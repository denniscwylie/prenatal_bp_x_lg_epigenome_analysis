#!/usr/bin/env Rscript

library(bedtoolsr)
library(data.table)
library(dplyr)
library(seqinr)
library(tidyr)
library(txtplot)

source("rrbs_utils.R")

## =============================================================================
## load rat genome into character vector
## -----------------------------------------------------------------------------
ratGenomeFile = "Rattus_norvegicus.mRatBN7.2.dna.toplevel.fa"
## download.file(
##     paste0("http://ftp.ensembl.org/pub/release-105/fasta/rattus_norvegicus/dna/",
##            paste0(ratGenomeFile, ".gz")),
##     paste0(ratGenomeFile, ".gz")
## )
## R.utils::gunzip(paste0(ratGenomeFile, ".gz"))
ratGenome = toupper(unlist(read.fasta(
    ratGenomeFile,
    as.string=TRUE
)))
ratGenomeNames = read.table("rat_refseq_chromosome_names.tsv",
                            sep="\t", header=TRUE, row.names=1)
##
ratGenome = ratGenome[names(ratGenome) %in% rownames(ratGenomeNames)]
names(ratGenome) = ratGenomeNames[as.character(names(ratGenome)), "RefSeq.Id"]

## =============================================================================
## read in bismark coverage files and identify data regions
## (separated by > 50 bp; see r=50 argument passed through
##  fileToRegions function along to identifyDataRegions function defined)
## -----------------------------------------------------------------------------
bisFiles = list.files("coverage_dedup", pattern="resorted.bismark.cov")
bisFiles = paste0("coverage_dedup/", bisFiles)
names(bisFiles) = gsub("^.*/|\\.sorted.*", "", bisFiles)
##
fileToRegions = function(f, r=50) {
    f = read.table(f, sep="\t", header=FALSE, row.names=NULL)
    colnames(f) = c("seqname", "start", "end",
                    "meth_pct", "n_meth", "n_unmeth")
    return(identifyDataRegions(f, r))  ## identifyDataRegions from rrbs_utils.R
}

## =============================================================================
## use bedtools (bedtoolsr::bt.merge and then system call to bedtools) to
## calculate merged coverage level of every position in genome;
## save output to merged_coverage.bed.gz file
## -----------------------------------------------------------------------------
set.seed(1234)
allUnion = fileToRegions(bisFiles[[1]])[ , 1:3]
cat(sum(allUnion[ , 3] - allUnion[ , 2]), "\n")
for (i in 2:length(bisFiles)) {
    fi = fileToRegions(bisFiles[i])
    allUnion = bt.merge(rbind(allUnion, fi) %>% arrange(seqname, start, end))
    colnames(allUnion) = c("seqname", "start", "end")
    cat(sum(fi[ , 3] - fi[ , 2]), " :: ",
        sum(allUnion[ , 3] - allUnion[ , 2]), "\n", sep="")
}
##
allExpanded = justExpandIt(allUnion)  ## justExpandIt from rrbs_utils.R
allExpanded$end = allExpanded$start + 1
write.table(allExpanded, "union.bed",
            sep="\t", col.names=FALSE, row.names=FALSE, quote=FALSE)
R.utils::gzip("union.bed", overwrite=TRUE)
##
bisBeds = lapply(bisFiles, read.table,
                 sep="\t", header=FALSE, row.names=NULL)
combBed = do.call(rbind, bisBeds)
##
combBed = combBed %>% arrange(V1, V2, V3)
combBed$V3 = combBed$V3 + 1
write.table(combBed, "covdedup_combined_sorted.bed",
            sep="\t", col.names=FALSE, row.names=FALSE, quote=FALSE)
R.utils::gzip("covdedup_combined_sorted.bed", overwrite=TRUE)
##
allUnion = NULL
combBed = NULL
##
system(paste0("bedtools coverage",
              " -a union.bed.gz",
              " -b covdedup_combined_sorted.bed.gz",
              " | gzip > merged_coverage.bed.gz"),
       intern = TRUE)

## =============================================================================
## filter genomic positions down to those with coverage in >= 25 samples
## and then merge resulting +/- 50 bp regions surrounding remaining positions
## to obtain set of genomic ranges for further analysis
## -----------------------------------------------------------------------------
covCounts = fread("merged_coverage.bed.gz", data.table=FALSE)
colnames(covCounts) = c("seqname", "start", "end",
                        "depth", "nbases", "size", "pct")
## filter positions:
covCounts25 = covCounts %>% filter(depth >= 25)
covCounts25m = covCounts25[ , 1:3]
## expand positions into +/- 50 bp regions centered on remaining positions:
covCounts25m$start = covCounts25$start - 50
covCounts25m$end = covCounts25m$end + 50
## merge overlapping expanded regions:
covCounts25m = bedtoolsr::bt.merge(covCounts25m)
colnames(covCounts25m) = c("seqname", "start", "end")
covCounts25m$end = covCounts25m$end - 1
## expand covCounts25m to have one row per position:
covCounts25 = justExpandIt(covCounts25m)
rownames(covCounts25) = paste0(covCounts25$seqname, "_", covCounts25$start)

## =============================================================================
## loop through samples and intersect methylation data with merged-and-trimmed
## set of genomic ranges defined above
## -----------------------------------------------------------------------------
for (bisFilename in names(bisFiles)) {
    ## read in bismark coverage file as data.frame:
    fi = fread(bisFiles[bisFilename], data.table=FALSE)
    colnames(fi) = c("seqname", "start", "end",
                     "meth_pct", "n_meth", "n_unmeth")
    rownames(fi) = paste0(fi$seqname, fi$start)
    ## expand to one row per position:
    fi = expandIt(fi, r=50, renumber=FALSE)
    rownames(fi) = paste0(gsub("_\\d+$", "", fi$seqname), "_", fi$start)
    ## convert to (named) numeric vector mapping position to methylation %age:
    fi = structure(fi$meth_pct, names=rownames(fi))
    ## add methylation %age in as column to covCounts25 (for this sample):
    fiint = covCounts25
    fiint$meth_pct = fi[rownames(fiint)]
    ## write resulting data.frame out as bed file:
    fiintFile = paste0("coverage_dedup_intersected/", bisFilename, ".bed")
    write.table(fiint, fiintFile,
                sep="\t", col.names=FALSE, row.names=FALSE, quote=FALSE)
    R.utils::gzip(fiintFile, overwrite=TRUE)
}
