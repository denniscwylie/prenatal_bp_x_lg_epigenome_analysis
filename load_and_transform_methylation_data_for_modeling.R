#!/usr/bin/env Rscript

library(dplyr)
library(data.table)
library(tidyr)

source("rrbs_utils.R")

## =============================================================================
## read in methylation data
## (after intersection with merged-and-trimmed set of genomic ranges constructed
##  in estimate_local_methylation_rates.R)
## -----------------------------------------------------------------------------
theBeds = list.files("coverage_dedup_intersected", pattern="bed")
theBeds = paste0("coverage_dedup_intersected/", theBeds)
names(theBeds) = gsub("^.*/|\\.bed\\.gz$", "", theBeds)
##
system("mkdir coverage_dedup_collapsed", intern=TRUE)
for (theBedName in names(theBeds)) {
    theBed = theBeds[[theBedName]]
    bed = fread(theBed, data.table=FALSE, header=FALSE)
    colnames(bed) = c("seqname", "start", "end", "meth_pct")
    ## reassign seqname column to track individual genomic range identifier,
    ## not just chromosome (and renumber start and end positions accordingly):
    bed = renumber(bed)  ## renumber from rrbs_utils.R
    ## now calculate position-weighted average methylation rate for each
    ## genomic range from the merged-and-trimmed set:
    bed = bed %>%
        group_by(seqname) %>%
        summarize(meth_pct = mean(meth_pct, na.rm=TRUE)) %>%
        as.data.frame
    ## write out region-averaged methylation rates to tsv file:
    outFile = paste0("coverage_dedup_collapsed/", theBedName, ".tsv")
    write.table(bed, outFile, sep="\t", row.names=FALSE, quote=FALSE)
    R.utils::gzip(outFile, overwrite=TRUE)
}

## =============================================================================
## process resulting region-averaged methylation rates into one data.frame
## allScores, then apply x -> arcsin(sqrt(x)) transformation
## (treating x as fraction, not %age, thus requiring division by 100):
## -----------------------------------------------------------------------------
scoreFiles = list.files("coverage_dedup_collapsed", pattern="tsv")
scoreFiles = paste0("coverage_dedup_collapsed/", scoreFiles)
names(scoreFiles) = gsub("^.*/|\\.tsv\\.gz$", "", scoreFiles)
## read in methylation rate ("score") files, pull together into one data.frame:
allScores = sapply(scoreFiles, function(.) {
    out = fread(., data.table=FALSE)
    return(structure(out[ , 2], names=out[ , 1]))
})
## arcsin(sqrt(...)) transform:
allScores = asin(sqrt(allScores / 100))

## =============================================================================
## read in sample annotation information (needed for linear modeling)
## -----------------------------------------------------------------------------
annot = read.csv("rrbs_annotation.csv", row.names=1)
annot = annot[colnames(allScores), ]
annot$Treatment = factor(
    as.character(annot$Treatment),
    levels = c("Corn Oil", "BPA (50 ug/kg)",
               "Mixed BP (50 ug/kg)", "Mixed BP (150 ug/kg)")
)
annot$Batch = factor(annot$Batch)
