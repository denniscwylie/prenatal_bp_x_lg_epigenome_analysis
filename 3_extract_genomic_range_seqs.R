#!/usr/bin/env Rscript

library(seqinr)
library(data.table)

source("rrbs_utils.R")

## all bed files in coverage_dedup_collapsed based on same
## merged-and-trimmed set of genomic ranges, so can use any one for
## this script:
aPostIntersectionBedFile = "coverage_dedup_collapsed/9M1.tsv.gz"
bed = fread(aPostIntersectionBedFile, data.table=FALSE, header=TRUE)
##
seqs = unique(bed$seqname)
names(seqs) = seqs
##
seqs = sapply(seqs, function(sn) {
    substr(ratGenome[[gsub("_(\\d+-\\d+)$", "", sn)]],
    as.integer(gsub("^.*_(\\d+)-\\d+$", "\\1", sn)),
    as.integer(gsub("^.*_\\d+-(\\d+)$", "\\1", sn)))
})
##
seqinr::write.fasta(as.list(seqs), names=names(seqs), as.string=TRUE,
                    file.out = "genomic_range_seqs.fa")
system("bgzip -f genomic_range_seqs.fa")
