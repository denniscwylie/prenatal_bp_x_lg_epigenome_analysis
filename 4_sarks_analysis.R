#!/usr/bin/env Rscript

## =============================================================================
## configure java memory options, load rJava and start it with .jinit()
## -----------------------------------------------------------------------------
options(java.parameters = '-Xmx128G')  ## may require adjustment for machines
                                       ## with less than 128G of RAM available
library(rJava)
.jinit()

## =============================================================================
## load other required libraries (*after* configuring and loading rJava)
## -----------------------------------------------------------------------------
library(data.table)
library(dplyr)
library(sarks)
library(tidyr)
##
source("sarks_utils.R")

## =============================================================================
## read in sequences (fasta file) and scores (tsv format) for sarks-ing
## - change analysisSuffix and re-run for various different analysis options
##   as indicated below
## -----------------------------------------------------------------------------
## (genomic_range_seqs.fa.gz constructed in 3_extract_genomic_range_seqs.R)
seqs = toupper(unlist(seqinr::read.fasta("genomic_range_seqs.fa.gz",
                                         as.string=TRUE)))
analysisSuffix = "_f" ## for female (with LG covariate); options here are:
                      ## _f, _m, _f_nolg, _m_nolg
allScores = read.table(paste0("lm_coefficients", analysisSuffix, ".tsv.gz"),
                       sep="\t", row.names=1, header=TRUE, check.names=FALSE)

## =============================================================================
## loop through BPA group coefficient columns in allScores,
## running sarks separately for each looking for both +vely and -vely correlated
## motif k-mers:
## -----------------------------------------------------------------------------
allPeaks = list()
allThresholds = list()
allFprs = list()
for (varName in colnames(allScores)[7:9]) {
    scores = structure(allScores[ , varName],
                       names=rownames(allScores))
    scores = scores[names(seqs)]
    ##
    hw = 2500  ## smoothing window half-width parameter for sarks
    sl = 3     ## spatial smoothing window (full) length for sarks
    nThreads = 12  ## number of threads for parallel sarksing
    filt = sarksFilters(halfWindow = hw,
                        spatialLength = sl,
                        minGini = 1.1)
    ##
    ## =========================================================================
    ## +vely correlated sarks analysis
    ## -------------------------------------------------------------------------
    posKey = paste0(gsub(" |\\(|/|\\)", "_", varName), "pos")
    sarksPos = Sarks(seqs, scores,
                     halfWindow=hw[[1]], spatialLength=sl, nThreads=nThreads)
    permDistPos = permutationDistribution(sarksPos, reps=100, filters=filt,
                                          seed=123)
    foundThresholdPos = findSarksThreshold(sarksPos, filt, permDistPos,
                                           minPeaks=5000, maxPeaks=50000,
                                           start=10)
    nSigPos = max(foundThresholdPos$nSig, 3.0)
    threshPos = permutationThresholds(
        filters=filt, permDist=permDistPos, nSigma=nSigPos
    )    
    peaksPos = mergedKmerSubPeaks(sarksPos,
                                  filters=filt, thresholds=threshPos, kMax=24)
    allPeaks[[posKey]] = peaksPos
    kmersPos = unique(peaksPos$kmer)
    kmersPos = kmersPos[!grepl("\\$", kmersPos)]
    ## 
    fprPos = estimateFalsePositiveRate(sarksPos, 250,
                                       filt, threshPos, seed=-123)
    fprPos$ci
    allThresholds[[posKey]] = foundThresholdPos
    allFprs[[posKey]] = fprPos
    ##
    ## =========================================================================
    ## -vely correlated sarks analysis
    ## -------------------------------------------------------------------------
    negKey = paste0(gsub(" |\\(|/|\\)", "_", varName), "neg")
    sarksNeg = Sarks(seqs, -scores,
                     halfWindow=hw[[1]], spatialLength=sl, nThreads=12)
    permDistNeg = permutationDistribution(sarksNeg, reps=100, filters=filt,
                                          seed=123)
    foundThresholdNeg = findSarksThreshold(sarksNeg, filt, permDistNeg,
                                           minPeaks=5000, maxPeaks=50000,
                                           start=10)
    nSigNeg = max(foundThresholdNeg$nSig, 3.0)    
    threshNeg = permutationThresholds(
        filters=filt, permDist=permDistNeg, nSigma=nSigNeg
    )
    peaksNeg = mergedKmerSubPeaks(sarksNeg,
                                  filters=filt, thresholds=threshNeg, kMax=24)
    allPeaks[[negKey]] = peaksNeg
    kmersNeg = unique(peaksNeg$kmer)
    kmersNeg = kmersNeg[!grepl("\\$", kmersNeg)]
    ##
    fprNeg = estimateFalsePositiveRate(sarksNeg, 250,
                                       filt, threshNeg, seed=-123)
    fprNeg$ci
    allThresholds[[negKey]] = foundThresholdNeg
    allFprs[[negKey]] = fprNeg
}

## =============================================================================
## filter list of results to retain only those for which suitably correlative
## motifs were found, then combine them into one big data.frame (allPeaks)
## -----------------------------------------------------------------------------
allPeaks = allPeaks[sapply(allPeaks, nrow) > 0]
allFprs = allFprs[names(allPeaks)]
for (key in names(allPeaks)) {
    allPeaks[[key]]$analysis = key
    allFprs[[key]]$analysis = key
}
allPeaks = do.call(rbind, allPeaks)
## write results out to tsv file
outFile = paste0("bpa_groups", analysisSuffix, "_sarks_peaks_alltogether.tsv")
write.table(allPeaks, outFile,
            sep="\t", row.names=FALSE, quote=FALSE)
R.utils::gzip(outFile, overwrite=TRUE)
saveRDS(allFprs,
        paste0("bpa_groups", analysisSuffix, "_sarks_fprs.rds"))
