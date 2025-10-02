#!/usr/bin/env Rscript

source("load_and_transform_methylation_data_for_modeling.R")

## =============================================================================
## run linear models (one per genomic range), assembling coefficients into
## data.frame (one row per genomic range, one column per term in model)
## -----------------------------------------------------------------------------
allCoefs = apply(allScores, MARGIN=1, FUN=function(score) {
    coef(lm(score ~ Batch + LG_Scaled + Treatment, data=annot))
})
allCoefNames = Reduce(union, lapply(allCoefs, names))
allCoefs = t(sapply(allCoefs, function(.) {.[allCoefNames]}))
## write matrix of linear model coefficients out as tsv file:
write.table(data.frame(seq=rownames(allCoefs), allCoefs, check.names=FALSE),
            "lm_coefficients.tsv",
            sep="\t", row.names=FALSE, quote=FALSE)
R.utils::gzip("lm_coefficients.tsv", overwrite=TRUE)

## =============================================================================
## linear modeling as above, but for female individuals only:
## -----------------------------------------------------------------------------
fem = rownames(annot)[annot$Sex == "Female"]
allCoefsF = apply(allScores[ , fem], MARGIN=1, FUN=function(score) {
    coef(lm(score ~ Batch + LG_Scaled + Treatment, data=annot[fem, ]))
})
allCoefNames = Reduce(union, lapply(allCoefsF, names))
allCoefsF = t(sapply(allCoefsF, function(.) {.[allCoefNames]}))
## 
write.table(data.frame(seq=rownames(allCoefsF), allCoefsF, check.names=FALSE),
            "lm_coefficients_f.tsv",
            sep="\t", row.names=FALSE, quote=FALSE)
R.utils::gzip("lm_coefficients_f.tsv", overwrite=TRUE)

## =============================================================================
## linear modeling as above, but for male individuals only:
## -----------------------------------------------------------------------------
mal = rownames(annot)[annot$Sex == "Male"]
allCoefsM = apply(allScores[ , mal], MARGIN=1, FUN=function(score) {
    coef(lm(score ~ Batch + LG_Scaled + Treatment, data=annot[mal, ]))
})
allCoefNames = Reduce(union, lapply(allCoefsM, names))
allCoefsM = t(sapply(allCoefsM, function(.) {.[allCoefNames]}))
## 
write.table(data.frame(seq=rownames(allCoefsM), allCoefsM, check.names=FALSE),
            "lm_coefficients_m.tsv",
            sep="\t", row.names=FALSE, quote=FALSE)
R.utils::gzip("lm_coefficients_m.tsv", overwrite=TRUE)
