## -----------------------------------------------------------------
dnaRevComp = function(s) {
    if (length(s) > 1) {return(sapply(s, dnaRevComp))}
    dnaComplements = c(A="T", C="G", G="C", N="N", T="A")
    return(paste(rev(dnaComplements[ strsplit(s, split="")[[1]] ]),
                 collapse = ""))
}

kmerCounts = function(seq, k, alphabet, overlap=TRUE) {
    if (is.numeric(k)) {
        chars = lapply(1:k, function(...) {alphabet})
        k = apply(X = do.call(expand.grid, chars),
                  MARGIN = 1,
                  FUN = function(x) paste(x, collapse=""))
    }
    names(k) = k
    if (overlap) {
        return(data.frame(lapply(k, function(km) {
            nchar(gsub("[^_]+", "",
                       gsub(paste0("(?=", km, ")"), "_",
                            toupper(seq), perl=TRUE)))
        }), check.names=FALSE))
    } else {
        return(data.frame(lapply(k, function(km) {
            nchar(gsub("[^_]+", "", gsub(km, "_", toupper(seq))))
        }), check.names=FALSE))
    }
}

orientSeqs = function(seqs, representative, k=4, alphabet=NA) {
    if (length(seqs) == 1) {return(seqs)}
    names(seqs) = seqs
    if (is.na(alphabet)) {
        alphabet = sort(unique(unlist(strsplit(kmers, split=""))))
    }    
    seqKmers = kmerCounts(seqs, k, alphabet, overlap=TRUE)
    revComps = sapply(seqs, dnaRevComp)
    revKmers = kmerCounts(revComps, k, alphabet, overlap=TRUE)
    reverse = rep(FALSE, length(seqs))
    repKmers = as.numeric(seqKmers[representative, ])
    for (i in 1:length(seqs)) {
        if (sum(as.numeric(revKmers[i, ]) * repKmers) >
            sum(as.numeric(seqKmers[i, ]) * repKmers)) {
            reverse[i] = TRUE
        }
    }
    return(ifelse(reverse, revComps, seqs))
}

## -----------------------------------------------------------------------------
clusterKmers = function(kmers, k=4, directional=FALSE,
                        boundary=FALSE,
                        hamming=FALSE,
                        nClusters=NA, msa=TRUE, remove=character(0)) {
    require(msa)
    if (!hamming) {
        kmers = kmers[nchar(kmers) >= k]
    }
    if (boundary) {kmers = paste0("0", kmers, "1")}
    names(kmers) = kmers
    if (boundary) {names(kmers) = substr(kmers, 2, nchar(kmers)-1)}
    alphabet = sort(unique(unlist(strsplit(kmers, split=""))))
    alphabet = setdiff(alphabet, remove)
    if (hamming) {
        hamdist = function(s, t) {
            n = max(nchar(s), nchar(t))
            out = 0
            for (i in 1:n) {
                out = out + (substr(s, i, i) != substr(t, i, i))
            }
            return(out)
        }
        d = outer(kmers, kmers, hamdist)
        rownames(d) = colnames(d) = names(kmers)
    } else {
        kCounts = kmerCounts(kmers, k, alphabet, overlap=TRUE)
        if (!directional) {
            unorientedTetramers = sort(unique(sapply(
                colnames(kCounts),
                function(km) {min(km, dnaRevComp(km))}
            )))
            tetraCountsUnorient = list()
            for (col in unorientedTetramers) {
                if (col == dnaRevComp(col)) {
                    tetraCountsUnorient[[col]] = kCounts[[col]]
                } else {
                    tetraCountsUnorient[[col]] = kCounts[[col]] +
                                                 kCounts[[dnaRevComp(col)]]
                }
            }
            kCounts = tetraCountsUnorient
        }
        kCounts = data.frame(kCounts, row.names=kmers, check.names=FALSE)
        kCounts = kCounts[ , colSums(kCounts) > 0]
        ##
        pq = as.matrix(kCounts) %*% t(as.matrix(kCounts))
        p2 = rowSums(kCounts^2)
        d = 1 - pq / (outer(p2, p2, `+`) - pq)
        rownames(d) = colnames(d) = rownames(kCounts)
        diag(d) = Inf
        d[d == 0] = min(d[d > 0]) / 2
        diag(d) = 0
        d[is.na(d)] = 1  ## needed in case remove argument is non-empty
    }
    ddist = as.dist(d)
    ##
    hcout = hclust(ddist, method="average")
    if (is.na(nClusters)) {
        suppressMessages(library(cluster))
        integralOptimize = function(f, lower, upper, resolution=10) {
            testPoints = unique(round(seq(lower, upper, by=(upper-lower)/(resolution-1))))
            if (testPoints[length(testPoints)] < upper) {
                testPoints = c(testPoints, upper)
            }
            testVals = sapply(testPoints, f)
            testMax = which.max(testVals)
            newLower = testPoints[ifelse(testMax == 1, testMax, testMax-1)]
            newUpper = testPoints[ifelse(testMax == length(testPoints), testMax, testMax+1)]
            if (newUpper <= (newLower+2)) {
                return(testPoints[testMax])
            } else {
                return(integralOptimize(f, newLower, newUpper, resolution))
            }
        }
        ctouts = data.frame(cutree(hcout, k=2:(nrow(d)-1)), check.names=FALSE)
        nClusters = integralOptimize(
            f = function(nc) {
                mean(cluster:::silhouette.default(ctouts[ , as.character(nc)],
                                                  ddist)[ , 3])
            },
            lower = 2,
            upper = nrow(d)-1
        )
    }
    ctout = cutree(hcout, k=nClusters)
    clusters = lapply(1:max(ctout), function(cl) {d[ctout==cl, ctout==cl, drop=FALSE]})
    if (boundary) {
        clusters = lapply(clusters, function(cl) {
            rownames(cl) = colnames(cl) = gsub("^0|1$", "", colnames(cl))
            return(cl)
        })
    }
    clustReps = sapply(clusters, function(d) {
        rownames(d)[which.min(rowMeans(d))]
    })
    names(clusters) = clustReps
    ##
    out = list(clust=lapply(clusters, rownames), dissim=clusters)
    names(out$clust) = clustReps
    if (msa) {
        msas = list()
        processSeqs = ifelse(directional, function(x, ...) {x}, orientSeqs)
        for (clust in clustReps) {
            if (nrow(clusters[[clust]]) > 1) {
                sink("/dev/null")
                msas[[clust]] = msa(
                    gsub("^0|1$", "", processSeqs(
                        rownames(clusters[[clust]]),
                        clust,
                        alphabet = alphabet
                    )),
                    type = if (length(alphabet) == 4) {"dna"} else {"protein"}
                )
                sink()
            } else {
                msas[[clust]] = NA
            }
        }
        out$msa = msas
        out$consensus = sapply(msas, function(msa) {
            if (is.na(msa)) {return(NA)} else {return(msaConsensusSequence(msa))}
        })
        out$consensus[is.na(out$consensus)] = gsub(
            "^0|1$",
            "", 
            unlist(out$clust[is.na(out$consensus)])
        )
    }
    return(out)
}


## -----------------------------------------------------------------------------
sarksData = function(sarks, blockInfo=NULL,
                     spatial=FALSE, halfWindow=NULL) {
    y = blockScores(sarks)
    blockBounds = sarks$getBounds()
    sarksData = data.frame(
        yhat = sarks$getYhat(),
        si = sarks$getSuffixArray()
    )
    if (spatial) {
        sarksData$yhat = sarks$getYdoubleHat()
    }
    sarksData$bi = sarks$sourceBlock(rJava::.jnull('[I')) + 1
    sarksData$yi = y[sarksData$bi]
    sarksData$wi = sarksData$si - blockBounds[sarksData$bi]
    sarksData$block_id = sarks$getTranscripts()[sarksData$bi]
    if (length(halfWindow) > 0) {
        sarksData$yhat = ((1 + 2*halfWindow) / (2*halfWindow)) *
                         (sarksData$yhat -
                          (sarksData$yi / (2*halfWindow)))
    }
    if (length(blockInfo) > 0) {
        sarksData = cbind(sarksData,
                          blockInfo[sarksData$block_id, , drop=FALSE])
    }
    return(sarksData)
}

sarksCorPlot = function(sarks, nup=0, blockInfo=NULL,
                        spatial=FALSE, halfWindow=NULL,
                        baseline=TRUE, points=TRUE, smooth=TRUE) {
    require(ggplot2)
    sarksData = sarksData(sarks, blockInfo=blockInfo,
                          spatial=spatial, halfWindow=halfWindow)
    facetCols = character(0)
    if (length(blockInfo) > 0) {
        facetCols = colnames(blockInfo)
    }
    cors = eval(parse(text=paste0(
        "group_by(sarksData, ",
        paste(c("wi", colnames(blockInfo)), collapse=", "),
        ")"
    )))
    cors = cors %>% summarize(## pearson = cor(yhat, yi),
                              spearman = cor(yhat, yi, method="spearman"))
    gg = ggplot(cors, aes(x=wi-(nup-1), y=spearman))
    if (length(facetCols) == 1) {
        gg = gg + eval(parse(text=paste0("facet_wrap(~ ", facetCols, ")")))
    } else if (length(facetCols) == 2) {
        gg = gg + eval(parse(text=paste0("facet_grid(",
                                         facetCols[[1]], " ~ ",
                                         facetCols[[2]], ")")))
    }
    if (baseline) {
        gg = gg + geom_hline(yintercept=0, color="gray")
    }
    if (points) {
        gg = gg + geom_point(size=0.5)
    }
    if (smooth) {
        gg = gg + stat_smooth(
            method='loess', method.args=list(degree=1), span=0.33
        )
    }
    return(gg)
}


## -----------------------------------------------------------------------------
scoreBoxByKmer = function(scores, seqs, kmers,
                          violin=FALSE, points=TRUE,
                          pointSize=4, pointColor="black") {
    require(ggplot2)
    commonNames = intersect(names(scores), names(seqs))
    scores = scores[commonNames]
    seqs = seqs[commonNames]
    kmMatch = rep("-", length(commonNames))
    names(kmMatch) = commonNames
    for (km in rev(kmers)) {
        kmMatch[grepl(km, commonNames)] = km
    }
    kmMatch = factor(kmMatch, levels=c(rev(kmers), "-"))
    ggd = data.frame(score=scores, seq=seqs, kmer=kmMatch)
    gg = ggplot(ggd, aes(x=kmer, y=score))
    if (violin) {
        gg = gg + geom_violin(scale = "width")
    } else {
        gg = gg + geom_boxplot(outlier.shape=NA)
    }
    if (points) {
        gg = gg + geom_point(shape="|", size=pointSize, alpha=0.3,
                             color=pointColor)
    }
    gg = gg + coord_flip()
    return(gg)
}


## -----------------------------------------------------------------------------
findSarksThreshold = function(sarks, filters, permDist,
                              minPeaks=10, maxPeaks=1000,
                              start=100, adj=1.05, maxAttempts=25,
                              ...) {
    nSig = start
    thresholds = permutationThresholds(filters, permDist, nSig)
    ## peaks = kmerPeaks(sarks, filters, thresholds, ...)
    peaks = mergedKmerSubPeaks(sarks, filters, thresholds, ...)
    nAttempts = 0
    done = (nrow(peaks) >= minPeaks) && (nrow(peaks) <= maxPeaks)
    while (!done) {
        if (nrow(peaks) < minPeaks) {
            nSigNew = round(nSig / adj)
            if (nSigNew == nSig) {nSigNew = nSigNew - 1}
        } else {
            nSigNew = round(nSig * adj)
            if (nSigNew == nSig) {nSigNew = nSigNew + 1}
        }
        nSig = nSigNew
        thresholds = permutationThresholds(filters, permDist, nSig)
        ## peaks = kmerPeaks(sarks, filters, thresholds, ...)
        peaks = mergedKmerSubPeaks(sarks, filters, thresholds, ...)
        peaks = peaks %>% arrange(-peaks$windowed)
        nAttempts = nAttempts + 1
        done = ((nrow(peaks) >= minPeaks) && (nrow(peaks) <= maxPeaks)) ||
               (nAttempts > maxAttempts)
    }
    return(list(nSigma=nSig, thresholds=thresholds, peaks=peaks))
}
