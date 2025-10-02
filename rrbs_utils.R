#!/usr/bin/env Rscript

if (!exists("ratGenome")) {
    ratGenome = toupper(unlist(seqinr::read.fasta(
        "Rattus_norvegicus.mRatBN7.2.dna.toplevel.fa",
        as.string=TRUE
    )))
    ratGenomeNames = read.table("rat_refseq_chromosome_names.tsv",
                                sep="\t", header=TRUE, row.names=1)
    ratGenome = ratGenome[names(ratGenome) %in% rownames(ratGenomeNames)]
    names(ratGenome) = ratGenomeNames[as.character(names(ratGenome)),
                                      "RefSeq.Id"]    
}

identifyDataRegions = function(x, r, seqname=NULL) {
    if (length(seqname) == 0) {
        return(do.call(rbind, lapply(names(ratGenome), function(sn) {
            identifyDataRegions(x, r, seqname=sn)
        })))
    }
    x = x[x$seqname == seqname, ]
    x = x[order(x$start), ]
     ## assume here that all(x$start == x$end) is TRUE
    startDiffs = diff(x$start)
    if (r == 0) {
        startJumpLoci = 1 + which(startDiffs > 1)
    } else {
        startJumpLoci = 1 + which(startDiffs > (2*r))
    }
    endJumpLoci = startJumpLoci - 1
    startJumpLoci = c(1, startJumpLoci)
    endJumpLoci = c(endJumpLoci, nrow(x))
    starts = x[startJumpLoci, "start"] - r
    starts[starts < 1] = 1
    ends = x[endJumpLoci, "end"] + r
    ends[ends > nchar(ratGenome[[seqname]])] = nchar(ratGenome[[seqname]])
    return(data.frame(seqname=seqname, start=starts, end=ends))
}

justExpandIt = function(x, seqname=NULL) {
    if (length(seqname) == 0) {
        seqnames = intersect(names(ratGenome), x$seqname)
        return(do.call(rbind, lapply(seqnames, function(sn) {
            justExpandIt(x, seqname=sn)
        })))
    }
    regs = identifyDataRegions(x, r=0, seqname)
    ## regs$seqname = paste0(regs$seqname, "_", regs$start)
    x = x[x$seqname == seqname, ]
    x = x[order(x$start), ]
    out = do.call(rbind, mapply(function(sn, s, e) {
        data.frame(seqname=sn, start=s:e, end=s:e)
    }, regs$seqname, regs$start, regs$end, SIMPLIFY=FALSE))
    return(out)
}

expandIt = function(x, r, seqname=NULL, renumber=TRUE) {
    if (length(seqname) == 0) {
        return(do.call(rbind, lapply(names(ratGenome), function(sn) {
            expandIt(x, r, seqname=sn, renumber=renumber)
        })))
    }
    regs = identifyDataRegions(x, r, seqname)
    regs$seqname = paste0(regs$seqname, "_", regs$start)
    x = x[x$seqname == seqname, ]
    x = x[order(x$start), ]
    out = do.call(rbind, mapply(function(sn, s, e) {
        data.frame(seqname=sn, start=s:e, end=s:e)
    }, regs$seqname, regs$start, regs$end, SIMPLIFY=FALSE))
    regIdx = 1
    s = out$start
    mpin = x$meth_pct
    mpout = numeric(nrow(out))
    for (i in 1:nrow(x)) {
        if (i == nrow(x)) {
            regEnd = max(regs$end)
        } else {
            regEnd = min(x$start[i]+r, floor(x$start[i]+x$start[i+1])/2)
        }
        while (regIdx <= length(s) && s[regIdx] <= regEnd) {
            mpout[regIdx] = mpin[i]
            regIdx = regIdx + 1
        }
    }
    out$meth_pct = mpout
    if (renumber) {
        offset = as.integer(gsub("^.*_", "", out$seqname)) - 1
        out$start = out$start - offset
        out$end = out$end - offset
    }
    return(out)
}

averageBeds = function(beds) {
    require(data.table)
    out = fread(beds[1], data.table=FALSE)
    colnames(out) = c("seqname", "start", "end", "meth_pct")
    out$n = as.integer(!is.na(out$meth_pct))
    out$meth_pct[is.na(out$meth_pct)] = 0
    for (bed in beds[2:length(beds)]) {
        toAdd = fread(bed, data.table=FALSE)
        colnames(toAdd) = colnames(out)[1:ncol(toAdd)]
        out$n = out$n + !is.na(toAdd$meth_pct)
        toAdd$meth_pct[is.na(toAdd$meth_pct)] = 0
        out$meth_pct = out$meth_pct + toAdd$meth_pct
    }
    out$meth_pct = out$meth_pct / out$n
    return(out[ , c("seqname", "start", "end", "meth_pct")])
}

renumber = function(positional, regions=NULL, seqname=NULL) {
    if (length(regions) == 0) {
        regions = identifyDataRegions(positional, r=0)
    }
    if (length(seqname) == 0) {
        return(do.call(rbind, lapply(unique(regions$seqname), function(sn) {
            renumber(positional, regions, sn)
        })))
    }
    regions = regions[regions$seqname == seqname, ]
    positional = positional[positional$seqname == seqname, ]
    s = regions$start
    e = regions$end
    sn = positional$seqname
    sout = positional$start
    eout = positional$end
    offset = 1
    for (r in 1:nrow(regions)) {
        rRange = offset + (0:(e[r]-s[r]))
        sn[rRange] = paste0(sn[rRange], "_", s[r], "-", e[r])
        sout[rRange] = 1 + sout[rRange] - s[r]
        eout[rRange] = 1 + eout[rRange] - s[r]
        offset = offset + length(rRange)
    }
    positional$seqname = sn
    positional$start = sout
    positional$end = eout
    return(positional)    
}
