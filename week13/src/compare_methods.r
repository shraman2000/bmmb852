#!/usr/bin/env Rscript
#
# Compare two DE methods (edgeR vs DESeq2) against the simulation ground truth.
# Reports each method's confusion matrix + scores over ALL simulated genes, and
# how often the two methods agree on the per-gene 'significant' call.
#
# Run from the PROJECT ROOT:
#   Rscript src/compare_methods.r TRUTH.csv A.csv B.csv
#   e.g.   Rscript src/compare_methods.r simulated_counts.csv edger.csv deseq2.csv

ALPHA <- 0.05
args  <- commandArgs(trailingOnly = TRUE)
if (length(args) < 3) stop("Usage: Rscript src/compare_methods.r TRUTH.csv A.csv B.csv")
TRUTH <- args[1]; FA <- args[2]; FB <- args[3]

idcol <- function(d) { h <- names(d); c(h[tolower(h) %in% c("id","gene","geneid","name")], "id")[1] }
fcolf <- function(d) names(d)[tolower(names(d)) %in% c("fdr","padj","adj.p.val","qvalue")][1]

truth <- read.csv(TRUTH, stringsAsFactors = FALSE)
tid   <- idcol(truth)

joined <- function(path) {
  r   <- read.csv(path, stringsAsFactors = FALSE)
  rid <- idcol(r); fc <- fcolf(r)
  m <- merge(truth[, c(tid, "status")], r[, c(rid, fc)], by.x = tid, by.y = rid, all.x = TRUE)
  names(m)[names(m) == fc] <- "FDR"; m$FDR[is.na(m$FDR)] <- 1
  m
}
metrics <- function(m) {
  changed <- tolower(m$status) == "changed"; called <- m$FDR < ALPHA
  TP<-sum(changed&called); FP<-sum(!changed&called); TN<-sum(!changed&!called); FN<-sum(changed&!called)
  sens<-TP/(TP+FN); spec<-TN/(TN+FP); prec<-if(TP+FP>0)TP/(TP+FP) else NA
  f1<-if(!is.na(prec)&&prec+sens>0)2*prec*sens/(prec+sens) else NA
  den<-sqrt(prod(c(TP+FP,TP+FN,TN+FP,TN+FN))); mcc<-if(den>0)(TP*TN-FP*FN)/den else NA
  c(TP=TP,FP=FP,TN=TN,FN=FN,sens=sens,spec=spec,prec=prec,f1=f1,mcc=mcc)
}
A <- joined(FA); B <- joined(FB)
mA <- metrics(A); mB <- metrics(B)
pr <- function(n,x) cat(sprintf("%-12s TP=%d FP=%d TN=%d FN=%d | sens=%.3f spec=%.3f prec=%.3f F1=%.3f MCC=%.3f\n",
                                n, x["TP"],x["FP"],x["TN"],x["FN"],x["sens"],x["spec"],x["prec"],x["f1"],x["mcc"]))
cat("# Performance vs simulation truth (all genes, FDR <", ALPHA, ")\n")
pr(basename(FA), mA); pr(basename(FB), mB)

# gene-level agreement on the 'significant' call
mm <- merge(A[, c(tid,"FDR")], B[, c(tid,"FDR")], by = tid, suffixes = c(".A",".B"))
cA <- mm$FDR.A < ALPHA; cB <- mm$FDR.B < ALPHA
cat(sprintf("\n# Agreement on 'significant' across %d shared genes\n", nrow(mm)))
cat(sprintf("  both significant   : %d\n", sum(cA & cB)))
cat(sprintf("  both not sig.      : %d\n", sum(!cA & !cB)))
cat(sprintf("  only %-11s: %d\n", basename(FA), sum(cA & !cB)))
cat(sprintf("  only %-11s: %d\n", basename(FB), sum(!cA & cB)))
cat(sprintf("  agreement          : %.1f%%\n", 100*mean(cA == cB)))
cat(sprintf("\n# Higher MCC (more accurate on this run): %s\n",
            if (mB["mcc"] > mA["mcc"]) basename(FB) else basename(FA)))
