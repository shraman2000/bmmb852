#!/usr/bin/env Rscript
#
# Evaluate a differential-expression result against the simulation ground truth.
#
# The simulation (simulated_counts.csv) labels every gene 'changed' or 'unchanged'
# (column 'status') and 'pass'/'fail' for coverage (column 'filter'). A method
# (edgeR / DESeq2) reports an FDR for the genes it retained; genes it dropped for
# low counts are absent from its output and are scored here as 'not significant'.
#
# Confusion matrix over ALL simulated genes (positive = truly 'changed'; called = FDR < ALPHA):
#   TP  changed   & FDR <  ALPHA
#   FP  unchanged & FDR <  ALPHA
#   TN  unchanged & FDR >= ALPHA (or dropped)
#   FN  changed   & FDR >= ALPHA (or dropped)
#
# Run from the PROJECT ROOT:
#   Rscript src/evaluate.r RESULTS.csv TRUTH.csv
#   e.g.   Rscript src/evaluate.r edger.csv simulated_counts.csv

ALPHA  = 0.05   # FDR significance threshold
N_SHOW = 6      # how many example FP / FN genes to print

args <- commandArgs(trailingOnly = TRUE)
if (length(args) < 2) stop("Usage: Rscript src/evaluate.r RESULTS.csv TRUTH.csv")
RESULTS <- args[1]
TRUTH   <- args[2]

cat("# Results :", RESULTS, "\n")
cat("# Truth   :", TRUTH,   "\n")
res   <- read.csv(RESULTS, stringsAsFactors = FALSE)
truth <- read.csv(TRUTH,   stringsAsFactors = FALSE)

idcol <- function(d) { h <- names(d); c(h[tolower(h) %in% c("id","gene","geneid","name")], "id")[1] }
rid <- idcol(res); tid <- idcol(truth)
fcol <- names(res)[tolower(names(res)) %in% c("fdr","padj","adj.p.val","qvalue")][1]
if (is.na(fcol)) stop("No FDR/padj column found in ", RESULTS)

# join the full truth table with the method's FDR; genes the method dropped -> FDR = 1
m <- merge(truth[, c(tid, "status", "filter")], res[, c(rid, fcol)],
           by.x = tid, by.y = rid, all.x = TRUE)
names(m)[names(m) == fcol] <- "FDR"
m$FDR[is.na(m$FDR)] <- 1

changed <- tolower(m$status) == "changed"
called  <- m$FDR < ALPHA
TP <- sum( changed &  called)
FP <- sum(!changed &  called)
TN <- sum(!changed & !called)
FN <- sum( changed & !called)
dropped <- sum(!(m[[tid]] %in% res[[rid]]))

cat(sprintf("# Genes (truth): %d   retained by method: %d   dropped by filter: %d   ALPHA=%.3g\n",
            nrow(m), nrow(res), dropped, ALPHA))
cat("\nConfusion matrix (positive = changed; called = FDR <", ALPHA, ")\n")
cat(sprintf("  TP = %5d   changed & significant\n",       TP))
cat(sprintf("  FP = %5d   unchanged & significant\n",     FP))
cat(sprintf("  TN = %5d   unchanged & not significant\n", TN))
cat(sprintf("  FN = %5d   changed & not significant\n",   FN))

sens <- TP/(TP+FN); spec <- TN/(TN+FP)
prec <- if (TP+FP > 0) TP/(TP+FP) else NA
acc  <- (TP+TN)/(TP+FP+TN+FN)
f1   <- if (!is.na(prec) && prec+sens > 0) 2*prec*sens/(prec+sens) else NA
den  <- sqrt(prod(c(TP+FP, TP+FN, TN+FP, TN+FN)))
mcc  <- if (den > 0) (TP*TN - FP*FN)/den else NA
cat("\nScores\n")
cat(sprintf("  Sensitivity/recall = %.3f   (TP / changed)\n",   sens))
cat(sprintf("  Specificity        = %.3f   (TN / unchanged)\n", spec))
cat(sprintf("  Precision/PPV      = %.3f   (TP / called)\n",    prec))
cat(sprintf("  Accuracy           = %.3f\n", acc))
cat(sprintf("  F1                 = %.3f\n", f1))
cat(sprintf("  MCC                = %.3f   (single-number score, -1..1)\n", mcc))

# example FP / FN genes with their simulated per-sample counts, to explain the calls
samples <- setdiff(names(truth), c(tid, "status", "filter"))
examples <- function(mask, label) {
  if (!any(mask)) { cat("#", label, ": none\n"); return(invisible()) }
  sub <- m[mask, ]
  sub <- sub[order(sub$FDR), ][seq_len(min(N_SHOW, nrow(sub))), ]
  tc  <- truth[match(sub[[tid]], truth[[tid]]), c(tid, "filter", samples)]
  out <- data.frame(tc, FDR = signif(sub$FDR, 3), check.names = FALSE, row.names = NULL)
  cat("#", label, "examples:\n"); print(out, row.names = FALSE)
}
cat("\n")
examples(!changed &  called, "False positives (unchanged, called significant)")
examples( changed & !called, "False negatives (changed, missed)")
cat("# Done.\n")
