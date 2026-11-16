#!/usr/bin/env Rscript
#
# Build a TRANSCRIPT-level or GENE-level count matrix from salmon quant.sf files.
#
# Transcript-level counts are how salmon reports them (one row per transcript).
# Gene-level counts are the SUM of the transcript counts for all transcripts in a gene.
# Both matrices carry the common gene name on every row (parsed from the GTF).
#
# Run from the PROJECT ROOT (paths below are relative to the root):
#   Rscript src/build_count_matrix.r transcript   # -> results/transcript_counts.csv
#   Rscript src/build_count_matrix.r gene          # -> results/gene_counts.csv
#
# Gene mode consumes the transcript matrix, so run 'transcript' first (the Makefile does this).

# ---- Parameters (capitalized = meant to be edited) ----
DESIGN     = "design.csv"                  # sample sheet with a 'sample' column, one row per sample
SALMON_DIR = "counts"                      # salmon output lives at counts/<sample>/quant.sf
GTF        = "gtf/chr22.gtf"               # annotation carrying transcript_id, gene_id, gene_name
OUT_TX     = "results/transcript_counts.csv"   # transcript-level output
OUT_GENE   = "results/gene_counts.csv"         # gene-level output
# -------------------------------------------------------

suppressMessages(library(tximport))

args <- commandArgs(trailingOnly = TRUE)
MODE <- if (length(args) >= 1) args[1] else "transcript"
if (!MODE %in% c("transcript", "gene"))
  stop("Usage: Rscript src/build_count_matrix.r [transcript|gene]")

strip_ver <- function(x) sub("\\.[0-9]+$", "", x)   # ENST00000x.2 -> ENST00000x

# --- Parse the GTF once: transcript_id -> (gene_id, gene_name) ---
cat("# Parsing annotation from:", GTF, "\n")
raw <- readLines(GTF)
raw <- raw[!grepl("^#", raw)]
fields <- strsplit(raw, "\t")
feat   <- vapply(fields, function(z) z[3], character(1))
attr9  <- vapply(fields, function(z) z[9], character(1))
keep   <- which(feat == "transcript")
get_attr <- function(x, key) {
  pat <- paste0(key, ' "([^"]+)"')
  m <- regmatches(x, regexpr(pat, x))
  if (length(m) == 0) return(NA_character_)
  sub(pat, "\\1", m)
}
tx2gene <- data.frame(
  tx   = vapply(attr9[keep], get_attr, character(1), key = "transcript_id"),
  gene = vapply(attr9[keep], get_attr, character(1), key = "gene_id"),
  name = vapply(attr9[keep], get_attr, character(1), key = "gene_name"),
  stringsAsFactors = FALSE, row.names = NULL
)
# fall back to the Ensembl id when a gene_name is missing
blank <- is.na(tx2gene$name) | tx2gene$name == ""
tx2gene$name[blank] <- tx2gene$gene[blank]
cat("#  parsed", nrow(tx2gene), "transcripts from the GTF\n")

# helper: look up a column of tx2gene for a set of transcript ids, with a
# version-insensitive fallback (salmon headers and GTF ids sometimes disagree on .version)
lookup_by_tx <- function(tx_ids, col) {
  idx <- match(tx_ids, tx2gene$tx)
  if (mean(is.na(idx)) > 0.5)                       # most unmatched -> version mismatch
    idx <- match(strip_ver(tx_ids), strip_ver(tx2gene$tx))
  tx2gene[[col]][idx]
}

# --- Read the sample sheet and locate the salmon files ---
cat("# Reading sample sheet:", DESIGN, "\n")
design <- read.csv(DESIGN, stringsAsFactors = FALSE)
files  <- file.path(SALMON_DIR, design$sample, "quant.sf")
names(files) <- design$sample
missing <- files[!file.exists(files)]
if (length(missing)) stop("Missing salmon files:\n  ", paste(missing, collapse = "\n  "))

dir.create("results", showWarnings = FALSE)

if (MODE == "transcript") {
  cat("# Importing salmon counts at TRANSCRIPT level (txOut=TRUE)\n")
  txi <- tximport(files, type = "salmon", txOut = TRUE, dropInfReps = TRUE)
  m <- txi$counts                                   # estimated COUNTS, not TPM (txi$abundance)
  df <- data.frame(transcript = rownames(m), m, check.names = FALSE, row.names = NULL)
  df$name <- lookup_by_tx(df$transcript, "name")
  df <- df[, c("transcript", "name", design$sample)]
  cat("# Writing:", OUT_TX, "(", nrow(df), "transcripts )\n")
  write.csv(df, OUT_TX, row.names = FALSE, quote = FALSE)

} else {
  cat("# Building GENE level by summing the transcript matrix:", OUT_TX, "\n")
  if (!file.exists(OUT_TX))
    stop("Run transcript mode first to create ", OUT_TX)
  tx  <- read.csv(OUT_TX, stringsAsFactors = FALSE, check.names = FALSE)
  gid <- lookup_by_tx(tx$transcript, "gene")        # transcript -> gene_id
  mat <- as.matrix(tx[, design$sample])
  ok  <- !is.na(gid)
  agg <- rowsum(mat[ok, , drop = FALSE], group = gid[ok])   # sum transcripts per gene
  df  <- data.frame(gene = rownames(agg), agg, check.names = FALSE, row.names = NULL)
  df$name <- tx2gene$name[match(df$gene, tx2gene$gene)]
  df <- df[, c("gene", "name", design$sample)]
  cat("# Writing:", OUT_GENE, "(", nrow(df), "genes )\n")
  write.csv(df, OUT_GENE, row.names = FALSE, quote = FALSE)
}
cat("# Done.\n")
