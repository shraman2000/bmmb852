# Week 12 - Transcript-level quantification and count matrices

## Assignment
Quantify RNA-Seq expression at the **transcript level** with salmon, then build two count matrices in R:

1. **Transcript-level matrix** - one row per transcript, exactly as salmon reports it.
2. **Gene-level matrix** - the sum of the transcript counts for all transcripts in each gene.

Both matrices carry the common **gene name** on every row. This extends Weeks 11's genome-based gene counts with a transcriptome-based alternative, and lets us check whether the two methods agree.

- **Data:** chr22 tutorial subset (Griffith *et al.* 2015) - 3 HBR (brain) + 3 UHR (cancer-line) single-end samples
- **Reference:** `fasta/chr22.transcripts.fa` (4,506 transcripts); annotation `gtf/chr22.gtf`
- **Quantifier:** salmon (selective alignment / mapping-based mode)

## Workflow
1. `salmon index` on the transcriptome.
2. `salmon quant -l A` per sample → `counts/<sample>/quant.sf`. `-l A` auto-detects the library
   type; salmon inferred **SR** (reverse, single-end), consistent with Week 11's `featureCounts -s 2`.
3. **R / tximport** imports the `quant.sf` files and writes the two matrices.

Mapping rates were ~30-35% (e.g. HBR_1 35.3%, UHR_1 32.8%) - lower than Week 11's ~53% genome alignment, because a transcriptome reference only captures reads from annotated exons; intronic, intergenic, and unannotated reads have nowhere to map.

## Scripts (`src/`)
One script with **two selectable behaviors** (the assignment allows either two scripts or one
two-mode script):

    src/build_count_matrix.r transcript   # -> results/transcript_counts.csv  (one row per transcript)
    src/build_count_matrix.r gene         # -> results/gene_counts.csv        (sum of transcripts per gene)

- **Transcript mode** uses `tximport(type="salmon", txOut=TRUE)` and exports `txi$counts`
  (estimated **counts**, *not* `txi$abundance`/TPM - see challenges).
- **Gene mode** reads the transcript matrix back in and sums rows per `gene_id`, so the gene
  counts are literally the sum of the transcript counts.
- **Gene names** are parsed directly from the GTF (`transcript_id → gene_id → gene_name`), with a
  version-insensitive fallback in case salmon's transcript IDs and the GTF disagree on the `.N` suffix.

## How to run

    micromamba activate rnaseq
    cd week12
    make all          # salmon index -> quant (6 samples) -> both matrices

Or step by step: `make index`, `make quant`, `make matrices`. The R scripts are runnable on their
own from the project root (`Rscript src/build_count_matrix.r transcript`), from the command line or
from RStudio once the working directory is set to the project root.

## Results
- `results/transcript_counts.csv` - **4,501 transcripts** × 6 samples (+ `transcript`, `name`)
- `results/gene_counts.csv` - **1,369 genes** × 6 samples (+ `gene`, `name`)

salmon counts are fractional (e.g. `543.815`) because the EM algorithm distributes multi-mapping reads probabilistically across transcripts - unlike `featureCounts`, which assigns whole reads.

### Does it support the Week 11 visual calls?
Week 11 identified three genes by eye in IGV: **DDX17** (high in all six), **CACNA1I** (HBR-only), and **PRAME** (UHR-only). The gene-level matrix reproduces all three, and the values closely match the Week 11 genome-based `featureCounts`:

| gene | method | HBR_1 | HBR_2 | HBR_3 | UHR_1 | UHR_2 | UHR_3 |
|---|---|---|---|---|---|---|---|
| **DDX17** | salmon (wk12) | 1518 | 1783 | 1613 | 2787 | 1786 | 2215 |
| | genome (wk11) | 1532 | 1796 | 1633 | 2808 | 1806 | 2237 |
| **CACNA1I** | salmon | 102 | 133 | 131 | 2 | 2 | 0 |
| | genome | 105 | 137 | 135 | 2 | 2 | 0 |
| **PRAME** | salmon | 0 | 0 | 0 | 809 | 462 | 596 |
| | genome | 0 | 0 | 0 | 814 | 464 | 600 |

The transcript-based quantification agrees with both the genome alignment and the IGV coverage - the same genes are on/off in the same samples, within a few percent.

Quick re-check:

    grep -E ',DDX17,|,PRAME,|,CACNA1I,' results/gene_counts.csv

## Experiences with AI prompting / programming
This week was mostly about driving an AI to write and debug the R code, and proofreading it.

- **Give the AI the real context up front.** Pointing it at the `Makefile`, `design.csv`, and the
  GTF was enough for it to figure out that gene names could come straight from the GTF - no `biomaRt`
  download or "this is the human genome" clarification needed. The heavy Bioconductor route was never
  required.
- **Proofread the output - the TPM trap.** The obvious first draft exports `txi$abundance`, which is
  **TPM**. TPM is a normalized abundance and is *not* valid for downstream statistics; we want
  `txi$counts`. The code looks correct and runs fine, so this is only caught by reading it. This is
  the single most important check in the whole task.
- **Spot-check, don't trust.** Verifying DDX17/CACNA1I/PRAME against last week's independent
  featureCounts numbers is what actually convinced me the matrices are right.

## Challenges
1. **tximport + salmon needs `jsonlite`** → `importing inferential replicates requires package
   'jsonlite'`. salmon writes bootstrap metadata that tximport tries to read. We only need point
   estimates, so we pass `dropInfReps = TRUE`.
2. **Transcript-ID versions.** salmon's transcript names and the GTF's `transcript_id` can disagree on
   the trailing `.version`, which would blank out the `name` column. The script detects a low match
   rate and retries with versions stripped. (Here the IDs matched, so the fallback wasn't needed - but
   it makes the script portable.)
3. **TPM vs counts** (above) - a reminder that with AI code the bug is rarely the syntax; it's the
   choice of what to compute.

## Tools not in the default bioinfo environment
Installed into the `rnaseq` env:

    micromamba install -n rnaseq -c conda-forge -c bioconda salmon r-base bioconductor-tximport -y

- **salmon** - transcript-level quantification
- **r-base** + **bioconductor-tximport** - importing salmon counts in R

## Reproducing this analysis

    micromamba activate rnaseq
    cd week12
    curl -sSL http://data.biostarhandbook.com/data/rnaseq-tutorial-2026.tar.gz | tar xzvf -
    make all

Outputs: `counts/<sample>/quant.sf` (salmon) and `results/{transcript,gene}_counts.csv`.
Large/regenerable data (`fasta/`, `fastq/`, `gtf/`, `idx/`, `counts/`, `results/`, `*.tar.gz`) is
gitignored; only `Makefile`, `src/`, `README.md`, and `.gitignore` are tracked.
