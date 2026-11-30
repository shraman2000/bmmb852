# Week 13 - Evaluate differential expression on simulated RNA-Seq

## Assignment
Since real RNA-Seq data has no known ground truth, we **simulate** counts with a known answer (PROPER), run differential expression (DE) with **edgeR** and **DESeq2**, then score each method against the truth. The simulation labels every gene `changed`/`unchanged` (column `status`) and `pass`/`fail` for coverage (column `filter`); each DE method reports an `FDR`.

A gene is **called significant** at `FDR < 0.05`. Against the known `status`:

- **TP** - changed & significant
- **FP** - unchanged & significant
- **TN** - unchanged & not significant
- **FN** - changed & not significant

## Workflow
1. `simulate_counts.r` → `simulated_counts.csv` (+ `simulated_design.csv`), 10,000 genes, 3+3 replicates.
2. `edger.r` / `deseq2.r` → `edger.csv` / `deseq2.csv` (each carries `id, status, filter, …, FDR`).
3. `src/evaluate.r` → confusion matrix + scores for one method.
4. `src/compare_methods.r` → both methods head-to-head + gene-level agreement.

Each method **drops low-count genes** before testing, so `evaluate.r` scores over **all 10,000
simulated genes**, treating any gene a method dropped as "not significant." This is both complete
(it counts changes lost to filtering) and puts the two methods on the same gene universe.

## How to run

    micromamba activate stats
    cd week13
    make all                 # fetch scripts -> simulate -> edgeR + DESeq2 -> evaluate -> compare

    # individual pieces
    Rscript src/evaluate.r edger.csv  simulated_counts.csv
    Rscript src/evaluate.r deseq2.csv simulated_counts.csv
    Rscript src/compare_methods.r simulated_counts.csv edger.csv deseq2.csv

The scripts run from the project root, from the command line or RStudio. `make SEED=42 all` fixes the
simulation seed (see reproducibility below).

## This run (random seed 30)
Simulation: **170 genes changed** (1.7%), 142 of them pass the coverage filter. edgeR retained
2,278 genes after filtering, DESeq2 retained 2,825.

| method | TP | FP | TN | FN | sensitivity | specificity | precision | F1 | **MCC** |
|---|---|---|---|---|---|---|---|---|---|
| **edgeR**  | 62 |  5 | 9825 | 108 | 0.365 | 0.999 | 0.925 | 0.523 | **0.577** |
| **DESeq2** | 72 | 17 | 9813 |  98 | 0.424 | 0.998 | 0.809 | 0.556 | **0.581** |

> **Accuracy is a trap here.** Both score 0.989 accuracy - but 9,830/10,000 genes are unchanged, so a
> classifier that calls *everything* unchanged already scores 0.983. The honest metrics are
> sensitivity, precision, F1, and MCC.

## Scoring formula (single number)
I use **Matthews Correlation Coefficient (MCC)** as the headline score:

    MCC = (TPxTN - FPxFN) / sqrt((TP+FP)(TP+FN)(TN+FP)(TN+FN))     # range -1..+1

MCC uses all four cells and stays meaningful under heavy class imbalance (unlike accuracy), which is
exactly this situation. I also report **F1** = 2 x precision x recall/(precision+recall) (ignores TN, so
it isn't fooled by the 9,800+ easy negatives) and **balanced accuracy** = (sensitivity+specificity)/2
(edgeR 0.68, DESeq2 0.71).

## Why the method made its FP/FN calls
Looking at the simulated counts for borderline genes (A = group A reps, B = group B reps):

**False positives** (truth = unchanged, but called significant):
- `GENE-275` `[828 711 816 | 314 382 382]` - tight within-group counts and a clean ~2.2x drop in B.
  It *looks* like a real halving, so both methods flag it; the simulation simply never injected a
  change here. Called by both (edgeR FDR 0.008, DESeq2 FDR 1.4e-6).
- `GENE-6362` `[221 116 646 | 4 0 0]` - B collapses to ~0 while A is high and noisy (the 646 outlier).
  Near-zero counts in one group make the ratio explode, so the test sees "strong down-regulation"
  from what is really an outlier. A classic low-count/zero-inflation false positive.

**False negatives** (truth = changed, but missed):
- `GENE-3819` `[3548 2585 3133 | 1766 2030 1368]` - a real ~1.8x decrease, high coverage, yet FDR 0.11.
  The within-group spread (A 2585-3548, B 1368-2030) inflates the dispersion estimate, so with only 3
  replicates the effect isn't separable from noise at 0.05. **Variance-limited.**
- `GENE-8639` `[4 0 5 | 18 16 20]` - genuinely up in B, but the counts are tiny; there simply isn't
  enough information to reach significance (FDR 0.12). **Coverage-limited.**

So the two FN causes are distinct: high biological variance (real effect buried in noise) and low
coverage (too few reads to decide). Both are worse with only 3 replicates.

## Answers to the assignment questions

**How many TP, FP, TN, FN?** edgeR = 62 / 5 / 9825 / 108; DESeq2 = 72 / 17 / 9813 / 98 (seed 30).

**Do edgeR and DESeq2 produce the same results?** Nearly, not exactly. They **agree on 99.8%** of genes (66 called significant by both, 9,910 by neither). They differ on the borderline cases: 23 genes are significant in DESeq2 only, 1 in edgeR only. DESeq2 filters less aggressively (2,825 vs 2,278 retained) and calls more genes significant (89 vs 67), so it is the more **liberal** method.

**Which is more accurate?** Essentially a tie, with a trade-off:
- **edgeR** - higher **precision** (0.925) and fewer false positives (5). When it calls a gene, it's
  almost always right, but it misses more true changes (recall 0.365).
- **DESeq2** - higher **recall** (0.424) and the marginally higher **MCC** (0.581 vs 0.577), at the
  cost of more false positives (17) and lower precision (0.809).

**If you rerun the simulation, do you get the same results?** **No** - `simulate_counts.r` uses a random seed by default (`-s 0` draws a seed each run; this run drew 30), so the counts, and therefore every TP/FP/TN/FN, change from run to run. Passing a fixed seed (`make SEED=42 all`) makes the whole pipeline reproducible, which is how you'd compare methods fairly or debug.

## Tools / environment
A dedicated `stats` env (none of these are in the earlier `bioinfo`/`rnaseq` envs):

    micromamba create -n stats -c conda-forge -c bioconda \
      r-base r-optparse bioconductor-proper bioconductor-edger bioconductor-deseq2 make -y

- **PROPER** - realistic RNA-Seq count simulation with known effects
- **edgeR**, **DESeq2** - differential expression
- **optparse** - CLI parsing for the course scripts

`src/evaluate.r` and `src/compare_methods.r` (this week's deliverables) use base R only.

## Reproducing this analysis

    micromamba activate stats
    cd week13
    make all              # or: make SEED=30 all  to reproduce the exact run above

`make` fetches the course scripts (`simulate_counts.r`, `edger.r`, `deseq2.r`) into `src/`. Generated
data (`simulated_*.csv`, `edger.csv`, `deseq2.csv`) and the downloaded course scripts are gitignored;
tracked files are the `Makefile`, `src/evaluate.r`, `src/compare_methods.r`, and this `README.md`.
