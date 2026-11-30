# Week 13 — RNA-Seq simulation + differential-expression evaluation
#
#   make all            # fetch scripts -> simulate -> edgeR + DESeq2 -> evaluate -> compare
#   make sim            # simulate counts (random seed each run)
#   make SEED=42 all    # fixed seed -> reproducible simulation
SHELL := bash
.SHELLFLAGS := -eu -o pipefail -c
.NOTPARALLEL:

R      = Rscript
URL    = https://data.biostarhandbook.com/rscript
COUNTS = simulated_counts.csv
DESIGN = simulated_design.csv
SEED  ?= 0                 # 0 = random seed each run; set SEED=<n> to reproduce a run

# fetch the course scripts on demand (simulate_counts.r, edger.r, deseq2.r)
src/%.r:
	mkdir -p src
	curl -fsSL $(URL)/$*.2026.r > $@

# 1. simulate counts; ground truth is in the 'status' and 'filter' columns
sim: src/simulate_counts.r
	$(R) src/simulate_counts.r -s $(SEED)

# 2. differential expression with each method
edger: src/edger.r
	$(R) src/edger.r -c $(COUNTS) -d $(DESIGN)

deseq2: src/deseq2.r
	$(R) src/deseq2.r -c $(COUNTS) -d $(DESIGN)

# 3. score each method against the known truth
eval:
	$(R) src/evaluate.r edger.csv  $(COUNTS)
	$(R) src/evaluate.r deseq2.csv $(COUNTS)

# 4. compare the two methods head to head
compare:
	$(R) src/compare_methods.r $(COUNTS) edger.csv deseq2.csv

all: sim edger deseq2 eval compare

clean:
	rm -f $(COUNTS) $(DESIGN) edger.csv deseq2.csv
