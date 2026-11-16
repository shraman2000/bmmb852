# Week 12 — transcript-level quantification (salmon) + count matrices (R)
#
#   make all      # index -> quantify all samples -> build both matrices
#   make index    # salmon index from the transcriptome
#   make quant     # salmon quant for every sample in design.csv
#   make matrices  # transcript_counts.csv + gene_counts.csv (R)
#   make clean

DESIGN ?= design.csv
TX      = fasta/chr22.transcripts.fa          # transcriptome FASTA (salmon reference)
IDX     = idx/salmon                          # salmon index directory
R       = Rscript

SAMPLES := $(shell tail -n +2 $(DESIGN) | cut -d, -f1)

SHELL := bash
.SHELLFLAGS := -eu -o pipefail -c
.NOTPARALLEL:

# --- salmon index from the transcriptome ---
$(IDX)/info.json: $(TX)
	mkdir -p idx
	salmon index -t $(TX) -i $(IDX) -k 31

index: $(IDX)/info.json

# --- quantify one sample: reads are single-end, -l A auto-detects the library type ---
counts/%/quant.sf: $(IDX)/info.json fastq/%_R1.fq
	mkdir -p counts
	salmon quant -i $(IDX) -l A -r fastq/$*_R1.fq -p 4 -o counts/$*

# --- quantify every sample listed in the design ---
quant: $(foreach s,$(SAMPLES),counts/$(s)/quant.sf)

# --- build both count matrices (gene mode consumes the transcript matrix) ---
matrices: quant
	$(R) src/build_count_matrix.r transcript
	$(R) src/build_count_matrix.r gene

all: index quant matrices

clean:
	rm -rf idx counts results
