.PHONY: test

RUN := $(if $(shell command -v uv 2>/dev/null),uv run,)

# Inputs. These should all be chmod -w to prevent accidental modification / deletion.
# All have to be downloaded from GISAID.
GISAID_SEQUENCES           := IN/gisaid-sequences/sequences.fasta
GISAID_TREE                := IN/gisaid-tree/global.tree
GISAID_TREE_METADATA       := IN/gisaid-tree/metadata.csv

# Outputs.
OUT                        := OUT
CLEAN_GISAID_TREE_METADATA := $(OUT)/gisaid-tree-metadata-long-ids.csv
CLEAN_SEQUENCES            := $(OUT)/sequences-clean.fasta
CLEAN_TSV                  := $(OUT)/fcs.tsv
FCS_SEQUENCES              := $(OUT)/fcs.fasta
PLOT_DIR                   := $(OUT)/plots
SUBTREES_DIR               := $(OUT)/subtrees
SEQUENCE_IDS               := $(OUT)/sequence-ids.txt
UNFILTERED_TSV             := $(OUT)/fcs-unfiltered.tsv.bz2
VALINE_FCS_TREES_JSON      := $(OUT)/valine-fcs-trees.json
VALINE_IDS                 := $(OUT)/valine-fcs-ids.txt
VALINE_SEQUENCES           := $(OUT)/valine-fcs.fasta

TREE_WITH_SEQ_IDS          := selection-analysis/tree-with-seq-id-tips.nwk
TREE_WITH_SEQ_IDS_FASTA    := selection-analysis/tree-with-seq-id-tips.fasta

FIGURE_1_PLOTS := \
    $(PLOT_DIR)/figure-1a-alignment.svg \
    $(PLOT_DIR)/nt-distance-scatter-2.svg \
    $(PLOT_DIR)/fcs-global.svg \
    $(PLOT_DIR)/valine-global-normalized.svg \
    $(PLOT_DIR)/valine-plot.svg


# DATA_TARGETS_1 and DATA_TARGETS_3 are names of final data targets
# (i.e., without intermediate files). Intermediates that can also be
# removed (by make clean-data) are added in DATA_TARGETS_TO_CLEAN.
DATA_TARGETS_1 := \
    $(CLEAN_SEQUENCES)

# This variable is unused. I just include it here to emphasize that
# there are three stages to making the data. The second (splitting the
# GISAID data with vsplit and aligning the sequences in SLURM jobs) is
# not fully automated by 'make'.
DATA_TARGETS_2 := ""

DATA_TARGETS_3 := \
    $(VALINE_IDS) \
    $(VALINE_SEQUENCES) \
    $(FCS_SEQUENCES) \
    $(CLEAN_TSV) \
    $(CLEAN_GISAID_TREE_METADATA) \
    $(VALINE_FCS_TREES_JSON) \
    $(OUT)/subtrees

DATA_TARGETS_TO_CLEAN := \
    $(DATA_TARGETS_1) \
    $(DATA_TARGETS_3) \
    $(SEQUENCE_IDS) \
    $(OUT)/sequences-conflicting-ids.txt \
    $(OUT)/sequences-duplicate-ids.txt \
    $(OUT)/sequences-info.txt \
    $(OUT)/sequences-clean.fasta \
    $(OUT)/fcs.fasta \
    $(OUT)/fcs.tsv.stderr \
    $(OUT)/missing-gisaid-tree-tip-names.fasta \
    $(OUT)/missing-gisaid-tree-tip-names.txt \
    $(OUT)/valine-fcs-trees.txt \
    $(OUT)/valine-fcs-ids.txt.stderr \
    $(OUT)/chunks.tsv

_:
	@echo "There is no default Make target."

# See README.md for how to make everything.

data-1: $(OUT) $(DATA_TARGETS_1)
data-2: $(OUT) print-sbatch-command
data-3: $(OUT) $(DATA_TARGETS_3)
plots: $(PLOT_DIR) $(FIGURE_1_PLOTS)

$(OUT):
	test -d $@ || mkdir $@

$(PLOT_DIR):
	test -d $@ || mkdir -p $@

$(SUBTREES_DIR):
	test -d $@ || mkdir -p $@

################################### DATA ###################################

$(CLEAN_TSV) $(VALINE_IDS): $(UNFILTERED_TSV)
	bzcat $< | $(RUN) simplify-tsv --valine-ids-file $(VALINE_IDS) > $@ 2>$@.stderr

$(CLEAN_GISAID_TREE_METADATA): $(SEQUENCE_IDS) $(GISAID_TREE_METADATA)
	$(RUN) expand-gisaid-tree-metadata --metadata-file $(GISAID_TREE_METADATA) < $(SEQUENCE_IDS) > $@

$(SEQUENCE_IDS) $(CLEAN_SEQUENCES): $(GISAID_SEQUENCES)
	time $(RUN) clean-sequences \
            --ids-file $(SEQUENCE_IDS) \
            --duplicate-ids-file $(OUT)/sequences-duplicate-ids.txt \
            --conflicting-ids-file $(OUT)/sequences-conflicting-ids.txt \
            < $(GISAID_SEQUENCES) \
            2>$(OUT)/sequences-info.txt \
            > $(CLEAN_SEQUENCES)

$(VALINE_SEQUENCES): $(VALINE_IDS) $(CLEAN_SEQUENCES)
	time $(RUN) get-valine-sequences \
            --valine-ids-file $(VALINE_IDS) \
            < $(CLEAN_SEQUENCES) \
            > $@

$(FCS_SEQUENCES): $(CLEAN_TSV) $(CLEAN_GISAID_TREE_METADATA)
	time $(RUN) get-fcs-sequences \
            --input-file $(CLEAN_TSV) \
            --ids short \
            --id-mapping-file $(CLEAN_GISAID_TREE_METADATA) \
            > $@

# Use --save-subtree-dir when calling analyze-tree to produce Newick files
# with interesting (valine FCS) subtrees. Add --save-subtree-dir
# $(SUBTREES_DIR) to the analyze-tree command line to enable this option, and
# also add $(SUBTREES_DIR) to the dependencies to make sure the subtree
# directory exists.
#
# Add --verbose to the following to get output showing problems with
# duplicates / conflicting / missing data, etc.
$(VALINE_FCS_TREES_JSON): $(GISAID_TREE) $(CLEAN_TSV) $(CLEAN_GISAID_TREE_METADATA) $(VALINE_IDS)
	time $(RUN) analyze-tree \
            --tree-file $(GISAID_TREE) \
            --fcs-file $(CLEAN_TSV) \
            --tree-metadata-file $(CLEAN_GISAID_TREE_METADATA) \
            --valine-ids-file $(VALINE_IDS) \
            --valine-fcs-fraction-threshold 0.05 \
            --valine-fcs-tree-summary-file $(OUT)/valine-fcs-trees.txt \
            --valine-fcs-tree-json-file $@ \
            > $(OUT)/tree-analysis.txt 2>&1

############################### PROCESSING GISAID SEQUENCES ##############

# The following prints an sbatch command for (virtually) splitting the 0.5 TB
# GISAID sequences.fasta file and extracting the FCS. The printed command has
# to be run on BIH (in an environment created by uv).
print-sbatch-command:
	time vsplit --sbatch --env --n-chunks 500 --chunk-offsets-filename $(OUT)/chunks.tsv \
                    --pattern '"\n>"' --eval-pattern --remove-prefix 1 \
                    --sbatch-args '--output $(OUT)/%03a.tsv --error $(OUT)/%03a.stderr --time 45:00' \
                    --command '$(RUN) extract-fcs' \
                    $(GISAID_SEQUENCES)

# Concatenate all the TSV chunks produced by the SLURM jobs above into a single
# compressed file.
$(UNFILTERED_TSV):
	cat $(OUT)/[0-9][0-9][0-9].tsv | bzip2 > $@

############################### SIMPLIFIED TREE FILE #######################

# How to make a tree (and asssociated alignment) that has GISAID
# sequence IDs as tip labels instead of GISAID EPI_* accession
# numbers. That is then used to calculate the dN/dS ratios for the
# four FCS sites.

simplified-tree: $(TREE_WITH_SEQ_IDS) $(TREE_WITH_SEQ_IDS_FASTA)

$(TREE_WITH_SEQ_IDS) $(TREE_WITH_SEQ_IDS_FASTA):
	$(RUN) make-tree-with-seq-ids-and-alignment \
            --output-tree-file $(TREE_WITH_SEQ_IDS) \
            --output-alignment-file $(TREE_WITH_SEQ_IDS_FASTA) \
            --tree-file $(GISAID_TREE) \
            --fcs-file $(CLEAN_TSV) \
            --tree-metadata-file $(CLEAN_GISAID_TREE_METADATA)

#################################### dN/dS ####################################

DNDS_ARGS := --tree $(TREE_WITH_SEQ_IDS) --aln $(TREE_WITH_SEQ_IDS_FASTA) --internal-only
DNDS_OUT_1 := selection-analysis/approach-1/result.txt
DNDS_OUT_2 := selection-analysis/approach-2/result.txt

selection: $(DNDS_OUT_1) $(DNDS_OUT_2)

$(DNDS_OUT_1): $(TREE_WITH_SEQ_IDS) $(TREE_WITH_SEQ_IDS_FASTA)
	$(RUN) codon-selection-1 $(DNDS_ARGS) --position  4 --ref-codon CGG  > $(DNDS_OUT_1)
	$(RUN) codon-selection-1 $(DNDS_ARGS) --position  7 --ref-codon CGG >> $(DNDS_OUT_1)
	$(RUN) codon-selection-1 $(DNDS_ARGS) --position 10 --ref-codon GCA >> $(DNDS_OUT_1)
	$(RUN) codon-selection-1 $(DNDS_ARGS) --position 13 --ref-codon CGT >> $(DNDS_OUT_1)

$(DNDS_OUT_2): $(TREE_WITH_SEQ_IDS) $(TREE_WITH_SEQ_IDS_FASTA)
	$(RUN) codon-selection-2 $(DNDS_ARGS) > $(DNDS_OUT_2)

############################### GLYCINE REVIEW QUESTION #######################

# A reviewer asked about the occurrence of Glycine in the 3rd FCS
# position. Note that the CLEAN_TSV file has the AA sequence in the
# 3rd column, that it has six AAs, and that awk uses 1-based indexing.
#
# This produces six lines of output on the GISAID data used in the paper.
glycine-occurrences:
	awk 'substr($$3, 4, 1) == "G"' $(CLEAN_TSV)


########################## PAPER FIGURES ################################

# Common arguments for figure 1 panels in the paper.
IMAGE_ARGS := --margin-top 5

# The following are in the ratio 1:1.22 which mirrors the 18:22cm
# ratio suggested by PNAS.  Width 18cm = 7.1 inches and at 300dpi,
# which is a bit over 2k pixels wide. There are five panels in Figure
# 1 and they collectively should occupy aobut 1.22 * 2125 = ~2600. So
# I'm setting the height to be 500 to see how it looks.
#
# This is all a bit academic since we send a lossless format and they
# can make it as wide/high as they like. But the aspect ratio is
# important.
#
# WIDTH := 2125
# HEIGHT := 500

WIDTH := 1200
HEIGHT := 300

HISTOGRAM_IMAGE_ARGS := $(IMAGE_ARGS) --image-height $(HEIGHT) --image-width $(WIDTH)
VALINE_PLOT_IMAGE_ARGS := $(IMAGE_ARGS) --image-height $(HEIGHT) --image-width $(WIDTH)
NT_DISTANCE_PLOT_IMAGE_ARGS := $(IMAGE_ARGS) --image-height $(HEIGHT) --image-width $(WIDTH) --until 2020-03-15 --force

PAPER_FCS_ARGS := --global --no-global-title --global-legend-title "FCS AA sequence (count)"

# Figure 1a: MA30 / MERS / SARS-2 FCS alignment
# $(PLOT_DIR)/figure-1a-alignment.png: $(CLEAN_TSV)
$(PLOT_DIR)/figure-1a-alignment.svg: $(CLEAN_TSV)
	$(RUN) make-figure-1a-alignment $@

# Figure 1b: GISAID sequences nt distance to Wuhan and MA30
$(PLOT_DIR)/nt-distance-scatter-2.svg: $(CLEAN_TSV)
	$(RUN) analyze-nt $(NT_DISTANCE_PLOT_IMAGE_ARGS) \
                          --output-file-scatter-2 $@ \
                          --nt-distance-summary-file $(PLOT_DIR)/nt-distance.xlsx \
                          > $@.txt

# Figure 1c: Global FCS counts.
$(PLOT_DIR)/fcs-global.svg: $(CLEAN_TSV)
	$(RUN) histogram --input-file $(CLEAN_TSV) --out $@ $(PAPER_FCS_ARGS) \
            $(HISTOGRAM_IMAGE_ARGS) --monochrome --min-freq 2000 --global --no-other

# Figure 1d: normalized valine-containing FCS.
$(PLOT_DIR)/valine-global-normalized.svg: $(CLEAN_TSV)
	$(RUN) histogram --input-file $(CLEAN_TSV) --out $@ $(PAPER_FCS_ARGS) \
            $(HISTOGRAM_IMAGE_ARGS) --monochrome --normalize --valine --min-freq 1 --no-other

# Figure 1e: Valine outbreaks over time.
$(PLOT_DIR)/valine-plot.svg: $(VALINE_FCS_TREES_JSON)
	$(RUN) valine-plot \
            --monochrome \
            --valine-subtree-json $(VALINE_FCS_TREES_JSON) \
            --no-title \
            $(VALINE_PLOT_IMAGE_ARGS) \
            --plot-file $@ \
            > $(PLOT_DIR)/valine-plot-info.txt 2>&1

# Figure 1e digital supplement: Zoomable HTML version.
$(PLOT_DIR)/valine-plot.html: $(VALINE_FCS_TREES_JSON)
	$(RUN) valine-plot \
            --monochrome \
            --valine-subtree-json $(VALINE_FCS_TREES_JSON) \
            --plot-file $@ \
            > $(PLOT_DIR)/valine-plot-info.txt 2>&1

figure-1-plots: $(FIGURE_1_PLOTS)

################################### MISC ###################################

wc:
	find src test -name '*.py' -print0 | xargs -0 wc -l

test:
	$(RUN) pytest

clean-selection:
	rm -f selection-analysis/tree-with-seq-id-tips.*

clean-data:
	rm -fr $(DATA_TARGETS_TO_CLEAN)
	rm -f $(OUT)/[0-9][0-9][0-9].tsv
	rm -f $(OUT)/*.txt

clean-plots:
	rm -rf $(PLOT_DIR)

clean: clean-selection clean-data clean-plots
	rm -fr src/fcs_analysis/__pycache__
	rm -fr src/fcs_analysis/cli/__pycache__
	rm -fr .pytest_cache
	find . -name '*~' -print0 | xargs -r rm -f
