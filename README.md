# SARS-CoV-2 furin cleavage site analysis

This repository contains Python code used in "Evaluation of a proposed
link between the SARS-CoV-2 furin cleavage site and mouse-adapted
MERS-coronavirus MA30" by Sarah M. Metzger, Terry C. Jones, Jenny
I. J. Meier, Anja Richter, Mark-Christian Klassen, Ruth Olmer, Nicolai
Diegmüller, Kim C. Heimsch, and Christian Drosten.

The paper was
[published](https://www.pnas.org/doi/10.1073/pnas.2601806123) in the
_Proceedings of the National Academy of Sciences_ on June
29, 2026. [Paper at PNAS](https://www.pnas.org/doi/10.1073/pnas.2601806123), DOI:
[10.1073/pnas.2601806123](https://doi.org/10.1073/pnas.2601806123).

This code was used to prepare Figure 1 and Table 1 and to perform the
dN/dS selection analysis.

# Obtaining GISAID data

To run the code in this repository, you will need to download SARS-2
data from [GISAID](https://gisaid.org). You'll need the following:

* Sequences and metadata. See [gisaid-sequences/README.md](gisaid-sequences/README.md) for details.
* A phylogenetic tree. See [gisaid-tree/README.md](gisaid-tree/README.md) for details.

Please note: we are unable to provide you with these data files as
that would violate the GISAID terms of service. You must obtain these
files from GISAID.

We gratefully acknowledge all data contributors, i.e., the Authors and
their Originating laboratories responsible for obtaining the
specimens, and their Submitting laboratories for generating the
genetic sequence and metadata and sharing via the GISAID Initiative,
on which the bioinformatics in our paper is based.

# Preparing to run the code

All code in this repository is written in
[Python](https://www.python.org/).  You need Python version 3.12, or
later.

## Running with uv

By far the easiest way to run the code is to install
[uv](https://docs.astral.sh/uv/). You can use `uv` to install Python
and all required dependencies:

```sh
$ uv python install
$ uv sync
```

The instructions in this file assume you will use `uv`.

## Running without uv

If you don't want to use `uv` for some reason and don't have Python
installed on your machine, or the Python version you have is earlier
than 3.12, you can download Python
[here](https://www.python.org/).

Then do the following (note that the second step assumes you are using
the `bash` shell - if you aren't, you probably know how to find the
appropriate activation script for your shell in `.venv/bin`):

```sh
$ python -m venv .venv
$ source .venv/bin/activate   # or .venv\Scripts\activate on Windows
$ pip install .
```

the `make` commands below should then work.

# Pre-processing GISAID data

There are three steps here. The middle one should be run on a SLURM cluster.

1. Run `make data-1`.  This will do some preliminary processing of the
   GISAID sequence data, resulting in some files in the `OUT`
   directory (change this in `Makefile` if you want another name).
   This takes about 15 minutes on a MacBook Pro with an M2 Max chip
   and 96GB of RAM.
1. Run `make data-2`. This will make a file `OUT/chunks.tsv` with
   offsets into the GISAID sequences file to virtually divide it into
   500 chunks. An `sbatch` command will be printed that should be run on
   a SLURM cluster.
   This takes about 25 minutes on our SLURM cluster, but the result could
   obviously be very different on yours. You can adjust the number of
   data chunks and the time per SLURM job in the `print-sbatch-command`
   in the `Makefile`.
1. When step 2 has completed, you will have 500 numbered TSV files in
   `OUT/NNN.tsv`. Run `make data-3` to complete the processing. That
   will concatenate and compress the files from SLURM into
   `OUT/fcs-unfiltered.tsv.bz2` and processing will continue from that
   file.  This takes about three minutes on a MacBook Pro with an M2
   Max chip and 96GB of RAM.

# Making plots

Once all data is in place, run `make plots`. The various panels of
figure 1 from the paper can then be found in `OUT/plots`. This takes
about 20 seconds on a MacBook Pro with an M2 Max chip and 96GB of RAM.

# Selection analysis

The results of two approaches to the dN/dS selection analysis
described in the paper are included in the repository, in
`selection-analysis/approach-1/result.txt` and
`selection-analysis/approach-2/result.txt`. To re-run the two analyses
to recreate these results, run `make selection`. This takes
about 16 minutes on a MacBook Pro with an M2 Max chip and 96GB of RAM.

# Source code

Library source code can be found in `src/fcs_analysis` and
command-line scripts (as listed in the `[project.scripts]` section of
`pyproject.toml`) can be found in `src/fcs_analysis/cli`.

# Testing

A small number of tests can be run via `make test`.
