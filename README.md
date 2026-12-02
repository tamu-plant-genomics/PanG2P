[![GitHub Release](https://img.shields.io/github/v/release/tamu-plant-genomics/PanG2P)](https://github.com/tamu-plant-genomics/PanG2P/releases)
[![GitHub Downloads](https://img.shields.io/github/downloads/tamu-plant-genomics/PanG2P/total)](https://github.com/tamu-plant-genomics/PanG2P/releases)

# PanG2P

**PanG2P: A pangenome-informed genome-to-phenome framework for trait mapping and prediction in crop plants.**

PanG2P constructs a catalog of nonredundant genomic blocks from pangenome assemblies and enables scalable, alignment-free, genotyping of pangenome-derived genomic loci across large populations.

## Table of Contents

- [Overview](#overview)
- [Installation](#installation)
- [Quick start](#quick-start)
- [Input files](#input-files)
- [Usage](#usage)
- [Configuration](#configuration)
- [Output](#output)
- [Running on SLURM](#running-on-slurm)
- [Limitations](#limitations)
- [Application (Examples)](#applications-examples)
- [AI Assistance](#ai-assistance)
- [License](#license)
- [Contact](#contact)

## Overview

PanG2P is a Python package that wraps a [Snakemake](https://snakemake.readthedocs.io/) workflow behind a single command, `pang2p`. The workflow has four stages:

1. **Non-redundant regions:** mask repeated regions in each genome using k-mers and extract non-redundant regions.
2. **Clustering:** cluster non-redundant genomic regions across genomes with MMseqs2 and pick representatives.
3. **Pangenomic sequence atlas:** build the pangenome sequence catalogue from the representatives.
4. **Genotyping:** identify pangenome block sequences in each sample's reads (BBTools), then normalize and export genotype tables.

## Installation

PanG2P supports **Linux**. It needs Python >= 3.9, Snakemake >= 9, and one of two ways of providing the bioinformatics tools (BBTools, samtools, bedtools, MMseqs2, R and others):

- **Conda/Mamba/Micromamba**: each rule creates its own environment.

conda is not pip-installable, so install conda separately ([Micromamba](https://mamba.readthedocs.io/en/latest/installation/micromamba-installation.html) instructions).

```bash
# Create and activate a dedicated environment
micromamba create -n pang2p -c conda-forge -c bioconda python=3.11 pip 
micromamba activate pang2p

# Install PanG2P
pip install git+https://github.com/tamu-plant-genomics/PanG2P.git
 or from a local clone:
   git clone https://github.com/tamu-plant-genomics/PanG2P.git
   pip install ./PanG2P

pang2p --version
```

`conda` or `mamba` can be used instead of `micromamba` in the commands above. If using `micromamba`, make sure to install `conda` in the environment, as Snakemake uses it to create environments for each rule.

## Quick start

`examples/run_test.sh` downloads a small test dataset, builds the input CSVs and runs the pipeline:

```bash
./examples/run_test.sh                      # or --use-container on a cluster
THREADS=8 MEM=16 ./examples/run_test.sh    # change resources
DRY_RUN=1 ./examples/run_test.sh            # show what would run
```

The script verifies the download against the published SHA-256 checksum, and writes everything to `pang2p_test/`.

## Input files

PanG2P takes two CSV files, each with a header row.

**Genomes** (`-g`): one row per assembly.

```csv
id,path
genomeA,/data/genomes/genomeA.fa
genomeB,/data/genomes/genomeB.fa
```

**Samples** (`-s`): one row per sequenced sample. `path` is either a single `.fq.gz`/`.fastq.gz` file or a directory containing such files (searched recursively).

```csv
sample_id,path
sampleA,/data/reads/sampleA.fq.gz
sampleB,/data/reads/sampleB_dir/
```

Notes:

- Relative paths are resolved against the folder containing the CSV, not the working directory.
- IDs must be unique. Use only letters, digits, `_` and `-` in genome IDs, because they become Snakemake wildcards.
- The CSVs are validated before anything runs, and copies with absolute paths are written to `<outdir>/inputs/`.

## Usage

1. Build the pangenomic block catalogue from pangenomes:

```bash
pang2p build-ref -g genomes.csv -t 32 -m 200g -b outdir
```

Use `--noconda` to use the system's PATH instead of conda environments.

Dry run to validate the workflow without executing any jobs:

```bash
pang2p build-ref -g genomes.csv -t 32 -m 200g -b outdir --dryrun
```

### Command-line options

| Option            | Description                                                                                   |
|-------------------|-----------------------------------------------------------------------------------------------|
| `--genomes`, `-g` | Path to input file with genomes FASTA file in id,path format. Header line is must. [required] |
| `--basedir`, `-b` |  Base directory path for the project. [default: pang2p_out]                                   |
| `--threads`, `-t` | Number of threads to use. [default: 4]                                                        |
| `--memory`, `-m`  |   Memory allocation limit in GB. [default: 16]                                                |
| `--noconda`       |  Disable conda environment creation and use system environment.                               |
| `--dryrun`        |  Perform a dry run of the workflow without executing commands.                                |
| `--force`         |  Overwrite existing output directory.                                                         |
| `--slurm`         |  Enable Slurm job submission for workflow execution.                                           |
| `--slurm-jobs`    |  Maximum concurrent Slurm jobs when --slurm is enabled. [default: 100]                        |
| `--slurm-account` |  Slurm account to use for job submission.                                                      |
| `--slurm-time`    |  Time limit for Slurm jobs in minutes. [default: 120]                                          |

```bash
pang2p build-ref --genomes genomes.csv --basedir results --threads 32 --memory 200g --noconda
```

2. Genotype samples against the pangenome blocks:

```bash
pang2p genotype --basedir results --samples samples.csv --threads 32 --memory 200g --noconda
```
Genotype specific command-line options:

| Option            | Description                                                                                   |
|-------------------|-----------------------------------------------------------------------------------------------|
| `--samples`, `-s` | Path to input file with samples FASTQ files in sample_id,path format. Header line is must. [required] |
| `--basedir`, `-b` |  Base directory path for the project. [default: pang2p_out]                                   |
| `--threads`, `-t` | Number of threads to use. [default: 4]                                                        |
| `--memory`, `-m`  |   Memory allocation limit in GB. [default: 16]                                                |
| `--noconda`       |  Disable conda environment creation and use system environment.                               |
| `--dryrun`        |  Perform a dry run of the workflow without executing commands.                                |
| `--force`         |  Overwrite existing output directory.                                                         |
| `--slurm`         |  Enable Slurm job submission for workflow execution.                                           |
| `--slurm-jobs`    |  Maximum concurrent Slurm jobs when --slurm is enabled. [default: 100]                        |
| `--slurm-account` |  Slurm account to use for job submission.                                                      |
| `--slurm-time`    |  Time limit for Slurm jobs in minutes. [default: 120]                                          |

## Output

Everything is written below the output directory:

```
out/                        # Output directory
├── 00.buildref             # Build reference processing and output directories
│ ├── 01.single_copy        # Single-copy regions processing and output
│ ├── 02.clustering         # Clustering output
│ └── 03.panblocks          # Pangenome block reference output
├── 01.genotype             # Genotyping processing and output directories
│ └── testrun               # Genotyping output for the test run
├── benchmarks              # Benchmarking output
│ ├── 00.buildref
│ ├── 01.genotype
│ ├── 01.single_copy
│ └── 03.panblocks
├── buildref.yaml           # Build reference run configuration
├── genomes.csv             # Input genomes CSV
├── logs                    # Snakemake logs
│ ├── 00.buildref
│ ├── 01.genotype
│ ├── 01.single_copy
│ ├── 03.panblocks
│ ├── pang2p.buildref.20261130_125030.log   # run log for build-ref
│ ├── panhap.genotype.20261130_125748.log   # run log for genotyping
│ ├── snakemake_20261130_125030.log         # Snakemake log for build-ref
│ └── snakemake_20261130_125817.log         # Snakemake log for genotyping
├── samples_testrun.csv             # Input samples CSV for the test run
└── testrun.yaml                    # Genotyping run configuration for the test run
```

## Running on SLURM

### Single-node job (simplest)

Install PanG2P once, then submit the jobs:

#### Part A: Build reference PanBlocks from pangenomes
```
sbatch --time 02:00:00 \
		-c 24 \
		--mem=124g \
		-J pang2p_buildref \
		-o pang2p_buildref.log \
		-e pang2p_buildref.err \
		-N 1 \
		pang2p build-ref -b outdir -g /scratch/group/pgenomics/PG1/selvanayagam/work/pang2p/examples/genomes/genomes.csv \
			--threads 24 \
			--memory 124 \
			--noconda \
			--slurm
```

#### Part B: Run Genotype using sequence data against the built PanBlocks
```
sbatch --time 02:00:00 \
		-c 24 \
		--mem=124g \
		-J pang2p_genotype \
		-o pang2p_genotype.log \
		-e pang2p_genotype.err \
		-N 1 \
		pang2p genotype -b outdir -s /scratch/group/pgenomics/PG1/selvanayagam/work/pang2p/examples/samples/samples.csv \
			--label testrun \
			--threads 24 \
			--memory 124 \
			--noconda \
			--slurm
```

```bash
sbatch run_pang2p.sh
tail -f results/logs/pang2p/run_*.log
```
Request more `--mem` than `-m`: `-m` sets only the Java heap, and the JVM, samtools and R need additional memory.

## Limitations

- **Resource allocation:** the workflow assigns most available resources to BBTools steps. Set `max_mem` and `threads` conservatively to avoid contention, especially on shared systems.
- **BBTools / BBDuk JVM memory:** BBTools (including `bbduk`) uses strict JVM memory management (`-m` / `max_mem`), and the JVM itself plus non-Java tools (`samtools`, `R`, etc.) require extra memory beyond the heap. Keep `-m` (`max_mem`) within your allocated memory limits (and request higher total job memory on SLURM) so jobs are not killed with out-of-memory errors.
- **Conda environment file counts (`.snakemake/`):** using `--use-conda` creates separate Conda environments and can generate **many thousands of small files** under `.snakemake/`.
- **Per-job parallelism:** every multithreaded rule requests the full `threads` value, so jobs generally run one after another on a single node.
- **Intermediate files:** the workflow does not clean up intermediate files on completion. Large runs can use a lot of disk space, and manual cleanup may be needed.

## Application (Examples)

### 1. Genome-wide association studies (GWAS) using GAPIT

Assuming the GAPIT library is installed in R (refer to https://github.com/jiabowang/GAPIT)

```R
# load GAPIT library
library(GAPIT)

# load genotype data
load("pang2p_out/01_genotyping/testrun/final.GAPIT.RData")

# load phenotype data
myY=read.table(file="phenotype.tsv", head = TRUE)

# run GAPIT with multiple models
myGAPIT <- GAPIT(
    Y=myY[,c(1,2)],
    GD=GD,
    GM=GM,
    model=c("Blink","GLM","MLM"), # choose the model(s) to run
    file.output=T
)
```

## AI Assistance

AI tools, including GitHub Copilot, were used to assist with code completion, refactoring, and documentation. All AI-generated content was reviewed by the authors.

## License

Licensed under the GPL-3.0 License.

## Contact

For bugs and feature requests, please [open an issue](https://github.com/tamu-plant-genomics/PanG2P/issues) on GitHub.

For questions or feedback, reach out to:

- [muru.jayakodi@ag.tamu.edu](mailto:muru.jayakodi@ag.tamu.edu)
- [c.s.sivasubramani@gmail.com](mailto:c.s.sivasubramani@gmail.com)
