#!/usr/bin/env python3
# Script        : pang2p.py
# Description   : Wrapper script to run the pang2p workflow via snakemake.
# Usage         : pang2p -g genomes.csv -s samples.csv -o outdir [options]
# Version       : 0.1.0
# Date          : 2026-11-23
# Contact       : c.s.sivasubramani@gmail.com

from datetime import datetime
from pathlib import Path

import typer

from pang2p.logger import SnakemakeRunner, print_header, setup_logging
from pang2p.utils import (
    build_buildref_config,
    build_genotype_config,
    validate_genomesfile,
    validate_samplesfile,
    seq_stat,
    check_dependencies,
    check_slurm_available
)

app = typer.Typer(context_settings={"help_option_names": ["-h", "--help"]})
stamp = datetime.now().strftime("%Y%m%d_%H%M%S")
WORKFLOW_DIR = Path(__file__).parent / "workflow"


@app.callback()
def cli():
    """Pang2P: Pangenome-informed Genome-to-Phenome Framework."""


@app.command("build-ref")
def buildref(
    genomes: Path = typer.Option(
        ...,
        "-g",
        "--genomes",
        help="Path to input file with genomes FASTA file in id,path format. Header line is must.",
    ),
    basedir: Path = typer.Option(
        Path("pang2p_out"), "-b", "--basedir", help="Base directory path for the project."
    ),
    nthreads: int = typer.Option(
        4, "-t", "--threads", help="Number of threads to use."
    ),
    mem_gb: int = typer.Option(
        16, "-m", "--memory", help="Memory allocation limit in GB."
    ),
    noconda: bool = typer.Option(
        False, "--noconda", help="Disable conda environment creation and use system environment."
    ),
    dryrun: bool = typer.Option(
        False, "--dryrun", help="Perform a dry run of the workflow without executing commands."
    ),
    slurm: bool = typer.Option(
        False, "--slurm", help="Submit jobs to Slurm using --threads and --memory per job."
    ),
    slurm_jobs: int = typer.Option(
        100, "--slurm-jobs", help="Maximum concurrent Slurm jobs when --slurm is enabled."
    ),
    slurm_time: int = typer.Option(
        120, "--slurm-time", help="Time limit for Slurm jobs in minutes."
    ),
    slurm_account: str | None = typer.Option(
        None, "--slurm-account", help="Slurm account to use for job submission."
    ),
    force: bool = typer.Option(
        False, "--force", help="Overwrite existing output directory."
    ),
):
    """
    Build reference genome from multiple genomes using pangenome-informed approach.
    """
    basedir = basedir.resolve()
    logs_dir = basedir / "logs"
    logs_dir.mkdir(parents=True, exist_ok=True)
    log = setup_logging(logs_dir / f"pang2p.buildref.{stamp}.log")

    k = 31  # Default k-mer size
    min_len = 100 # Default minimum length for single copy sequences
    max_gap = 50 # Default maximum gap length for single copy sequences
    min_seq_id = 0.9 # Default minimum sequence identity for mmseqs2 clustering
    min_cov = 0.8 # Default minimum coverage for mmseqs2 clustering
    cov_mode = "1" # Default coverage mode for mmseqs2 clustering
    pan_k = 51 # Default k-mer size for genotyping
    skip_k = 5 # Default skip k-mer size for genotyping
    min_k_count = 2 # Default minimum k-mer count for single copy extraction

    print_header(
        "buildref",
        {
            "genomes": genomes.resolve(),
            "basedir": basedir,
            "kmer size": k,
            "threads": nthreads,
            "memory": f"{mem_gb} GB",
            "min len": min_len,
            "max gap": max_gap,
            "min seq id": min_seq_id,
            "min cov": min_cov,
            "cov mode": cov_mode,
            "pan k": pan_k,
            "skip k": skip_k,
            "min k count": min_k_count
        },
    )

    if slurm and not check_slurm_available(log):
        raise typer.Exit(1)

    if noconda:
        log.info("Conda environment creation is disabled. Using system environment for dependencies.")
        if not check_dependencies(log, check_r_packages=True):
            raise typer.Exit(1)

    genome_map = validate_genomesfile(genomes)
    if genome_map is None:
        raise typer.Exit(1)

    n_chroms = 0
    g_size = 0
    genomes_abs = basedir / "genomes.csv"
    with genomes_abs.open("w") as out:
        out.write("id,path\n")
        for gid, path in genome_map.items():
            if n_chroms == 0:
                (n_chroms, g_size) = seq_stat(Path(path))
            out.write(f"{gid},{path}\n")

    # if g_size * 8 > mem_gb: throw error that minimum memory required is atleast g_size * 8 GB
    if g_size * 8 > mem_gb:
        log.error(f"Insufficient memory allocation. Minimum required memory is {g_size * 8} GB for the given genomes.")
        raise typer.Exit(1)

    configfile = build_buildref_config(
        basedir=basedir,
        genomes_abs=genomes_abs,
        threads=nthreads,
        mem_gb=mem_gb,
        params={
            "n_chroms": n_chroms,
            "g_size": g_size,
            "k": k,
            "min_len": min_len,
            "max_gap": max_gap,
            "min_seq_id": min_seq_id,
            "min_cov": min_cov,
            "cov_mode": cov_mode,
            "pan_k": pan_k,
            "skip_k": skip_k,
            "min_k_count": min_k_count,
        },
    )

    extra_args: list[str] = []
    if force:
        extra_args.append("--forceall")
    if dryrun:
        extra_args.append("--dry-run")

    runner = SnakemakeRunner(
        snakefile=WORKFLOW_DIR / "Snakefile",
        workdir=basedir,
        configfile=configfile,
        cores=nthreads,
        resources={"mem_gb": mem_gb},
        targets=("BuildRef_complete",),
        log_file=logs_dir / f"snakemake_{stamp}.log",
        extra_args=extra_args,
        deployment_methods=[] if noconda else ["conda"],
        auto_unlock=True,
        slurm=slurm,
        slurm_jobs=slurm_jobs,
        slurm_time=slurm_time,
        slurm_account=slurm_account
    )
    raise typer.Exit(runner.run())


@app.command("genotype")
def genotype(
    basedir: Path = typer.Option(
        Path("panhap_out"), "-b", "--basedir", help="Base directory path for the project."
    ),
    samples: Path = typer.Option(
        ...,
        "-s",
        "--samples",
        help="Path to input file with samples FASTA/FASTQ files in id,path format. Header line is must.",
    ),
    label: str = typer.Option(
        ..., "-l", "--label", help="Label for the genotype run."
    ),
    noconda: bool = typer.Option(
        False, "--noconda", help="Disable conda environment creation and use system environment."
    ),
    nthreads: int = typer.Option(
        4, "-t", "--threads", help="Number of threads per job (or total cores locally)."
    ),
    mem_gb: int = typer.Option(
        16, "-m", "--memory", help="Memory limit in GB per job (or total locally)."
    ),
    slurm: bool = typer.Option(
        False, "--slurm", help="Submit jobs to Slurm using --threads and --memory per job."
    ),
    slurm_jobs: int = typer.Option(
        100, "--slurm-jobs", help="Maximum concurrent Slurm jobs when --slurm is enabled."
    ),
    slurm_time: int = typer.Option(
        120, "--slurm-time", help="Time limit for Slurm jobs in minutes."
    ),
    slurm_account: str | None = typer.Option(
        None, "--slurm-account", help="Slurm account to use for job submission."
    ),
    dryrun: bool = typer.Option(
        False, "--dryrun", help="Perform a dry run of the workflow without executing commands."
    ),
    force: bool = typer.Option(
        False, "--force", help="Overwrite existing output directory (including build-ref run)."
    ),
):
    """
    Genotype samples against the reference genome built from multiple genomes.
    """
    basedir = basedir.resolve()
    logs_dir = basedir / "logs"
    logs_dir.mkdir(parents=True, exist_ok=True)
    log = setup_logging(logs_dir / f"panhap.genotype.{stamp}.log")

    pan_k = 51 # Default k-mer size for genotyping
    skip_k = 5 # Default skip k-mer size for genotyping

    print_header(
        "genotype",
        {
            "basedir": basedir,
            "samples": samples.resolve(),
            "label": label,
            "threads": nthreads,
            "memory": f"{mem_gb} GB",
            "slurm": slurm,
            "slurm_jobs": slurm_jobs,
        },
    )

    if slurm and not check_slurm_available(log):
        raise typer.Exit(1)

    if noconda:
        log.info("Conda environment creation is disabled. Using system environment for dependencies.")
        if not check_dependencies(log, check_r_packages=True):
            raise typer.Exit(1)

    sample_map = validate_samplesfile(samples)
    if sample_map is None:
        raise typer.Exit(1)

    samples_abs = basedir / f"samples_{label}.csv"
    with samples_abs.open("w") as out:
        out.write("id,path\n")
        for sid, paths in sample_map.items():
            for path in paths:
                out.write(f"{sid},{path}\n")

    configfile = build_genotype_config(
        basedir=basedir,
        label=label,
        samples_abs=samples_abs,
        threads=nthreads,
        mem_gb=mem_gb,
        params={
        "pan_k": pan_k,
        "skip_k": skip_k
        }
    )

    target = f"01.genotype/{label}/.done"
    extra_args: list[str] = []
    if force:
        extra_args.append("--forceall")
    if dryrun:
        extra_args.append("--dry-run")

    runner = SnakemakeRunner(
        snakefile=WORKFLOW_DIR / "Snakefile",
        workdir=basedir,
        configfile=configfile,
        cores=nthreads,
        resources={"mem_gb": mem_gb},
        targets=(target,),
        log_file=logs_dir / f"snakemake_{stamp}.log",
        extra_args=extra_args,
        deployment_methods=[] if noconda else ["conda"],
        auto_unlock=True,
        slurm=slurm,
        slurm_jobs=slurm_jobs,
        slurm_time=slurm_time,
        slurm_account=slurm_account,
    )
    raise typer.Exit(runner.run())