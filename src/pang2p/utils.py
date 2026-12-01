from pathlib import Path

import typer
import yaml
import shutil
import subprocess
import importlib.util
from rich.markup import escape
from rich.table import Table

from pang2p.logger import console, log

MAX_ROWS = 50  # don't flood the terminal on a badly broken file
RESOURCE_KEYS = {"threads", "mem_gb"}
ALLOWED_SEQ_SUFFIXES = {
    ".fa",
    ".fasta",
    ".fna",
    ".fas",
    ".fq",
    ".fastq",
}

REQUIRED_CLI_TOOLS = [
    "bbduk.sh",
    "kmercountexact.sh",
    "samtools",
    "bedtools",
    "faToTwoBit",
    "twoBitInfo",
    "mmseqs",
    "Rscript",
]

REQUIRED_R_PACKAGES = [
    "data.table",
    "optparse",
    "igraph",
]

def check_slurm_available(logger, timeout: float = 5.0) -> bool:
    """Verify Slurm CLI tools, daemon reachability, and Snakemake Slurm plugin."""
    missing_bins = [cmd for cmd in ("sbatch", "sinfo") if shutil.which(cmd) is None]
    if missing_bins:
        logger.error(
            f"--slurm requested, but required Slurm command(s) not found in PATH: {', '.join(missing_bins)}"
        )
        return False

    if importlib.util.find_spec("snakemake_executor_plugin_slurm") is None:
        logger.error(
            "--slurm requested, but 'snakemake-executor-plugin-slurm' is not installed in the Python environment."
        )
        return False

    try:
        proc = subprocess.run(
            ["sinfo", "-h"],
            capture_output=True,
            text=True,
            timeout=timeout,
        )
    except (OSError, subprocess.TimeoutExpired) as exc:
        logger.error(f"--slurm requested, but could not query Slurm controller ('sinfo'): {exc}")
        return False

    if proc.returncode != 0:
        detail = (proc.stderr or proc.stdout or "").strip()
        msg = f"--slurm requested, but 'sinfo' failed (exit {proc.returncode})"
        if detail:
            msg += f": {detail}"
        logger.error(msg)
        return False

    logger.info("Slurm environment verified (--slurm).")
    return True

def check_dependencies(logger, check_r_packages: bool = True) -> bool:
    """Verify required CLI tools in PATH (and R packages if Rscript is present)."""
    missing_cli = [tool for tool in REQUIRED_CLI_TOOLS if shutil.which(tool) is None]

    missing_r: list[str] = []
    if check_r_packages and shutil.which("Rscript") is not None:
        pkgs_expr = ", ".join(f'"{pkg}"' for pkg in REQUIRED_R_PACKAGES)
        r_code = (
            f"pkgs <- c({pkgs_expr}); "
            "missing <- pkgs[!vapply(pkgs, requireNamespace, logical(1), quietly = TRUE)]; "
            "if (length(missing) > 0) { cat(paste(missing, collapse = ',')); quit(status = 1) }"
        )
        proc = subprocess.run(
            ["Rscript", "-e", r_code],
            capture_output=True,
            text=True,
            timeout=30,
        )
        if proc.returncode != 0:
            out = proc.stdout.strip()
            missing_r = [p.strip() for p in out.split(",") if p.strip()] if out else REQUIRED_R_PACKAGES

    if not missing_cli and not missing_r:
        logger.info("All required dependencies found in PATH (--noconda).")
        return True

    if missing_cli:
        logger.error(f"Missing CLI tools in PATH: {', '.join(missing_cli)}")
    if missing_r:
        logger.error(f"Missing R packages: {', '.join(missing_r)}")
    return False


def validate_genomesfile(genomes: Path) -> dict[str, Path] | None:
    """Validate an id,path genomes CSV.

    Returns {genome_id: absolute_path} on success, or None after logging
    every problem found.
    """
    genomes = Path(genomes)

    if not genomes.exists():
        log.error(f"Genomes file not found: [bold]{escape(str(genomes))}[/]")
        return None
    if not genomes.is_file():
        log.error(f"Expected a file but got a directory: [bold]{escape(str(genomes))}[/]")
        return None

    issues: list[tuple[int, str, str]] = []  # (line number, content, problem)
    entries: dict[str, Path] = {}
    seen: dict[str, int] = {}

    with genomes.open() as f:
        header = f.readline().strip().lstrip("\ufeff")  # tolerate Excel's BOM
        if header != "id,path":
            log.error(
                f"Genomes file must start with the header [bold]id,path[/], "
                f"found: [yellow]{escape(header) or '(empty line)'}[/]"
            )
            return None

        for lineno, raw in enumerate(f, start=2):
            line = raw.strip()
            if not line:
                continue  # ignore blank lines

            parts = [p.strip() for p in line.split(",")]
            if len(parts) != 2:
                issues.append((lineno, line, f"expected 2 columns, found {len(parts)}"))
                continue

            gid, gpath = parts
            if not gid:
                issues.append((lineno, line, "empty genome id"))
                continue
            if not gpath:
                issues.append((lineno, line, "empty path"))
                continue

            if gid in seen:
                issues.append((lineno, line, f"duplicate id '{gid}' (first on line {seen[gid]})"))
                continue
            seen[gid] = lineno

            path = Path(gpath).expanduser().resolve()
            if not path.exists():
                issues.append((lineno, line, "file not found"))
            elif not path.is_file():
                issues.append((lineno, line, "path is a directory"))
            else:
                entries[gid] = path

    if issues:
        table = Table(
            title=f"Problems in {genomes.name}",
            title_style="bold red",
            header_style="bold",
            border_style="red",
        )
        table.add_column("Line", justify="right", style="dim")
        table.add_column("Content", overflow="fold")
        table.add_column("Problem", style="red")
        for lineno, content, problem in issues[:MAX_ROWS]:
            table.add_row(str(lineno), escape(content), escape(problem))
        if len(issues) > MAX_ROWS:
            table.add_row("…", f"and {len(issues) - MAX_ROWS} more", "")

        console.print(table)
        log.error(f"Found {len(issues)} problem(s) in [bold]{escape(str(genomes))}[/]")
        return None

    if not entries:
        log.error(f"No genomes listed in [bold]{escape(str(genomes))}[/]")
        return None

    log.info(f"Validated [bold]{len(entries)}[/] genomes from {escape(str(genomes))}")
    return entries

def seq_stat(genome_file: Path) -> tuple[int, int]:
    """Return the number of chromosomes and genome size from a genome FASTA file."""
    n_chroms = 0
    g_size = 0
    log.info(f"Counting chromosomes in {escape(str(genome_file))}")
    with open(genome_file, "r", encoding="utf-8") as f:
        for line in f:
            if line.startswith(">"):
                n_chroms += 1
            else:
                g_size += len(line.strip())
        g_size = int((g_size / (1000 * 1000 * 1000)) + 1)  # into gb
    return (n_chroms, g_size)


def _is_valid_seq_file(path: Path) -> bool:
    """Return True if path ends with a FASTA/FASTQ extension, optionally .gz."""
    lower_name = path.name.lower()
    if lower_name.endswith(".gz"):
        lower_name = lower_name[:-3]
    return any(lower_name.endswith(ext) for ext in ALLOWED_SEQ_SUFFIXES)


def validate_samplesfile(samples: Path) -> dict[str, list[Path]] | None:
    """Validate an id,path samples CSV allowing multiple files per sample.

    Enforces:
    - Header line 'id,path' (tolerates UTF-8 BOM)
    - Non-empty sample id and path
    - Existing regular file
    - FASTA or FASTQ file (plain or .gz)
    - No duplicate filenames across entries

    Returns {sample_id: [abs_path, ...]} on success, or None if invalid.
    """
    samples = Path(samples)

    if not samples.exists():
        log.error(f"Samples file not found: [bold]{escape(str(samples))}[/]")
        return None
    if not samples.is_file():
        log.error(f"Expected a file but got a directory: [bold]{escape(str(samples))}[/]")
        return None

    issues: list[tuple[int, str, str]] = []
    entries: dict[str, list[Path]] = {}
    seen_filenames: dict[str, tuple[int, str]] = {}

    with samples.open() as f:
        header = f.readline().strip().lstrip("\ufeff")
        if header != "sample_id,path":
            log.error(
                f"Samples file must start with the header [bold]sample_id,path[/], "
                f"found: [yellow]{escape(header) or '(empty line)'}[/]"
            )
            return None

        for lineno, raw in enumerate(f, start=2):
            line = raw.strip()
            if not line:
                continue

            parts = [p.strip() for p in line.split(",")]
            if len(parts) != 2:
                issues.append((lineno, line, f"expected 2 columns, found {len(parts)}"))
                continue

            sid, spath = parts
            if not sid:
                issues.append((lineno, line, "empty sample id"))
                continue
            if not spath:
                issues.append((lineno, line, "empty path"))
                continue

            path = Path(spath).expanduser().resolve()
            if not path.exists():
                issues.append((lineno, line, "file not found"))
                continue
            if not path.is_file():
                issues.append((lineno, line, "path is a directory"))
                continue
            if not _is_valid_seq_file(path):
                issues.append(
                    (lineno, line, "unsupported file type (expected FASTA/FASTQ, optionally .gz)")
                )
                continue

            fname_key = path.name.lower()
            if fname_key in seen_filenames:
                prev_line, prev_sid = seen_filenames[fname_key]
                issues.append(
                    (
                        lineno,
                        line,
                        f"duplicate filename '{path.name}' (first on line {prev_line} for '{prev_sid}')",
                    )
                )
                continue
            seen_filenames[fname_key] = (lineno, sid)

            entries.setdefault(sid, []).append(path)

    if issues:
        table = Table(
            title=f"Problems in {samples.name}",
            title_style="bold red",
            header_style="bold",
            border_style="red",
        )
        table.add_column("Line", justify="right", style="dim")
        table.add_column("Content", overflow="fold")
        table.add_column("Problem", style="red")
        for lineno, content, problem in issues[:MAX_ROWS]:
            table.add_row(str(lineno), escape(content), escape(problem))
        if len(issues) > MAX_ROWS:
            table.add_row("…", f"and {len(issues) - MAX_ROWS} more", "")

        console.print(table)
        log.error(f"Found {len(issues)} problem(s) in [bold]{escape(str(samples))}[/]")
        return None

    if not entries:
        log.error(f"No samples listed in [bold]{escape(str(samples))}[/]")
        return None

    total_files = sum(len(v) for v in entries.values())
    log.info(
        f"Validated [bold]{len(entries)}[/] samples ([bold]{total_files}[/] files) "
        f"from {escape(str(samples))}"
    )
    return entries


def _load_yaml_dict(path: Path) -> dict[str, object]:
    if not path.exists():
        return {}
    loaded = yaml.safe_load(path.read_text())
    return loaded if isinstance(loaded, dict) else {}


def _dump_pretty_yaml(data: dict[str, object]) -> str:
    """Serialize config dict into clean block-style YAML."""
    return yaml.safe_dump(
        data,
        sort_keys=False,
        indent=2,
        default_flow_style=False,
        allow_unicode=True,
    )


def write_config(configfile: Path, updates: dict[str, object]) -> Path:
    """Load existing YAML config if present, merge updates, and write pretty YAML."""
    config: dict[str, object] = _load_yaml_dict(configfile)

    for key, value in updates.items():
        if isinstance(value, dict) and isinstance(config.get(key), dict):
            config[key] = {**config[key], **value}
        else:
            config[key] = value

    configfile.parent.mkdir(parents=True, exist_ok=True)
    configfile.write_text(_dump_pretty_yaml(config))
    return configfile


def build_buildref_config(
    basedir: Path,
    genomes_abs: Path,
    threads: int,
    mem_gb: int,
    params: dict[str, object] | None = None,
) -> Path:
    """Create or update buildref.yaml with shared inputs, resources, and buildref params."""
    ref_cfg_path = basedir / "buildref.yaml"
    existing = _load_yaml_dict(ref_cfg_path)
    existing_params = existing.get("buildref") if isinstance(existing.get("buildref"), dict) else {}

    merged: dict[str, object] = {
        **existing,
        "genomes": str(genomes_abs),
        "threads": threads,
        "mem_gb": mem_gb,
        "buildref": {
            **existing_params,
            **(params or {}),
        },
    }
    return write_config(ref_cfg_path, merged)


def build_genotype_config(
    basedir: Path,
    label: str,
    samples_abs: Path,
    threads: int,
    mem_gb: int,
    params: dict[str, object] | None = None,
) -> Path:
    """Create <label>.yaml inheriting buildref.yaml settings except resources."""
    ref_cfg_path = basedir / "buildref.yaml"
    if not ref_cfg_path.exists():
        log.error(
            f"Reference config not found at [bold]{escape(str(ref_cfg_path))}[/]. "
            "Run [bold]panhap build-ref[/] first."
        )
        raise typer.Exit(1)

    inherited = {
        k: v for k, v in _load_yaml_dict(ref_cfg_path).items() if k not in RESOURCE_KEYS
    }
    label_cfg_path = basedir / f"{label}.yaml"
    existing = _load_yaml_dict(label_cfg_path)
    existing_params = existing.get("genotype") if isinstance(existing.get("genotype"), dict) else {}

    merged: dict[str, object] = {
        **inherited,
        **existing,
        "label": label,
        "samples": str(samples_abs),
        "threads": threads,
        "mem_gb": mem_gb,
        "genotype": {
            **existing_params,
            **(params or {}),
        },
    }
    return write_config(label_cfg_path, merged)