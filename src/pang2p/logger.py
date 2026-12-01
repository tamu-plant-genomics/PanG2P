"""Pretty terminal logging for panhap + a quiet, Nextflow-style Snakemake runner."""
from __future__ import annotations

import logging
import os
import re
import shlex
import shutil
import subprocess
import sys
import threading
import time
from collections import deque
from contextlib import nullcontext
from dataclasses import dataclass
from datetime import datetime
from pathlib import Path
from typing import Mapping, Sequence

from rich.console import Console, Group
from rich.live import Live
from rich.logging import RichHandler
from rich.markup import escape
from rich.panel import Panel
from rich.spinner import Spinner
from rich.table import Table
from rich.text import Text

LOGGER_NAME = "pang2p"
console = Console(stderr=True)  # keep stdout clean for real output
log = logging.getLogger(LOGGER_NAME)


# --------------------------------------------------------------------------- #
# Wrapper logging
# --------------------------------------------------------------------------- #
class _PlainFormatter(logging.Formatter):
    """Strip rich markup so the log file stays plain text."""

    def format(self, record: logging.LogRecord) -> str:
        s = super().format(record)
        try:
            return Text.from_markup(s).plain
        except Exception:
            return s


def setup_logging(log_file: Path | None = None, verbose: bool = False) -> logging.Logger:
    logger = logging.getLogger(LOGGER_NAME)
    logger.setLevel(logging.DEBUG)
    logger.handlers.clear()
    logger.propagate = False

    term = RichHandler(
        console=console,
        show_path=False,
        markup=True,
        rich_tracebacks=True,
        log_time_format="[%H:%M:%S]",
        omit_repeated_times=False,
    )
    term.setLevel(logging.DEBUG if verbose else logging.INFO)
    logger.addHandler(term)

    if log_file is not None:
        log_file.parent.mkdir(parents=True, exist_ok=True)
        fh = logging.FileHandler(log_file, mode="a")
        fh.setLevel(logging.DEBUG)
        fh.setFormatter(
            _PlainFormatter("%(asctime)s %(levelname)-8s | %(message)s", "%Y-%m-%d %H:%M:%S")
        )
        logger.addHandler(fh)
    return logger


def _version() -> str:
    try:
        from importlib.metadata import version
        return version("pang2p")
    except Exception:
        return "dev"


def print_header(command: str, params: Mapping[str, object]) -> None:
    """Nextflow / nf-core style launch banner."""
    console.print()
    console.print(
        Text.assemble(("P A N G 2 P", "bold cyan"), ("  ~  ", "dim"), f"version {_version()}")
    )
    console.print(Text.assemble("Launching ", (command, "bold magenta"), ("  ", ""),
                                (datetime.now().strftime("%Y-%m-%d %H:%M:%S"), "dim")))
    console.rule(style="dim")
    width = max((len(k) for k in params), default=0)
    for k, v in params.items():
        console.print(f"[bold]{k:<{width}}[/] : [green]{escape(str(v))}[/]")
    console.rule(style="dim")
    console.print()


def _fmt_duration(seconds: float) -> str:
    s = int(seconds)
    h, rem = divmod(s, 3600)
    m, s = divmod(rem, 60)
    if h:
        return f"{h}h {m}m {s}s"
    return f"{m}m {s}s" if m else f"{s}s"


def detect_conda_frontend() -> str | None:
    """Return 'mamba' if mamba is accessible on PATH, else None (Snakemake default)."""
    if shutil.which("mamba") is not None:
        return "mamba"
    return None


# --------------------------------------------------------------------------- #
# Rule display formatting
# --------------------------------------------------------------------------- #
RULE_LABELS: dict[str, str] = {}

_STAGE_PREFIX_RE = re.compile(r"^(?:BuildRe[df]|Genotype)_+", re.IGNORECASE)


def format_rule_label(rule_name: str, overrides: Mapping[str, str] | None = None) -> str:
    """Format a Snakefile rule name into a clean bioinformatics stage label."""
    if overrides and rule_name in overrides:
        return overrides[rule_name]
    if rule_name in RULE_LABELS:
        return RULE_LABELS[rule_name]

    cleaned = re.sub(r"^BuildRed_", "BuildRef_", rule_name)
    stage = ""
    if re.match(r"^BuildRef_", cleaned, re.IGNORECASE):
        stage = "buildref:"
        cleaned = re.sub(r"^BuildRef_+", "", cleaned, flags=re.IGNORECASE)
    elif re.match(r"^Genotype_", cleaned, re.IGNORECASE):
        stage = "genotype:"
        cleaned = re.sub(r"^Genotype_+", "", cleaned, flags=re.IGNORECASE)

    step = cleaned.replace("_", " ").strip()
    return f"{stage} {step}".strip() if stage else step


# --------------------------------------------------------------------------- #
# Snakemake runner
# --------------------------------------------------------------------------- #
_RULE_RE = re.compile(r"^(?:local)?(?:rule|checkpoint)\s+([\w.-]+):\s*$")
_JOBID_RE = re.compile(r"^\s+jobid:\s*(\d+)")
_WILDCARDS_RE = re.compile(r"^\s+wildcards:\s*(.+)$")
_FINISHED_RE = re.compile(r"Finished job(?:id)?[:\s]+(\d+)")
_PROGRESS_RE = re.compile(r"(\d+) of (\d+) steps \((\d+(?:\.\d+)?)%\) done")
_ERROR_RE = re.compile(r"^Error in rule ([\w.-]+):")
_STATS_ROW_RE = re.compile(r"^([\w.-]+)\s+(\d+)\b")
_NOTHING_RE = re.compile(r"Nothing to be done")
_CONDA_CREATE_RE = re.compile(
    r"(?:Creating (?:conda|mamba) environment|environment .* will be created)",
    re.IGNORECASE,
)
_CONDA_STEP_RE = re.compile(
    r"(?:Downloading and extracting|Preparing transaction|Verifying transaction|Executing transaction|Solving environment|conda\s+create|mamba\s+create)",
    re.IGNORECASE,
)


@dataclass
class RuleStatus:
    name: str
    total: int = 0
    started: int = 0
    done: int = 0
    failed: int = 0
    last_jobid: int | None = None
    last_tag: str = ""


class SnakemakeRunner:
    def __init__(
        self,
        snakefile: Path,
        workdir: Path,
        log_file: Path,
        cores: int = 1,
        configfile: Path | None = None,
        resources: Mapping[str, int] | None = None,
        targets: Sequence[str] = (),
        extra_args: Sequence[str] = (),
        hide_rules: Sequence[str] = ("all",),
        rule_labels: Mapping[str, str] | None = None,
        deployment_methods: Sequence[str] = (),
        conda_prefix: Path | None = None,
        apptainer_prefix: Path | None = None,
        apptainer_args: str | None = None,
        unlock: bool = False,
        auto_unlock: bool = True,
        slurm: bool = False,
        slurm_jobs: int = 100,
        slurm_time: int = 120,
        slurm_account: str | None = None,
    ):
        self.snakefile = Path(snakefile)
        self.workdir = Path(workdir)
        self.log_file = Path(log_file)
        self.cores = cores
        self.configfile = configfile
        self.resources = dict(resources or {})
        self.targets = list(targets)
        self.extra_args = list(extra_args)
        self.hide_rules = set(hide_rules)
        self.rule_labels = dict(rule_labels or {})
        self.deployment_methods = list(deployment_methods)
        self.conda_prefix = Path(conda_prefix) if conda_prefix else None
        self.apptainer_prefix = Path(apptainer_prefix) if apptainer_prefix else None
        self.apptainer_args = apptainer_args
        self.unlock = unlock
        self.auto_unlock = auto_unlock
        self.slurm = slurm
        self.slurm_jobs = slurm_jobs
        self.slurm_time = slurm_time
        self.slurm_account = slurm_account

        self.rules: dict[str, RuleStatus] = {}
        self.jobs: dict[int, str] = {}
        self.job_tags: dict[int, str] = {}
        self.errors: dict[str, list[str]] = {}
        self.steps_done = 0
        self.steps_total = 0
        self.nothing_to_do = False

        self._lock = threading.Lock()
        self._tail: deque[str] = deque(maxlen=30)
        self._current_rule: str | None = None
        self._current_jobid: int | None = None
        self._error_rule: str | None = None
        self._stats_state: str | None = None  # None -> "reading" -> "done"
        self._phase: str | None = None
        self._env_detail: str = ""
        self._logged_env_phase = False
        self._start = time.monotonic()
        self._spinner = Spinner("dots", style="yellow")
        self._interactive = console.is_terminal

    def _display_name(self, rule_name: str) -> str:
        return format_rule_label(rule_name, self.rule_labels)

    def _has_lock_files(self) -> bool:
        locks_dir = self.workdir / ".snakemake" / "locks"
        if not locks_dir.is_dir():
            return False
        try:
            return any(locks_dir.iterdir())
        except OSError:
            return False

    def _resolve_slurm_account(self) -> str | None:
        if self.slurm_account:
            return self.slurm_account

        env_acct = (os.environ.get("SLURM_ACCOUNT") or "").strip()
        if env_acct:
            return env_acct

        user = (os.environ.get("USER") or "").strip()
        if user and shutil.which("sacctmgr") is not None:
            try:
                proc = subprocess.run(
                    ["sacctmgr", "-n", "-P", "show", "user", user, "format=DefaultAccount"],
                    capture_output=True,
                    text=True,
                    timeout=5.0,
                )
            except (OSError, subprocess.TimeoutExpired):
                proc = None

            if proc and proc.returncode == 0 and proc.stdout:
                for line in proc.stdout.splitlines():
                    acct = line.strip().split("|")[0].strip()
                    if acct:
                        return acct

        if shutil.which("myproject") is not None:
            try:
                proc = subprocess.run(
                    ["myproject"],
                    capture_output=True,
                    text=True,
                    timeout=5.0,
                )
            except (OSError, subprocess.TimeoutExpired):
                proc = None

            if proc and proc.returncode == 0 and proc.stdout:
                headers: list[str] = []
                for raw_line in proc.stdout.splitlines():
                    line = raw_line.strip()
                    if not line.startswith("|"):
                        continue
                    cells = [c.strip() for c in line.strip("|").split("|")]
                    if not headers and "Account" in cells and "Default" in cells:
                        headers = cells
                        continue
                    if headers and len(cells) == len(headers):
                        row = dict(zip(headers, cells))
                        if row.get("Default", "").upper() == "Y" and row.get("Account"):
                            return row["Account"].strip()

        return None

    def _run_unlock(self, env: dict[str, str], fh) -> int:
        unlock_cmd = [
            sys.executable, "-m", "snakemake",
            "--snakefile", str(self.snakefile),
            "--directory", str(self.workdir),
            "--cores", "1",
        ]

        if self.configfile:
            unlock_cmd += ["--configfile", str(self.configfile)]

        unlock_cmd.append("--unlock")

        log.warning("Detected Snakemake lock files; attempting automatic unlock...")
        log.debug(f"Unlock command: {escape(shlex.join(unlock_cmd))}")

        fh.write(f"# {shlex.join(unlock_cmd)}\n")

        res = subprocess.run(
            unlock_cmd,
            stdout=subprocess.PIPE,
            stderr=subprocess.STDOUT,
            text=True,
            env=env,
        )

        if res.stdout:
            fh.write(res.stdout)
            fh.flush()
            self._tail.extend(res.stdout.splitlines())

        return res.returncode

    def _sbatch_env(self, env: dict[str, str]) -> dict[str, str]:
        """Bypass site sbatch wrappers that break argument quoting (e.g. TAMU Grace)."""
        real = Path(os.environ.get("PANG2P_SBATCH", "/usr/bin/sbatch"))
        current = shutil.which("sbatch", path=env.get("PATH"))
        if not real.exists() or current is None or Path(current).resolve() == real.resolve():
            return env
        shim_dir = self.workdir / ".pang2p" / "bin"
        shim_dir.mkdir(parents=True, exist_ok=True)
        link = shim_dir / "sbatch"
        if link.is_symlink() or link.exists():
            link.unlink()
        link.symlink_to(real)
        log.debug(f"Using {real} instead of wrapper {current} for Slurm submission")
        return {**env, "PATH": f"{shim_dir}{os.pathsep}{env.get('PATH', '')}"}

    # ---- command ---------------------------------------------------------- #
    def build_cmd(self) -> list[str]:
        cmd = [
            sys.executable, "-m", "snakemake",
            "--snakefile", str(self.snakefile),
            "--directory", str(self.workdir),
        ]

        if self.slurm:
            mem_gb = int(self.resources.get("mem_gb", 16))
            mem_mb = max(1024, mem_gb * 1024)
            default_res = [
                f"mem_mb={mem_mb}",
                f"runtime={self.slurm_time}",
                "nodes=1",
                "tasks=1",
            ]
            acct = self._resolve_slurm_account()
            if acct:
                default_res.append(f"slurm_account={acct}")
            cmd += [
                "--executor", "slurm",
                "--jobs", str(self.slurm_jobs),
                "--default-resources", *default_res,
            ]
        else:
            cmd += ["--cores", str(self.cores)]

        if self.unlock:
            cmd.append("--unlock")
            return cmd + self.extra_args

        cmd += [
            "--printshellcmds",
            "--rerun-incomplete",
            "--show-failed-logs",
        ]
        if self.deployment_methods:
            cmd += ["--software-deployment-method", *self.deployment_methods]

        uses_conda = ("conda" in self.deployment_methods) or (self.conda_prefix is not None)
        has_explicit_frontend = any(
            arg == "--conda-frontend" or arg.startswith("--conda-frontend=")
            for arg in self.extra_args
        )
        frontend = detect_conda_frontend() if (uses_conda and not has_explicit_frontend) else None
        if frontend:
            cmd += ["--conda-frontend", frontend]

        if self.conda_prefix:
            cmd += ["--conda-prefix", str(self.conda_prefix)]
        if self.apptainer_prefix:
            cmd += ["--apptainer-prefix", str(self.apptainer_prefix)]
        if self.apptainer_args:
            cmd += ["--apptainer-args", self.apptainer_args]
        if self.configfile:
            cmd += ["--configfile", str(self.configfile)]
        extra_resources = {k: v for k, v in self.resources.items() if k != "mem_gb"}
        if extra_resources:
            cmd += ["--resources", *[f"{k}={v}" for k, v in extra_resources.items()]]

        cmd += self.extra_args
        if self.targets:
            cmd += ["--", *self.targets]
        return cmd

    def _run_subprocess(self, cmd: list[str], env: dict[str, str], fh, use_live: bool) -> int:
        fh.write(f"# {shlex.join(cmd)}\n")
        fh.flush()
        live = (
            Live(console=console, refresh_per_second=8, get_renderable=self._render)
            if (use_live and self._interactive) else nullcontext()
        )
        with live:
            proc = subprocess.Popen(
                cmd, stdout=subprocess.PIPE, stderr=subprocess.STDOUT,
                text=True, bufsize=1, env=env,
            )
            try:
                assert proc.stdout is not None
                for line in proc.stdout:
                    fh.write(line)
                    fh.flush()
                    self._parse(line.rstrip("\n"))
                return proc.wait()
            except KeyboardInterrupt:
                # Ctrl+C already reached snakemake (same process group); let it clean up.
                log.warning("Interrupted — waiting for Snakemake to shut down...")
                try:
                    proc.wait(timeout=60)
                except subprocess.TimeoutExpired:
                    proc.kill()
                return 130

    # ---- run -------------------------------------------------------------- #
    def run(self) -> int:
        cmd = self.build_cmd()
        self.log_file.parent.mkdir(parents=True, exist_ok=True)
        log.info(f"Snakemake log: [cyan]{escape(str(self.log_file))}[/]")
        log.debug(f"Command: {escape(shlex.join(cmd))}")

        env = {**os.environ, "PYTHONUNBUFFERED": "1"}
        if self.slurm:
            env = self._sbatch_env(env)
        self._start = time.monotonic()
        self._phase = None
        self._env_detail = ""
        self._logged_env_phase = False

        rc = 1
        with self.log_file.open("w") as fh:
            if not self.unlock and self.auto_unlock and self._has_lock_files():
                unlock_rc = self._run_unlock(env, fh)
                if unlock_rc != 0:
                    log.error("Automatic --unlock failed; run with --unlock manually.")
                    self._summary(unlock_rc, time.monotonic() - self._start)
                    return unlock_rc

            rc = self._run_subprocess(cmd, env, fh, use_live=not self.unlock)

        self._summary(rc, time.monotonic() - self._start)
        return rc

    # ---- parsing ---------------------------------------------------------- #
    def _rule(self, name: str) -> RuleStatus:
        return self.rules.setdefault(name, RuleStatus(name))

    def _parse(self, line: str) -> None:
        self._tail.append(line)
        with self._lock:
            # Capture error blocks until a blank line
            if self._error_rule is not None:
                if line.strip():
                    self.errors[self._error_rule].append(line)
                    return
                self._error_rule = None

            # Detect conda / mamba environment setup
            if _CONDA_CREATE_RE.search(line):
                self._phase = "Building conda environment"
                self._env_detail = ""
                if not self._interactive and not self._logged_env_phase:
                    self._logged_env_phase = True
                    log.info("[yellow]Building conda environment...[/]")
                return

            if self._phase == "Building conda environment":
                if _CONDA_STEP_RE.search(line):
                    self._env_detail = line.strip()[:80]
                elif line.startswith(("Job stats:", "Select jobs to execute...")) or _RULE_RE.match(line):
                    self._phase = None
                    self._env_detail = ""

            # Job stats table -> per-rule totals
            if self._stats_state is None and line.startswith("Job stats:"):
                self._phase = None
                self._stats_state = "reading"
                return
            if self._stats_state == "reading":
                m = _STATS_ROW_RE.match(line)
                if m:
                    if m[1] == "total":
                        self._stats_state = "done"
                    else:
                        self._rule(m[1]).total = int(m[2])
                elif not line.strip() and self.rules:
                    self._stats_state = "done"
                return

            if (m := _ERROR_RE.match(line)):
                rule = m[1]
                self._phase = None
                self._rule(rule).failed += 1
                self.errors[rule] = [line]
                self._error_rule = rule
                if not self._interactive:
                    log.error(f"[red]✘[/] {escape(self._display_name(rule))}")
                return

            if (m := _RULE_RE.match(line)):
                self._phase = None
                self._current_rule = m[1]
                self._current_jobid = None
                self._rule(m[1])
                return

            if self._current_rule:
                r = self.rules[self._current_rule]
                if (m := _JOBID_RE.match(line)):
                    jid = int(m[1])
                    self.jobs[jid] = r.name
                    self._current_jobid = jid
                    r.started += 1
                    r.last_jobid = jid
                    return
                if (m := _WILDCARDS_RE.match(line)):
                    tag = m[1].strip()
                    r.last_tag = tag
                    if self._current_jobid is not None:
                        self.job_tags[self._current_jobid] = tag
                    return
                if not line.strip():
                    self._current_rule = None
                    self._current_jobid = None

            if (m := _FINISHED_RE.search(line)):
                jid = int(m[1])
                name = self.jobs.get(jid)
                if name:
                    r = self.rules[name]
                    r.done += 1
                    if not self._interactive and name not in self.hide_rules:
                        label = self._display_name(name)
                        job_tag = self.job_tags.get(jid, r.last_tag)
                        tag = f" ({job_tag})" if job_tag else ""
                        log.info(f"[green]✔[/] {escape(label)}{escape(tag)}  {r.done} of {max(r.total, r.started)}")
                return

            if (m := _PROGRESS_RE.search(line)):
                self.steps_done, self.steps_total = int(m[1]), int(m[2])
                return

            if _NOTHING_RE.search(line):
                self._phase = None
                self.nothing_to_do = True

    # ---- rendering -------------------------------------------------------- #
    def _render(self):
        prefix = "process > "
        with self._lock:
            avail_width = max(console.width - 30, 20)
            target_width = int(avail_width * 0.50)
            display_labels = {
                r.name: self._display_name(r.name)
                for r in self.rules.values()
                if r.name not in self.hide_rules
            }
            max_rule_len = max(
                (len(lbl) for lbl in display_labels.values()),
                default=12,
            )
            proc_width = max(target_width, len(prefix) + max_rule_len + 2)

            grid = Table.grid(padding=(0, 1))
            grid.add_column(no_wrap=True)
            grid.add_column(no_wrap=True, width=proc_width)
            grid.add_column(no_wrap=True, justify="right")
            grid.add_column(no_wrap=True, justify="right")
            grid.add_column(no_wrap=True)

            for r in self.rules.values():
                if r.name in self.hide_rules:
                    continue
                label = display_labels[r.name]
                total = max(r.total, r.started)
                pct = int(100 * r.done / total) if total else 0
                jid = f"[{r.last_jobid:>4}]" if r.last_jobid is not None else "[   -]"

                raw_tag = f" ({r.last_tag})" if r.last_tag and r.done < total else ""
                max_tag_len = proc_width - len(prefix) - len(label)
                if raw_tag and max_tag_len > 1:
                    if len(raw_tag) > max_tag_len:
                        raw_tag = raw_tag[: max_tag_len - 1] + "…"
                elif raw_tag:
                    raw_tag = ""

                name = Text.assemble((prefix, "dim"), (label, "bold"), (raw_tag, "dim"))
                if r.failed:
                    status = Text("✘", style="bold red")
                elif total and r.done >= total:
                    status = Text("✔", style="bold green")
                elif r.started > r.done:
                    status = self._spinner
                else:
                    status = Text("")

                grid.add_row(
                    Text(jid, style="dim"),
                    name,
                    Text(f"[{pct:>3}%]"),
                    Text(f"{r.done} of {total}"),
                    status,
                )

            parts: list[object] = [grid, Text("")]
            if self._phase:
                detail = f" — {self._env_detail}" if self._env_detail else ""
                phase_line = Text.assemble(
                    ("  ", ""),
                    (self._phase, "bold yellow"),
                    (detail, "dim"),
                )
                phase_row = Table.grid(padding=(0, 1))
                phase_row.add_column(no_wrap=True)
                phase_row.add_column(no_wrap=True)
                phase_row.add_row(self._spinner, phase_line)
                parts.append(phase_row)
                parts.append(Text(""))

            pct = int(100 * self.steps_done / self.steps_total) if self.steps_total else 0
            footer = Text(
                f"Steps: {self.steps_done} of {self.steps_total} ({pct}%)  ·  "
                f"elapsed {_fmt_duration(time.monotonic() - self._start)}",
                style="dim",
            )
            parts.append(footer)
            return Group(*parts)

    def _summary(self, rc: int, elapsed: float) -> None:
        succeeded = sum(r.done for n, r in self.rules.items() if n not in self.hide_rules)
        failed = sum(r.failed for r in self.rules.values())

        if rc == 0 and self.nothing_to_do:
            log.info("Nothing to be done — all outputs are up to date.")

        if rc != 0:
            console.print()
            if self.errors:
                for rule, lines in self.errors.items():
                    label = self._display_name(rule)
                    title = f"Error in {label}" if label == rule else f"Error in {label} ({rule})"
                    body = "\n".join(lines[:60]) + ("\n..." if len(lines) > 60 else "")
                    console.print(Panel(Text(body), title=title,
                                        border_style="red", title_align="left"))
            else:
                console.print(Panel(Text("\n".join(self._tail)),
                                    title="Last lines of Snakemake output",
                                    border_style="red", title_align="left"))

        ok = rc == 0
        color = "green" if ok else "red"
        console.print()
        console.print(f"[{color}]{'Completed' if ok else 'Failed'} at[/] : "
                      f"{datetime.now().strftime('%d-%b-%Y %H:%M:%S')}")
        console.print(f"Duration     : {_fmt_duration(elapsed)}")
        console.print(f"Succeeded    : {succeeded}")
        console.print(f"Failed       : {failed}")
        if not ok:
            console.print(f"Full log     : [cyan]{escape(str(self.log_file))}[/]")
        console.print()