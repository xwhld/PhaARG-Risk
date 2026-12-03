#!/usr/bin/env python
# -*- coding: utf-8 -*-
# @Author  : Shawe
# @Email   : wei.xu@catas.cn
# @Time    : 2026/10/25
# @Software: PyCharm
from __future__ import annotations
from importlib import import_module
from importlib.metadata import PackageNotFoundError, version
from pathlib import Path
from typing import Any
import click
from loguru import logger
from .config import DEFAULT_DATABASE


PACKAGE_NAME = "VirARG-Risk"
INPUT_FILE = click.Path(exists=True, file_okay=True, dir_okay=False, readable=True, path_type=Path)
INPUT_DIR = click.Path(exists=True, file_okay=False, dir_okay=True, readable=True, path_type=Path)
OUTPUT_DIR = click.Path(file_okay=False, dir_okay=True, path_type=Path)
THREADS = click.IntRange(min=1)
TASK_COUNT = click.IntRange(min=1)


def _get_version() -> str:
    """Read the installed package version.

    Returns
    -------
    str
        Installed version or development fallback.
    """
    try:
        return version(PACKAGE_NAME)
    except PackageNotFoundError:
        return "0.1.0"


class OrderedGroup(click.Group):
    """Show commands in their workflow order."""

    def list_commands(self, ctx: click.Context) -> list[str]:
        """List registered commands in insertion order.

        Parameters
        ----------
        ctx : click.Context
            Current Click context.

        Returns
        -------
        list of str
            Command names.
        """
        return list(self.commands)

    def format_commands(self, ctx: click.Context, formatter: click.HelpFormatter) -> None:
        """Display complete command descriptions in aligned columns."""
        rows = []
        for name in self.list_commands(ctx):
            command = self.get_command(ctx, name)
            if command is not None and not command.hidden:
                rows.append((name, command.help or ""))
        if rows:
            with formatter.section("Commands"):
                formatter.write_dl(rows, col_max=18, col_spacing=2)


def _dispatch(module_name: str, entrypoint_name: str = "run", **options: Any) -> None:
    """Execute a stage entry point with file-only logging.

    Parameters
    ----------
    module_name : str
        Python module in the varisk package.
    entrypoint_name : str, optional
        Function in the target module.
    **options : Any
        Command-line options passed to the function.

    Returns
    -------
    None
        Runs the requested stage.
    """
    # Keep the report directory free of log files; write report logs to the workflow root.
    logger.remove()
    log_dir = Path(options["input_dir"]).expanduser().resolve() if module_name == "report" else Path.cwd()
    logger.add(log_dir / "VirARG-Risk.log", level="TRACE", format="{time:YYYY-MM-DD HH:mm:ss} {level} {message}", encoding="utf-8", enqueue=True)

    try:
        module = import_module(f".{module_name}", package=__package__ or "varisk")
        entrypoint = getattr(module, entrypoint_name, None)

        if not callable(entrypoint):
            raise NotImplementedError(f"varisk.{module_name} must define {entrypoint_name}(...).")

        entrypoint(**options)

    except click.ClickException:
        raise

    except Exception as exc:
        logger.exception(f"VirARG-Risk command failed: {module_name}.{entrypoint_name}")
        raise click.ClickException(str(exc)) from exc

    finally:
        logger.complete()


@click.group(cls=OrderedGroup, context_settings={"help_option_names": ["-h", "--help"], "max_content_width": 200}, epilog="Run 'VirARG-Risk COMMAND --help' for command-specific help.")
@click.version_option(_get_version(), "-v", "--version", prog_name="VirARG-Risk", message="%(prog)s %(version)s")
def main() -> None:
    """VirARG-Risk: identification and integrated risk assessment of viral ARGs."""


@main.command(help="Run the complete six-stage viral ARG risk workflow.")
@click.option("--virus-fasta", type=INPUT_FILE, required=True, help="Viral scaffold FASTA file.")
@click.option("--host-list", type=INPUT_FILE, required=True, help="Host MAG FASTA path list or two-column TSV.")
@click.option("--reads-table", type=INPUT_FILE, required=True, help="TSV with SampleID, ForwardRead, ReverseRead.")
@click.option("--host-associations", type=INPUT_FILE, help="Optional virus-host association TSV.")
@click.option("--database", type=INPUT_DIR, default=DEFAULT_DATABASE, show_default=True, help="Reference database root directory.")
@click.option("--genomad-db", type=INPUT_DIR, help="Optional external geNomad database directory.")
@click.option("--gtdbtk-db", type=INPUT_DIR, help="Optional GTDB-Tk reference database directory.")
@click.option("--risk-config", type=INPUT_FILE, help="Optional risk-scoring configuration file.")
@click.option("--arg-identity", type=click.FloatRange(min=0, max=100), default=60, show_default=True, help="Minimum ARG sequence identity (%).")
@click.option("--arg-query-cover", type=click.FloatRange(min=0, max=100), default=80, show_default=True, help="Minimum ARG query coverage (%).")
@click.option("--arg-subject-cover", type=click.FloatRange(min=0, max=100), default=50, show_default=True, help="Minimum ARG subject coverage (%).")
@click.option("-o", "--outdir", type=OUTPUT_DIR, default=".", show_default=True, help="Root directory for six-stage output.")
@click.option("-t", "--threads", type=THREADS, default=16, show_default=True, help="Total CPU thread budget.")
@click.option("--task-count", type=TASK_COUNT, default=4, show_default=True, help="Maximum parallel tasks.")
@click.option("--tmpdir", type=OUTPUT_DIR, help="Optional temporary working directory.")
def run(**options: Any) -> None:
    """Execute all six analysis stages."""
    _dispatch("run", **options)


@main.command(help="Standardize genomes, map IDs and predict host/viral coding genes.")
@click.option("--virus-fasta", type=INPUT_FILE, required=True, help="Viral scaffold FASTA file.")
@click.option("--host-list", type=INPUT_FILE, required=True, help="Host MAG FASTA path list or TSV.")
@click.option("-o", "--outdir", type=OUTPUT_DIR, default=".", show_default=True, help="Output directory for prepared sequences and CDS predictions.")
@click.option("-t", "--threads", type=THREADS, default=16, show_default=True, help="Total CPU thread budget.")
@click.option("--task-count", type=TASK_COUNT, default=4, show_default=True, help="Maximum parallel host MAG prediction tasks.")
def prepare(**options: Any) -> None:
    """Standardize viral and host sequences and predict coding genes."""
    _dispatch("prepare", **options)


@main.command(help="Classify host MAG scaffolds and infer a GTDB-Tk BAC120 phylogenetic tree.")
@click.option("--input-dir", type=INPUT_DIR, required=True, help="Output directory of the prepare stage.")
@click.option("--database", type=INPUT_DIR, default=DEFAULT_DATABASE, show_default=True, help="Reference database root directory.")
@click.option("--genomad-db", type=INPUT_DIR, help="Optional external geNomad database directory.")
@click.option("--gtdbtk-db", type=INPUT_DIR, help="Optional GTDB-Tk reference database directory.")
@click.option("-o", "--outdir", type=OUTPUT_DIR, default=".", show_default=True, help="Genome characterization output directory.")
@click.option("-t", "--threads", type=THREADS, default=16, show_default=True, help="Total CPU thread budget.")
@click.option("--task-count", type=TASK_COUNT, default=4, show_default=True, help="Maximum parallel characterization tasks.")
def characterize(**options: Any) -> None:
    """Classify host MAG scaffolds and infer a BAC120 phylogenetic tree."""
    _dispatch("characterize", **options)


@main.command(help="Annotate host and viral ARGs, VFDB, CheckV hallmark and mobileOG genes.")
@click.option("--input-dir", type=INPUT_DIR, required=True, help="Output directory of the prepare stage (contains FAA and coordinates).")
@click.option("--database", type=INPUT_DIR, default=DEFAULT_DATABASE, show_default=True, help="Reference database root directory.")
@click.option("--host-associations", type=INPUT_FILE, help="Optional virus-host association TSV.")
@click.option("--arg-identity", type=click.FloatRange(min=0, max=100), default=60, show_default=True, help="Minimum ARG sequence identity (%).")
@click.option("--arg-query-cover", type=click.FloatRange(min=0, max=100), default=80, show_default=True, help="Minimum ARG query coverage (%).")
@click.option("--arg-subject-cover", type=click.FloatRange(min=0, max=100), default=50, show_default=True, help="Minimum ARG subject coverage (%).")
@click.option("-o", "--outdir", type=OUTPUT_DIR, default=".", show_default=True, help="Functional annotation output directory.")
@click.option("-t", "--threads", type=THREADS, default=16, show_default=True, help="DIAMOND/PyHMMER CPU threads.")
def annotate(**options: Any) -> None:
    """Annotate viral and host protein functions."""
    _dispatch("annotate", **options)


@main.command(help="Quantify viral and ARG abundance across paired-end read samples.")
@click.option("--input-dir", type=INPUT_DIR, required=True, help="Root directory containing 01.prepare and 03.annotate.")
@click.option("--reads-table", type=INPUT_FILE, required=True, help="TSV with SampleID, ForwardRead, ReverseRead.")
@click.option("-o", "--outdir", type=OUTPUT_DIR, default=".", show_default=True, help="Multi-sample abundance output directory.")
@click.option("-t", "--threads", type=THREADS, default=16, show_default=True, help="Total CPU thread budget.")
@click.option("--task-count", type=TASK_COUNT, default=4, show_default=True, help="Maximum concurrent sample tasks.")
def abundance(**options: Any) -> None:
    """Calculate abundance for all samples in a paired-read TSV."""
    _dispatch("pipeline", entrypoint_name="run_abundance", **options)


@main.command(help="Score ARG, viral and sample risks using M, C and H.")
@click.option("--input-dir", type=INPUT_DIR, required=True, help="Root directory containing preceding stage outputs.")
@click.option("--host-associations", type=INPUT_FILE, help="Optional virus-host association TSV.")
@click.option("--risk-config", type=INPUT_FILE, help="Optional risk-scoring configuration file.")
@click.option("-o", "--outdir", type=OUTPUT_DIR, default=".", show_default=True, help="Risk assessment output directory.")
def risk(**options: Any) -> None:
    """Evaluate ARG, virus and sample risk scores."""
    _dispatch("risk", **options)


@main.command(help="Consolidate TSV results and generate visual reports.")
@click.option("--input-dir", type=INPUT_DIR, required=True, help="Root directory containing preceding stage outputs.")
@click.option("-o", "--outdir", type=OUTPUT_DIR, default=".", show_default=True, help="Final report output directory.")
def report(**options: Any) -> None:
    """Summarize analysis results and create reports."""
    _dispatch("report", **options)


if __name__ == "__main__":
    main(prog_name="VirARG-Risk")
