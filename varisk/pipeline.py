#!/usr/bin/env python
# -*- coding: utf-8 -*-
# @Author  : Shawe
# @Email   : wei.xu@catas.cn
# @Time    : 2026/10/25
# @Software: PyCharm
from __future__ import annotations
import os, re, tempfile, time
from importlib import import_module
from pathlib import Path
from typing import Any
import pandas as pd
from loguru import logger

STAGE_DIRS = {"prepare": "01.prepare", "characterize": "02.characterize", "annotate": "03.annotate",
              "abundance": "04.abundance","risk": "05.risk","report": "06.report",}
SAMPLE_COLUMNS = ["SampleID", "ForwardRead", "ReverseRead"]
SAMPLE_ID_PATTERN = re.compile(r"^[A-Za-z0-9][A-Za-z0-9._-]*$")


def read_sample_table(reads_table: Path) -> list[tuple[str, Path, Path]]:
    """Read and validate a paired-end sequencing sample table.

    Parameters
    ----------
    reads_table : Path
        TSV with SampleID, ForwardRead and ReverseRead columns.

    Returns
    -------
    list of tuple
        Ordered (sample_id, forward_read, reverse_read) entries.
    """
    table = Path(reads_table).expanduser().resolve()
    data = pd.read_csv(table, sep="\t", dtype=str, keep_default_na=False)
    if list(data.columns) != SAMPLE_COLUMNS:
        raise ValueError("Reads table must contain exactly: SampleID, ForwardRead, ReverseRead.")

    samples = []
    seen = set()
    for row in data.itertuples(index=False):
        sample_id = row.SampleID.strip()
        if not SAMPLE_ID_PATTERN.fullmatch(sample_id) or sample_id in seen:
            raise ValueError(f"Invalid or duplicate SampleID: {sample_id!r}")
        forward = (table.parent / Path(row.ForwardRead.strip()).expanduser()).resolve()
        reverse = (table.parent / Path(row.ReverseRead.strip()).expanduser()).resolve()
        if not forward.is_file() or not reverse.is_file() or forward == reverse:
            raise ValueError(f"Invalid FASTQ pair for sample {sample_id}: {forward}, {reverse}")
        samples.append((sample_id, forward, reverse))
        seen.add(sample_id)
    if not samples:
        raise ValueError(f"Reads table contains no samples: {table}")
    return samples


def create_output_dirs(outdir: Path) -> dict[str, Path]:
    """Create the six numbered workflow stage directories.

    Parameters
    ----------
    outdir : Path
        Root directory for workflow results.

    Returns
    -------
    dict of str to Path
        Stage names mapped to output directories.
    """
    root = Path(outdir).expanduser().resolve()
    directories = {stage: root / folder for stage, folder in STAGE_DIRS.items()}
    for directory in directories.values():
        directory.mkdir(parents=True, exist_ok=True)
    return directories


def execute_stage(stage: str, **options: Any) -> None:
    """Import and execute a registered analysis stage.

    Parameters
    ----------
    stage : str
        Registered stage module name.
    **options : Any
        Keyword arguments passed to the stage's run function.

    Returns
    -------
    None
        Executes the selected module.
    """
    if stage not in STAGE_DIRS:
        raise ValueError(f"Unknown workflow stage: {stage}")
    module = import_module(f".{stage}", package=__package__ or "varisk")
    entrypoint = getattr(module, "run", None)
    if not callable(entrypoint):
        raise NotImplementedError(f"varisk.{stage} must define run(...).")
    entrypoint(**options)


def run_abundance(input_dir, reads_table, outdir, threads=16, task_count=4):
    """
    Run multi-sample viral scaffold and CDS abundance analysis.

    Parameters
    ----------
    input_dir : Path
        Prepare-stage output directory.
    reads_table : Path
        TSV containing SampleID, ForwardRead, and ReverseRead.
    outdir : Path
        Abundance-stage output directory.
    threads : int, optional
        Total CPU thread budget.
    task_count : int, optional
        Maximum number of concurrent sample tasks.

    Returns
    -------
    None
        Writes per-sample abundance results and merged matrices.
    """
    from . import abundance

    # Delegate multi-sample quantification to the abundance module.
    abundance.run(input_dir=input_dir, reads_table=reads_table, outdir=outdir, threads=threads, task_count=task_count)


def run(virus_fasta: Path, host_list: Path, reads_table: Path, outdir: Path, host_associations: Path | None = None, database: Path | None = None, genomad_db: Path | None = None, gtdbtk_db: Path | None = None, pathogen_reference: Path | None = None, min_class_score: float = 0.7, skip_scaffold_classification: bool = False, risk_config: Path | None = None, threads: int = 16, task_count: int = 4, tmpdir: Path | None = None, arg_identity: float = 60, arg_query_cover: float = 80, arg_subject_cover: float = 50) -> None:
    """Execute the six-stage VirARG-Risk workflow in dependency order.

    Parameters
    ----------
    virus_fasta : Path
        Viral scaffold FASTA input.
    host_list : Path
        Host MAG FASTA path list.
    reads_table : Path
        Three-column sequencing sample TSV.
    outdir : Path
        Root workflow output directory.
    host_associations : Path or None, optional
        Virus-host associations.
    database : Path or None, optional
        Reference database root.
    genomad_db : Path or None, optional
        Optional geNomad reference database override.
    gtdbtk_db : Path or None, optional
        Optional GTDB-Tk reference database override.
    pathogen_reference : Path or None, optional
        Curated high-risk pathogen reference genomes.
    min_class_score : float, optional
        Minimum geNomad class score.
    skip_scaffold_classification : bool, optional
        Skip scaffold classification.
    risk_config : Path or None, optional
        Optional risk scoring configuration.
    threads : int, optional
        Maximum total CPU threads.
    task_count : int, optional
        Maximum simultaneous independent tasks.
    tmpdir : Path or None, optional
        Optional external-tool temporary directory.
    arg_identity : float, optional
        Minimum ARG sequence identity percentage.
    arg_query_cover : float, optional
        Minimum ARG query coverage percentage.
    arg_subject_cover : float, optional
        Minimum ARG subject coverage percentage.

    Returns
    -------
    None
        Writes all six stage outputs under the output root.
    """
    if threads < 1 or task_count < 1:
        raise ValueError("threads and task_count must be positive integers.")
    if min_class_score != 0.7 or skip_scaffold_classification:
        raise ValueError("Custom min_class_score and skip_scaffold_classification are not supported by characterize.run().")
    read_sample_table(reads_table)
    root = Path(outdir).expanduser().resolve()
    directories = create_output_dirs(root)
    db_dir = Path(database).expanduser().resolve() if database is not None else Path(__file__).resolve().parent.parent / "database"
    associations = Path(host_associations).expanduser().resolve() if host_associations is not None else None
    risk_parameters = Path(risk_config).expanduser().resolve() if risk_config is not None else None
    if risk_parameters is None and (db_dir / "PathogenDB" / "Pathogen_Info.tsv").is_file():
        risk_parameters = db_dir / "PathogenDB" / "Pathogen_Info.tsv"
    stages = [
        ("prepare", {"virus_fasta": Path(virus_fasta).expanduser().resolve(), "host_list": Path(host_list).expanduser().resolve(), "outdir": directories["prepare"], "threads": threads, "task_count": task_count}),
        ("characterize", {"input_dir": directories["prepare"], "outdir": directories["characterize"], "database": db_dir, "genomad_db": genomad_db, "gtdbtk_db": gtdbtk_db, "pathogen_reference": pathogen_reference, "threads": threads, "task_count": task_count}),
        ("annotate", {"input_dir": directories["prepare"], "outdir": directories["annotate"], "database": db_dir, "host_associations": associations, "threads": threads, "arg_identity": arg_identity, "arg_query_cover": arg_query_cover, "arg_subject_cover": arg_subject_cover}),
        ("abundance", {"input_dir": root, "outdir": directories["abundance"], "reads_table": reads_table, "threads": threads, "task_count": task_count}),
        ("risk", {"input_dir": root, "outdir": directories["risk"], "host_associations": associations, "risk_config": risk_parameters}),
        ("report", {"input_dir": root, "outdir": directories["report"]}),
    ]

    # A temporary directory override applies to all external tools in the pipeline.
    old_tmpdir = os.environ.get("TMPDIR")
    old_cache = tempfile.tempdir
    if tmpdir is not None:
        temporary = Path(tmpdir).expanduser().resolve()
        temporary.mkdir(parents=True, exist_ok=True)
        os.environ["TMPDIR"] = str(temporary)
        tempfile.tempdir = str(temporary)
    started = time.perf_counter()
    logger.info(f"Starting VirARG-Risk workflow: {root}")
    try:
        for stage, options in stages:
            stage_started = time.perf_counter()
            logger.info(f"Starting {STAGE_DIRS[stage]}")
            try:
                execute_stage(stage, **options)
            except Exception as exc:
                logger.exception(f"Failed stage: {stage}")
                raise RuntimeError(f"Workflow stopped at {stage}: {exc}") from exc
            logger.success(f"Completed {STAGE_DIRS[stage]} in {time.perf_counter() - stage_started:.1f} seconds")
        logger.success(f"VirARG-Risk completed in {time.perf_counter() - started:.1f} seconds")
    finally:
        if old_tmpdir is None:
            os.environ.pop("TMPDIR", None)
        else:
            os.environ["TMPDIR"] = old_tmpdir
        tempfile.tempdir = old_cache


if __name__ == "__main__":
    raise SystemExit("Use 'VirARG-Risk run --help' to execute the workflow.")
