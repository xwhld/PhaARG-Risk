#!/usr/bin/env python
# -*- coding: utf-8 -*-
"""Execute the six-stage VirARG-Risk workflow through the installed CLI."""
from __future__ import annotations
from pathlib import Path
from . import pipeline


def run(virus_fasta: Path, host_list: Path, reads_table: Path, outdir: Path, host_associations: Path | None = None, database: Path | None = None, genomad_db: Path | None = None, gtdbtk_db: Path | None = None, risk_config: Path | None = None, threads: int = 16, task_count: int = 4, tmpdir: Path | None = None, arg_identity: float = 60, arg_query_cover: float = 80, arg_subject_cover: float = 50) -> None:
    """Run all six pipeline stages via the existing workflow orchestrator.

    Parameters
    ----------
    virus_fasta : Path
        Viral scaffold FASTA file.
    host_list : Path
        Host MAG file list or two-column TSV.
    reads_table : Path
        Paired-end read sample table.
    outdir : Path
        Root directory for the six-stage analysis results.
    host_associations : Path or None, optional
        Virus–host association table.
    database : Path or None, optional
        Root directory for reference databases.
    genomad_db : Path or None, optional
        External geNomad database location.
    gtdbtk_db : Path or None, optional
        External GTDB-Tk database location.
    risk_config : Path or None, optional
        Optional pathogen information or risk configuration file.
    threads : int, optional
        Total thread budget.
    task_count : int, optional
        Maximum number of concurrent tasks.
    tmpdir : Path or None, optional
        Temporary working directory.
    arg_identity : float, optional
        Minimum ARG sequence identity percentage.
    arg_query_cover : float, optional
        Minimum ARG query coverage percentage.
    arg_subject_cover : float, optional
        Minimum ARG subject coverage percentage.

    Returns
    -------
    None
        Writes the six stage outputs in their respective directories.
    """
    pipeline.run(virus_fasta=virus_fasta, host_list=host_list, reads_table=reads_table, outdir=outdir, host_associations=host_associations, database=database, genomad_db=genomad_db, gtdbtk_db=gtdbtk_db, risk_config=risk_config, threads=threads, task_count=task_count, tmpdir=tmpdir, arg_identity=arg_identity, arg_query_cover=arg_query_cover, arg_subject_cover=arg_subject_cover)


if __name__ == "__main__":
    raise SystemExit("Use 'VirARG-Risk run --help' and 'VirARG-Risk run' after installation.")
