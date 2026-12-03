#!/usr/bin/env python
# -*- coding: utf-8 -*-
# @Author  : Shawe
# @Email   : wei.xu@catas.cn
# @Time    : 2026/10/25
# @Software: PyCharm
from __future__ import annotations
import subprocess, tempfile
from pathlib import Path
import pandas as pd
import pyhmmer
from loguru import logger
from .config import DEFAULT_DATABASE, DATABASE_SUBDIRS


DIAMOND_COLUMNS = ["qseqid", "qlen", "qstart", "qend", "sseqid", "slen", "sstart", "send", "qstrand", "evalue", "length", "pident", "qcovhsp", "scovhsp", "bitscore", "nident", "mismatch", "positive", "gapopen", "gaps", "cigar"]
ANNOTATION_COLUMNS = {"qseqid": "GeneID", "qlen": "QryLength", "qstart": "QryStart", "qend": "QryEnd", "sseqid": "HitID", "slen": "HitLength", "sstart": "HitStart", "send": "HitEnd", "qstrand": "QryStrand", "evalue": "Evalue", "length": "AlignLength", "pident": "Identity", "qcovhsp": "QryCoverage", "scovhsp": "HitCoverage", "bitscore": "BitScore", "mismatch": "MismatchNum"}


def diamond_args(protein_file, database, outdir, prefix, threads=16, arg_identity=60, arg_query_cover=80, arg_subject_cover=50):
    """
    Annotate host or viral antimicrobial resistance genes using DIAMOND.

    Parameters
    ----------
    protein_file : Path
        Host or viral protein FASTA file.
    database : Path
        Reference database root containing ARGs.
    outdir : Path
        Annotation output directory.
    prefix : str
        Output prefix: Host or Virous.
    threads : int, optional
        Number of CPU threads.
    arg_identity : float, optional
        Minimum sequence identity percentage.
    arg_query_cover : float, optional
        Minimum query coverage percentage.
    arg_subject_cover : float, optional
        Minimum subject coverage percentage.

    Returns
    -------
    pandas.DataFrame
        Best ARG annotation per gene, including coordinates and metadata.
    """
    protein_file = Path(protein_file).expanduser().resolve()
    database = Path(database).expanduser().resolve()
    outdir = Path(outdir).expanduser().resolve()
    db_file = database / DATABASE_SUBDIRS["args"] / "ARGs_Seq.dmnd"
    info_file = database / DATABASE_SUBDIRS["args"] / "ARGs_info.tsv"
    coords_file = protein_file.parent / ("Host_genomes_coordinates.tsv" if prefix == "Host" else "Virous_scaffold_coordinates.tsv")
    output_file = outdir / f"{prefix}_ARGs_Annotation.tsv"
    outdir.mkdir(parents=True, exist_ok=True)

    # Search ARGs reference sequences with user-defined thresholds.
    with tempfile.TemporaryDirectory(prefix="virarg_args_") as temp_dir:
        align_file = Path(temp_dir) / "args_align.tsv"
        command = ["diamond", "blastp", "--query", str(protein_file), "--db", str(db_file), "--out", str(align_file), "--threads", str(threads), "--quiet", "--sensitive", "--evalue", "1e-5", "--id", str(arg_identity), "--query-cover", str(arg_query_cover), "--subject-cover", str(arg_subject_cover), "--max-target-seqs", "25", "--max-hsps", "1", "--outfmt", "6", *DIAMOND_COLUMNS]
        logger.info(f"Annotating {prefix} proteins against ARGs using DIAMOND")
        command_run = subprocess.Popen(command, stdout=subprocess.PIPE, stderr=subprocess.STDOUT, text=True, encoding="utf-8", bufsize=1)
        for line in command_run.stdout:
            logger.info(f"[ARGs][{prefix}] {line.rstrip()}")
        command_run.wait()
        if command_run.returncode != 0:
            raise RuntimeError(f"DIAMOND ARGs annotation failed: {command_run.returncode}")
        alignments = pd.read_csv(align_file, sep="\t", header=None, names=DIAMOND_COLUMNS) if align_file.stat().st_size else pd.DataFrame(columns=DIAMOND_COLUMNS)

    # Standardize columns and retain the best qualifying hit per gene.
    alignments.rename(columns=ANNOTATION_COLUMNS, inplace=True)
    alignments = alignments[list(ANNOTATION_COLUMNS.values())].copy()
    for column in ("Evalue", "Identity", "QryCoverage", "HitCoverage", "BitScore"):
        alignments[column] = pd.to_numeric(alignments[column], errors="coerce")
    alignments = alignments[(alignments["Evalue"] <= 1e-5) & (alignments["Identity"] >= arg_identity) & (alignments["QryCoverage"] >= arg_query_cover) & (alignments["HitCoverage"] >= arg_subject_cover)]

    # Join ARGs metadata, including subtype, type and risk ranking.
    metadata = pd.read_csv(info_file, sep="\t", dtype=str, keep_default_na=False)
    metadata.rename(columns={"GeneID": "HitID"}, inplace=True)
    alignments = alignments.merge(metadata, on="HitID", how="inner", validate="many_to_one")
    alignments = alignments.sort_values(["BitScore", "Evalue", "Identity", "HitID"], ascending=[False, True, False, True], kind="stable").drop_duplicates(subset="GeneID", keep="first")

    # Attach genome coordinates and export annotated genes.
    coords = pd.read_csv(coords_file, sep="\t", dtype=str, keep_default_na=False)
    coords.drop(columns=["Type"], inplace=True, errors="ignore")
    annotated = coords.merge(alignments, on="GeneID", how="inner", validate="one_to_one")
    annotated.to_csv(output_file, sep="\t", index=False)
    logger.success(f"{prefix} ARGs annotation completed: {len(annotated)} genes; output: {output_file}")
    return annotated


def diamond_vfdb(protein_file, database, outdir, threads=16):
    """Annotate host virulence-associated genes with VFDB Set A.

    Parameters
    ----------
    protein_file : Path
        Merged host protein FASTA from the predict stage.
    database : Path
        Database root containing VFDB reference files.
    outdir : Path
        Directory for the final VFDB annotation table.
    threads : int, optional
        Number of CPU threads allocated to DIAMOND.

    Returns
    -------
    pandas.DataFrame
        Best VFDB annotation per host GeneID, including gene coordinates.
    """
    # Resolve paths and locate reference databases.
    protein_file = Path(protein_file).expanduser().resolve()
    database = Path(database).expanduser().resolve()
    outdir = Path(outdir).expanduser().resolve()
    vfdb_dir = database / DATABASE_SUBDIRS["vfdb"] if (database / DATABASE_SUBDIRS["vfdb"]).is_dir() else database
    db_file = vfdb_dir / "VFDB_setA_Seq.dmnd"
    info_file = vfdb_dir / "VFDB_setA_Info.tsv"
    coords_file = protein_file.parent / "Host_genomes_coordinates.tsv"
    output_file = outdir / "Host_VFDB_Annotation.tsv"

    if threads < 1:
        raise ValueError("threads must be a positive integer.")
    for input_file in (protein_file, db_file, info_file, coords_file):
        if not input_file.is_file():
            raise FileNotFoundError(f"Required VFDB input not found: {input_file}")

    outdir.mkdir(parents=True, exist_ok=True)

    # Run DIAMOND and store intermediate alignments in a temporary directory.
    # DIAMOND applies the final identity and coverage thresholds directly.
    with tempfile.TemporaryDirectory(prefix="virarg_vfdb_") as temp_dir:
        align_file = Path(temp_dir) / "vfdb_align.tsv"
        command = ["diamond", "blastp", "--query", str(protein_file), "--db", str(db_file), "--out", str(align_file), "--threads", str(threads), "--quiet", "--sensitive", "--evalue", "1e-5", "--id", "80", "--query-cover", "70", "--subject-cover", "50", "--max-target-seqs", "3", "--max-hsps", "1", "--outfmt", "6", *DIAMOND_COLUMNS]
        logger.info("Annotating host proteins against VFDB Set A using DIAMOND")
        result = subprocess.run(command, capture_output=True, text=True, encoding="utf-8")
        if result.returncode != 0:
            raise RuntimeError(f"DIAMOND VFDB annotation failed: {result.stderr.strip()}")

        if align_file.stat().st_size:
            alignments = pd.read_csv(align_file, sep="\t", header=None, names=DIAMOND_COLUMNS)
        else:
            alignments = pd.DataFrame(columns=DIAMOND_COLUMNS)

    # Standardize DIAMOND columns while retaining the required alignment metrics.
    alignments.rename(columns=ANNOTATION_COLUMNS, inplace=True)
    alignments = alignments[list(ANNOTATION_COLUMNS.values())].copy()

    # Retain one highest-scoring, threshold-compliant hit per host gene.
    for column in ("Evalue", "Identity", "QryCoverage", "HitCoverage", "BitScore"):
        alignments[column] = pd.to_numeric(alignments[column], errors="coerce")
    alignments = alignments[(alignments["Evalue"] <= 1e-5) & (alignments["Identity"] >= 80) & (alignments["QryCoverage"] >= 70) & (alignments["HitCoverage"] >= 50)]
    alignments = alignments.sort_values(["BitScore", "Evalue", "Identity", "HitID"], ascending=[False, True, False, True], kind="stable").drop_duplicates(subset="GeneID", keep="first")

    # Attach VFDB reference metadata to the best-scoring gene hits.
    info = pd.read_csv(info_file, sep="\t", dtype=str, keep_default_na=False)
    info.rename(columns={info.columns[0]: "HitID"}, inplace=True)
    if info["HitID"].duplicated().any():
        logger.warning("Duplicate HitID entries in VFDB metadata; retaining the first annotation")
        info = info.drop_duplicates(subset="HitID", keep="first")
    alignments = alignments.merge(info, on="HitID", how="left", validate="many_to_one")

    # Add genomic coordinates without including unannotated CDS.
    coords = pd.read_csv(coords_file, sep="\t", dtype=str, keep_default_na=False)
    coords.drop(columns=["Type"], inplace=True, errors="ignore")
    annotated = coords.merge(alignments, on="GeneID", how="inner", validate="one_to_one")
    annotated.to_csv(output_file, sep="\t", index=False)
    logger.success(f"VFDB Set A annotation completed: {len(annotated)} genes; output: {output_file}")
    return annotated


def pyhmmer_hallmark(protein_file, database, outdir, prefix, threads=16):
    """Annotate viral or host proteins with CheckV hallmark HMM profiles.

    Parameters
    ----------
    protein_file : Path
        Protein FASTA from the predict stage.
    database : Path
        Database root containing the Hallmark directory.
    outdir : Path
        Directory for the final hallmark annotation table.
    prefix : str
        Output prefix: Host or Virous.
    threads : int, optional
        Number of CPU threads allocated to PyHMMER.

    Returns
    -------
    pandas.DataFrame
        Best valid CheckV HMM hit per gene, with metadata and coordinates.
    """
    # Resolve paths and locate reference databases.
    protein_file = Path(protein_file).expanduser().resolve()
    database = Path(database).expanduser().resolve()
    outdir = Path(outdir).expanduser().resolve()
    hmm_file = database / DATABASE_SUBDIRS["hallmark"] / "checkv_hmms.hmm"
    info_file = database / DATABASE_SUBDIRS["hallmark"] / "checkv_hmms.tsv"
    coords_name = "Host_genomes_coordinates.tsv" if prefix == "Host" else "Virous_scaffold_coordinates.tsv"
    coords_file = protein_file.parent / coords_name
    output_file = outdir / f"{prefix}_Hallmark_Annotation.tsv"

    if threads < 1:
        raise ValueError("threads must be a positive integer.")
    for input_file in (protein_file, hmm_file, info_file, coords_file):
        if not input_file.is_file():
            raise FileNotFoundError(f"Required hallmark input not found: {input_file}")

    outdir.mkdir(parents=True, exist_ok=True)

    # Apply the HMM-specific cutoff with a minimum bit score of 25.
    metadata = pd.read_csv(info_file, sep="\t", dtype=str, keep_default_na=False)
    metadata["score_cutoff"] = pd.to_numeric(metadata["score_cutoff"]).clip(lower=25.0)
    if metadata["hmm"].duplicated().any():
        logger.warning("Duplicate HMM names in CheckV metadata; retaining the first annotation")
        metadata = metadata.drop_duplicates(subset="hmm", keep="first")
    cutoffs = dict(zip(metadata["hmm"], metadata["score_cutoff"], strict=True))

    # Search CheckV profiles and collect hits above their individual cutoffs.
    rows = []
    logger.info(f"Annotating {prefix} proteins against CheckV HMM profiles using PyHMMER")
    with pyhmmer.easel.SequenceFile(str(protein_file), digital=True) as sequences:
        with pyhmmer.plan7.HMMFile(str(hmm_file)) as hmms:
            for hits in pyhmmer.hmmer.hmmsearch(hmms, sequences, cpus=threads, E=10):
                hmm_name = hits.query.name
                hmm_name = hmm_name.decode() if isinstance(hmm_name, bytes) else hmm_name
                cutoff = cutoffs.get(hmm_name)
                if cutoff is None:
                    continue
                for hit in hits:
                    if hit.score >= cutoff:
                        gene_id = hit.name.decode() if isinstance(hit.name, bytes) else hit.name
                        rows.append((gene_id, hmm_name, hit.evalue, hit.score))

    # Retain the highest-scoring hallmark annotation for each gene.
    annotations = pd.DataFrame(rows, columns=["GeneID", "hmm", "evalue", "score"])
    annotations = annotations.sort_values(["GeneID", "score", "evalue", "hmm"], ascending=[True, False, True, True], kind="stable").drop_duplicates(subset="GeneID", keep="first")
    annotations = annotations.merge(metadata[["hmm", "category", "desc"]], on="hmm", how="left", validate="many_to_one")
    annotations["score"] = annotations["score"].round(1)
    annotations["evalue"] = annotations["evalue"].map(lambda value: f"{value:.1e}")
    annotations["desc"] = annotations["desc"].replace("", "-")

    # Add genomic coordinates without including unannotated CDS.
    coords = pd.read_csv(coords_file, sep="\t", dtype=str, keep_default_na=False)
    coords.drop(columns=["Type"], inplace=True, errors="ignore")
    annotated = coords.merge(annotations, on="GeneID", how="inner", validate="one_to_one")
    annotated.to_csv(output_file, sep="\t", index=False)
    logger.success(f"{prefix} hallmark annotation completed: {len(annotated)} genes; output: {output_file}")
    return annotated


def diamond_mobileog(protein_file, database, outdir, threads=16):
    """Annotate host MGE-associated genes using mobileOG-db.

    Parameters
    ----------
    protein_file : Path
        Merged host protein FASTA from the predict stage.
    database : Path
        Database root containing the mobileOG directory.
    outdir : Path
        Directory for the final MGE annotation table.
    threads : int, optional
        Number of CPU threads allocated to DIAMOND.

    Returns
    -------
    pandas.DataFrame
        Best non-phage mobileOG annotation per host gene, with coordinates.
    """
    # Resolve paths and locate reference databases.
    protein_file = Path(protein_file).expanduser().resolve()
    database = Path(database).expanduser().resolve()
    outdir = Path(outdir).expanduser().resolve()
    db_file = database / DATABASE_SUBDIRS["mobileog"] / "mobileOG_Seq.dmnd"
    info_file = database / DATABASE_SUBDIRS["mobileog"] / "mobileOG_Info.tsv"
    coords_file = protein_file.parent / "Host_genomes_coordinates.tsv"
    output_file = outdir / "Host_MGE_Annotation.tsv"

    for input_file in (protein_file, db_file, info_file, coords_file):
        if not input_file.is_file():
            raise FileNotFoundError(f"Required mobileOG input not found: {input_file}")
    outdir.mkdir(parents=True, exist_ok=True)

    # Retain multiple candidates so that non-phage matches can be selected.
    with tempfile.TemporaryDirectory(prefix="virarg_mobileog_") as temp_dir:
        align_file = Path(temp_dir) / "mobileog_align.tsv"
        command = ["diamond", "blastp", "--query", str(protein_file), "--db", str(db_file), "--out", str(align_file), "--threads", str(threads), "--quiet", "--sensitive", "--evalue", "1e-5", "--id", "60", "--query-cover", "80", "--subject-cover", "50", "--max-target-seqs", "25", "--max-hsps", "1", "--outfmt", "6", *DIAMOND_COLUMNS]
        logger.info("Annotating host MGE markers against mobileOG-db using DIAMOND")
        result = subprocess.run(command, capture_output=True, text=True, encoding="utf-8")
        if result.returncode != 0:
            raise RuntimeError(f"DIAMOND mobileOG annotation failed: {result.stderr.strip()}")
        if align_file.stat().st_size:
            alignments = pd.read_csv(align_file, sep="\t", header=None, names=DIAMOND_COLUMNS)
        else:
            alignments = pd.DataFrame(columns=DIAMOND_COLUMNS)

    # Standardize DIAMOND columns while retaining the required alignment metrics.
    alignments.rename(columns=ANNOTATION_COLUMNS, inplace=True)
    alignments = alignments[list(ANNOTATION_COLUMNS.values())].copy()
    for column in ("Evalue", "Identity", "QryCoverage", "HitCoverage", "BitScore"):
        alignments[column] = pd.to_numeric(alignments[column], errors="coerce")
    alignments = alignments[(alignments["Evalue"] <= 1e-5) & (alignments["Identity"] >= 60) & (alignments["QryCoverage"] >= 80) & (alignments["HitCoverage"] >= 50)]

    # Normalize mobileOG subject IDs before joining their reference metadata.
    alignments["HitID"] = alignments["HitID"].str.split("|", n=1, regex=False).str[0]
    metadata = pd.read_csv(info_file, sep="\t", dtype=str, keep_default_na=False)
    metadata.rename(columns={"GeneID": "HitID"}, inplace=True)
    if metadata["HitID"].duplicated().any():
        logger.warning("Duplicate HitID entries in mobileOG metadata; retaining the first annotation")
        metadata = metadata.drop_duplicates(subset="HitID", keep="first")

    # Exclude phage genes before selecting the best MGE-associated hit.
    alignments = alignments.merge(metadata, on="HitID", how="inner", validate="many_to_one")
    alignments = alignments[alignments["Major mobileOG Category"].str.strip().str.casefold() != "phage"]
    alignments = alignments.sort_values(["BitScore", "Evalue", "Identity", "HitID"], ascending=[False, True, False, True], kind="stable").drop_duplicates(subset="GeneID", keep="first")

    # Add genomic coordinates without including unannotated CDS.
    coords = pd.read_csv(coords_file, sep="\t", dtype=str, keep_default_na=False)
    coords.drop(columns=["Type"], inplace=True, errors="ignore")
    annotated = coords.merge(alignments, on="GeneID", how="inner", validate="one_to_one")
    annotated.to_csv(output_file, sep="\t", index=False)
    logger.success(f"Host mobileOG annotation completed: {len(annotated)} genes; output: {output_file}")
    return annotated


def run(input_dir, outdir, database=None, host_associations=None, threads=16, arg_identity=60, arg_query_cover=80, arg_subject_cover=50):
    """Annotate host and viral proteins with ARGs, VFDB, CheckV, and mobileOG.

    Parameters
    ----------
    input_dir : Path
        Prepare-stage output directory.
    outdir : Path
        Annotation-stage output directory.
    database : Path or None, optional
        Reference database root; defaults to the project database directory.
    host_associations : Path or None, optional
        Reserved for subsequent host association analyses.
    threads : int, optional
        Number of DIAMOND or PyHMMER CPU threads.
    arg_identity : float, optional
        Minimum ARG sequence identity percentage.
    arg_query_cover : float, optional
        Minimum ARG query coverage percentage.
    arg_subject_cover : float, optional
        Minimum ARG subject coverage percentage.

    Returns
    -------
    None
        Writes host/viral ARGs, host VFDB, hallmark, and host MGE annotation TSVs.
    """
    # Resolve input, output, and database paths.
    input_dir = Path(input_dir).expanduser().resolve()
    outdir = Path(outdir).expanduser().resolve()
    database = Path(database).expanduser().resolve() if database is not None else DEFAULT_DATABASE
    outdir.mkdir(parents=True, exist_ok=True)

    if threads < 1:
        raise ValueError("threads must be a positive integer.")

    # Locate the host and viral protein sequences from the prepare stage.
    host_protein = input_dir / "Host_genomes_protein.faa"
    viral_protein = input_dir / "Virous_scaffold_protein.faa"

    # Annotate host/viral ARGs, host virulence genes, hallmarks, and mobile elements.
    diamond_args(host_protein, database, outdir, "Host", threads=threads, arg_identity=arg_identity, arg_query_cover=arg_query_cover, arg_subject_cover=arg_subject_cover)
    diamond_args(viral_protein, database, outdir, "Virous", threads=threads, arg_identity=arg_identity, arg_query_cover=arg_query_cover, arg_subject_cover=arg_subject_cover)
    diamond_vfdb(host_protein, database, outdir, threads=threads)
    pyhmmer_hallmark(host_protein, database, outdir, "Host", threads=threads)
    pyhmmer_hallmark(viral_protein, database, outdir, "Virous", threads=threads)
    diamond_mobileog(host_protein, database, outdir, threads=threads)

    logger.success(f"Functional annotation completed: {outdir}")


if __name__ == "__main__":
    raise SystemExit("Use 'VirARG-Risk annotate --help' to run this module.")
