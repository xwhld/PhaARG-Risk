#!/usr/bin/env python
# -*- coding: utf-8 -*-
# @Author  : Shawe
# @Email   : wei.xu@catas.cn
# @Time    : 2026/10/25
# @Software: PyCharm
from __future__ import annotations
import gzip, io, pyrodigal, pyrodigal_gv
from pathlib import Path
from shutil import copyfileobj
import pandas as pd
from Bio import SeqIO
from Bio.Seq import Seq
from Bio.SeqRecord import SeqRecord
from loguru import logger
from .config import submit_task


COORDINATE_COLUMNS = ["GenomicID", "ScaffoldID", "GeneID", "Strand", "Type", "Start", "End"]
SCAFFOLD_COLUMNS = ["GenomicID", "ScaffoldID"]


def read_host_list(host_list):
    """
    Read a path-only host list or a two-column host genome TSV.

    Parameters
    ----------
    host_list : str or Path
        One FASTA path per row, or GenomeID and GenomePath columns.

    Returns
    -------
    pandas.DataFrame
        GenomeID and resolved GenomePath columns, in input order.
    """
    # Resolve paths relative to the host list instead of the working directory.
    table = Path(host_list).expanduser().resolve()
    data = pd.read_csv(table, sep="\t", header=None, dtype=str, keep_default_na=False, comment="#")

    if data.empty:
        raise ValueError(f"Host genome list is empty: {table}")

    # Accept either a path-only list or a two-column genome metadata table.
    if data.shape[1] == 1:
        if data.iat[0, 0].strip() in ("GenomePath", "Path"):
            data = data.iloc[1:].copy()
        data.columns = ["GenomePath"]
        data["GenomeID"] = data["GenomePath"].map(lambda value: Path(value.strip()).name)
    elif data.shape[1] == 2:
        if [value.strip() for value in data.iloc[0]] in (["GenomeID", "GenomePath"], ["GenomeID", "Path"]):
            data = data.iloc[1:].copy()
        data.columns = ["GenomeID", "GenomePath"]
    else:
        raise ValueError("Host list must contain one or two tab-separated columns.")

    data = data[["GenomeID", "GenomePath"]].copy().reset_index(drop=True)
    if data.empty:
        raise ValueError(f"Host genome list contains no records: {table}")
    data["GenomeID"] = data["GenomeID"].map(lambda value: Path(value.strip()).name.removesuffix(".gz").removesuffix(".fna").removesuffix(".fa").removesuffix(".fasta"))
    data["GenomePath"] = data["GenomePath"].map(lambda value: (table.parent / Path(value.strip()).expanduser()).resolve())
    return data


def iter_fasta(fasta):
    """
    Read plain or gzip-compressed nucleotide FASTA records.

    Parameters
    ----------
    fasta : str or Path
        Input FASTA file.

    Yields
    ------
    Bio.SeqRecord.SeqRecord
        FASTA sequence records.
    """
    # Transparently handle compressed and uncompressed input FASTA files.
    path = Path(fasta)
    opener = gzip.open if path.suffix.lower() == ".gz" else open
    with opener(path, "rt", encoding="utf-8-sig") as handle:
        yield from SeqIO.parse(handle, "fasta")


def count_fasta(fasta):
    """
    Count sequences and nucleotide bases in a FASTA file.

    Parameters
    ----------
    fasta : str or Path
        Input FASTA file.

    Returns
    -------
    tuple of int
        Sequence count and total length in base pairs.
    """
    count = 0
    total_bp = 0
    for record in iter_fasta(fasta):
        count += 1
        total_bp += len(record.seq)
    return count, total_bp


def write_predictions(records, prefix, outdir, viral=False):
    """
    Predict coding genes and record host scaffold membership.

    Parameters
    ----------
    records : iterable of SeqRecord
        Host contigs or standardized viral scaffolds.
    prefix : str
        Output and host CDS identifier prefix.
    outdir : Path
        Prediction output directory.
    viral : bool, optional
        Use Pyrodigal-gv and restart CDS numbering per viral scaffold.

    Returns
    -------
    int
        Number of predicted coding sequences.
    """
    # Use the viral gene model only for standardized viral scaffolds.
    finder = pyrodigal_gv.ViralGeneFinder(meta=True) if viral else pyrodigal.GeneFinder(meta=True)
    outdir.mkdir(parents=True, exist_ok=True)
    annotation_file = outdir / f"{prefix}_annotation.gff"
    nucleotide_file = outdir / f"{prefix}_nucleotide.fnn"
    protein_file = outdir / f"{prefix}_protein.faa"
    coordinate_file = outdir / f"{prefix}_coordinates.tsv"
    rows = []
    scaffold_rows = []
    gene_count = 0

    # Preserve native Pyrodigal GFF attributes and replace only the CDS ID.
    with annotation_file.open("w", encoding="utf-8") as gff, nucleotide_file.open("w", encoding="utf-8") as fnn, protein_file.open("w", encoding="utf-8") as faa:
        gff.write("##gff-version 3\n")
        for record in records:
            # Record every host scaffold, including those without predicted CDS.
            if not viral:
                scaffold_rows.append((prefix, record.id))

            genes = finder.find_genes(bytes(record.seq))
            buffer = io.StringIO()
            genes.write_gff(buffer, sequence_id=record.id, header=False, include_translation_table=True)
            gff_lines = (line for line in buffer.getvalue().splitlines() if line and not line.startswith("#"))

            for index, (gene, line) in enumerate(zip(genes, gff_lines, strict=True), start=1):
                gene_count += 1
                # Number viral CDS per scaffold and host CDS per MAG.
                gene_id = f"{record.id}_CDS_{index:03d}" if viral else f"{prefix}_CDS_{gene_count:03d}"
                fields = line.split("\t", 8)
                attributes = fields[8].split(";")
                fields[8] = ";".join(f"ID={gene_id}" if item.startswith("ID=") else item for item in attributes)
                gff.write("\t".join(fields) + "\n")

                SeqIO.write(SeqRecord(Seq(gene.sequence()), id=gene_id, description=""), fnn, "fasta")
                SeqIO.write(SeqRecord(Seq(gene.translate(include_stop=False)), id=gene_id, description=""), faa, "fasta")
                rows.append((record.id if viral else prefix, record.id, gene_id, "+" if gene.strand == 1 else "-", "CDS", gene.begin, gene.end))

    # Write gene coordinates and the separate two-column scaffold mapping.
    pd.DataFrame(rows, columns=COORDINATE_COLUMNS).to_csv(coordinate_file, sep="\t", index=False)
    if not viral:
        pd.DataFrame(scaffold_rows, columns=SCAFFOLD_COLUMNS).to_csv(outdir / f"{prefix}_scaffolds.tsv", sep="\t", index=False)
    return gene_count


def create_commands(host_files, host_dir):
    """
    Create independent prediction tasks for all host MAGs.

    Parameters
    ----------
    host_files : list
        Standardized host MAG FASTA paths.
    host_dir : Path
        Host genome output directory.

    Returns
    -------
    dict
        Prediction tasks indexed by genomic identifier.
    """
    # Submit one independent gene-prediction task per host MAG.
    command_dict = {}
    for fasta in host_files:
        prefix = fasta.stem
        command_dict[prefix] = {"fasta": fasta, "out_dir": host_dir / prefix, "prefix": prefix}
    return command_dict


def execute_command(task_info):
    """
    Predict coding genes and list scaffolds for one host MAG.

    Parameters
    ----------
    task_info : dict
        Host FASTA path, output directory, and genomic identifier.

    Returns
    -------
    list
        Genomic identifier and predicted CDS count.
    """
    fasta = Path(task_info["fasta"])
    out_dir = Path(task_info["out_dir"])
    prefix = task_info["prefix"]
    # Predict CDS and collect scaffold membership in a single FASTA pass.
    gene_count = write_predictions(iter_fasta(fasta), prefix, out_dir)
    logger.info(f"Host genome {prefix}: {gene_count} CDS")
    return [prefix, gene_count]


def merge_results(result_list, host_dir, outdir):
    """
    Merge host CDS nucleotide and protein sequences, coordinates, and scaffolds.

    Parameters
    ----------
    result_list : list
        Genomic identifiers and predicted CDS counts.
    host_dir : Path
        Directory containing individual host prediction results.
    outdir : Path
        Main prepare-stage output directory.

    Returns
    -------
    None
        Writes merged host FNN, FAA, coordinate TSV, and scaffold TSV.
    """
    nucleotide_output = outdir / "Host_genomes_nucleotide.fnn"
    protein_output = outdir / "Host_genomes_protein.faa"
    coordinate_output = outdir / "Host_genomes_coordinates.tsv"
    scaffold_output = outdir / "Host_genomes_scaffolds.tsv"

    # Concatenate all MAG data without changing identifiers or removing rows.
    with nucleotide_output.open("w", encoding="utf-8") as merged_fnn, protein_output.open("w", encoding="utf-8") as merged_faa, coordinate_output.open("w", encoding="utf-8") as merged_tsv, scaffold_output.open("w", encoding="utf-8") as merged_scaffolds:
        merged_tsv.write("\t".join(COORDINATE_COLUMNS) + "\n")
        merged_scaffolds.write("\t".join(SCAFFOLD_COLUMNS) + "\n")
        for prefix, _ in result_list:
            source_dir = host_dir / prefix
            with (source_dir / f"{prefix}_nucleotide.fnn").open("r", encoding="utf-8") as source:
                copyfileobj(source, merged_fnn)
            with (source_dir / f"{prefix}_protein.faa").open("r", encoding="utf-8") as source:
                copyfileobj(source, merged_faa)
            with (source_dir / f"{prefix}_coordinates.tsv").open("r", encoding="utf-8") as source:
                next(source, None)
                copyfileobj(source, merged_tsv)
            with (source_dir / f"{prefix}_scaffolds.tsv").open("r", encoding="utf-8") as source:
                next(source, None)
                copyfileobj(source, merged_scaffolds)

    logger.info(f"Merged host CDS nucleotides: {nucleotide_output}")
    logger.info(f"Merged host proteins: {protein_output}")
    logger.info(f"Merged host coordinates: {coordinate_output}")
    logger.info(f"Merged host scaffolds: {scaffold_output}")


def run(virus_fasta, host_list, outdir, threads=16, task_count=4):
    """
    Standardize viral and host sequences and predict all coding genes.

    Parameters
    ----------
    virus_fasta : Path
        Original viral genome or scaffold FASTA.
    host_list : Path
        One-column host FASTA path list or GenomeID/GenomePath TSV.
    outdir : Path
        Prepare-stage output directory.
    threads : int, optional
        Overall CPU budget for host MAG prediction.
    task_count : int, optional
        Maximum concurrent host MAG prediction processes.

    Returns
    -------
    None
        Writes standardized sequences, CDS predictions, and scaffold mapping.
    """
    root = Path(outdir).expanduser().resolve()
    host_dir = root / "Host_genomes"
    host_table = read_host_list(host_list)
    virus_count, virus_bp = count_fasta(virus_fasta)
    host_width = max(3, len(str(len(host_table))))
    virus_width = max(3, len(str(virus_count)))

    if threads < 1 or task_count < 1:
        raise ValueError("threads and task_count must be positive integers.")
    root.mkdir(parents=True, exist_ok=True)
    host_dir.mkdir(parents=True, exist_ok=True)
    logger.info(f"Host genomes: {len(host_table)}; viral scaffolds: {virus_count}")

    # Standardize host FASTA filenames without changing scaffold identifiers.
    host_rows = []
    host_files = []
    for index, row in enumerate(host_table.itertuples(index=False), start=1):
        source = Path(row.GenomePath)
        name = f"Host_genomic_{index:0{host_width}d}"
        fasta = host_dir / f"{name}.fna"
        # Reuse existing standardized FASTA; decompress .gz or link plain FASTA.
        if fasta.exists() or fasta.is_symlink():
            logger.warning(f"Host genome file already exists, skipping: {fasta.name}")
        elif source.suffix.lower() == ".gz":
            with gzip.open(source, "rb") as compressed, fasta.open("wb") as output:
                copyfileobj(compressed, output)
        else:
            fasta.symlink_to(source)
        contig_count, total_bp = count_fasta(source)
        host_rows.append((row.GenomeID, name, contig_count, total_bp))
        host_files.append(fasta)

    pd.DataFrame(host_rows, columns=["Name", "Rename", "Contig_count", "Total_bp"]).to_csv(root / "Host_genomic_map.tsv", sep="\t", index=False)

    # Rename viral scaffolds and preserve original identifiers in the mapping TSV.
    viral_rows = []
    virus_output = root / "Virous_scaffold_seq.fna"
    with virus_output.open("w", encoding="utf-8") as handle:
        for index, record in enumerate(iter_fasta(virus_fasta), start=1):
            new_name = f"Virous_scaffold_{index:0{virus_width}d}"
            viral_rows.append((record.id, new_name, len(record.seq)))
            record.id = record.name = record.description = new_name
            SeqIO.write(record, handle, "fasta")
    pd.DataFrame(viral_rows, columns=["Name", "Rename", "Length_bp"]).to_csv(root / "Virous_scaffold_map.tsv", sep="\t", index=False)
    logger.success(f"Standardized {len(host_table)} host genomes and {virus_count} viral scaffolds ({virus_bp} bp)")

    # Predict host MAGs in parallel using the shared task scheduler.
    workers = min(threads, task_count, len(host_files))
    logger.info(f"Predicting {len(host_files)} host genomes with {workers} processes")
    # Return task results in input order for deterministic file concatenation.
    command_dict = create_commands(host_files, host_dir)
    result_list = submit_task(execute_command, command_dict, workers)
    merge_results(result_list, host_dir, root)
    logger.success(f"Host prediction completed: {sum(count for _, count in result_list)} CDS")

    # Predict viral coding genes using Pyrodigal-gv.
    viral_genes = write_predictions(iter_fasta(virus_output), "Virous_scaffold", root, viral=True)
    logger.success(f"Viral prediction completed: {viral_genes} CDS")
    logger.success(f"Prepare stage completed: {root}")


if __name__ == "__main__":
    raise SystemExit("Use 'PhaARG-Risk prepare --help' to run this module.")
