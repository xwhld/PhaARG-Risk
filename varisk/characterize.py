#!/usr/bin/env python
# -*- coding: utf-8 -*-
# @Author  : Shawe
# @Email   : wei.xu@catas.cn
# @Time    : 2026/10/25
# @Software: PyCharm
from __future__ import annotations
import os, shutil, subprocess, dendropy
from pathlib import Path
import pandas as pd
from loguru import logger
from .config import DEFAULT_DATABASE, DATABASE_SUBDIRS, EXTERNAL_TOOLS, submit_task


def create_commands(host_files, outdir, database, genomad_db, threads):
    """
    Create classification commands for all input genome FASTA files.

    Parameters
    ----------
    host_files : list
        Input genome FASTA files.
    outdir : Path
        Output directory.
    database : Path
        Reference database directory.
    genomad_db : Path
        geNomad database directory.
    threads : int
        Number of CPU threads per task.

    Returns
    -------
    dict
        Dictionary containing commands and task information.
    """
    command_dict = {}

    for genome in host_files:
        genome = Path(genome).absolute()
        prefix = genome.stem

        # Define output directories.
        platon_out = outdir / "Platon" / prefix
        genomad_out = outdir / "geNomad" / prefix
        mob_out = outdir / "MOBsuite" / prefix

        # Get Conda environments and executables.
        platon_env, platon_exec = EXTERNAL_TOOLS["platon"]
        genomad_env, genomad_exec = EXTERNAL_TOOLS["genomad"]
        mob_env, mob_exec = EXTERNAL_TOOLS["mobsuite"]

        # Build external tool commands.
        platon_command = ["conda", "run", "-p", str(platon_env), platon_exec, "--db", str(database / DATABASE_SUBDIRS["platon"]), "--meta", "--mode", "accuracy", "--threads", str(threads), "--prefix", prefix, "--output", str(platon_out), str(genome)]
        genomad_command = ["conda", "run", "-p", str(genomad_env), genomad_exec, "end-to-end", "--quiet", "--threads", str(threads), "--disable-find-proviruses", str(genome), str(genomad_out), str(genomad_db)]
        mob_command = ["conda", "run", "-p", str(mob_env), mob_exec, "--force", "--database_directory", str(database / DATABASE_SUBDIRS["mobsuite"]), "--infile", str(genome), "--outdir", str(mob_out), "--num_threads", str(threads), "--prefix", prefix, "--sample_id", prefix]

        # Define expected result files.
        platon_result = platon_out / f"{prefix}.tsv"
        genomad_result = genomad_out / f"{prefix}_aggregated_classification" / f"{prefix}_aggregated_classification.tsv"
        mob_result = mob_out / f"{prefix}.contig_report.txt"

        # Store commands and output information.
        command_dict[f"{prefix}_platon"] = {"command": platon_command, "out_dir": platon_out, "result_file": platon_result, "prefix": prefix, "tools": "platon"}
        command_dict[f"{prefix}_genomad"] = {"command": genomad_command, "out_dir": genomad_out, "result_file": genomad_result, "prefix": prefix, "tools": "genomad"}
        command_dict[f"{prefix}_mobsuite"] = {"command": mob_command, "out_dir": mob_out, "result_file": mob_result, "prefix": prefix, "tools": "mobsuite"}

    return command_dict


def execute_command(task_info):
    """
    Execute an external command and collect its result.

    Parameters
    ----------
    task_info : dict
        Dictionary containing command and output information.

    Returns
    -------
    list or None
        Tool name, genome prefix, and result file path if successful.
    """
    command_list = task_info["command"]
    out_dir = Path(task_info["out_dir"])
    result_file = Path(task_info["result_file"])
    prefix = task_info["prefix"]
    tools = task_info["tools"]

    result = [tools, prefix, result_file]

    # Skip existing nonempty results.
    if result_file.is_file() and result_file.stat().st_size > 0:
        logger.info(f"[{tools}][{prefix}] Result already exists, skipping: {result_file}")
        return result

    out_dir.mkdir(parents=True, exist_ok=True)
    logger.info(f"[{tools}][{prefix}] Running command: {' '.join(command_list)}")

    try:
        command_run = subprocess.Popen(command_list, stdout=subprocess.PIPE, stderr=subprocess.STDOUT, text=True, encoding="utf-8", bufsize=1)
        for line in command_run.stdout:
            logger.info(f"[{tools}][{prefix}] {line.rstrip()}")
        command_run.wait()
    except OSError as exc:
        logger.error(f"[{tools}][{prefix}] Command execution failed: {exc}")
        return None

    if command_run.returncode != 0:
        logger.error(f"[{tools}][{prefix}] Command failed with exit code: {command_run.returncode}")
        return None

    if not result_file.is_file() or result_file.stat().st_size == 0:
        logger.warning(f"[{tools}][{prefix}] Result file missing or empty: {result_file}")
        return None

    logger.success(f"[{tools}][{prefix}] Command completed successfully: {result_file}")
    return result


def merge_results(result_list, outdir):
    """
    Merge raw result tables from different analysis tools.

    Parameters
    ----------
    result_list : list
        List containing tool names, genome prefixes, and result file paths.
    outdir : Path
        Output directory for merged results.

    Returns
    -------
    dict
        Dictionary containing merged result file paths.
    """
    result_dict = {}

    # Collect original result tables by tool.
    for tools, prefix, result_file in result_list:
        if result_file is None:
            logger.warning(f"[{tools}][{prefix}] No result file, skipping merge.")
            continue

        dat = pd.read_csv(result_file, sep="\t", dtype=str, keep_default_na=False)
        if tools in ("genomad", "platon") and "GenomicID" not in dat.columns:
            dat.insert(0, "GenomicID", prefix)
        result_dict.setdefault(tools, []).append(dat)

    # Merge and save results separately for each tool.
    merged_dict = {}
    final_dir = Path(outdir)
    final_dir.mkdir(parents=True, exist_ok=True)

    for tools, data_list in result_dict.items():
        merged_data = pd.concat(data_list, ignore_index=True)
        output_file = final_dir / f"Host_{tools}_merged.tsv"
        merged_data.to_csv(output_file, sep="\t", index=False)
        merged_dict[tools] = output_file
        logger.success(f"[{tools}] Merged results saved: {output_file}")

    return merged_dict



def run_gtdbtk(input_dir, outdir, database, gtdbtk_db, pathogen_reference=None, threads=16):
    """
    Identify BAC120 markers, align sequences and infer a phylogenetic tree.

    Parameters
    ----------
    input_dir : Path
        Prepare-stage output directory.
    outdir : Path
        Characterization output directory.
    database : Path
        Reference database root containing Pathogens.
    gtdbtk_db : Path
        GTDB-Tk reference database directory.
    pathogen_reference : Path or None, optional
        Directory containing reference pathogen genome FASTA files.
    threads : int, optional
        Number of CPU threads.

    Returns
    -------
    Path
        Inferred BAC120 phylogenetic tree file; exports its matrix to the stage root.
    """
    outdir = Path(outdir).expanduser().resolve() / "GTDB-tk"
    outdir.mkdir(parents=True, exist_ok=True)
    batch_file = outdir / "GTDBtk_Genome_List.tsv"

    # Collect pathogen and host genome FASTA files.
    pathogen_dir = Path(pathogen_reference).expanduser().resolve() if pathogen_reference is not None else Path(database).expanduser().resolve() / DATABASE_SUBDIRS["pathogens"]
    host_dir = Path(input_dir).expanduser().resolve() / "Host_genomes"
    pathogen_files = sorted(path for path in pathogen_dir.rglob("*") if path.is_file() and path.name.lower().endswith((".fna", ".fa", ".fasta", ".fna.gz", ".fa.gz", ".fasta.gz")))
    host_files = sorted(path for path in host_dir.glob("Host_genomic_*.fna") if path.is_file())
    if not pathogen_files:
        raise FileNotFoundError(f"No reference pathogen FASTA files found: {pathogen_dir}")
    if not host_files:
        raise FileNotFoundError(f"No host genome FASTA files found: {host_dir}")

    with batch_file.open("w", encoding="utf-8") as output:
        for genome in pathogen_files + host_files:
            genome_id = Path(genome.stem).stem if genome.suffix.lower() == ".gz" else genome.stem
            output.write(f"{genome.resolve()}\t{genome_id}\n")

    logger.info(f"GTDB-Tk genome list: {len(pathogen_files)} reference pathogens, {len(host_files)} host genomes; {batch_file}")

    # Get GTDB-Tk environment and executable.
    gtdbtk_env, gtdbtk_exec = EXTERNAL_TOOLS["gtdbtk"]

    # Build GTDB-Tk commands.
    identify_command = ["conda", "run", "--no-capture-output", "-p", str(gtdbtk_env), gtdbtk_exec, "identify", "--batchfile", str(batch_file), "--out_dir", str(outdir), "--cpus", str(threads)]
    align_command = ["conda", "run", "--no-capture-output", "-p", str(gtdbtk_env), gtdbtk_exec, "align", "--identify_dir", str(outdir), "--out_dir", str(outdir), "--skip_gtdb_refs", "--cpus", str(threads)]
    infer_command = ["conda", "run", "--no-capture-output", "-p", str(gtdbtk_env), gtdbtk_exec, "infer", "--msa_file", str(outdir / "align" / "gtdbtk.bac120.user_msa.fasta.gz"), "--out_dir", str(outdir), "--cpus", str(threads)]

    # Configure GTDB-Tk reference database.
    env = os.environ.copy()
    env["GTDBTK_DATA_PATH"] = str(Path(gtdbtk_db).expanduser().resolve())

    # Execute GTDB-Tk commands sequentially.
    for tools, command_list in (("Identify", identify_command), ("Align", align_command), ("Infer", infer_command)):
        logger.info(f"[GTDB-Tk][{tools}] Running command: {' '.join(command_list)}")
        command_run = subprocess.Popen(command_list, stdout=subprocess.PIPE, stderr=subprocess.STDOUT, text=True, encoding="utf-8", bufsize=1, env=env)
        for line in command_run.stdout:
            logger.info(f"[GTDB-Tk][{tools}] {line.rstrip()}")
        command_run.wait()
        if command_run.returncode != 0:
            raise RuntimeError(f"GTDB-Tk {tools} failed: {command_run.returncode}")

    # Export the phylogenetic tree and pairwise distance matrix.
    tree_file = outdir / "gtdbtk.unrooted.tree"
    result_dir = outdir.parent
    result_dir.mkdir(parents=True, exist_ok=True)
    shutil.copyfile(tree_file, result_dir / tree_file.name)

    tree = dendropy.Tree.get(path=str(tree_file), schema="newick", preserve_underscores=True)
    distance_matrix = tree.phylogenetic_distance_matrix()
    taxa = [node.taxon for node in tree.leaf_node_iter()]
    pd.DataFrame([[distance_matrix.distance(t1, t2) for t2 in taxa] for t1 in taxa], index=[taxon.label for taxon in taxa], columns=[taxon.label for taxon in taxa]).rename_axis("GenomeID").to_csv(result_dir / "GTDBtk_Distance_Matrix.tsv", sep="\t")

    logger.success(f"GTDB-Tk phylogenetic tree saved: {result_dir / tree_file.name}")
    logger.success(f"GTDB-Tk distance matrix saved: {result_dir / 'GTDBtk_Distance_Matrix.tsv'}")
    return tree_file



def run(input_dir, outdir, database=None, genomad_db=None, gtdbtk_db=None, pathogen_reference=None, threads=16, task_count=4):
    """
    Run host MAG scaffold classification and BAC120 tree inference.

    Parameters
    ----------
    input_dir : Path
        Prepare-stage output directory.
    outdir : Path
        Characterization output directory.
    database : Path or None, optional
        Reference database root directory.
    genomad_db : Path or None, optional
        geNomad reference database directory.
    gtdbtk_db : Path or None, optional
        GTDB-Tk reference database directory.
    pathogen_reference : Path or None, optional
        Reserved optional pathogen database override.
    threads : int, optional
        Total CPU thread budget.
    task_count : int, optional
        Maximum number of concurrent tasks.

    Returns
    -------
    None
        Writes characterization tables, a BAC120 tree and its distance matrix.
    """
    input_dir = Path(input_dir).expanduser().resolve()
    outdir = Path(outdir).expanduser().resolve()
    database = Path(database).expanduser().resolve() if database is not None else DEFAULT_DATABASE
    outdir.mkdir(parents=True, exist_ok=True)

    # Validate runtime parameters.
    if threads < 1 or task_count < 1:
        raise ValueError("threads and task_count must be positive integers.")

    # Collect standardized host MAG FASTA files.
    host_dir = input_dir / "Host_genomes"
    host_files = sorted(path for path in host_dir.glob("Host_genomic_*.fna") if path.is_file())
    if not host_files:
        raise FileNotFoundError(f"No host genome FASTA files found: {host_dir}")

    # Locate reference databases.
    genomad_db = Path(genomad_db).expanduser().resolve() if genomad_db is not None else database / DATABASE_SUBDIRS["genomad"]
    gtdbtk_db = Path(gtdbtk_db).expanduser().resolve() if gtdbtk_db is not None else database / DATABASE_SUBDIRS["gtdbtk"]

    # Allocate CPU threads across parallel classification tasks.
    workers = min(threads, task_count, len(host_files) * 3)
    worker_threads = max(1, threads // workers)

    # Create classification commands for Platon, geNomad and MOB-suite.
    command_dict = create_commands(host_files, outdir, database, genomad_db, worker_threads)
    result_list = submit_task(execute_command, command_dict, workers)
    if not result_list:
        raise RuntimeError("No successful scaffold classification results.")

    # Merge classification results and infer the BAC120 tree.
    merge_results(result_list, outdir)
    run_gtdbtk(input_dir, outdir, database, gtdbtk_db, pathogen_reference=pathogen_reference, threads=threads)

    logger.success(f"Host MAG characterization completed: {len(host_files)} MAGs, {len(result_list)} result tables.")


if __name__ == "__main__":
    raise SystemExit("Use 'VirARG-Risk characterize --help' to run this module.")
