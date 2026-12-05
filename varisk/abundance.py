#!/usr/bin/env python
# -*- coding: utf-8 -*-
# @Author  : Shawe
# @Email   : wei.xu@catas.cn
# @Time    : 2026/10/25
# @Software: PyCharm
from __future__ import annotations
import os, shlex, shutil, subprocess, sys
from pathlib import Path
import pandas as pd
from loguru import logger
from .config import submit_task


def _resolve_executable(name: str) -> str:
    """Return the absolute path of a required external executable.

    Resolving executables in the parent process avoids relying on PATH lookup
    inside Bash pipelines and multiprocessing workers.
    """
    executable = shutil.which(name)
    if executable is None:
        raise FileNotFoundError(
            f"Required executable '{name}' was not found on PATH. "
            "Activate the PhaARG-Risk Conda environment and verify the installation."
        )
    return str(Path(executable).expanduser().resolve())


def prepare_indices(input_dir, outdir, threads=16, arg_fasta=None, tool_paths=None):
    """
    Build shared BWA-MEM2 and Kallisto indices for the abundance stage.

    Parameters
    ----------
    input_dir : Path
        Prepare-stage directory or root containing 01.prepare.
    outdir : Path
        Abundance-stage output directory.
    threads : int, optional
        Number of threads for index construction.
    arg_fasta : Path or None, optional
        Legacy pipeline argument; the combined host/viral CDS reference is used.

    Returns
    -------
    dict
        BWA-MEM2 and Kallisto index paths.
    """
    input_dir = Path(input_dir).expanduser().resolve()
    outdir = Path(outdir).expanduser().resolve()
    prepare_dir = input_dir / "01.prepare" if (input_dir / "01.prepare").is_dir() else input_dir
    index_dir = outdir / "Index"
    index_dir.mkdir(parents=True, exist_ok=True)

    tool_paths = tool_paths or {
        "bwa-mem2": _resolve_executable("bwa-mem2"),
        "kallisto": _resolve_executable("kallisto"),
    }
    process_env = os.environ.copy()

    viral_fasta = prepare_dir / "Virous_scaffold_seq.fna"
    host_cds = prepare_dir / "Host_genomes_nucleotide.fnn"
    viral_cds = prepare_dir / "Virous_scaffold_nucleotide.fnn"

    # Build viral scaffold BWA-MEM2 index.
    bwa_index = index_dir / "Virous_scaffold_seq"
    bwa_command = [tool_paths["bwa-mem2"], "index", "-p", str(bwa_index), str(viral_fasta)]
    command_run = subprocess.Popen(bwa_command, stdout=subprocess.PIPE, stderr=subprocess.STDOUT, text=True, encoding="utf-8", bufsize=1, env=process_env)

    for line in command_run.stdout:
        logger.info(line.rstrip())

    command_run.wait()
    if command_run.returncode != 0:
        logger.error(f"BWA-MEM2 index failed: {command_run.returncode}")
        sys.exit(1)

    logger.success(f"BWA-MEM2 index created successfully: {bwa_index}")

    # Merge host and viral CDS sequences.
    combined_fasta = index_dir / "ToTal_scaffold_nucleotide.fnn"
    with combined_fasta.open("wb") as output:
        for source in (host_cds, viral_cds):
            with source.open("rb") as handle:
                shutil.copyfileobj(handle, output)
                output.write(b"\n")

    # Build Kallisto index.
    kallisto_index = index_dir / "ToTal_scaffold_nucleotide.idx"
    kallisto_command = [tool_paths["kallisto"], "index", "-i", str(kallisto_index), "-t", str(threads), str(combined_fasta)]
    command_run = subprocess.Popen(kallisto_command, stdout=subprocess.PIPE, stderr=subprocess.STDOUT, text=True, encoding="utf-8", bufsize=1, env=process_env)

    for line in command_run.stdout:
        logger.info(line.rstrip())

    command_run.wait()
    if command_run.returncode != 0:
        logger.error(f"Kallisto index failed: {command_run.returncode}")
        sys.exit(1)

    logger.success(f"Kallisto index created successfully: {kallisto_index}")

    return {"bwa_index": bwa_index, "kallisto_index": kallisto_index}


def create_commands(samples, outdir, bwa_index, kallisto_index, threads, tool_paths=None):
    """
    Create BWA-MEM2, SAMtools, CoverM and Kallisto commands for paired-end samples.

    Parameters
    ----------
    samples : list of tuple
        SampleID and paired-end FASTQ paths.
    outdir : Path
        Abundance-stage output directory.
    bwa_index : Path
        Viral scaffold BWA-MEM2 index prefix.
    kallisto_index : Path
        Combined host and viral CDS Kallisto index.
    threads : int
        Number of CPU threads per sample.

    Returns
    -------
    dict
        Sample-specific commands and output information.
    """
    outdir = Path(outdir)
    command_dict = {}
    tool_paths = tool_paths or {
        name: _resolve_executable(name)
        for name in ("bash", "bwa-mem2", "samtools", "coverm", "kallisto")
    }
    process_env = os.environ.copy()

    for sample, reads1, reads2 in samples:
        sample = str(sample)
        reads1 = Path(reads1).absolute()
        reads2 = Path(reads2).absolute()

        # Define output directories and files.
        coverm_out = outdir / "CoverM" / sample
        kallisto_out = outdir / "Kallisto" / sample
        bam_file = coverm_out / f"{sample}.sort.bam"
        coverm_result = coverm_out / f"{sample}_coverm.tsv"

        # Build BWA-MEM2 and SAMtools pipeline.
        bwa_pipeline = (
            f'{shlex.quote(tool_paths["bwa-mem2"])} mem -t "$1" -v 2 -M -R "$2" "$3" "$4" "$5" '
            f'| {shlex.quote(tool_paths["samtools"])} view -@ "$1" -b -f 1 -F 12 - '
            f'| {shlex.quote(tool_paths["samtools"])} sort -@ "$1" -o "$6" -'
        )
        bwa_command = [
            tool_paths["bash"], "-o", "pipefail", "-c", bwa_pipeline,
            "bash", str(threads),
            f"@RG\\tID:{sample}\\tSM:{sample}\\tPL:ILLUMINA\\tLB:lib",
            str(bwa_index), str(reads1), str(reads2), str(bam_file)
        ]

        # Build BAM index command.
        index_command = [tool_paths["samtools"], "index", "-@", str(threads), str(bam_file)]

        # Build CoverM command.
        coverm_command = [tool_paths["coverm"], "contig", "-b", str(bam_file), "-m", "count", "tpm", "-o", str(coverm_result), "--quiet", "--threads", str(threads)]

        # Build Kallisto command.
        kallisto_command = [tool_paths["kallisto"], "quant", "-i", str(kallisto_index), "-o", str(kallisto_out), "-t", str(threads), "--plaintext", str(reads1), str(reads2)]

        # Store commands and output information.
        command_dict[sample] = {"sample": sample, "coverm_out": coverm_out, "kallisto_out": kallisto_out, "bam_file": bam_file,
                                "coverm_result": coverm_result, "kallisto_result": kallisto_out / f"{sample}_kallisto.tsv",
                                "bwa_command": bwa_command, "index_command": index_command,
                                "coverm_command": coverm_command, "kallisto_command": kallisto_command,
                                "env": process_env}

    return command_dict


def execute_command(task_info):
    """
    Quantify viral scaffolds and host/viral CDS in one paired-end sample.

    Parameters
    ----------
    task_info : dict
        Sample-specific commands and output file paths.

    Returns
    -------
    list or None
        Sample ID, CoverM result path, and Kallisto result path.
    """
    sample = task_info["sample"]
    coverm_result = task_info["coverm_result"]
    kallisto_result = task_info["kallisto_result"]

    task_info["coverm_out"].mkdir(parents=True, exist_ok=True)
    task_info["kallisto_out"].mkdir(parents=True, exist_ok=True)

    # Build commands in execution order.
    commands = []
    if not coverm_result.is_file():
        if not task_info["bam_file"].is_file():
            commands.append(("BWA-MEM2", task_info["bwa_command"]))
        commands.append(("SAMtools", task_info["index_command"]))
        commands.append(("CoverM", task_info["coverm_command"]))

    if not kallisto_result.is_file():
        commands.append(("Kallisto", task_info["kallisto_command"]))

    # Execute commands sequentially.
    try:
        for tools, command_list in commands:
            logger.info(f"[{tools}][{sample}] Running command: {' '.join(command_list)}")
            command_run = subprocess.Popen(command_list, stdout=subprocess.PIPE, stderr=subprocess.STDOUT, text=True, encoding="utf-8", bufsize=1, env=task_info["env"])

            for line in command_run.stdout:
                logger.info(f"[{tools}][{sample}] {line.rstrip()}")

            command_run.wait()
            if command_run.returncode != 0:
                logger.error(f"[{tools}][{sample}] Command failed: {command_run.returncode}")
                return None

            if tools == "Kallisto":
                (task_info["kallisto_out"] / "abundance.tsv").replace(kallisto_result)

    except OSError as exc:
        logger.error(f"[{sample}] Command execution failed: {exc}")
        return None

    logger.success(f"[{sample}] Abundance analysis completed")
    return [sample, coverm_result, kallisto_result]


def merge_results(result_list, outdir):
    """
    Merge CoverM and Kallisto abundance tables across samples.

    Parameters
    ----------
    result_list : list
        Sample IDs and abundance result file paths.
    outdir : Path
        Abundance-stage output directory.

    Returns
    -------
    dict
        Dictionary containing merged abundance file paths.
    """
    data_dict = {"Virous_Scaffold_Count": [], "Virous_Scaffold_TPM": [], "ToTal_Genes_TPM": [], "ToTal_Genes_Counts": []}

    # Collect CoverM and Kallisto abundance results.
    for sample, coverm_file, kallisto_file in result_list:
        coverm = pd.read_csv(coverm_file, sep="\t")
        coverm.columns = coverm.columns.str.strip()
        coverm.set_index(coverm.columns[0], inplace=True)

        for metric in ("count", "tpm"):
            column = next(column for column in coverm.columns if column.lower().endswith(f" {metric}"))
            data_dict[f"Virous_Scaffold_{'Count' if metric == 'count' else 'TPM'}"].append(coverm[column].rename(sample))

        kallisto = pd.read_csv(kallisto_file, sep="\t", dtype={"target_id": str})
        kallisto.set_index("target_id", inplace=True)
        data_dict["ToTal_Genes_TPM"].append(kallisto["tpm"].rename(sample))
        data_dict["ToTal_Genes_Counts"].append(kallisto["est_counts"].rename(sample))

    # Merge and save abundance matrices.
    merged_dict = {}
    final_dir = Path(outdir)
    final_dir.mkdir(parents=True, exist_ok=True)

    for name, data_list in data_dict.items():
        merged_data = pd.concat(data_list, axis=1).fillna(0)
        merged_data.index.name = "GeneID" if name.startswith("ToTal_Genes") else "ScaffoldID"
        output_file = final_dir / f"{name}.tsv"
        merged_data.to_csv(output_file, sep="\t")

        merged_dict[name] = output_file
        logger.success(f"Merged abundance results saved: {output_file}")

    return merged_dict


def run(input_dir, outdir, reads_table=None, reads1=None, reads2=None, sample_id=None, threads=16, task_count=4):
    """
    Run viral scaffold and host/viral gene abundance quantification.

    Parameters
    ----------
    input_dir : Path
        Prepare-stage output directory.
    outdir : Path
        Abundance-stage output directory.
    reads_table : Path or None, optional
        TSV containing SampleID, ForwardRead, and ReverseRead.
    reads1 : Path or None, optional
        Forward FASTQ file for single-sample mode.
    reads2 : Path or None, optional
        Reverse FASTQ file for single-sample mode.
    sample_id : str or None, optional
        Sample identifier for single-sample mode.
    threads : int, optional
        Total CPU threads.
    task_count : int, optional
        Maximum number of parallel sample tasks.

    Returns
    -------
    None
        Writes CoverM and Kallisto abundance results.
    """
    input_dir = Path(input_dir).expanduser().resolve()
    outdir = Path(outdir).expanduser().resolve()

    # Collect paired-end FASTQ files.
    if reads_table is not None:
        reads_table = Path(reads_table).expanduser().resolve()
        samples_table = pd.read_csv(reads_table, sep="\t", dtype=str, keep_default_na=False)
        samples = [(row.SampleID, (reads_table.parent / row.ForwardRead).resolve(), (reads_table.parent / row.ReverseRead).resolve()) for row in samples_table.itertuples(index=False)]
    else:
        outdir = outdir.parent if outdir.name == str(sample_id) else outdir
        samples = [(sample_id, reads1, reads2)]

    if not samples or threads < 1 or task_count < 1:
        raise ValueError("Invalid samples or thread parameters.")

    # Resolve every required executable before starting expensive analysis.
    # Absolute paths are passed to all workers and Bash pipeline commands.
    tool_names = ("bash", "bwa-mem2", "samtools", "coverm", "kallisto")
    tool_paths = {name: _resolve_executable(name) for name in tool_names}
    logger.info(
        "Resolved abundance executables: "
        + "; ".join(f"{name}={path}" for name, path in tool_paths.items())
    )

    # Build BWA-MEM2 and Kallisto indices.
    indices = prepare_indices(input_dir, outdir, threads=threads, tool_paths=tool_paths)

    # Allocate CPU threads across parallel tasks.
    workers = min(threads, task_count, len(samples))
    worker_threads = max(1, threads // workers)

    # Create abundance commands.
    command_dict = create_commands(samples, outdir, indices["bwa_index"], indices["kallisto_index"], worker_threads, tool_paths=tool_paths)

    # Execute abundance tasks in parallel.
    result_list = submit_task(execute_command, command_dict, workers)

    if not result_list:
        raise RuntimeError("No successful abundance results.")

    # Merge abundance results for batch mode.
    if reads_table is not None:
        merge_results(result_list, outdir)

    logger.success(f"Abundance analysis completed: {len(result_list)} samples.")


if __name__ == "__main__":
    raise SystemExit("Use 'PhaARG-Risk abundance --help' to run this module.")
