#!/usr/bin/env python
# -*- coding: utf-8 -*-
# @Author  : Shawe
# @Email   : wei.xu@catas.cn
# @Time    : 2026/11/12
# @Software: PyCharm
"""Restore original identifiers and create English and Chinese risk reports."""
from __future__ import annotations

from datetime import datetime, timezone
from html import escape
from math import isfinite
from pathlib import Path
from shutil import copy2
from string import Template

import pandas as pd
from loguru import logger


RISK_LEVELS = ("R1", "R2", "R3")
LEVEL_COLORS = {"R1": "#c94b4b", "R2": "#d89a31", "R3": "#398b86"}
TOP_N = 20




# Restore original identifiers and consolidate stage results within the report stage.
# (source stage, filename, identifier columns and their mapping rules).
# Host scaffold identifiers were not changed by prepare.py; only GenomicID and
# host-derived CDS IDs need restoration for host tables.
RESULT_FILES = ( ("01.prepare", "Host_genomes_coordinates.tsv", {"GenomicID": "host", "GeneID": "gene"}), ("01.prepare", "Virous_scaffold_coordinates.tsv", {"GenomicID": "viral", "ScaffoldID": "viral", "GeneID": "gene"}), ("03.annotate", "Host_ARGs_Annotation.tsv", {"GenomicID": "host", "GeneID": "gene"}), ("03.annotate", "Host_Hallmark_Annotation.tsv", {"GenomicID": "host", "GeneID": "gene"}), ("03.annotate", "Host_MGE_Annotation.tsv", {"GenomicID": "host", "GeneID": "gene"}), ("03.annotate", "Host_VFDB_Annotation.tsv", {"GenomicID": "host", "GeneID": "gene"}), ("03.annotate", "Virous_ARGs_Annotation.tsv", {"GenomicID": "viral", "ScaffoldID": "viral", "GeneID": "gene"}), ("03.annotate", "Virous_Hallmark_Annotation.tsv", {"GenomicID": "viral", "ScaffoldID": "viral", "GeneID": "gene"}), ("04.abundance", "ToTal_Genes_Counts.tsv", {"GeneID": "gene"}), ("04.abundance", "ToTal_Genes_TPM.tsv", {"GeneID": "gene"}), ("04.abundance", "Virous_Scaffold_Count.tsv", {"ScaffoldID": "viral"}), ("04.abundance", "Virous_Scaffold_TPM.tsv", {"ScaffoldID": "viral"}), ("05.risk", "ARG_Nearby_Hallmarks.tsv", {"GenomicID": "host", "ARG_GeneID": "gene", "Hallmark_GeneID": "gene"}), ("05.risk", "ARG_Risk_Scores.tsv", {}), ("05.risk", "Sample_Risk_Scores.tsv", {}), ("05.risk", "Viral_Risk_Scores.tsv", {"ContigID": "viral"}), )

# prepare.py produces these exact IDs; do not rename arbitrary text fields.
GENE_PATTERN = r"^(Host_genomic_\d+|Virous_scaffold_\d+)(_CDS_\d+)$"


def _load_mapping(path):
    """Load a prepare-stage ID mapping and require unambiguous identifiers.

    Parameters
    ----------
    path : pathlib.Path
        Input mapping TSV with Name and Rename columns.

    Returns
    -------
    dict of str to str
        Standardized identifier to original identifier.
    """
    data = pd.read_csv(path, sep="\t", dtype=str, keep_default_na=False)
    if not {"Name", "Rename"}.issubset(data.columns):
        raise ValueError(f"{path.name} must contain Name and Rename columns.")
    data = data[["Name", "Rename"]].copy()
    data["Name"] = data["Name"].str.strip()
    data["Rename"] = data["Rename"].str.strip()
    if data.empty or data.eq("").any().any():
        raise ValueError(f"{path.name} contains empty mappings.")
    if data["Name"].duplicated().any() or data["Rename"].duplicated().any():
        raise ValueError(f"{path.name} contains duplicate original or standardized IDs.")
    return dict(zip(data["Rename"], data["Name"]))


def _rename_direct(values, mapping, prefix, field, source):
    """Rename standardized host or viral genome/scaffold identifiers.

    Parameters
    ----------
    values : pandas.Series
        Identifier column.
    mapping : dict
        Standardized to original identifiers.
    prefix : str
        Standardized identifier prefix.
    field : str
        Identifier field name.
    source : str
        Source filename, for validation errors.

    Returns
    -------
    tuple of pandas.Series and int
        Restored IDs and number of changed values.
    """
    mapped = values.map(mapping)
    missing = values.str.match(rf"^{prefix}\d+$", na=False) & mapped.isna()
    if missing.any():
        examples = values[missing].drop_duplicates().head(5).tolist()
        raise ValueError(f"{source}: unmapped standardized IDs in {field}: {examples}")
    restored = mapped.fillna(values)
    return restored, int(restored.ne(values).sum())


def _rename_genes(values, hosts, viruses, field, source):
    """Restore the scaffold/genome prefix of generated CDS identifiers.

    Parameters
    ----------
    values : pandas.Series
        Standardized GeneID values.
    hosts, viruses : dict
        Standardized-to-original name maps.
    field, source : str
        Field and source names for error messages.

    Returns
    -------
    tuple of pandas.Series and dict
        Restored GeneIDs and host/viral substitution counts.
    """
    parts = values.str.extract(GENE_PATTERN, expand=True)
    bases, suffixes = parts[0], parts[1]
    host_rows = bases.str.startswith("Host_genomic_", na=False)
    viral_rows = bases.str.startswith("Virous_scaffold_", na=False)
    replacements = bases.map({**hosts, **viruses})
    missing = bases.notna() & replacements.isna()
    if missing.any():
        examples = bases[missing].drop_duplicates().head(5).tolist()
        raise ValueError(f"{source}: unmapped standardized CDS prefixes in {field}: {examples}")
    candidate = replacements.fillna("") + suffixes.fillna("")
    restored = values.where(bases.isna(), candidate)
    changed = restored.ne(values)
    counts = { "Host_CDS": int((changed & host_rows).sum()), "Viral_CDS": int((changed & viral_rows).sum()), }
    return restored, counts


def _restore_table(path, target, rules, hosts, viruses):
    """Write a single stage TSV with original identifiers and unchanged values.

    Parameters
    ----------
    path, target : pathlib.Path
        Source and output paths.
    rules : dict
        Column-specific identifier restoration rules.
    hosts, viruses : dict
        Standardized-to-original name maps.

    Returns
    -------
    dict
        Number of rows and changes by identifier class.
    """
    data = pd.read_csv(path, sep="\t", dtype=str, keep_default_na=False)
    absent = sorted(set(rules).difference(data.columns))
    if absent:
        raise ValueError(f"{path.name}: missing identifier columns: {absent}")

    changes = {"Host_ID": 0, "Viral_ID": 0, "Host_CDS": 0, "Viral_CDS": 0}
    target.parent.mkdir(parents=True, exist_ok=True)
    if not rules:
        copy2(path, target)  # Preserve the exact bytes of Type–Subtype and sample scores.
    else:
        for field, kind in rules.items():
            if kind == "gene":
                data[field], counts = _rename_genes(data[field], hosts, viruses, field, path.name)
                changes["Host_CDS"] += counts["Host_CDS"]
                changes["Viral_CDS"] += counts["Viral_CDS"]
            else:
                mapping = hosts if kind == "host" else viruses
                prefix = "Host_genomic_" if kind == "host" else "Virous_scaffold_"
                data[field], count = _rename_direct(data[field], mapping, prefix, field, path.name)
                changes["Host_ID" if kind == "host" else "Viral_ID"] += count
        # Collision check: one TPM row must represent one original gene/scaffold.
        if path.name.startswith(("ToTal_Genes_", "Virous_Scaffold_")):
            identifier = "GeneID" if path.name.startswith("ToTal_Genes_") else "ScaffoldID"
            if data[identifier].duplicated().any():
                raise ValueError(f"{path.name}: renamed {identifier} values are not unique.")
        data.to_csv(target, sep="\t", index=False)
    return {"Rows": len(data), **changes}


def _counts(data, key):
    """Return grouped row counts, preserving empty result tables.

    Parameters
    ----------
    data : pandas.DataFrame or None
        Organized input table.
    key : str
        Grouping identifier.

    Returns
    -------
    pandas.Series
        Per-identifier counts.
    """
    if data is None or data.empty or key not in data.columns:
        return pd.Series(dtype="int64")
    return data.groupby(key, dropna=False).size()


def _read_if_available(files, filename):
    """Load an organized TSV when present.

    Parameters
    ----------
    files : dict
        Organized filename-to-path index.
    filename : str
        Requested organized file.

    Returns
    -------
    pandas.DataFrame or None
        Table or None when the source was unavailable.
    """
    path = files.get(filename)
    return pd.read_csv(path, sep="\t", dtype=str, keep_default_na=False) if path else None


def _genome_summaries(files, hosts, viruses, output_dir):
    """Aggregate annotation and abundance counts with restored original names.

    Parameters
    ----------
    files : dict
        Organized file paths.
    hosts, viruses : dict
        Standardized-to-original name maps.
    output_dir : pathlib.Path
        Report output directory (reserved for interface compatibility).

    Returns
    -------
    tuple of pandas.DataFrame
        Host and viral summary tables, kept in memory for HTML rendering.
    """
    host = pd.DataFrame({"Host_Genome": list(hosts.values())})
    host_sources = ( ("Host_genomes_coordinates.tsv", "CDS_Count"), ("Host_ARGs_Annotation.tsv", "ARG_Count"), ("Host_Hallmark_Annotation.tsv", "Hallmark_Annotation_Count"), ("Host_MGE_Annotation.tsv", "MGE_Annotation_Count"), ("Host_VFDB_Annotation.tsv", "VFDB_Count"), )
    for filename, target in host_sources:
        table = _read_if_available(files, filename)
        counts = _counts(table, "GenomicID")
        host[target] = host["Host_Genome"].map(counts).fillna(0).astype(int)
    args = _read_if_available(files, "Host_ARGs_Annotation.tsv")
    if args is not None and {"GenomicID", "Type", "Subtype"}.issubset(args.columns):
        unique = args[["GenomicID", "Type", "Subtype"]].drop_duplicates()
        host["ARG_TypeSubtype_Count"] = host["Host_Genome"].map(_counts(unique, "GenomicID")).fillna(0).astype(int)
    else:
        host["ARG_TypeSubtype_Count"] = 0
    # Distinguish viral hallmark hits and non-phage mobileOG annotations.
    hallmark = _read_if_available(files, "Host_Hallmark_Annotation.tsv")
    if hallmark is not None and "category" in hallmark.columns:
        viral_only = hallmark.loc[hallmark["category"].str.strip().str.casefold().eq("viral")]
        host["Viral_Hallmark_Count"] = host["Host_Genome"].map( _counts(viral_only, "GenomicID") ).fillna(0).astype(int)
    else:
        host["Viral_Hallmark_Count"] = 0

    mge = _read_if_available(files, "Host_MGE_Annotation.tsv")
    if mge is not None and "Major mobileOG Category" in mge.columns:
        non_phage = mge.loc[ mge["Major mobileOG Category"].str.strip().str.casefold().ne("phage") ].copy()
        if hallmark is not None and {"GenomicID", "ScaffoldID", "GeneID", "category"}.issubset(hallmark.columns):
            viral_genes = hallmark.loc[hallmark["category"].str.strip().str.casefold().eq("viral"), ["GenomicID", "ScaffoldID", "GeneID"]].drop_duplicates()
            gene_ids = ["GenomicID", "ScaffoldID", "GeneID"]
            if all(key in non_phage.columns for key in gene_ids):
                non_phage = non_phage.merge( viral_genes.assign(_viral_hallmark=True), on=gene_ids, how="left", validate="many_to_one" )
                non_phage = non_phage.loc[non_phage["_viral_hallmark"].isna()].drop(columns="_viral_hallmark")
        if {"GenomicID", "ScaffoldID", "GeneID"}.issubset(non_phage.columns):
            non_phage = non_phage.drop_duplicates(["GenomicID", "ScaffoldID", "GeneID"])
        host["NonPhage_MGE_Genes"] = host["Host_Genome"].map( _counts(non_phage, "GenomicID") ).fillna(0).astype(int)
    else:
        host["NonPhage_MGE_Genes"] = 0

    vfdb = _read_if_available(files, "Host_VFDB_Annotation.tsv")
    if vfdb is not None and "VFID" in vfdb.columns:
        unique_vfids = vfdb.loc[vfdb["VFID"].ne(""), ["GenomicID", "VFID"]].drop_duplicates()
        host["Unique_VFIDs"] = host["Host_Genome"].map( _counts(unique_vfids, "GenomicID") ).fillna(0).astype(int)
    else:
        host["Unique_VFIDs"] = 0


    viral = pd.DataFrame({"Viral_Scaffold": list(viruses.values())})
    viral_sources = ( ("Virous_scaffold_coordinates.tsv", "CDS_Count"), ("Virous_ARGs_Annotation.tsv", "ARG_Count"), ("Virous_Hallmark_Annotation.tsv", "Hallmark_Annotation_Count"), )
    for filename, target in viral_sources:
        table = _read_if_available(files, filename)
        counts = _counts(table, "ScaffoldID")
        viral[target] = viral["Viral_Scaffold"].map(counts).fillna(0).astype(int)
    args = _read_if_available(files, "Virous_ARGs_Annotation.tsv")
    if args is not None and {"ScaffoldID", "Type", "Subtype"}.issubset(args.columns):
        unique = args[["ScaffoldID", "Type", "Subtype"]].drop_duplicates()
        viral["ARG_TypeSubtype_Count"] = viral["Viral_Scaffold"].map(_counts(unique, "ScaffoldID")).fillna(0).astype(int)
    else:
        viral["ARG_TypeSubtype_Count"] = 0

    tpm = _read_if_available(files, "Virous_Scaffold_TPM.tsv")
    if tpm is not None:
        numeric = tpm.drop(columns="ScaffoldID").apply(pd.to_numeric, errors="coerce")
        if numeric.isna().any().any():
            raise ValueError("Virous_Scaffold_TPM.tsv contains missing or invalid abundance values.")
        total = pd.Series(numeric.sum(axis=1).to_numpy(), index=tpm["ScaffoldID"])
        viral["Total_TPM_All_Samples"] = viral["Viral_Scaffold"].map(total).fillna(0.0)
    else:
        viral["Total_TPM_All_Samples"] = pd.NA

    risk = _read_if_available(files, "Viral_Risk_Scores.tsv")
    if risk is not None:
        if risk["ContigID"].duplicated().any():
            raise ValueError("Viral_Risk_Scores.tsv has duplicate restored ContigID values.")
        scores = risk.set_index("ContigID")
        for source_col, target_col in ( ("Abundance", "Scored_Abundance"), ("RiskDegree", "RiskDegree"), ("RiskScore", "RiskScore"), ):
            viral[target_col] = pd.to_numeric(viral["Viral_Scaffold"].map(scores[source_col]), errors="coerce")
    return host, viral


def _organize_results(input_dir, outdir):
    """Restore original identifiers into the report directory without subfolders.

    Parameters
    ----------
    input_dir : str or pathlib.Path
        Workflow root containing 01.prepare through 05.risk.
    outdir : str or pathlib.Path
        Report output directory, normally 06.report.

    Returns
    -------
    tuple
        Filename-to-path index, optional host and viral summaries, and mapping flag.

    Notes
    -----
    Original stage result files remain untouched. The report directory receives
    only restored copies of available stage TSV files and the HTML report.
    """
    root = Path(input_dir).expanduser().resolve()
    output_dir = Path(outdir).expanduser().resolve()
    if output_dir == root or any(output_dir == root / stage or root / stage in output_dir.parents for stage in ("01.prepare", "02.characterize", "03.annotate", "04.abundance", "05.risk")):
        raise ValueError("Report output directory must not overwrite the workflow root or an upstream stage directory.")
    prepare_dir = root / "01.prepare"
    host_map = prepare_dir / "Host_genomic_map.tsv"
    viral_map = prepare_dir / "Virous_scaffold_map.tsv"
    if host_map.exists() != viral_map.exists():
        raise FileNotFoundError("Name restoration requires both 01.prepare/Host_genomic_map.tsv and 01.prepare/Virous_scaffold_map.tsv.")
    mapped = host_map.is_file() and viral_map.is_file()
    if not mapped:
        logger.warning("Mapping files were not found; copying available stage results without identifier restoration.")
    hosts = _load_mapping(host_map) if mapped else {}
    viruses = _load_mapping(viral_map) if mapped else {}
    if mapped and set(hosts.values()) & set(viruses.values()):
        logger.warning("Original host and viral names overlap; verify gene identifier uniqueness in abundance tables.")
    output_dir.mkdir(parents=True, exist_ok=True)
    index = {}
    for stage, filename, rules in RESULT_FILES:
        source = root / stage / filename
        target = output_dir / filename
        if not source.is_file():
            logger.warning(f"Report input is unavailable: {source}")
            continue
        if mapped:
            counts = _restore_table(source, target, rules, hosts, viruses)
            logger.debug(f"Restored identifiers in {filename}: {counts['Rows']} rows")
        else:
            copy2(source, target)
        index[filename] = target
    host_stats, viral_stats = _genome_summaries(index, hosts, viruses, output_dir) if mapped else (None, None)
    logger.success(f"Prepared {len(index)}/{len(RESULT_FILES)} result files directly in {output_dir}")
    return index, host_stats, viral_stats, mapped


def _load_table(path, columns, text_columns=()):
    """Read a risk-stage TSV and validate its required columns.

    Parameters
    ----------
    path : Path
        TSV file to load.
    columns : tuple of str
        Required column names.
    text_columns : tuple of str, optional
        Columns to read verbatim as strings, preserving identifiers.

    Returns
    -------
    pandas.DataFrame
        Validated table.
    """
    path = Path(path)
    if not path.is_file():
        raise FileNotFoundError(f"Missing report input: {path}")
    data = pd.read_csv(path, sep="\t", dtype={col: str for col in text_columns})
    missing = [column for column in columns if column not in data.columns]
    if missing:
        raise ValueError(f"{path.name} is missing required columns: {missing}")
    return data


def _validate_number(data, columns, source):
    """Reject missing, nonnumeric, infinite and negative risk quantities.

    Parameters
    ----------
    data : pandas.DataFrame
        Input table to validate in place.
    columns : tuple of str
        Numeric columns to check.
    source : str
        Source filename for diagnostic messages.

    Returns
    -------
    None
        Updates numeric columns in place.
    """
    for column in columns:
        data[column] = pd.to_numeric(data[column], errors="coerce")
        invalid = data[column].isna() | ~data[column].map(isfinite) | (data[column] < 0)
        if invalid.any():
            raise ValueError(f"{source}: {int(invalid.sum())} invalid values in {column}.")


def _validate_unique(data, columns, source):
    """Check the unique identifier for a risk table.

    Parameters
    ----------
    data : pandas.DataFrame
        Input data to validate.
    columns : tuple of str
        Key column names.
    source : str
        Source filename for diagnostics.

    Returns
    -------
    None
        Raises for missing or duplicate keys.
    """
    if data[list(columns)].isna().any().any():
        raise ValueError(f"{source}: missing values in identifier columns {columns}.")
    if data.duplicated(list(columns)).any():
        raise ValueError(f"{source}: duplicated identifiers in {columns}.")


def _load_results(root):
    """Load the ARG, sample and virus score tables from the risk stage.

    Parameters
    ----------
    root : Path
        Workflow output root.

    Returns
    -------
    tuple of pandas.DataFrame
        ARG-, sample- and viral-scaffold-level scores.
    """
    risk_dir = root / "05.risk"
    arg = _load_table( risk_dir / "ARG_Risk_Scores.tsv", ("Type", "Subtype", "M1", "M2", "M", "C1", "C2", "C", "H1", "H2", "H", "RiskScore", "RiskLevel"), ("Type", "Subtype", "RiskLevel"), )
    sample = _load_table(risk_dir / "Sample_Risk_Scores.tsv", ("Sample", "RiskScore"), ("Sample",))
    viral = _load_table( risk_dir / "Viral_Risk_Scores.tsv", ("ContigID", "Abundance", "RiskDegree", "RiskScore"), ("ContigID",), )

    _validate_unique(arg, ("Type", "Subtype"), "ARG_Risk_Scores.tsv")
    _validate_unique(sample, ("Sample",), "Sample_Risk_Scores.tsv")
    _validate_unique(viral, ("ContigID",), "Viral_Risk_Scores.tsv")
    _validate_number(arg, ("M1", "M2", "M", "C1", "C2", "C", "H1", "H2", "H", "RiskScore"), "ARG_Risk_Scores.tsv")
    _validate_number(sample, ("RiskScore",), "Sample_Risk_Scores.tsv")
    _validate_number(viral, ("Abundance", "RiskDegree", "RiskScore"), "Viral_Risk_Scores.tsv")

    # The scoring stage exports only positively scored ARG combinations.
    if (arg["RiskScore"] <= 0).any():
        raise ValueError("ARG_Risk_Scores.tsv must contain positive risk scores only.")
    if not arg["RiskLevel"].isin(RISK_LEVELS).all():
        raise ValueError("ARG_Risk_Scores.tsv contains risk levels other than R1, R2 or R3.")
    expected = pd.cut( arg["RiskScore"], bins=[0, 0.2, 1, float("inf")], labels=["R3", "R2", "R1"], right=False, ).astype(str)
    if not arg["RiskLevel"].eq(expected).all():
        raise ValueError("ARG_Risk_Scores.tsv contains risk levels inconsistent with RiskScore.")

    logger.info(f"Loaded {len(arg)} ARG combinations, {len(sample)} samples and {len(viral)} viral scaffolds.")
    return arg, sample, viral


def _type_summary(arg):
    """Aggregate counts and descriptive scores by ARG resistance type.

    Parameters
    ----------
    arg : pandas.DataFrame
        Type–Subtype risk scores.

    Returns
    -------
    pandas.DataFrame
        Per-Type risk subtype counts and descriptive scores.
    """
    columns = ["Type", "ARG_Subtypes", "R1", "R2", "R3", "Mean_RiskScore", "Max_RiskScore"]
    if arg.empty:
        return pd.DataFrame(columns=columns)

    grouped = arg.groupby("Type", as_index=False).agg( ARG_Subtypes=("Subtype", "size"), Mean_RiskScore=("RiskScore", "mean"), Max_RiskScore=("RiskScore", "max"), )
    counts = arg.groupby(["Type", "RiskLevel"]).size().unstack(fill_value=0)
    counts = counts.reindex(columns=RISK_LEVELS, fill_value=0).reset_index()
    grouped = grouped.merge(counts, on="Type", validate="one_to_one")
    return grouped[columns].sort_values(["R1", "ARG_Subtypes", "Type"], ascending=[False, False, True]).reset_index(drop=True)


def _level_summary(arg):
    """Count ARG Type–Subtype combinations in each risk level.

    Parameters
    ----------
    arg : pandas.DataFrame
        ARG Type–Subtype scoring results.

    Returns
    -------
    pandas.DataFrame
        Level, ARG_Subtypes and Percentage columns.
    """
    counts = arg["RiskLevel"].value_counts()
    total = len(arg)
    return pd.DataFrame({ "RiskLevel": list(RISK_LEVELS), "ARG_Subtypes": [int(counts.get(level, 0)) for level in RISK_LEVELS], "Percentage": [float(counts.get(level, 0) / total * 100) if total else 0.0 for level in RISK_LEVELS], })



def _number(value):
    """Format a scalar for compact human-readable HTML tables.

    Parameters
    ----------
    value : object
        Table scalar.

    Returns
    -------
    str
        Human-readable scalar.
    """
    if pd.isna(value):
        return "—"
    if isinstance(value, bool):
        return str(value)
    if isinstance(value, int):
        return f"{value:,}"
    if isinstance(value, float):
        if value == 0:
            return "0"
        if abs(value) >= 10000 or abs(value) < 0.001:
            return f"{value:,.3g}"
        return f"{value:,.4f}".rstrip("0").rstrip(".")
    return str(value)


def _html_table(data, columns, headings=None, max_rows=TOP_N, empty_label="No data available"):
    """Render a compact, HTML-escaped data table.

    Parameters
    ----------
    data : pandas.DataFrame
        Source data.
    columns : tuple of str
        Column names to display.
    headings : dict or None, optional
        Override displayed column headings.
    max_rows : int, optional
        Maximum rows shown in HTML.

    Returns
    -------
    str
        HTML table fragment.
    """
    headings = headings or {}
    headers = "".join(f"<th>{escape(headings.get(col, col))}</th>" for col in columns)
    if data.empty:
        rows = f'<tr><td colspan="{len(columns)}" class="muted">{escape(empty_label)}</td></tr>'
    else:
        rows = []
        for _, record in data.head(max_rows).iterrows():
            cells = []
            for col in columns:
                value = _number(record[col])
                full = escape(value, quote=True)
                css_class = "num" if pd.api.types.is_numeric_dtype(data[col]) else ""
                cells.append(f'<td class="{css_class}" title="{full}">{full}</td>')
            rows.append("<tr>" + "".join(cells) + "</tr>")
        rows = "".join(rows)
    return f'<div class="table-scroll"><table><thead><tr>{headers}</tr></thead><tbody>{rows}</tbody></table></div>'


def _bars(data, name_col, score_col, maximum=12, empty_label="No data available"):
    """Render a ranked horizontal bar chart without additional dependencies.

    Parameters
    ----------
    data : pandas.DataFrame
        Ranked input table.
    name_col : str
        Category column.
    score_col : str
        Numeric value column.
    maximum : int, optional
        Maximum number of bars.

    Returns
    -------
    str
        HTML figure fragment.
    """
    if data.empty:
        return f'<p class="muted">{escape(empty_label)}</p>'
    ordered = data.sort_values(score_col, ascending=False).head(maximum)
    max_value = float(ordered[score_col].max())
    rows = []
    for _, record in ordered.iterrows():
        name = escape(str(record[name_col]), quote=True)
        score = float(record[score_col])
        width = score / max_value * 100 if max_value > 0 else 0.0
        rows.append(f'<div class="bar-row"><div class="bar-name" title="{name}">{name}</div><div class="bar-track"><div class="bar-fill" style="width:{width:.3f}%"></div></div><div class="bar-value">{escape(_number(score))}</div></div>')
    return '<div class="ranked-bars">' + "".join(rows) + '</div>'


def _level_visual(level):
    """Render a relative risk-level distribution bar and legend.

    Parameters
    ----------
    level : pandas.DataFrame
        Risk level counts and percentages.

    Returns
    -------
    str
        HTML figure fragment.
    """
    segments = []
    legends = []
    for record in level.itertuples(index=False):
        label = record.RiskLevel
        percentage = float(record.Percentage)
        count = int(record.ARG_Subtypes)
        color = LEVEL_COLORS[label]
        segments.append(f'<div class="stack-segment" style="width:{percentage:.5f}%;background:{color}" title="{label}: {count:,} ({percentage:.1f}%)"></div>')
        legends.append(f'<span class="legend-item"><i style="background:{color}"></i>{label}: {count:,} ({percentage:.1f}%)</span>')
    return '<div class="stacked-bar">' + "".join(segments) + '</div><div class="legend">' + "".join(legends) + '</div>'




# English and Chinese report copy; scientific field names and filenames are unchanged.
REPORT_LANGUAGES = {}
REPORT_LANGUAGES['en'] = {'page_title': 'PhaARG-Risk | Risk Assessment Report', 'report_kicker': 'PhaARG-Risk · Analysis Report', 'report_title': 'Viral Antibiotic Resistance Gene Risk Assessment', 'report_subtitle': 'ARG Type–Subtype, sample and viral-scaffold risk summary', 'generated_label': 'Generated', 'risk_level_heading': 'ARG risk levels', 'risk_level_note': 'Risk levels are defined for positive Type–Subtype risk scores. R1 ≥ 1; R2: 0.2 ≤ RS < 1; R3: 0 < RS < 0.2.', 'highest_samples_heading': 'Highest-risk samples', 'highest_samples_note': 'Sample risk: Σ(viral ARG gene TPM × subtype RS).', 'highest_viruses_heading': 'Highest-risk viral scaffolds', 'highest_viruses_note': 'Viral-scaffold risk: summed TPM across samples × summed ARG risk scores.', 'highest_args_heading': 'Highest-risk ARG Type–Subtype combinations', 'highest_args_note': 'RS = M × C × H. Scores describe prioritization, not a transfer probability.', 'arg_type_heading': 'ARG resistance type summary', 'arg_type_note': 'Counts summarize positively scored Type–Subtype combinations, not per-sample gene abundance.', 'sample_table_heading': 'Top sample risk scores', 'viral_table_heading': 'Top viral-scaffold risk scores', 'host_heading': 'Host MAG overview', 'host_note': 'Annotations and distinct virulence factors per original host genome (showing the first 20).', 'viral_heading': 'Viral scaffold overview', 'viral_note': 'ARG annotations, scaffold abundance and risk by original viral scaffold name (showing the first 20).', 'file_guide_heading': 'Output files and descriptions', 'file_guide_note': 'The 16 result tables are organized directly in 06.report/. Host and viral identifiers are restored to their original names using the prepare-stage mapping tables when available. Select a filename to open the corresponding TSV file.', 'file_guide_footer': 'All files are tab-separated (TSV). Original upstream stage files remain unchanged; this directory contains restored copies for downstream interpretation.', 'file_name_heading': 'Output file', 'file_desc_heading': 'Content and interpretation', 'interpretation_heading': 'Scoring interpretation and scope', 'interpretation_note': 'This descriptive report does not recalculate risk scores or apply inferential statistics.', 'footer_label': 'PhaARG-Risk · Self-contained HTML report', 'mapping_restored': 'The 16 stage result tables with restored original identifiers are saved directly in 06.report; original stage results remain unchanged.', 'mapping_unavailable': 'ID mapping files were not found; stage result files were copied without changing identifiers.', 'card_arg': 'Scored ARG subtypes', 'card_arg_desc': 'Distinct Type–Subtype combinations', 'card_samples': 'Samples', 'card_samples_desc': 'Sample-level risk records', 'card_viral': 'Viral scaffolds', 'card_viral_desc': 'Viral-scaffold risk records', 'card_high': 'High-risk ARG subtypes', 'card_high_desc': 'R1: RiskScore ≥ 1', 'empty': 'No data available'}
REPORT_LANGUAGES['zh'] = {'page_title': 'PhaARG-Risk | 抗生素抗性基因风险评估报告', 'report_kicker': 'PhaARG-Risk · 分析报告', 'report_title': '病毒携带抗生素抗性基因风险评估', 'report_subtitle': 'ARG Type–Subtype、样本与病毒 Scaffold 三级风险概览', 'generated_label': '生成时间', 'risk_level_heading': 'ARG 风险等级分布', 'risk_level_note': '仅对风险评分大于 0 的 Type–Subtype 组合进行分级：R1 ≥ 1；R2：0.2 ≤ RS < 1；R3：0 < RS < 0.2。', 'highest_samples_heading': '高风险样本', 'highest_samples_note': '样本风险：Σ（病毒 ARG 基因 TPM × 对应亚型 RS）。', 'highest_viruses_heading': '高风险病毒 Scaffold', 'highest_viruses_note': '病毒 Scaffold 风险：跨样本 TPM 总和 × 所携带 ARG 风险评分之和。', 'highest_args_heading': '高风险 ARG Type–Subtype 组合', 'highest_args_note': 'RS = M × C × H。该评分用于风险优先级排序，不代表实际转移概率。', 'arg_type_heading': 'ARG 耐药类别汇总', 'arg_type_note': '统计对象为获得正风险评分的 Type–Subtype 组合，而不是各样本中的 ARG 基因丰度。', 'sample_table_heading': '样本风险评分排名', 'viral_table_heading': '病毒 Scaffold 风险评分排名', 'host_heading': '宿主 MAG 概览', 'host_note': '按恢复后的宿主基因组原始名称汇总功能注释及不同毒力因子数量（展示前 20 条）。', 'viral_heading': '病毒 Scaffold 概览', 'viral_note': '按恢复后的病毒 Scaffold 原始名称汇总 ARG 注释、病毒丰度与风险评分（展示前 20 条）。', 'file_guide_heading': '输出文件说明', 'file_guide_note': '16 个结果表直接保存在 06.report/ 目录中。如果存在前期名称映射表，宿主和病毒标识符已恢复为原始名称。点击文件名可打开对应的 TSV 表格。', 'file_guide_footer': '所有文件均采用制表符分隔（TSV）。上游分析阶段的原始文件保持不变；本目录保存名称还原后的副本，以供后续分析。', 'file_name_heading': 'Output file', 'file_desc_heading': 'Content and interpretation', 'interpretation_heading': '评分含义与适用范围', 'interpretation_note': '本报告仅对已有结果进行描述性汇总，不重新计算风险评分，也不开展统计推断。', 'footer_label': 'PhaARG-Risk · 独立 HTML 风险报告', 'mapping_restored': '16 个阶段结果表已恢复原始标识符并直接保存于 06.report；上游原始结果保持不变。', 'mapping_unavailable': '未检测到名称映射文件，阶段结果文件直接复制，未更改标识符。', 'card_arg': '已评分 ARG 亚型', 'card_arg_desc': '不同 Type–Subtype 组合数量', 'card_samples': '样本数量', 'card_samples_desc': '具有样本风险结果的记录数', 'card_viral': '病毒 Scaffold 数', 'card_viral_desc': '具有病毒风险结果的记录数', 'card_high': '高风险 ARG 亚型', 'card_high_desc': 'R1：RiskScore ≥ 1', 'empty': '暂无可用数据'}


# File descriptions are bilingual; identifiers always match the exported TSV filenames.
REPORT_FILE_GUIDE = []
REPORT_FILE_GUIDE.append(('Gene coordinates · prepare', '基因坐标 · prepare', (('Host_genomes_coordinates.tsv', 'Coordinates and identifiers of predicted protein-coding genes in host MAGs, including their genomic/scaffold locations. Provides positional context for host annotations.', '宿主 MAG 预测蛋白编码基因的标识符、起止坐标和所在 Scaffold 信息，为宿主功能基因注释提供位置依据。'), ('Virous_scaffold_coordinates.tsv', 'Coordinates and identifiers of predicted protein-coding genes on viral scaffolds. Links viral gene annotations to their positions.', '病毒 Scaffold 预测蛋白编码基因的标识符及基因坐标，用于定位病毒功能注释结果。'))))
REPORT_FILE_GUIDE.append(('Functional annotations · annotate', '功能注释 · annotate', (('Host_ARGs_Annotation.tsv', 'Antibiotic resistance genes identified in host MAGs, including ARG Type and Subtype, gene identifiers, genomic coordinates and clinical-importance annotations.', '宿主 MAG 的 ARG 注释结果，包括耐药类别（Type）、亚型（Subtype）、基因位置及临床重要性信息。'), ('Host_Hallmark_Annotation.tsv', 'Host MAG genes matching viral hallmark profiles, with associated functional matches, scores and locations. Used as evidence of viral-related genomic context for M1.', '宿主 MAG 中病毒标记基因（Hallmark）的功能匹配、评分及位置注释，为 M1 提供病毒相关基因组邻近证据。'), ('Host_MGE_Annotation.tsv', 'Host MAG genes annotated against mobileOG, including mobile genetic element categories and positions. Non-phage MGEs inform the M1 nearest-neighbor exclusion rule.', '宿主 MAG 中基于 mobileOG 的移动遗传元件（MGE）相关基因注释，记录类别及位置；非噬菌体 MGE 用于 M1 最近邻排除规则。'), ('Host_VFDB_Annotation.tsv', 'Host MAG virulence factor annotations, including VFDB identifiers (VFID). Distinct VFIDs are aggregated across the hosts of each ARG Type–Subtype for H2.', '宿主 MAG 的 VFDB 毒力因子注释及其 VFID；按 ARG Type–Subtype 汇总关联宿主中不同的 VFID，用于计算 H2。'), ('Virous_ARGs_Annotation.tsv', 'ARG annotations located on viral scaffolds, with Type, Subtype and gene identifiers. Used to count viral ARGs for M2 and map ARG risk scores to viral genes.', '病毒 Scaffold 的 ARG 注释，包括 Type、Subtype 和基因标识符；用于计算 M2 中病毒 ARG 数量及关联基因风险评分。'), ('Virous_Hallmark_Annotation.tsv', 'Viral hallmark gene annotations identified on viral scaffolds, describing virus-associated functional signatures and gene locations.', '病毒 Scaffold 上的 Hallmark 基因注释，描述病毒相关功能特征及基因组位置。'))))
REPORT_FILE_GUIDE.append(('Abundance matrices · abundance', '丰度矩阵 · abundance', (('ToTal_Genes_Counts.tsv', 'Per-sample estimated read counts for predicted host and viral genes, with genes as rows and samples as columns.', '宿主和病毒预测基因在各样本中的估计 Reads 计数矩阵，行代表基因，列代表样本。'), ('ToTal_Genes_TPM.tsv', 'Per-sample gene abundances in transcripts per million (TPM), covering host and viral genes. Viral ARG gene TPM values are used for sample-level risk.', '宿主和病毒基因在各样本中的 TPM 丰度矩阵；其中病毒 ARG 基因 TPM 用于样本风险计算。'), ('Virous_Scaffold_Count.tsv', 'Per-sample mapped-read counts for viral scaffolds, with scaffolds as rows and samples as columns.', '病毒 Scaffold 在各样本中的 Reads 计数矩阵，行代表 Scaffold，列代表样本。'), ('Virous_Scaffold_TPM.tsv', "Per-sample viral scaffold abundances in TPM. The viral-level risk model uses each scaffold's TPM summed across all samples.", '病毒 Scaffold 在各样本中的 TPM 丰度矩阵；病毒风险使用同一 Scaffold 跨全部样本的 TPM 总和。'))))
REPORT_FILE_GUIDE.append(('Risk assessment · risk', '风险评估 · risk', (('ARG_Nearby_Hallmarks.tsv', 'Host ARG–hallmark pairs within 5 kb, with positions and distances. This audit table includes overlapping and MGE-excluded pairs; not every row contributes to M1.', '宿主 ARG 上下游 5 kb 范围内的 ARG–Hallmark 配对及其位置、距离；包含重叠和被 MGE 规则排除的配对，并非每条记录都计入 M1。'), ('ARG_Risk_Scores.tsv', 'Positive risk scores for ARG Type–Subtype combinations, including M1, M2, M, C1, C2, C, H1, H2, H, total RS and risk level (R1–R3).', 'ARG Type–Subtype 的正风险评分结果，包含 M1、M2、M、C1、C2、C、H1、H2、H、综合 RS 及风险等级（R1–R3）。'), ('Sample_Risk_Scores.tsv', 'Sample-level abundance-weighted risk: the sum of viral ARG gene TPM multiplied by the corresponding positive ARG risk score.', '样本层面的丰度加权风险：累加各病毒 ARG 基因的 TPM 与其对应正风险评分的乘积。'), ('Viral_Risk_Scores.tsv', 'Viral scaffold-level risk, including scaffold abundance summed across samples, the sum of its scored ARG contributions and their abundance-weighted risk score.', '病毒 Scaffold 层面的风险：包括跨样本累计丰度、所携带有效 ARG 风险评分之和，以及二者相乘得到的丰度加权风险。'))))

REPORT_METHODS = {}
REPORT_METHODS['en'] = (('M1', 'Proximity of host MAG ARGs to viral hallmark genes within 5 kb, excluding overlapping pairs and ARGs with a nearer non-phage MGE. Normalization uses the maximum raw non-overlapping pair count across host Type–Subtype combinations.'), ('M2', 'Viral ARG count / (viral + non-plasmid host-chromosomal ARG count); M2 is set to zero if the Type–Subtype is absent from host chromosomes. This shared-subtype condition is an additional design rule.'), ('C and H', 'C is the precomputed clinical importance score (C1 + C2); H is phylogenetic pathogen relevance (H1) plus cross-host distinct VFID diversity (H2).'), ('RS', 'RS = M × C × H. Only positively scored Type–Subtype combinations appear in the ARG risk table; sample and viral risks use annotations with a positive RS.'), ('Viral-scaffold abundance', 'Summed scaffold TPM across all samples. Viral-scaffold risk is an overall scaffold-level quantity, not a per-sample scaffold risk.'), ('Nearby hallmark table', 'ARG_Nearby_Hallmarks.tsv is an audit table containing potentially overlapping or MGE-excluded pairs; not every row is an effective M1 pair.'))
REPORT_METHODS['zh'] = (('M1', '根据宿主 MAG 中 ARG 与上下游 5 kb 范围内病毒 Hallmark 基因的邻近关系计算；排除重叠配对，以及存在更近非噬菌体 MGE 的 ARG 对应配对。归一化分母为全部宿主 Type–Subtype 中筛选前非重叠配对数量的最大值。'), ('M2', '病毒 ARG 数量除以病毒 ARG 与宿主非质粒染色体 ARG 数量之和；当宿主染色体中没有相同 Type–Subtype 时，M2 设为 0。这是额外规定的共同亚型判定规则。'), ('C 与 H', 'C 为预先计算的临床重要性评分（C1 + C2）；H 为宿主系统发育病原体相关性（H1）与跨宿主不同 VFID 多样性评分（H2）之和。'), ('RS', 'RS = M × C × H。ARG 风险表仅保留具有正风险评分的 Type–Subtype 组合；样本和病毒风险只累计具有有效正 RS 的 ARG 注释。'), ('病毒 Scaffold 丰度', '将同一病毒 Scaffold 在全部样本中的 TPM 求和。因此病毒风险为 Scaffold 总体风险，并非逐样本的病毒 Scaffold 风险。'), ('邻近 Hallmark 结果表', 'ARG_Nearby_Hallmarks.tsv 属于核查表，可能包含重叠或被 MGE 排除的配对，不能将每一行都解释为有效的 M1 配对。'))


def _file_guide_html(lang):
    """Render all sixteen output file descriptions in the selected language."""
    text = REPORT_LANGUAGES[lang]
    parts = [f'<div class="table-scroll"><table class="file-guide"><thead><tr><th>{escape(text["file_name_heading"])}</th><th>{escape(text["file_desc_heading"])}</th></tr></thead><tbody>']
    for category_en, category_zh, rows in REPORT_FILE_GUIDE:
        parts.append(f'<tr class="group-heading"><th colspan="2">{escape(category_en if lang == "en" else category_zh)}</th></tr>')
        for filename, desc_en, desc_zh in rows:
            parts.append(f'<tr><td><a href="{escape(filename, quote=True)}">{escape(filename)}</a></td><td>{escape(desc_en if lang == "en" else desc_zh)}</td></tr>')
    return "".join(parts) + "</tbody></table></div>"


def _method_html(lang):
    """Render the scientific scoring interpretation in the selected language."""
    return '<ul class="method-list">' + "".join(f'<li><strong>{escape(label)}:</strong> {escape(description)}</li>' for label, description in REPORT_METHODS[lang]) + '</ul>'

def _generate_html(arg, sample, viral, type_stats, level_stats, summary, host_stats=None, viral_stats=None, mapped_names=False, lang="en"):
    """Render a standalone English or Chinese report using one HTML template.

    Parameters
    ----------
    arg, sample, viral : pandas.DataFrame
        Validated risk score tables.
    type_stats, level_stats : pandas.DataFrame
        Risk summaries kept in memory.
    summary : dict
        Global descriptive statistics.
    host_stats, viral_stats : pandas.DataFrame or None, optional
        Original-name host and viral summaries.
    mapped_names : bool, optional
        Whether original genome identifiers were restored.
    lang : {"en", "zh"}, optional
        Output language.

    Returns
    -------
    str
        Self-contained report HTML.
    """
    if lang not in REPORT_LANGUAGES:
        raise ValueError(f"Unsupported report language: {lang}")
    t = REPORT_LANGUAGES[lang]
    headers = {}  # Preserve original TSV field names in both report languages.
    top_arg = arg.sort_values("RiskScore", ascending=False)
    top_sample = sample.sort_values("RiskScore", ascending=False)
    top_viral = viral.sort_values("RiskScore", ascending=False)
    generated = datetime.now(timezone.utc).strftime("%Y-%m-%d %H:%M UTC")
    mapping_note = t["mapping_restored"] if mapped_names else t["mapping_unavailable"]
    def metric_card(label, count, description):
        return f'<div class="metric"><div class="metric-label">{escape(label)}</div><div class="metric-count">{escape(_number(count))}</div><div class="metric-desc">{escape(description)}</div></div>'
    cards = "".join([metric_card(t["card_arg"], summary["ARG_TypeSubtype_Combinations"], t["card_arg_desc"]), metric_card(t["card_samples"], summary["Samples"], t["card_samples_desc"]), metric_card(t["card_viral"], summary["Viral_Scaffolds"], t["card_viral_desc"]), metric_card(t["card_high"], summary["R1_ARG_Subtypes"], t["card_high_desc"])])
    genome_sections = ""
    if host_stats is not None:
        genome_sections += f'<section class="section"><h2>{escape(t["host_heading"])}</h2><p class="note">{escape(t["host_note"])}</p>' + _html_table(host_stats, tuple(host_stats.columns), headings=headers, max_rows=TOP_N, empty_label=t["empty"]) + '</section>'
    if viral_stats is not None:
        genome_sections += f'<section class="section"><h2>{escape(t["viral_heading"])}</h2><p class="note">{escape(t["viral_note"])}</p>' + _html_table(viral_stats, tuple(viral_stats.columns), headings=headers, max_rows=TOP_N, empty_label=t["empty"]) + '</section>'
    template_path = Path(__file__).with_name("report.html")
    if not template_path.is_file():
        raise FileNotFoundError(f"HTML report template not found: {template_path}. Keep report.html alongside report.py.")
    template = Template(template_path.read_text(encoding="utf-8"))
    language_links = '<a href="PhaARG_Risk_Report_en.html"' + (' class="active"' if lang == "en" else '') + '>English</a> · <a href="PhaARG_Risk_Report_ch.html"' + (' class="active"' if lang == "zh" else '') + '>中文</a>'
    fragments = {**{key: escape(value) for key, value in t.items()}, "lang": "zh-CN" if lang == "zh" else "en", "generated": escape(generated), "language_links": language_links, "cards": cards, "level_visual": _level_visual(level_stats), "level_table": _html_table(level_stats, ("RiskLevel", "ARG_Subtypes", "Percentage"), {"RiskLevel": "Risk level", "ARG_Subtypes": "Type–Subtype combinations", "Percentage": "Percentage (%)"} if lang == "en" else {}, empty_label=t["empty"]), "sample_bars": _bars(top_sample, "Sample", "RiskScore", maximum=12, empty_label=t["empty"]), "viral_bars": _bars(top_viral, "ContigID", "RiskScore", maximum=12, empty_label=t["empty"]), "arg_table": _html_table(top_arg, ("Type", "Subtype", "M1", "M2", "M", "C", "H1", "H2", "H", "RiskScore", "RiskLevel"), {"RiskScore": "RS", "RiskLevel": "Level"} if lang == "en" else headers, empty_label=t["empty"]), "type_table": _html_table(type_stats, ("Type", "ARG_Subtypes", "R1", "R2", "R3", "Mean_RiskScore", "Max_RiskScore"), {"ARG_Subtypes": "Scored subtypes", "Mean_RiskScore": "Mean RS", "Max_RiskScore": "Max RS"} if lang == "en" else headers, max_rows=100, empty_label=t["empty"]), "sample_table": _html_table(top_sample, ("Sample", "RiskScore"), {"RiskScore": "RS"} if lang == "en" else headers, empty_label=t["empty"]), "viral_table": _html_table(top_viral, ("ContigID", "Abundance", "RiskDegree", "RiskScore"), {"Abundance": "Summed TPM", "RiskDegree": "ARG score sum", "RiskScore": "RS"} if lang == "en" else headers, empty_label=t["empty"]), "genome_sections": genome_sections, "file_guide": _file_guide_html(lang), "method_list": _method_html(lang), "mapping_note": escape(mapping_note)}
    return template.substitute(fragments)


def _remove_legacy_report_files(output_dir):
    """Remove only obsolete report-generated tables and known Organized copies.

    Parameters
    ----------
    output_dir : pathlib.Path
        Report directory containing earlier report outputs.

    Returns
    -------
    None
        Cleans known obsolete files without deleting unrelated user files.
    """
    obsolete = ("VirARG_Risk_Report.html", "VirARG_Risk_Report_ZH.html", "VirARG_Risk_Report_EN.html", "VirARG_Risk_Report_en.html", "VirARG_Risk_Report_ch.html", "Report_Summary.tsv", "Risk_Level_Summary.tsv", "ARG_Type_Summary.tsv", "Top_ARGs.tsv", "Top_Samples.tsv", "Top_Viruses.tsv", "Viral_ARG_Scoring_Coverage.tsv", "Name_Restoration_Summary.tsv", "Host_ID_Mapping.tsv", "Viral_ID_Mapping.tsv", "Host_Genome_Summary.tsv", "Viral_Scaffold_Summary.tsv")
    for filename in obsolete:
        path = output_dir / filename
        if path.is_file() or path.is_symlink():
            path.unlink()
    old = output_dir / "Organized"
    if old.is_dir():
        for stage, filename, _ in RESULT_FILES:
            path = old / stage / filename
            if path.is_file() or path.is_symlink():
                path.unlink()
        for stage in ("01.prepare", "03.annotate", "04.abundance", "05.risk"):
            path = old / stage
            if path.is_dir() and not any(path.iterdir()):
                path.rmdir()
        if not any(old.iterdir()):
            old.rmdir()
        else:
            logger.warning(f"Keeping nonstandard files inside previous Organized directory: {old}")


def run(input_dir, outdir):
    """Restore stage result identifiers and generate bilingual HTML reports.

    Parameters
    ----------
    input_dir : Path
        Workflow root containing 01.prepare mapping files and stage results.
    outdir : Path
        Report directory (normally 06.report).

    Returns
    -------
    None
        Writes restored result TSVs and two HTML reports; no statistical TSV exports.
    """
    root = Path(input_dir).expanduser().resolve()
    output_dir = Path(outdir).expanduser().resolve()
    logger.info(f"Generating PhaARG-Risk report from {root / '05.risk'}")
    organized, host_stats, viral_stats, mapped = _organize_results(root, output_dir)
    arg, sample, viral = _load_results(root)
    if "Viral_Risk_Scores.tsv" in organized:
        restored = _load_table(organized["Viral_Risk_Scores.tsv"], ("ContigID", "Abundance", "RiskDegree", "RiskScore"), ("ContigID",))
        _validate_unique(restored, ("ContigID",), "restored Viral_Risk_Scores.tsv")
        _validate_number(restored, ("Abundance", "RiskDegree", "RiskScore"), "restored Viral_Risk_Scores.tsv")
        viral = restored
    level_stats = _level_summary(arg)
    type_stats = _type_summary(arg)
    level_counts = dict(zip(level_stats["RiskLevel"], level_stats["ARG_Subtypes"]))
    summary = {"ARG_TypeSubtype_Combinations": len(arg), "ARG_Resistance_Types": arg["Type"].nunique(), "R1_ARG_Subtypes": int(level_counts["R1"]), "R2_ARG_Subtypes": int(level_counts["R2"]), "R3_ARG_Subtypes": int(level_counts["R3"]), "Samples": len(sample), "Viral_Scaffolds": len(viral), "Max_ARG_RiskScore": float(arg["RiskScore"].max()) if not arg.empty else 0.0, "Max_Sample_RiskScore": float(sample["RiskScore"].max()) if not sample.empty else 0.0, "Max_Viral_RiskScore": float(viral["RiskScore"].max()) if not viral.empty else 0.0}
    english_html = _generate_html(arg, sample, viral, type_stats, level_stats, summary, host_stats, viral_stats, mapped_names=mapped, lang="en")
    chinese_html = _generate_html(arg, sample, viral, type_stats, level_stats, summary, host_stats, viral_stats, mapped_names=mapped, lang="zh")
    english_path = output_dir / "PhaARG_Risk_Report_en.html"
    chinese_path = output_dir / "PhaARG_Risk_Report_ch.html"
    english_path.write_text(english_html, encoding="utf-8")
    chinese_path.write_text(chinese_html, encoding="utf-8")
    _remove_legacy_report_files(output_dir)
    logger.success(f"PhaARG-Risk bilingual reports created: {english_path} and {chinese_path}")


if __name__ == "__main__":
    raise SystemExit("Use 'PhaARG-Risk report --help' to execute this stage.")
