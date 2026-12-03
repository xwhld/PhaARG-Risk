#!/usr/bin/env python
# -*- coding: utf-8 -*-
# @Author  : Shawe
# @Email   : wei.xu@catas.cn
# @Time    : 2026/11/12
# @Software: PyCharm
from __future__ import annotations
import json
from pathlib import Path
import pandas as pd
from loguru import logger
from .config import DEFAULT_DATABASE, DATABASE_SUBDIRS

def identify_scaffold(input_dir):
    """
    Identify non-plasmid chromosome scaffolds.

    Parameters
    ----------
    input_dir : Path
        Directory containing merged characterization results.

    Returns
    -------
    pandas.DataFrame
        Chromosome scaffolds containing GenomicID and ScaffoldID.
    """
    input_dir = Path(input_dir)

    genomad = pd.read_csv(input_dir / "Host_genomad_merged.tsv", sep="\t")
    mobsuite = pd.read_csv(input_dir / "Host_mobsuite_merged.tsv", sep="\t")
    platon = pd.read_csv(input_dir / "Host_platon_merged.tsv", sep="\t")

    # Select chromosome scaffolds classified by geNomad.
    genomad = genomad.loc[genomad["chromosome_score"] > 0.7, ["GenomicID", "seq_name"]].rename(columns={"seq_name": "ScaffoldID"})

    # Select chromosome scaffolds classified by MOB-suite.
    mobsuite = mobsuite.loc[mobsuite["molecule_type"] == "chromosome", ["sample_id", "contig_id"]].rename(columns={"sample_id": "GenomicID", "contig_id": "ScaffoldID"})
    mobsuite["ScaffoldID"] = mobsuite["ScaffoldID"].str.split().str[0]

    # Combine geNomad and MOB-suite chromosome scaffolds.
    chromosomes = pd.concat([genomad, mobsuite], ignore_index=True).drop_duplicates()

    # Exclude all Platon-identified scaffolds from the combined results.
    platon = platon[["GenomicID", "ID"]].rename(columns={"ID": "ScaffoldID"})
    chromosomes = chromosomes[~pd.MultiIndex.from_frame(chromosomes).isin(pd.MultiIndex.from_frame(platon))]

    return chromosomes.sort_values(["GenomicID", "ScaffoldID"]).reset_index(drop=True)


def calculate_mobility(input_dir, scaffolds, outdir=None):
    """
    Calculate ARG mobility scores after filtering nearby non-phage MGEs.

    Parameters
    ----------
    input_dir : Path
        Directory containing ARG, hallmark and MGE annotations.
    scaffolds : pandas.DataFrame
        Non-plasmid chromosomal scaffolds returned by identify_scaffold().
    outdir : Path or None, optional
        Output directory for nearby Hallmark annotations; defaults to input_dir.

    Returns
    -------
    pandas.DataFrame
        Type- and subtype-level M1, M2 and M scores.
    """
    input_dir = Path(input_dir)

    viral_args = pd.read_csv(input_dir / "Virous_ARGs_Annotation.tsv", sep="\t")
    host_args = pd.read_csv(input_dir / "Host_ARGs_Annotation.tsv", sep="\t")
    host_hallmark = pd.read_csv(input_dir / "Host_Hallmark_Annotation.tsv", sep="\t")
    host_mge = pd.read_csv(input_dir / "Host_MGE_Annotation.tsv", sep="\t")

    # Collect the best viral hallmark annotation for each host gene.
    viral_hallmark = host_hallmark[host_hallmark["category"] == "viral"].sort_values("score", ascending=False).drop_duplicates(["GenomicID", "ScaffoldID", "GeneID"])
    hallmark_dict = {key: list(group[["GeneID", "Start", "End", "hmm", "desc", "score", "evalue"]].itertuples(index=False, name=None)) for key, group in viral_hallmark.groupby(["GenomicID", "ScaffoldID"])}

    # Retain non-phage MGEs and exclude genes identified as viral hallmarks.
    host_mge = host_mge[host_mge["Major mobileOG Category"].fillna("").str.strip().str.casefold() != "phage"]
    hallmark_keys = pd.MultiIndex.from_frame(viral_hallmark[["GenomicID", "ScaffoldID", "GeneID"]])
    mge_keys = pd.MultiIndex.from_frame(host_mge[["GenomicID", "ScaffoldID", "GeneID"]])
    host_mge = host_mge[~mge_keys.isin(hallmark_keys)]
    mge_dict = {key: list(group.drop_duplicates("GeneID")[["GeneID", "Start", "End"]].itertuples(index=False, name=None)) for key, group in host_mge.groupby(["GenomicID", "ScaffoldID"])}

    # Identify nearby viral hallmarks and filter ARGs closer to non-phage MGEs.
    results = []
    valid_pairs = []
    excluded = 0

    for arg in host_args.itertuples(index=False):
        key = (arg.GenomicID, arg.ScaffoldID)
        nearby = []
        hallmark_distances = []

        for gene, start, end, hmm, desc, score, evalue in hallmark_dict.get(key, []):
            if end < arg.Start:
                position = "upstream"
                distance = arg.Start - end
            elif start > arg.End:
                position = "downstream"
                distance = start - arg.End
            else:
                position = "overlap"
                distance = 0

            if distance <= 5000:
                nearby.append({"GenomicID": arg.GenomicID, "ScaffoldID": arg.ScaffoldID, "Type": arg.Type, "Subtype": arg.Subtype, "ARG_GeneID": arg.GeneID, "ARG_Start": arg.Start, "ARG_End": arg.End, "Hallmark_GeneID": gene, "Hallmark_Start": start, "Hallmark_End": end, "hmm": hmm, "desc": desc, "score": score, "evalue": evalue, "relative_position": position, "distance": distance})
                if position != "overlap":
                    hallmark_distances.append(distance)

        results.extend(nearby)

        # Compare distances to the nearest non-phage MGE and viral hallmark.
        mge_distances = [max(0, start - arg.End, arg.Start - end) for gene, start, end in mge_dict.get(key, []) if gene != arg.GeneID]
        mge_distances = [distance for distance in mge_distances if distance <= 5000]

        if hallmark_distances:
            if mge_distances and min(mge_distances) < min(hallmark_distances):
                excluded += 1
            else:
                valid_pairs.extend(row for row in nearby if row["relative_position"] != "overlap")

    # Export nearby hallmark annotations, including overlaps and excluded pairs.
    annotations = pd.DataFrame(results, columns=["GenomicID", "ScaffoldID", "Type", "Subtype", "ARG_GeneID", "ARG_Start", "ARG_End", "Hallmark_GeneID", "Hallmark_Start", "Hallmark_End", "hmm", "desc", "score", "evalue", "relative_position", "distance"])
    annotations = annotations.sort_values(["GenomicID", "ScaffoldID", "ARG_Start", "distance"])
    output_dir = Path(outdir) if outdir is not None else input_dir
    output_dir.mkdir(parents=True, exist_ok=True)
    annotations.to_csv(output_dir / "ARG_Nearby_Hallmarks.tsv", sep="\t", index=False)

    # Count all non-overlapping pairs across host ARG types and subtypes.
    all_host_pairs = annotations[annotations["relative_position"] != "overlap"].groupby(["Type", "Subtype"]).size()
    hallmark_max = all_host_pairs.max() if not all_host_pairs.empty else 0

    # Count valid pairs after non-phage MGE filtering.
    hallmark_count = pd.DataFrame(valid_pairs, columns=["Type", "Subtype"]).groupby(["Type", "Subtype"]).size().reset_index(name="Hallmark_Count")

    # Construct type- and subtype-level mobility results.
    mobility = viral_args.groupby(["Type", "Subtype"]).size().reset_index(name="V_Count")
    mobility = mobility.merge(hallmark_count, on=["Type", "Subtype"], how="left")
    mobility["Hallmark_Count"] = mobility["Hallmark_Count"].fillna(0).astype(int)

    # Normalize M1 against the maximum pair count across all host ARGs.
    mobility["M1"] = (mobility["Hallmark_Count"] / hallmark_max).round(3) if hallmark_max else 0.0

    # Calculate M2 using viral ARGs and non-plasmid chromosomal ARGs.
    host_args = host_args.merge(scaffolds, on=["GenomicID", "ScaffoldID"], how="inner")
    host_count = host_args.groupby(["Type", "Subtype"]).size().reset_index(name="Host_Count")
    mobility = mobility.merge(host_count, on=["Type", "Subtype"], how="left")
    mobility["Host_Count"] = mobility["Host_Count"].fillna(0).astype(int)
    # Compute M2 only when the same Type-Subtype occurs on host chromosomes.
    # This shared-subtype rule is an additional user requirement beyond V/(V+CHR).
    mobility["M2"] = (
        mobility["V_Count"] / (mobility["V_Count"] + mobility["Host_Count"])
    ).where(mobility["Host_Count"] > 0, 0.0)

    # Calculate final mobility scores.
    mobility["M"] = mobility["M1"] + mobility["M2"]

    logger.success(f"Mobility assessment completed: {len(mobility)} ARG type-subtype combinations; {excluded} ARGs excluded from M1; {len(annotations)} nearby hallmark annotations exported.")
    return mobility[["Type", "Subtype", "M1", "M2", "M"]]


def calculate_clinical(input_dir):
    """
    Calculate clinical significance of viral and host ARG types and subtypes.

    Parameters
    ----------
    input_dir : Path
        Directory containing viral and host ARG annotations.

    Returns
    -------
    pandas.DataFrame
        Type- and subtype-level C1, C2 and C scores.
    """
    input_dir = Path(input_dir)

    viral_args = pd.read_csv(input_dir / "Virous_ARGs_Annotation.tsv", sep="\t")[["Type", "Subtype", "C1", "C2", "C"]].drop_duplicates(["Type", "Subtype"])
    host_args = pd.read_csv(input_dir / "Host_ARGs_Annotation.tsv", sep="\t")[["Type", "Subtype", "C1", "C2", "C"]].drop_duplicates(["Type", "Subtype"])

    # Combine viral and host ARGs, prioritizing viral annotations.
    clinical = pd.concat([viral_args, host_args], ignore_index=True).drop_duplicates(["Type", "Subtype"])
    return clinical


def host_pathogenicity(input_dir, pathogen_info=None, distance_matrix=None):
    """
    Calculate host pathogenicity scores for ARG types and subtypes.

    Parameters
    ----------
    input_dir : Path
        Directory containing host ARG and VFDB annotation tables.
    pathogen_info : Path or None, optional
        Pathogen_Info.tsv path; defaults to input_dir / Pathogen_Info.tsv.
    distance_matrix : Path or None, optional
        GTDBtk_Distance_Matrix.tsv path; defaults to input_dir.

    Returns
    -------
    pandas.DataFrame
        Type- and subtype-level H1, H2 and H scores.
    """
    input_dir = Path(input_dir)

    host_args = pd.read_csv(input_dir / "Host_ARGs_Annotation.tsv", sep="\t")
    vfdb = pd.read_csv(input_dir / "Host_VFDB_Annotation.tsv", sep="\t")
    pathogen_file = Path(pathogen_info) if pathogen_info is not None else input_dir / "Pathogen_Info.tsv"
    matrix_file = Path(distance_matrix) if distance_matrix is not None else input_dir / "GTDBtk_Distance_Matrix.tsv"
    pathogen = pd.read_csv(pathogen_file, sep="\t")
    distances = pd.read_csv(matrix_file, sep="\t", index_col=0)
    logger.info(f"Reference pathogen genomes loaded: {len(pathogen)}.")

    # Match reference pathogens using DbNames.
    pathogen["DbNames"] = pathogen["DbNames"].str.strip()
    if pathogen["DbNames"].isna().any() or pathogen["DbNames"].duplicated().any():
        raise ValueError("Pathogen_Info.tsv contains missing or duplicated DbNames.")

    pathogen = pathogen.set_index("DbNames")["Deaths"].astype(float)
    if pathogen.isna().any() or (pathogen <= 0).any() or pathogen.isin([float("inf"), -float("inf")]).any():
        raise ValueError("Reference pathogen death burdens must be finite and greater than zero.")

    distances.index = distances.index.str.strip()
    distances.columns = distances.columns.str.strip()

    # Identify distinct host genomes carrying each ARG type and subtype.
    hosts = host_args[["Type", "Subtype", "GenomicID"]].drop_duplicates()

    # Check reference pathogen and host genome identifiers.
    missing = pathogen.index.difference(distances.columns)
    if len(missing):
        raise ValueError(f"Missing reference pathogen DbNames in GTDB-Tk distance matrix: {missing.tolist()}")

    missing = pd.Index(hosts["GenomicID"].unique()).difference(distances.index)
    if len(missing):
        raise ValueError(f"Missing host genomes in GTDB-Tk distance matrix: {missing.tolist()}")

    # Calculate mortality-weighted phylogenetic relevance (H1).
    host_distances = distances.loc[hosts["GenomicID"].unique(), pathogen.index].apply(pd.to_numeric, errors="coerce")
    if host_distances.isna().any().any() or (host_distances < 0).any().any() or host_distances.isin([float("inf"), -float("inf")]).any().any():
        raise ValueError("GTDB-Tk host-to-pathogen distances contain missing, invalid or negative values.")

    weighted = host_distances.div(pathogen, axis=1)
    distance_sums = weighted.sum(axis=1)
    if (distance_sums <= 0).any():
        raise ValueError("Mortality-weighted phylogenetic distance sums must be greater than zero.")
    relevance = 1 / distance_sums
    hosts["H1"] = hosts["GenomicID"].map(relevance / relevance.max())

    # Average H1 across distinct host genomes for each ARG type and subtype.
    pathogenicity = hosts.groupby(["Type", "Subtype"], as_index=False)["H1"].mean()

    # Count distinct virulence factors across all hosts carrying each ARG type and subtype.
    host_vfs = hosts.merge(vfdb[["GenomicID", "VFID"]].dropna().drop_duplicates(), on="GenomicID", how="inner")
    h2 = host_vfs.groupby(["Type", "Subtype"], as_index=False)["VFID"].nunique().rename(columns={"VFID": "VFs"})

    # Normalize H2 against the maximum VF diversity across all host ARG types and subtypes.
    h2["H2"] = h2["VFs"] / h2["VFs"].max() if not h2.empty and h2["VFs"].max() else 0.0

    # Combine H1 and H2 scores.
    pathogenicity = pathogenicity.merge(h2[["Type", "Subtype", "H2"]], on=["Type", "Subtype"], how="left")
    pathogenicity["H2"] = pathogenicity["H2"].fillna(0.0)
    pathogenicity["H"] = pathogenicity["H1"] + pathogenicity["H2"]

    logger.success(f"Host pathogenicity assessment completed: {len(pathogenicity)} ARG type-subtype combinations.")
    return pathogenicity[["Type", "Subtype", "H1", "H2", "H"]]


def calculate_risk(input_dir, mobility, clinical, pathogenicity, abundance_dir=None, outdir=None):
    """
    Calculate and export ARG, sample and viral risk scores.

    Parameters
    ----------
    input_dir : Path
        Directory containing viral ARG annotations and TPM matrices.
    mobility : pandas.DataFrame
        Type- and subtype-level M1, M2 and M scores.
    clinical : pandas.DataFrame
        Type- and subtype-level C1, C2 and C scores.
    pathogenicity : pandas.DataFrame
        Type- and subtype-level H1, H2 and H scores.
    abundance_dir : Path or None, optional
        Abundance-stage output directory; defaults to input_dir.
    outdir : Path or None, optional
        Risk result directory; defaults to input_dir.
    """
    input_dir = Path(input_dir)
    abundance_dir = Path(abundance_dir) if abundance_dir is not None else input_dir
    output_dir = Path(outdir) if outdir is not None else input_dir
    output_dir.mkdir(parents=True, exist_ok=True)

    # Calculate integrated ARG risk scores.
    risk = mobility.merge(clinical, on=["Type", "Subtype"], how="left", validate="one_to_one")
    risk = risk.merge(pathogenicity, on=["Type", "Subtype"], how="left", validate="one_to_one")
    risk["RiskScore"] = risk["M"] * risk["C"] * risk["H"]
    # Retain only ARG combinations with positive, fully defined risk scores.
    risk = risk.loc[risk["RiskScore"].notna() & (risk["RiskScore"] > 0)].copy()
    risk["RiskLevel"] = pd.cut(risk["RiskScore"], bins=[0, 0.2, 1, float("inf")], labels=["R3", "R2", "R1"], right=False)
    risk = risk[["Type", "Subtype", "M1", "M2", "M", "C1", "C2", "C", "H1", "H2", "H", "RiskScore", "RiskLevel"]]
    risk = risk.sort_values("RiskScore", ascending=False)
    risk.to_csv(output_dir / "ARG_Risk_Scores.tsv", sep="\t", index=False)

    # Match viral ARG annotations with risk scores.
    viral_args = pd.read_csv(input_dir / "Virous_ARGs_Annotation.tsv", sep="\t", dtype={"GeneID": str, "ScaffoldID": str})
    viral_args = viral_args[["GeneID", "ScaffoldID", "Type", "Subtype"]].drop_duplicates()
    # Use only annotated viral ARG genes with a valid subtype risk score.
    annotated_count = len(viral_args)
    viral_args = viral_args.merge(risk[["Type", "Subtype", "RiskScore"]], on=["Type", "Subtype"], how="inner", validate="many_to_one")
    logger.info(f"Viral ARG annotations retained for risk scoring: {len(viral_args)}/{annotated_count}.")

    # Read gene and viral scaffold abundance matrices.
    gene_tpm = pd.read_csv(abundance_dir / "ToTal_Genes_TPM.tsv", sep="\t", index_col="GeneID")
    viral_tpm = pd.read_csv(abundance_dir / "Virous_Scaffold_TPM.tsv", sep="\t", index_col="ScaffoldID")
    gene_tpm.index = gene_tpm.index.astype(str)
    viral_tpm.index = viral_tpm.index.astype(str)
    if gene_tpm.index.has_duplicates or viral_tpm.index.has_duplicates:
        raise ValueError("GeneID and ScaffoldID must be unique within their TPM matrices.")

    # Calculate sample risk from only the ARG genes with a valid risk score.
    gene_scores = viral_args.groupby("GeneID")["RiskScore"].sum()
    missing_genes = gene_scores.index.difference(gene_tpm.index)
    if len(missing_genes):
        raise ValueError(f"Viral ARG GeneIDs missing from ToTal_Genes_TPM.tsv: {missing_genes.tolist()[:10]}")

    arg_tpm = gene_tpm.loc[gene_scores.index]
    sample_scores = arg_tpm.mul(gene_scores, axis=0).sum(axis=0)
    sample_risk = sample_scores.rename_axis("Sample").reset_index(name="RiskScore")
    sample_risk = sample_risk.sort_values("RiskScore", ascending=False)
    sample_risk.to_csv(output_dir / "Sample_Risk_Scores.tsv", sep="\t", index=False)

    # Calculate the sum of valid ARG risk scores carried by each viral scaffold.
    scaffold_scores = viral_args.groupby("ScaffoldID")["RiskScore"].sum()
    missing_scaffolds = scaffold_scores.index.difference(viral_tpm.index)
    if len(missing_scaffolds):
        raise ValueError(f"Viral ScaffoldIDs missing from Virous_Scaffold_TPM.tsv: {missing_scaffolds.tolist()[:10]}")

    # Calculate total viral scaffold abundance across all samples.
    scaffold_abundance = viral_tpm.loc[scaffold_scores.index].sum(axis=1)

    # Calculate viral risk scores.
    viral_risk = pd.DataFrame({"ContigID": scaffold_scores.index, "Abundance": scaffold_abundance.values, "RiskDegree": scaffold_scores.values})
    viral_risk["RiskScore"] = viral_risk["Abundance"] * viral_risk["RiskDegree"]
    viral_risk = viral_risk.dropna(subset=["RiskScore"]).sort_values("RiskScore", ascending=False)
    viral_risk.to_csv(output_dir / "Viral_Risk_Scores.tsv", sep="\t", index=False)

    logger.success(f"Risk assessment completed: {len(risk)} ARG type-subtype combinations, {len(sample_risk)} samples and {len(viral_risk)} viral scaffolds.")


def _locate_pathogen_info(root, risk_config=None):
    """Locate Pathogen_Info.tsv or read its path from an optional JSON config.

    Parameters
    ----------
    root : Path
        Workflow output root containing numbered stages.
    risk_config : Path or None, optional
        JSON file containing a ``pathogen_info`` path; relative paths use the
        JSON file's parent directory. A Pathogen_Info.tsv can also be supplied
        directly as risk_config.

    Returns
    -------
    Path
        Existing pathogen information table.
    """
    root = Path(root)

    if risk_config is not None:
        config_file = Path(risk_config).expanduser().resolve()
        if not config_file.is_file():
            raise FileNotFoundError(f"Risk configuration file not found: {config_file}")
        if config_file.suffix.lower() == ".tsv":
            return config_file
        if config_file.suffix.lower() != ".json":
            raise ValueError("risk_config must be a JSON file or a Pathogen_Info.tsv file.")
        with config_file.open(encoding="utf-8") as handle:
            settings = json.load(handle)
        if not isinstance(settings, dict) or not settings.get("pathogen_info"):
            raise ValueError("Risk JSON config must contain a nonempty 'pathogen_info' path.")
        table = Path(settings["pathogen_info"]).expanduser()
        if not table.is_absolute():
            table = config_file.parent / table
        table = table.resolve()
        if not table.is_file():
            raise FileNotFoundError(f"Configured Pathogen_Info.tsv not found: {table}")
        return table

    candidates = [
        root / "Pathogen_Info.tsv",
        root / "02.characterize" / "Pathogen_Info.tsv",
        DEFAULT_DATABASE / DATABASE_SUBDIRS["pathogens"] / "Pathogen_Info.tsv",
        DEFAULT_DATABASE / "Pathogen_Info.tsv",
    ]
    for table in candidates:
        if table.is_file():
            return table
    locations = "\n".join(f"  - {path}" for path in candidates)
    raise FileNotFoundError(
        "Could not locate Pathogen_Info.tsv. Checked:\n"
        f"{locations}\n"
        "Supply --risk-config as a Pathogen_Info.tsv or JSON file pointing to it."
    )


def run(input_dir, outdir, host_associations=None, risk_config=None):
    """Execute the VirARG-Risk risk stage using outputs of preceding stages.

    Parameters
    ----------
    input_dir : Path
        Workflow root containing 02.characterize, 03.annotate and 04.abundance.
    outdir : Path
        Output directory (normally 05.risk).
    host_associations : Path or None, optional
        Accepted for pipeline CLI compatibility; the confirmed M/C/H model
        groups ARGs by Type and Subtype without association-level weighting.
    risk_config : Path or None, optional
        Optional Pathogen_Info.tsv file or JSON with a pathogen_info path.

    Returns
    -------
    None
        Writes ARG, sample and viral risk TSVs and nearby Hallmark annotations.
    """
    root = Path(input_dir).expanduser().resolve()
    output_dir = Path(outdir).expanduser().resolve()
    characterization_dir = root / "02.characterize"
    annotation_dir = root / "03.annotate"
    abundance_dir = root / "04.abundance"
    matrix_file = characterization_dir / "GTDBtk_Distance_Matrix.tsv"
    pathogen_file = _locate_pathogen_info(root, risk_config)

    required = [
        characterization_dir / "Host_genomad_merged.tsv",
        characterization_dir / "Host_mobsuite_merged.tsv",
        characterization_dir / "Host_platon_merged.tsv",
        matrix_file,
        *[annotation_dir / name for name in (
            "Host_ARGs_Annotation.tsv", "Virous_ARGs_Annotation.tsv",
            "Host_Hallmark_Annotation.tsv", "Host_MGE_Annotation.tsv",
            "Host_VFDB_Annotation.tsv",
        )],
        abundance_dir / "ToTal_Genes_TPM.tsv",
        abundance_dir / "Virous_Scaffold_TPM.tsv",
        pathogen_file,
    ]
    missing = [str(path) for path in required if not path.is_file()]
    if missing:
        raise FileNotFoundError("Missing risk-stage input files:\n" + "\n".join(missing))

    output_dir.mkdir(parents=True, exist_ok=True)
    logger.info(f"Starting ARG risk assessment: {root}")
    logger.info(f"Using reference pathogen information: {pathogen_file}")
    if host_associations is not None:
        logger.debug("host_associations is accepted but not used in the confirmed Type–Subtype risk formulas.")

    scaffolds = identify_scaffold(characterization_dir)
    mobility = calculate_mobility(annotation_dir, scaffolds, outdir=output_dir)
    clinical = calculate_clinical(annotation_dir)
    pathogenicity = host_pathogenicity(annotation_dir, pathogen_info=pathogen_file, distance_matrix=matrix_file)
    calculate_risk(annotation_dir, mobility, clinical, pathogenicity, abundance_dir=abundance_dir, outdir=output_dir)
    logger.success(f"Risk stage completed: {output_dir}")


if __name__ == "__main__":
    raise SystemExit("Use 'VirARG-Risk risk --help' to execute this stage.")
