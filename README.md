# PhaARG-Risk

![Version](https://img.shields.io/badge/version-0.1.0-blue) ![Python](https://img.shields.io/badge/Python-3.12-blue) ![Platform](https://img.shields.io/badge/platform-Linux-green) ![License](https://img.shields.io/badge/license-Non--Commercial-orange) [![Zenodo DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.24788240.svg)](https://doi.org/10.5281/zenodo.24788240)

**PhaARG-Risk** is a bioinformatics toolkit for the identification, multidimensional risk assessment, and prioritization of virus-borne antibiotic resistance genes (ARGs) in metagenomic datasets.

## Contents

- [Overview](#overview)
- [Risk assessment framework](#risk-assessment-framework)
- [Analytical workflow](#analytical-workflow)
- [Installation](#installation)
- [Reference database](#reference-database)
- [Command-line interface](#command-line-interface)
- [Citation](#citation)
- [License](#license)

## Overview

PhaARG-Risk integrates viral and bacterial genomic features, functional annotations, clinical information, and metagenomic abundance profiles to evaluate the potential risks associated with virus-borne ARGs. The framework extends the multidimensional resistome risk assessment approach described by [Li et al. (2025)](https://doi.org/10.1126/sciadv.adt8073) to the context of virus-mediated ARG dissemination.

Given viral scaffolds, predicted bacterial host metagenome-assembled genomes (MAGs), and quality-controlled paired-end sequencing reads, PhaARG-Risk performs an integrated analysis and generates risk scores at the ARG subtype, environmental sample, and viral scaffold levels.

### Key features

- **Multidimensional risk assessment:** integrates virus-mediated ARG mobility, clinical significance, and host pathogenic relevance.
- **Curated ARG reference database:** integrates CARD and SARG annotations with clinical significance scores, covering 715 ARG subtypes across 24 resistance categories and 8,490 unique reference GeneIDs.
- **Genomic-context analysis:** identifies ARG–viral hallmark gene associations while accounting for nearby non-phage mobile genetic elements (MGEs).
- **Host characterization:** combines chromosome-like scaffold identification, mortality-weighted phylogenetic distances to reference pathogens, and virulence factor annotations.
- **Abundance-weighted risk prioritization:** integrates ARG gene and viral scaffold abundance to estimate risk burdens across samples and prioritize ARG-carrying viral scaffolds.
- **Modular workflow:** supports end-to-end analysis and independent execution of individual modules, with standardized tabular outputs and bilingual HTML reports.

## Risk assessment framework

PhaARG-Risk evaluates each ARG type–subtype combination using three dimensions, each comprising two indicators:

| Dimension | Indicator | Description |
| --- | --- | --- |
| Virus-mediated ARG mobility (M) | M1 | Normalized frequency of non-overlapping ARG–viral hallmark gene pairs within 5 kb on host scaffolds, after filtering pairs associated with closer non-phage MGEs. |
| | M2 | Relative occurrence of an ARG subtype in viral sequences and non-plasmid, chromosome-like host sequences. |
| Clinical significance (C) | C1 | Clinical importance of the associated antimicrobial classes. |
| | C2 | Relative clinical consumption of the associated antimicrobial classes. |
| Host pathogenic relevance (H) | H1 | Mortality-weighted phylogenetic relatedness of ARG-associated host MAGs to reference bacterial pathogens. |
| | H2 | Normalized diversity of distinct virulence factors across ARG-associated host MAGs. |

The two indicators within each dimension are summed:

$$
M_i = M_{1i} + M_{2i}, \qquad C_i = C_{1i} + C_{2i}, \qquad H_i = H_{1i} + H_{2i}
$$

The composite risk score is calculated as:

$$
RS_i = M_i \times C_i \times H_i
$$

ARG type–subtype combinations with positive risk scores are classified into three risk-priority categories:

| Risk category | Risk priority | Score range |
| --- | --- | --- |
| R1 | High | RS ≥ 1 |
| R2 | Intermediate | 0.2 ≤ RS < 1 |
| R3 | Low | 0 < RS < 0.2 |

The composite scores are subsequently combined with transcripts per million (TPM)-normalized gene and viral scaffold abundance to quantify sample-level and viral scaffold-level risk.

**Interpretation:** The scores represent potential risk and relative prioritization rather than experimentally measured transfer rates, infectivity, or disease probabilities. Dataset-dependent normalization should be considered when comparing scores from independent analyses.

### Implementation notes (v0.1.0)

The following details describe the implementation used in v0.1.0.

**M2 special case.** Let $V_i$ denote the number of detections of ARG subtype $i$ in viral sequences, and let $CHR_i$ denote its number of detections in retained non-plasmid, chromosome-like host scaffolds. M2 is calculated as:

$$
M_{2i} =
\begin{cases}
\dfrac{V_i}{V_i + CHR_i}, & CHR_i > 0,\\
0, & CHR_i = 0.
\end{cases}
$$

Thus, M2 is assigned a value of zero when the corresponding ARG type–subtype combination is absent from the retained host chromosome-like sequences.

**Host pathogenic relevance.** H1 and H2 are calculated from the supplied host MAGs carrying the corresponding ARG type–subtype combination. The current scoring implementation does not use explicit virus–host pair assignments for these H-score calculations.

**Sample-level risk.** For sample $k$, the risk contribution of each viral ARG-encoding gene is calculated from its TPM-normalized abundance and the sum of the composite risk scores for its retained ARG annotations:

$$
SRB_k =
\sum_{g \in G_{\mathrm{ARG}}}
TPM_{gk}
\left(
\sum_{a \in A_g} RS_{s(a)}
\right).
$$

Here, $G_{\mathrm{ARG}}$ is the set of viral ARG-encoding genes with at least one valid retained risk annotation; $TPM_{gk}$ is the abundance of gene $g$ in sample $k$; $A_g$ is the set of retained ARG type–subtype annotations assigned to gene $g$; and $RS_{s(a)}$ is the composite risk score of the subtype associated with annotation $a$. When a gene has multiple retained ARG annotations, their subtype risk scores are summed before multiplication by the gene TPM.

**Viral scaffold-level risk.** For viral scaffold $j$, the implementation sums its TPM-normalized abundance across all analyzed samples and weights this cumulative abundance by the sum of the risk scores for its retained gene-level ARG annotations:

$$
VRS_j =
\left(\sum_{k=1}^{K} A_{jk}\right)
\left(
\sum_{g \in G_j}
\sum_{a \in A_g} RS_{s(a)}
\right).
$$

Here, $A_{jk}$ is the TPM-normalized abundance of viral scaffold $j$ in sample $k$; $K$ is the number of analyzed samples; $G_j$ is the set of retained viral ARG-encoding genes on scaffold $j$; and $A_g$ is the set of retained ARG annotations assigned to gene $g$. Each retained gene-level annotation contributes to the scaffold-level risk sum. Viral scaffolds are ranked by descending $VRS_j$.

## Analytical workflow

PhaARG-Risk consists of six analytical modules coordinated through a unified command-line interface (CLI).

| Module | Description | Main tools |
| --- | --- | --- |
| prepare | Standardize sequence identifiers, predict coding sequences (CDSs), and extract genomic coordinates. | Pyrodigal, Pyrodigal-gv |
| characterize | Identify non-plasmid, chromosome-like host scaffolds and calculate host-to-pathogen phylogenetic distances. | geNomad, MOB-suite, Platon, GTDB-Tk, DendroPy |
| annotate | Annotate ARGs, viral hallmark genes, virulence factors, and non-phage MGEs. | DIAMOND, PyHMMER |
| abundance | Quantify viral scaffold and CDS abundance across paired-end read samples. | BWA-MEM2, SAMtools, CoverM, Kallisto |
| risk | Calculate multidimensional ARG risk scores and abundance-weighted sample and viral scaffold risks. | PhaARG-Risk |
| report | Consolidate results, restore sequence identifiers, and generate English and Chinese HTML reports. | PhaARG-Risk |

## Installation

PhaARG-Risk uses a main Conda environment and four isolated Conda environments to reduce dependency conflicts among external bioinformatics tools.

### Prerequisites

- A Linux environment with Bash.
- Conda (e.g., [Miniconda](https://www.anaconda.com/docs/getting-started/miniconda/main) or [Miniforge](https://github.com/conda-forge/miniforge)).
- Python 3.12 (installed automatically through the main environment configuration).
- Sufficient storage for the software environments and reference databases.

Clone the repository and enter its root directory before running the installation commands:

```bash
git clone https://github.com/xwhld/PhaARG-Risk.git
cd PhaARG-Risk
```

### Step 1. Create the main environment

Create and activate the `PhaARG-Risk` Conda environment using the provided [environment.yml](environment.yml):

```bash
conda env create -y -f environment.yml
conda activate PhaARG-Risk
```

The main environment includes Python 3.12, the Python packages required by PhaARG-Risk, and the command-line bioinformatics tools listed below.

**Bioinformatics-related Python packages**

| Package | Version | Role in PhaARG-Risk |
| --- | --- | --- |
| biopython | 1.88 | Parses and writes FASTA files and handles biological sequence records. |
| dendropy | 5.0.13 | Reads phylogenetic trees and calculates phylogenetic distances. |
| pyrodigal | 3.7.1 | Predicts coding sequences (CDSs) in host MAG sequences. |
| pyrodigal-gv | 0.3.2 | Predicts coding sequences (CDSs) in viral sequences. |
| pyhmmer | 0.12.3 | Performs HMM-based searches against CheckV profiles during annotation. |

**Command-line bioinformatics tools**

| Tool | Version | Role in PhaARG-Risk |
| --- | --- | --- |
| DIAMOND | 2.2.8 | Performs protein sequence similarity searches for ARG, virulence factor, and mobile genetic element annotation. |
| BWA-MEM2 | 2.3 | Aligns paired-end metagenomic reads to viral scaffold sequences. |
| SAMtools | 1.24 | Converts, filters, sorts, and indexes read-alignment files (BAM) for downstream abundance estimation. |
| CoverM | 0.8.0 | Calculates viral scaffold-level read counts and TPM-normalized abundance from BAM alignments. |
| Kallisto | 0.52.0 | Quantifies host and viral coding-sequence abundance from paired-end reads, reporting estimated counts and TPM. |

### Step 2. Install PhaARG-Risk

With the main environment activated, install PhaARG-Risk from the repository root:

```bash
pip install .
```

Verify that the command-line entry point is available:

```bash
PhaARG-Risk --version
PhaARG-Risk --help
```

### Step 3. Set up isolated environments

PhaARG-Risk provides two methods for setting up the four isolated Conda environments: automatic installation and manual installation.

#### Method 1. Automatic installation (Recommended)

Run `setup_envs.py` in the activated `PhaARG-Risk` main environment:

```bash
python setup_envs.py
```

The script automatically creates and configures the following isolated Conda environments:

| Conda environment | Software  | Version |
| ----------------- | --------- | ------- |
| `PhaARG-geNomad`  | geNomad   | 1.13.0  |
| `PhaARG-GTDBTk`   | GTDB-Tk   | 2.8.0   |
| `PhaARG-MOBsuite` | MOB-suite | 3.1.9   |
| `PhaARG-Platon`   | Platon    | 1.8     |

The installation script provides the following features:

- Automatically creates the four isolated environments under the main environment prefix.
- Checks existing environments and skips installation if the required software and executables are available.
- Automatically verifies software versions and executable availability.
- Suppresses routine Conda installation output while displaying installation status and error messages.

**MOB-suite installation:** The script first attempts to install MOB-suite through Conda. If the standard Conda installation fails, the script automatically switches to the alternative method using Conda for dependencies and pip for MOB-suite itself.

#### Method 2. Manual installation

Alternatively, users can create the four environments individually using the following commands.

```bash
ENV_DIR="$CONDA_PREFIX/conda-envs"
conda create -y -p "$ENV_DIR/PhaARG-geNomad" -c conda-forge -c bioconda --strict-channel-priority genomad=1.13.0
conda create -y -p "$ENV_DIR/PhaARG-GTDBTk" -c conda-forge -c bioconda --strict-channel-priority gtdbtk=2.8.0
conda create -y -p "$ENV_DIR/PhaARG-MOBsuite" -c conda-forge -c bioconda --strict-channel-priority mob_suite=3.1.9
conda create -y -p "$ENV_DIR/PhaARG-Platon" -c conda-forge -c bioconda --strict-channel-priority platon=1.8
```

**Note: MOB-suite installation**

When installing MOB-suite directly through Conda, its post-installation process automatically initializes and downloads the MOB-suite database. On servers with slow or restricted network connections, the database download may fail, causing the Conda environment creation to fail.

If the standard Conda installation fails, use the following alternative method. This approach installs MOB-suite dependencies using Conda and the MOB-suite package using pip, avoiding automatic database initialization during installation.

```bash
conda create -y -p "$ENV_DIR/PhaARG-MOBsuite" -c conda-forge -c bioconda --strict-channel-priority --solver libmamba python=3.11 pip "numpy>=1.11.1,<1.23.5" "pandas>=0.22,<=1.5.3" pytables "biopython>=1.8,<2" "pycurl>=7.43.0" "scipy>=1.1.0" "ete3>=3.1.3" six "blast>=2.9.0,<2.16.0" "mash>=2.0" "libsqlite<3.49"
conda run -p "$ENV_DIR/PhaARG-MOBsuite" python -m pip install --no-deps mob-suite==3.1.9
```

#### Environment directory structure

All four isolated environments are installed under the main environment prefix:

```
$CONDA_PREFIX/
└── conda-envs/
    ├── PhaARG-geNomad/
    ├── PhaARG-GTDBTk/
    ├── PhaARG-MOBsuite/
    └── PhaARG-Platon/
```

PhaARG-Risk automatically invokes the external tools from these environments. Users do not need to activate them individually during analysis.

After completing the software installation, proceed to the [Reference database](#reference-database) section to download, verify, extract, and configure the reference databases.

**Note:** The automatic environment setup script installs the isolated software environments but does not download or install the reference database package. Database preparation is performed separately.

## Reference database

The companion **VirARG-Risk Reference Database v1.0** is available from Zenodo:

> **Naming note:** The Zenodo record and archive were originally published under the name **VirARG-Risk Reference Database v1.0**. Their title and filenames are retained unchanged to preserve download, checksum, and citation compatibility.

- **DOI:** [10.5281/zenodo.24788240](https://doi.org/10.5281/zenodo.24788240)
- **Zenodo record:** [VirARG-Risk Reference Database v1.0](https://zenodo.org/records/24788240)
- **Archive:** `VirARG-Risk_DB_v1.0.tar.gz` (approximately 4.41 GB).

### Download and verify

Download both the database archive and its SHA256 checksum file, `VirARG-Risk_DB_v1.0.tar.gz.sha256`, from the Zenodo record. Place the two files in the same directory and verify the archive before extraction:

```bash
sha256sum -c VirARG-Risk_DB_v1.0.tar.gz.sha256
```

The expected result is:

```text
VirARG-Risk_DB_v1.0.tar.gz: OK
```

Do not use the archive if checksum verification fails. Download it again and repeat the check.

### Extract the database

Choose a persistent storage location with sufficient free disk space. For example:

```bash
mkdir -p /data/PhaARG-Risk
tar -xzf VirARG-Risk_DB_v1.0.tar.gz -C /data/PhaARG-Risk
```

After extraction, inspect the directory structure:

```bash
find /data/PhaARG-Risk -maxdepth 2 -type d | sort
```

**Important:** Set the database path to the directory that directly contains the database subdirectories listed below. If the archive creates an additional top-level directory, use that inner directory as the database root.

### Expected database directory structure

PhaARG-Risk uses the following directory names under the database root:

```text
database/
├── ARGs/
│   ├── ARGs_Seq.dmnd
│   └── ARGs_info.tsv
├── Hallmark/
│   ├── checkv_hmms.hmm
│   └── checkv_hmms.tsv
├── VFDB/
│   ├── VFDB_setA_Seq.dmnd
│   └── VFDB_setA_Info.tsv
├── mobileOG/
│   ├── mobileOG_Seq.dmnd
│   └── mobileOG_Info.tsv
├── geNomad/
├── Platon/
├── MOBsuite/
├── GTDB/
└── PathogenDB/
    ├── Pathogen_Info.tsv
    └── pathogen reference genome FASTA files
```

The directory names and key filenames are used by the current PhaARG-Risk implementation. Do not rename these directories or required files. The PathogenDB directory should contain the reference genome FASTA files used by the workflow. The `GTDB/` entry may be a symbolic link to an external GTDB-Tk release directory (for example, `release232`); PhaARG-Risk resolves the link automatically and uses its target as `GTDBTK_DATA_PATH`.

### Configure the database path

The `--database` option specifies the database root directory. We recommend supplying this option explicitly, especially when the database is stored outside the software installation directory.

For example:

```bash
DATABASE_ROOT="/data/PhaARG-Risk/database_root"
```

Use the actual directory that directly contains `ARGs/`, `Hallmark/`, `VFDB/`, `mobileOG/`, `geNomad/`, `Platon/`, `MOBsuite/`, `GTDB/`, and `PathogenDB/`. If GTDB-Tk is installed in an external release directory, create `GTDB/` as a symbolic link to that release, for example:

```bash
ln -s /mnt/sdb/share/database/Tools/GTDB/release232 "$DATABASE_ROOT/GTDB"
```

Only the `--database` option is needed. PhaARG-Risk automatically locates geNomad under `geNomad/` and GTDB-Tk under `GTDB/` inside the supplied database root. Separate `--genomad-db` and `--gtdbtk-db` options are no longer supported.

### Prepare the database for analysis

After downloading and extracting the reference database package, confirm that the database root contains all required subdirectories and files.

Set the database root directory:

```bash
DATABASE_ROOT="/data/PhaARG-Risk/database_root"
```

Run the complete analytical workflow:

```bash
PhaARG-Risk run \
  --virus-fasta /path/to/viral_scaffolds.fasta \
  --host-list /path/to/host_genomes.tsv \
  --reads-table /path/to/reads.tsv \
  --database "$DATABASE_ROOT" \
  --outdir /path/to/phaarg_results \
  --threads 16 \
  --task-count 4
```

**Important:** The `--database` parameter is mandatory. PhaARG-Risk does not provide a default database path. Users must explicitly specify the database root directory when running the workflow.

PhaARG-Risk automatically identifies the required reference databases within the specified directory. Separate database paths for geNomad and GTDB-Tk are not required.

### Database version and licensing information

The Zenodo record includes:

- `database_versions.tsv`: database source and version information.
- `THIRD_PARTY_LICENSES.txt`: third-party attribution and license notices.
- `VirARG-Risk_DB_v1.0.tar.gz.sha256`: archive integrity checksum.

Review the version and licensing documents before using or redistributing database materials. The PhaARG-Risk software license does not replace or override the original licenses or terms of third-party databases and reference data.

## Command-line interface

### Input file formats

The complete workflow requires three input files:

**1. Viral scaffold FASTA (`--virus-fasta`)**

A nucleotide FASTA file containing the viral scaffolds to be analyzed.

**2. Host genome list (`--host-list`)**

A tab-separated file containing either one column of host genome FASTA paths, or two columns with genome identifiers and paths. The two-column format is:

```text
GenomeID	GenomePath
MAG_001	/path/to/MAG_001.fna
MAG_002	/path/to/MAG_002.fna
```

Paths can be absolute or relative to the directory containing the host list.

**3. Paired-end read table (`--reads-table`)**

A tab-separated file with exactly three columns: `SampleID`, `ForwardRead`, and `ReverseRead`.

```text
SampleID	ForwardRead	ReverseRead
Sample_1	/path/to/Sample_1_R1.fastq.gz	/path/to/Sample_1_R2.fastq.gz
Sample_2	/path/to/Sample_2_R1.fastq.gz	/path/to/Sample_2_R2.fastq.gz
```

Each sample must have a unique identifier and a valid forward/reverse read pair. Relative read paths are resolved relative to the directory containing the read table.

### Available commands

The following commands are available after installation:

| Command | Function |
| --- | --- |
| `PhaARG-Risk run` | Execute the complete six-stage workflow. |
| `PhaARG-Risk prepare` | Prepare viral and host genomic sequences and predict CDSs. |
| `PhaARG-Risk characterize` | Characterize host scaffolds and infer phylogenetic relationships. |
| `PhaARG-Risk annotate` | Perform functional annotation. |
| `PhaARG-Risk abundance` | Quantify viral scaffold and gene abundance. |
| `PhaARG-Risk risk` | Calculate ARG, sample, and viral scaffold risk scores. |
| `PhaARG-Risk report` | Generate consolidated results and visualization reports. |

For command-specific input requirements, parameter descriptions, and output locations, consult the corresponding `--help` page. For example:

```bash
PhaARG-Risk run --help
PhaARG-Risk risk --help
```

The standalone `PhaARG-Risk risk` command also requires `--database`. It automatically reads `PathogenDB/Pathogen_Info.tsv` from that database root; no separate risk configuration file is needed.


## Citation

**The PhaARG-Risk software manuscript has not yet been published.** Please do not cite an unpublished PhaARG-Risk software paper. For research using this project, cite the PhaARG-Risk reference database and the original publications for the databases and software tools that were used in your analysis.

### Companion reference database (Zenodo record retains the original VirARG-Risk name)

If you use the companion **VirARG-Risk Reference Database v1.0**, cite its Zenodo record:

> VirARG-Risk Reference Database v1.0. Zenodo. https://doi.org/10.5281/zenodo.24788240

Please cite the database version actually used. The software repository and the reference database are separate research resources.

### Reference databases

Cite the original publication(s) corresponding to the database resources included in or used with your analysis:

- **CARD (Comprehensive Antibiotic Resistance Database):** Alcock, B. P., Huynh, W., Chalil, R., et al. (2023). CARD 2023: expanded curation, support for machine learning, and resistome prediction at the Comprehensive Antibiotic Resistance Database. *Nucleic Acids Research*, 51(D1), D690–D699. https://doi.org/10.1093/nar/gkac920
- **SARG (Structured ARG database):** Yang, Y., Jiang, X., Chai, B., et al. (2016). ARGs-OAP: online analysis pipeline for antibiotic resistance genes detection from metagenomic data using an integrated structured ARG-database. *Bioinformatics*, 32(15), 2346–2351. https://doi.org/10.1093/bioinformatics/btw136  
  For **SARG v2.0**, also cite: Yin, X., Jiang, X.-T., Chai, B., et al. (2018). ARGs-OAP v2.0 with an expanded SARG database and Hidden Markov Models for enhancement characterization and quantification of antibiotic resistance genes in environmental metagenomes. *Bioinformatics*, 34(13), 2263–2270. https://doi.org/10.1093/bioinformatics/bty053
- **VFDB (Virulence Factor Database):** cite the paper matching the VFDB release included in your database package. Liu, B., Zheng, D., Zhou, S., Chen, L., & Yang, J. (2022). VFDB 2022: a general classification scheme for bacterial virulence factors. *Nucleic Acids Research*, 50(D1), D912–D917. https://doi.org/10.1093/nar/gkab1107  
  For the 2025 resource update, cite: Zhou, S., Liu, B., Zheng, D., Chen, L., & Yang, J. (2025). VFDB 2025: an integrated resource for exploring anti-virulence compounds. *Nucleic Acids Research*, 53(D1), D871–D877. https://doi.org/10.1093/nar/gkae968
- **mobileOG-db:** Brown, C. L., Mullet, J., Hindi, F., et al. (2022). mobileOG-db: a manually curated database of protein families mediating the life cycle of bacterial mobile genetic elements. *Applied and Environmental Microbiology*, 88(18), e00991-22. https://doi.org/10.1128/aem.00991-22
- **CheckV hallmark HMM profiles:** Nayfach, S., Camargo, A. P., Schulz, F., et al. (2021). CheckV assesses the quality and completeness of metagenome-assembled viral genomes. *Nature Biotechnology*, 39, 578–585. https://doi.org/10.1038/s41587-020-00774-7
- **geNomad marker database:** cite Camargo, A. P., Roux, S., Schulz, F., et al. (2024). Identification of mobile genetic elements with geNomad. *Nature Biotechnology*, 42, 1303–1312. https://doi.org/10.1038/s41587-023-01953-y
- **GTDB (Genome Taxonomy Database):** Parks, D. H., Chuvochina, M., Rinke, C., Mussig, A. J., Chaumeil, P.-A., & Hugenholtz, P. (2022). GTDB: an ongoing census of bacterial and archaeal diversity through a phylogenetically consistent, rank normalized and complete genome-based taxonomy. *Nucleic Acids Research*, 50(D1), D785–D794. https://doi.org/10.1093/nar/gkab776
- **PathogenDB:** use the source publications and genome accession records for the pathogen reference genomes included in the package. Consult `Pathogen_Info.tsv` and the database version/source metadata to identify the exact records. A separate PathogenDB paper is not specified here because the upstream database identity and release need to be confirmed before assigning a citation.

### Bioinformatics software and libraries

The following are the principal tools and libraries used by the PhaARG-Risk v0.1.0 workflow. Cite the publications for the tools that were used in your analysis. Versions shown here are those specified in the repository's environment configuration.

- **DIAMOND 2.2.8:** Buchfink, B., Reuter, K., & Drost, H.-G. (2021). Sensitive protein alignments at tree-of-life scale using DIAMOND. *Nature Methods*, 18, 366–368. https://doi.org/10.1038/s41592-021-01101-x
- **geNomad 1.13.0:** Camargo et al. (2024), cited above. This publication describes both the tool and its marker-based classification framework.
- **MOB-suite 3.1.9:** Robertson, J., & Nash, J. H. E. (2018). MOB-suite: software tools for clustering, reconstruction and typing of plasmids from draft assemblies. *Microbial Genomics*, 4(8), e000206. https://doi.org/10.1099/mgen.0.000206  
  Also cite the subsequent update when using its whole-sequence-based plasmid typing and host-range features: Robertson, J., Bessonov, K., Schonfeld, J., & Nash, J. H. E. (2020). Universal whole-sequence-based plasmid typing and its utility to prediction of host range and epidemiological surveillance. *Microbial Genomics*, 6(10), e000435. https://doi.org/10.1099/mgen.0.000435
- **Platon 1.8:** Schwengers, O., Barth, P., Falgenhauer, L., Hain, T., Chakraborty, T., & Goesmann, A. (2020). Platon: identification and characterization of bacterial plasmid contigs in short-read draft assemblies exploiting protein sequence-based replicon distribution scores. *Microbial Genomics*, 6(10), e000398. https://doi.org/10.1099/mgen.0.000398  
  Platon's authors also recommend citing the underlying resources used by Platon, where applicable: Carattoli et al. (2014), PlasmidFinder, https://doi.org/10.1128/AAC.02412-14; and Garcillán-Barcia et al. (2020), MOBscan, https://doi.org/10.1007/978-1-4939-9877-7_21.
- **GTDB-Tk 2.8.0:** Chaumeil, P.-A., Mussig, A. J., Hugenholtz, P., & Parks, D. H. (2022). GTDB-Tk v2: memory friendly classification with the genome taxonomy database. *Bioinformatics*, 38(23), 5315–5316. https://doi.org/10.1093/bioinformatics/btac672. Also cite the GTDB database paper above.
- **PyHMMER 0.12.3:** Larralde, M., & Zeller, G. (2023). PyHMMER: a Python library binding to HMMER for efficient sequence analysis. *Bioinformatics*, 39(5), btad214. https://doi.org/10.1093/bioinformatics/btad214
- **Pyrodigal 3.7.1 / Prodigal:** Larralde, M. (2022). Pyrodigal: Python bindings and interface to Prodigal, an efficient method for gene prediction in prokaryotes. *Journal of Open Source Software*, 7(72), 4296. https://doi.org/10.21105/joss.04296  
  Also cite the original method: Hyatt, D., Chen, G.-L., LoCascio, P. F., et al. (2010). Prodigal: prokaryotic gene recognition and translation initiation site identification. *BMC Bioinformatics*, 11, 119. https://doi.org/10.1186/1471-2105-11-119
- **Pyrodigal-gv 0.3.2:** cite the geNomad publication above for the virus-specific gene-prediction extensions, in addition to Pyrodigal and Prodigal.
- **BWA-MEM2 2.3:** Vasimuddin, M., Misra, S., Li, H., & Aluru, S. (2019). Efficient architecture-aware acceleration of BWA-MEM for multicore systems. *2019 IEEE International Parallel and Distributed Processing Symposium (IPDPS)*, 314–324. https://doi.org/10.1109/IPDPS.2019.00041
- **SAMtools 1.24:** Danecek, P., Bonfield, J. K., Liddle, J., et al. (2021). Twelve years of SAMtools and BCFtools. *GigaScience*, 10(2), giab008. https://doi.org/10.1093/gigascience/giab008
- **CoverM 0.8.0:** Aroney, S. T. N., Newell, R. J., Nissen, J. N., Camargo, A. P., Tyson, G. W., & Woodcroft, B. J. (2025). CoverM: read alignment statistics for metagenomics. *Bioinformatics*, 41(4), btaf147. https://doi.org/10.1093/bioinformatics/btaf147
- **kallisto 0.52.0:** Bray, N. L., Pimentel, H., Melsted, P., & Pachter, L. (2016). Near-optimal probabilistic RNA-seq quantification. *Nature Biotechnology*, 34, 525–527. https://doi.org/10.1038/nbt.3519
- **DendroPy 5.0.13:** Moreno, M. A., Holder, M. T., & Sukumaran, J. (2024). DendroPy 5: a mature Python library for phylogenetic computing. *Journal of Open Source Software*, 9(101), 6943. https://doi.org/10.21105/joss.06943
- **Biopython:** Cock, P. J. A., Antao, T., Chang, J. T., et al. (2009). Biopython: freely available Python tools for computational molecular biology and bioinformatics. *Bioinformatics*, 25(11), 1422–1423. https://doi.org/10.1093/bioinformatics/btp163
- **pandas:** McKinney, W. (2010). Data Structures for Statistical Computing in Python. *Proceedings of the 9th Python in Science Conference*, 56–61. https://doi.org/10.25080/Majora-92bf1922-00a

### Methodological background

For the conceptual background of multidimensional resistome risk assessment, see:

> Li, B., Jiang, L., Johnson, T. A., Wang, G., Sun, W., Wei, G., Jiao, S., Gu, J., Tiedje, J. M., & Qian, X. (2025). Global health risks lurking in livestock resistome. *Science Advances*, 11(26), eadt8073. https://doi.org/10.1126/sciadv.adt8073

This methodological reference does not replace citations to the specific databases and software tools used.

### Software manuscript status

The PhaARG-Risk software manuscript has not yet been published. When citing the implementation itself, identify the repository and the exact version or Git commit used; do not present the software as a published journal article. The repository's `CITATION.cff` file provides machine-readable metadata for citing the software source code.

## License

The original PhaARG-Risk software source code, scripts, and accompanying documentation owned by the copyright holder are distributed under the **VirARG-Risk Non-Commercial Software License, Version 1.0**.

The software is available for permitted non-commercial purposes, including academic and scientific research, education, teaching, and personal learning. Commercial use requires prior written authorization from the copyright holder.

See the [LICENSE](LICENSE) file for the complete terms.

Third-party software, reference databases, sequences, HMM profiles, database indexes, and annotations are **not** covered by the PhaARG-Risk software license. They remain subject to their respective original licenses, copyright notices, and terms of use. See the `THIRD_PARTY_LICENSES.txt` file provided with the Zenodo database record for third-party attribution and licensing information.

For commercial licensing inquiries concerning the original PhaARG-Risk software, please contact the project maintainers.
