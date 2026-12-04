# VirARG-Risk

![Version](https://img.shields.io/badge/version-0.1.0-blue) ![Python](https://img.shields.io/badge/Python-3.12-blue) ![Platform](https://img.shields.io/badge/platform-Linux-green) ![License](https://img.shields.io/badge/license-Non--Commercial-orange) [![Zenodo DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.24788240.svg)](https://doi.org/10.5281/zenodo.24788240)

**VirARG-Risk** is a bioinformatics toolkit for the identification, multidimensional risk assessment, and prioritization of virus-borne antibiotic resistance genes (ARGs) in metagenomic datasets.

## Contents

- [Overview](#overview)
- [Risk assessment framework](#risk-assessment-framework)
- [Analytical workflow](#analytical-workflow)
- [Reference database](#reference-database)
- [Installation](#installation)
- [Command-line interface](#command-line-interface)
- [Citation](#citation)
- [License](#license)

## Overview

VirARG-Risk integrates viral and bacterial genomic features, functional annotations, clinical information, and metagenomic abundance profiles to evaluate the potential risks associated with virus-borne ARGs. The framework extends the multidimensional resistome risk assessment approach described by [Li et al. (2025)](https://doi.org/10.1126/sciadv.adt8073) to the context of virus-mediated ARG dissemination.

Given viral scaffolds, predicted bacterial host metagenome-assembled genomes (MAGs), and quality-controlled paired-end sequencing reads, VirARG-Risk performs an integrated analysis and generates risk scores at the ARG subtype, environmental sample, and viral scaffold levels.

### Key features

- **Multidimensional risk assessment:** integrates virus-mediated ARG mobility, clinical significance, and host pathogenic relevance.
- **Curated ARG reference database:** integrates CARD and SARG annotations with clinical significance scores, covering 715 ARG subtypes across 24 resistance categories and 8,490 unique reference GeneIDs.
- **Genomic-context analysis:** identifies ARG–viral hallmark gene associations while accounting for nearby non-phage mobile genetic elements (MGEs).
- **Host characterization:** combines chromosome-like scaffold identification, mortality-weighted phylogenetic distances to reference pathogens, and virulence factor annotations.
- **Abundance-weighted risk prioritization:** integrates ARG gene and viral scaffold abundance to estimate risk burdens across samples and prioritize ARG-carrying viral scaffolds.
- **Modular workflow:** supports end-to-end analysis and independent execution of individual modules, with standardized tabular outputs and bilingual HTML reports.

## Risk assessment framework

VirARG-Risk evaluates each ARG type–subtype combination using three dimensions, each comprising two indicators:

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

VirARG-Risk consists of six analytical modules coordinated through a unified command-line interface (CLI).

| Module | Description | Main tools |
| --- | --- | --- |
| prepare | Standardize sequence identifiers, predict coding sequences (CDSs), and extract genomic coordinates. | Pyrodigal, Pyrodigal-gv |
| characterize | Identify non-plasmid, chromosome-like host scaffolds and calculate host-to-pathogen phylogenetic distances. | geNomad, MOB-suite, Platon, GTDB-Tk, DendroPy |
| annotate | Annotate ARGs, viral hallmark genes, virulence factors, and non-phage MGEs. | DIAMOND, PyHMMER |
| abundance | Quantify viral scaffold and CDS abundance across paired-end read samples. | BWA-MEM2, SAMtools, CoverM, Kallisto |
| risk | Calculate multidimensional ARG risk scores and abundance-weighted sample and viral scaffold risks. | VirARG-Risk |
| report | Consolidate results, restore sequence identifiers, and generate English and Chinese HTML reports. | VirARG-Risk |

## Reference database

The companion **VirARG-Risk Reference Database v1.0** is available from Zenodo:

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
mkdir -p /data/VirARG-Risk
tar -xzf VirARG-Risk_DB_v1.0.tar.gz -C /data/VirARG-Risk
```

After extraction, inspect the directory structure:

```bash
find /data/VirARG-Risk -maxdepth 2 -type d | sort
```

**Important:** Set the database path to the directory that directly contains the database subdirectories listed below. If the archive creates an additional top-level directory, use that inner directory as the database root.

### Expected database directory structure

VirARG-Risk uses the following directory names under the database root:

```text
database_root/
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

The directory names and key filenames are used by the current VirARG-Risk implementation. Do not rename these directories or required files. The PathogenDB directory should contain the reference genome FASTA files used by the workflow.

### Configure the database path

The `--database` option specifies the database root directory. We recommend supplying this option explicitly, especially when the database is stored outside the software installation directory.

For example:

```bash
DATABASE_ROOT="/data/VirARG-Risk/database_root"
```

Use the actual directory that directly contains `ARGs/`, `Hallmark/`, `VFDB/`, `mobileOG/`, `geNomad/`, `Platon/`, `MOBsuite/`, `GTDB/`, and `PathogenDB/`.

The `--genomad-db` and `--gtdbtk-db` options can be used when the geNomad or GTDB-Tk reference database is stored separately from the main database root. If omitted, VirARG-Risk looks for these resources under `geNomad/` and `GTDB/` within the specified database root.

### Database version and licensing information

The Zenodo record includes:

- `database_versions.tsv`: database source and version information.
- `THIRD_PARTY_LICENSES.txt`: third-party attribution and license notices.
- `VirARG-Risk_DB_v1.0.tar.gz.sha256`: archive integrity checksum.

Review the version and licensing documents before using or redistributing database materials. The VirARG-Risk software license does not replace or override the original licenses or terms of third-party databases and reference data.

## Installation

VirARG-Risk uses a main Conda environment and four isolated Conda environments to reduce dependency conflicts among external bioinformatics tools.

### Prerequisites

- A Linux environment with Bash.
- Conda (e.g., [Miniconda](https://www.anaconda.com/docs/getting-started/miniconda/main) or [Miniforge](https://github.com/conda-forge/miniforge)).
- Python 3.12 (installed automatically through the main environment configuration).
- Sufficient storage for the software environments and reference databases.

Clone the repository and enter its root directory before running the installation commands:

```bash
git clone https://github.com/xwhld/VirARG-Risk.git
cd VirARG-Risk
```

### Step 1. Create the main environment

Create and activate the `VirARG-Risk` Conda environment using the provided [environment.yml](environment.yml):

```bash
conda env create -y -f environment.yml
conda activate VirARG-Risk
```

The main environment includes Python 3.12, the Python packages required by VirARG-Risk, and the command-line bioinformatics tools listed below.

**Bioinformatics-related Python packages**

| Package | Version | Role in VirARG-Risk |
| --- | --- | --- |
| biopython | 1.88 | Parses and writes FASTA files and handles biological sequence records. |
| dendropy | 5.0.13 | Reads phylogenetic trees and calculates phylogenetic distances. |
| pyrodigal | 3.7.1 | Predicts coding sequences (CDSs) in host MAG sequences. |
| pyrodigal-gv | 0.3.2 | Predicts coding sequences (CDSs) in viral sequences. |
| pyhmmer | 0.12.3 | Performs HMM-based searches against CheckV profiles during annotation. |

**Command-line bioinformatics tools**

| Tool | Version | Role in VirARG-Risk |
| --- | --- | --- |
| DIAMOND | 2.2.8 | Performs protein sequence similarity searches for ARG, virulence factor, and mobile genetic element annotation. |
| BWA-MEM2 | 2.3 | Aligns paired-end metagenomic reads to viral scaffold sequences. |
| SAMtools | 1.24 | Converts, filters, sorts, and indexes read-alignment files (BAM) for downstream abundance estimation. |
| CoverM | 0.8.0 | Calculates viral scaffold-level read counts and TPM-normalized abundance from BAM alignments. |
| Kallisto | 0.52.0 | Quantifies host and viral coding-sequence abundance from paired-end reads, reporting estimated counts and TPM. |

### Step 2. Install VirARG-Risk

With the main environment activated, install VirARG-Risk from the repository root:

```bash
pip install .
```

Verify that the command-line entry point is available:

```bash
VirARG-Risk --version
VirARG-Risk --help
```

### Step 3. Set up isolated environments

VirARG-Risk provides two methods for setting up the four isolated Conda environments: automatic installation and manual installation.

#### Method 1. Automatic installation (Recommended)

Run `setup_envs.py` in the activated `VirARG-Risk` main environment:

```bash
python setup_envs.py
```

The script automatically creates and configures the following isolated Conda environments:

| Conda environment | Software  | Version |
| ----------------- | --------- | ------- |
| `VirARG-geNomad`  | geNomad   | 1.13.0  |
| `VirARG-GTDBTk`   | GTDB-Tk   | 2.8.0   |
| `VirARG-MOBsuite` | MOB-suite | 3.1.9   |
| `VirARG-Platon`   | Platon    | 1.8     |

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
conda create -y -p "$ENV_DIR/VirARG-geNomad" -c conda-forge -c bioconda --strict-channel-priority genomad=1.13.0
conda create -y -p "$ENV_DIR/VirARG-GTDBTk" -c conda-forge -c bioconda --strict-channel-priority gtdbtk=2.8.0
conda create -y -p "$ENV_DIR/VirARG-MOBsuite" -c conda-forge -c bioconda --strict-channel-priority mob_suite=3.1.9
conda create -y -p "$ENV_DIR/VirARG-Platon" -c conda-forge -c bioconda --strict-channel-priority platon=1.8
```

**Note: MOB-suite installation**

When installing MOB-suite directly through Conda, its post-installation process automatically initializes and downloads the MOB-suite database. On servers with slow or restricted network connections, the database download may fail, causing the Conda environment creation to fail.

If the standard Conda installation fails, use the following alternative method. This approach installs MOB-suite dependencies using Conda and the MOB-suite package using pip, avoiding automatic database initialization during installation.

```bash
conda create -y -p "$ENV_DIR/VirARG-MOBsuite" -c conda-forge -c bioconda --strict-channel-priority --solver libmamba python=3.11 pip "numpy>=1.11.1,<1.23.5" "pandas>=0.22,<=1.5.3" pytables "biopython>=1.8,<2" "pycurl>=7.43.0" "scipy>=1.1.0" "ete3>=3.1.3" six "blast>=2.9.0,<2.16.0" "mash>=2.0" "libsqlite<3.49"
conda run -p "$ENV_DIR/VirARG-MOBsuite" python -m pip install --no-deps mob-suite==3.1.9
```

#### Environment directory structure

All four isolated environments are installed under the main environment prefix:

```
$CONDA_PREFIX/
└── conda-envs/
    ├── VirARG-geNomad/
    ├── VirARG-GTDBTk/
    ├── VirARG-MOBsuite/
    └── VirARG-Platon/
```

VirARG-Risk automatically invokes the external tools from these environments. Users do not need to activate them individually during analysis.

### Step 4. Prepare reference databases

Follow the [Reference database](#reference-database) instructions to download, verify, and extract the database package.

Before analysis, confirm that the database root contains the required subdirectories and files. Then provide this directory with the `--database` option when running VirARG-Risk. For example:

```bash
VirARG-Risk run \
  --virus-fasta /path/to/viral_scaffolds.fasta \
  --host-list /path/to/host_genomes.tsv \
  --reads-table /path/to/reads.tsv \
  --database "$DATABASE_ROOT" \
  --outdir /path/to/virarg_results \
  --threads 16 \
  --task-count 4
```

The automatic environment setup script installs the isolated software environments; it does **not** download or install the reference database package. Database download and extraction are separate steps.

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
| `VirARG-Risk run` | Execute the complete six-stage workflow. |
| `VirARG-Risk prepare` | Prepare viral and host genomic sequences and predict CDSs. |
| `VirARG-Risk characterize` | Characterize host scaffolds and infer phylogenetic relationships. |
| `VirARG-Risk annotate` | Perform functional annotation. |
| `VirARG-Risk abundance` | Quantify viral scaffold and gene abundance. |
| `VirARG-Risk risk` | Calculate ARG, sample, and viral scaffold risk scores. |
| `VirARG-Risk report` | Generate consolidated results and visualization reports. |

For command-specific input requirements, parameter descriptions, and output locations, consult the corresponding `--help` page. For example:

```bash
VirARG-Risk run --help
```


## Citation

If you use **VirARG-Risk** in academic research, please cite the software and specify the version used.

### Software

The current repository version is **0.1.0**. Until a versioned software release is archived with its own DOI, use the following repository citation:

> Xu, W. (2026). *VirARG-Risk: A bioinformatics toolkit for multidimensional risk assessment of virus-borne antibiotic resistance genes* (Version 0.1.0) [Computer software]. GitHub. https://github.com/xwhld/VirARG-Risk

BibTeX:

```bibtex
@software{xu2026virarg_risk,
  author  = {Xu, Wei},
  title   = {{VirARG-Risk}: A bioinformatics toolkit for multidimensional risk assessment of virus-borne antibiotic resistance genes},
  version = {0.1.0},
  year    = {2026},
  url     = {https://github.com/xwhld/VirARG-Risk}
}
```

For reproducibility, report the exact software version or Git commit used in your analysis. When a version-specific software DOI becomes available, prefer citing that archived release.

### Reference database

If you use the companion **VirARG-Risk Reference Database v1.0**, cite the database record separately:

> VirARG-Risk Reference Database v1.0. Zenodo. https://doi.org/10.5281/zenodo.24788240

Use the DOI and version corresponding to the database release actually used. The software and reference database are separate research resources and should be cited separately.

### Methodological background

VirARG-Risk builds on the multidimensional resistome risk-assessment framework described in the following study:

> Li, B., Jiang, L., Johnson, T. A., Wang, G., Sun, W., Wei, G., Jiao, S., Gu, J., Tiedje, J. M., & Qian, X. (2025). Global health risks lurking in livestock resistome. *Science Advances, 11*(26), eadt8073. https://doi.org/10.1126/sciadv.adt8073

Cite this article when discussing the methodological background or conceptual framework. Its citation does not replace citations to the VirARG-Risk software or the companion reference database.
## License

The original VirARG-Risk software source code, scripts, and accompanying documentation owned by the copyright holder are distributed under the **VirARG-Risk Non-Commercial Software License, Version 1.0**.

The software is available for permitted non-commercial purposes, including academic and scientific research, education, teaching, and personal learning. Commercial use requires prior written authorization from the copyright holder.

See the [LICENSE](LICENSE) file for the complete terms.

Third-party software, reference databases, sequences, HMM profiles, database indexes, and annotations are **not** covered by the VirARG-Risk software license. They remain subject to their respective original licenses, copyright notices, and terms of use. See the `THIRD_PARTY_LICENSES.txt` file provided with the Zenodo database record for third-party attribution and licensing information.

For commercial licensing inquiries concerning the original VirARG-Risk software, please contact the project maintainers.
