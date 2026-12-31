# PhaARG-Risk

![Version](https://img.shields.io/badge/version-1.0.0-blue) ![Python](https://img.shields.io/badge/Python-3.12-blue)  ![Platform](https://img.shields.io/badge/platform-Linux-green) ![License](https://img.shields.io/badge/license-Non--Commercial-orange)  [![Zenodo DOI](https://img.shields.io/badge/DOI-10.5281%2Fzenodo.24788240-blue.svg)](https://doi.org/10.5281/zenodo.24788240)

**PhaARG-Risk** is a bioinformatics toolkit for the identification, multidimensional risk assessment, and prioritization of virus-borne antibiotic resistance genes (ARGs) in metagenomic datasets.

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

### Risk identification and evaluation

To systematically evaluate the potential risks posed by virus-borne antibiotic resistance genes (ARGs), we adapted the multidimensional risk assessment framework proposed by [Li et al. (2025)](https://doi.org/10.1126/sciadv.adt8073) to incorporate viral genomic features and virus–host associations. The framework comprises three dimensions: virus-mediated ARG mobility (M), clinical significance (C), and host pathogenic relevance (H). M reflects the potential for ARG dissemination or transfer via viral vectors within microbial communities; C captures the clinical importance and use of the antimicrobial classes associated with each ARG; and H evaluates the phylogenetic proximity of predicted viral hosts to high-risk bacterial pathogens and their potential pathogenic relevance. These three dimensions are integrated to evaluate and prioritize ARG type–subtype combinations according to their potential risk. The software calculates H1 and H2 from supplied host MAGs carrying the corresponding ARG type–subtype combination, without requiring explicit virus–host pair assignments.

Each dimension comprises two indicators, as summarized below:

| Dimension | Indicator | Description |
| --- | --- | --- |
| Virus-mediated ARG mobility (M) | M1 | Normalized frequency of non-overlapping ARG–viral hallmark gene pairs within 5 kb on host scaffolds, after filtering pairs associated with closer non-phage MGEs. |
| | M2 | Relative occurrence of an ARG subtype in viral sequences and non-plasmid, chromosome-like host sequences. |
| Clinical significance (C) | C1 | Clinical importance of the associated antimicrobial classes. |
| | C2 | Relative clinical consumption of the associated antimicrobial classes. |
| Host pathogenic relevance (H) | H1 | Mortality-weighted phylogenetic relatedness of ARG-associated host MAGs to reference bacterial pathogens. |
| | H2 | Normalized diversity of distinct virulence factors across ARG-associated host MAGs. |

<p align="center">
  <img src="docs/figures/Fig1.png"
       alt="Multilevel risk assessment framework for virus-mediated ARGs"
       width="100%">
</p>
<p align="center">
  <em>Figure 1. Multilevel risk assessment framework for virus-mediated ARGs.</em>
</p>

Following composite risk scoring and classification, TPM-normalized ARG and viral scaffold abundances are incorporated to quantify risk burdens at the environmental-sample and viral scaffold levels. For each viral scaffold, the software sums its TPM across analyzed samples and multiplies that total by the sum of risk scores for its retained gene-level ARG annotations.

The current implementation calculates M2 as `V / (V + CHR)` when `V + CHR > 0` and assigns zero when the total is zero. An ARG subtype detected exclusively in viral sequences therefore receives M2 = 1. For example, 5 detections in viral sequences and 0 in chromosome-like host sequences give `5 / (5 + 0) = 1`. See Section 6.1 of Supplementary Method 1.

**Interpretation:** The scores represent potential risk and relative prioritization rather than experimentally measured transfer rates, infectivity, or disease probabilities. Dataset-dependent normalization should be considered when comparing scores from independent analyses.

The complete methodological description of the multidimensional risk assessment framework, including the calculation of the six indicators (M1, M2, C1, C2, H1, and H2), composite risk scoring and classification, abundance-weighted risk quantification, mathematical formulations, and supporting references, is provided in [Supplementary Method 1](docs/Supplementary_Method.md).

## Installation

PhaARG-Risk uses a main Conda environment and four isolated Conda environments to reduce dependency conflicts among external bioinformatics tools.

### Prerequisites

- A Linux environment with Bash.
- Conda (e.g., [Miniconda](https://www.anaconda.com/docs/getting-started/miniconda/main) or [Miniforge](https://github.com/conda-forge/miniforge)).
- Python 3.12 (installed automatically through the main environment configuration).
- Sufficient storage for the software environments and reference databases.

Clone the repository and enter its root directory before running the installation commands:

```shell
git clone https://github.com/xwhld/PhaARG-Risk.git
cd PhaARG-Risk
```

### Step 1. Create the main environment

Create and activate the PhaARG-Risk Conda environment using the provided [environment.yml](environment.yml):

```shell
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
| PhaARG-geNomad    | geNomad   | 1.13.0  |
| PhaARG-GTDBTk     | GTDB-Tk   | 2.8.0   |
| PhaARG-MOBsuite   | MOB-suite | 3.1.9   |
| PhaARG-Platon     | Platon    | 1.8     |

The installation script provides the following features:

- Automatically creates the four isolated environments under the main environment prefix.
- Checks existing environments and skips installation if the required software and executables are available.
- Automatically verifies software versions and executable availability.
- Suppresses routine Conda installation output while displaying installation status and error messages.

**MOB-suite installation:** The script first attempts to install MOB-suite through Conda. If the standard Conda installation fails, the script automatically switches to the alternative method using Conda for dependencies and pip for MOB-suite itself.

#### Method 2. Manual installation

Alternatively, users can create the four environments individually using the following commands.

```shell
ENV_DIR="$CONDA_PREFIX/conda-envs"
conda create -y -p "$ENV_DIR/PhaARG-geNomad" -c conda-forge -c bioconda --strict-channel-priority genomad=1.13.0
conda create -y -p "$ENV_DIR/PhaARG-GTDBTk" -c conda-forge -c bioconda --strict-channel-priority gtdbtk=2.8.0
conda create -y -p "$ENV_DIR/PhaARG-MOBsuite" -c conda-forge -c bioconda --strict-channel-priority mob_suite=3.1.9
conda create -y -p "$ENV_DIR/PhaARG-Platon" -c conda-forge -c bioconda --strict-channel-priority platon=1.8
```

**Note: MOB-suite installation**

When installing MOB-suite directly through Conda, its post-installation process automatically initializes and downloads the MOB-suite database. On servers with slow or restricted network connections, the database download may fail, causing the Conda environment creation to fail.

If the standard Conda installation fails, use the following alternative method. This approach installs MOB-suite dependencies using Conda and the MOB-suite package using pip, avoiding automatic database initialization during installation.

```shell
conda create -y -p "$ENV_DIR/PhaARG-MOBsuite" -c conda-forge -c bioconda --strict-channel-priority --solver libmamba python=3.11 pip "numpy>=1.11.1,<1.23.5" "pandas>=0.22,<=1.5.3" pytables "biopython>=1.8,<2" "pycurl>=7.43.0" "scipy>=1.1.0" "ete3>=3.1.3" six "blast>=2.9.0,<2.16.0" "mash>=2.0" "libsqlite<3.49"
conda run -p "$ENV_DIR/PhaARG-MOBsuite" python -m pip install --no-deps mob-suite==3.1.9
```

#### Environment directory structure

All four isolated environments are installed under the main environment prefix:

```shell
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

## Reference Database

The companion **VirARG-Risk Reference Database v1.0** for PhaARG-Risk is available through Zenodo. The database integrates the reference sequences, functional annotation resources, and supporting datasets required for multidimensional risk assessment of virus-borne antibiotic resistance genes (ARGs).

- **DOI:** [10.5281/zenodo.24788240](https://doi.org/10.5281/zenodo.24788240)
- **Zenodo record:** [VirARG-Risk Reference Database v1.0](https://zenodo.org/records/24788240)
- **Database archive:** VirARG-Risk_DB_v1.0.tar.gz (approximately 4.41 GB)

### Step1. Download and Verify the Database

The companion VirARG-Risk Reference Database v1.0 is hosted on Zenodo. Users can download the database using either a web browser or command-line tools.

#### Option 1. Download via Web Browser

1. Visit the [VirARG-Risk Reference Database v1.0](https://zenodo.org/records/24788240) on Zenodo.
2. Navigate to the **Files** section.
3. Download the following two files:
   - `VirARG-Risk_DB_v1.0.tar.gz` (approximately 4.41 GB).
   - `VirARG-Risk_DB_v1.0.tar.gz.sha256` (SHA256 checksum file).
4. Save both files in the same local directory.

#### Option 2. Download via Command Line

For Linux servers and HPC environments, the database can also be downloaded directly from Zenodo using `wget`.

First, create a directory for storing the database:

```shell
mkdir -p /data/PhaARG-Risk
cd /data/PhaARG-Risk
```

Download the database archive:

```shell
wget -c --content-disposition "https://zenodo.org/records/24788240/files/VirARG-Risk_DB_v1.0.tar.gz?download=1"
```

Download the corresponding SHA256 checksum file:

```shell
wget -c --content-disposition "https://zenodo.org/records/24788240/files/VirARG-Risk_DB_v1.0.tar.gz.sha256?download=1"
```

The `-c` option enables download resumption if the connection is interrupted.

Regardless of the download method, place both files in the same directory and verify the integrity of the database archive before extraction:

```shell
sha256sum -c VirARG-Risk_DB_v1.0.tar.gz.sha256
```

A successful verification should return:

```shell
VirARG-Risk_DB_v1.0.tar.gz: OK
```

If checksum verification fails, do not use the downloaded archive. Download the file again and repeat the verification procedure.

### Step 2. Extract the Database

Choose a persistent storage location with sufficient available disk space to accommodate the extracted reference database. It is recommended to store the database in a dedicated directory rather than inside the PhaARG-Risk software installation directory.

Extract the downloaded database archive into the specified directory:

```shell
tar -xzf VirARG-Risk_DB_v1.0.tar.gz
```

If the database archive is located in a different directory, specify its full path in the extraction command:

```shell
tar -xzf /path/to/VirARG-Risk_DB_v1.0.tar.gz -C /data/PhaARG-Risk
```

### Step 3. Verify the Database Directory Structure and Configure the Database Path

After extracting the reference database, verify its directory structure and configure the database root directory to ensure that PhaARG-Risk can correctly locate and access all required reference resources.

#### 3.1. Expected Database Directory Structure

The extracted reference database should follow the directory structure shown below. PhaARG-Risk uses these predefined directories to locate and access the reference resources required by different analytical modules.

```shell
database/
├── ARGs/
│   ├── ARGs_Info.tsv
│   ├── ARGs_Seq.dmnd
│   └── ARGs_Seq.faa
├── geNomad/
├── GTDB -> /path/to/GTDB/release232
├── Hallmark/
│   ├── checkv_hmms.hmm
│   └── checkv_hmms.tsv
├── mobileOG/
│   ├── mobileOG_Info.tsv
│   └── mobileOG_Seq.dmnd
├── MOBsuite/
├── PathogenDB/
│   ├── Pathogen_Info.tsv
│   └── reference_*.fna
├── Platon/
└── VFDB/
    ├── VFDB_setA_Info.tsv
    ├── VFDB_setA_Seq.dmnd
    ├── VFDB_setB_Info.tsv
    └── VFDB_setB_Seq.dmnd
```

The main functions of each database directory are summarized below:

| Directory   | Description                                                  |
| ----------- | ------------------------------------------------------------ |
| ARGs/       | Contains ARG reference sequences and associated annotation information. |
| geNomad/    | Contains geNomad reference databases and viral/plasmid hallmark annotation resources. |
| GTDB/       | Provides access to the GTDB-Tk reference database through a symbolic link. |
| Hallmark/   | Contains HMM profiles and associated annotation information for viral hallmark gene identification. |
| mobileOG/   | Contains mobile genetic element reference sequences and associated annotation information. |
| MOBsuite/   | Contains reference resources for plasmid classification and characterization. |
| PathogenDB/ | Contains high-risk bacterial pathogen reference genomes and associated annotation information. |
| Platon/     | Contains reference resources for plasmid identification.     |
| VFDB/       | Contains virulence factor reference databases, including setA and setB. |

**Important:** Preserve the directory names and required filenames as shown above. PhaARG-Risk relies on this predefined directory structure to locate and access the corresponding reference databases.

The GTDB/ directory should be configured as a symbolic link to an externally installed GTDB-Tk database release (e.g., release232). Replace the example path above with the actual GTDB-Tk database location on your system.

#### 3.2. Set the Database Root Directory

The --database option specifies the root directory containing all required reference databases. We recommend explicitly specifying this path, particularly when the database is stored outside the PhaARG-Risk software installation directory.

Set the database root directory:

```shell
DATABASE_ROOT="/data/PhaARG-Risk/database"
```

Replace the example path with the actual location of your extracted database directory.

**Important:** The specified directory must directly contain all nine database subdirectories listed in Section 3.1. Do not specify their parent directory or the PhaARG-Risk software installation directory as the database root.

#### 3.3. Configure the GTDB-Tk Database

The GTDB/ directory should be configured as a symbolic link to an externally installed GTDB-Tk reference database.

For example, to link the GTDB-Tk release 232 database:

```shell
ln -s /path/to/GTDB/release232 "$DATABASE_ROOT/GTDB"
```

Replace /path/to/GTDB/release232 with the actual location of your GTDB-Tk reference database.

If the GTDB/ symbolic link already exists, inspect its target before creating a new link:

```shell
ls -ld "$DATABASE_ROOT/GTDB"
readlink -f "$DATABASE_ROOT/GTDB"
```

If the existing symbolic link points to an incorrect or inaccessible location, update it to point to the correct GTDB-Tk database release.

#### 3.4. Verify the Database Configuration

Before running the analysis, verify that all required database directories exist and are accessible.

Run the following commands:

```shell
for dir in ARGs geNomad GTDB Hallmark mobileOG MOBsuite PathogenDB Platon VFDB; do
    if [ ! -d "$DATABASE_ROOT/$dir" ]; then
        echo "ERROR: Missing or inaccessible database directory: $dir"
        exit 1
    fi
done

if [ ! -L "$DATABASE_ROOT/GTDB" ]; then
    echo "ERROR: GTDB/ must be a symbolic link to an external GTDB-Tk database."
    exit 1
fi

echo "Database directory structure verified successfully."
```

A successful verification should return:

```shell
Database directory structure verified successfully.
```

You can also inspect the resolved GTDB-Tk database location:

```shell
readlink -f "$DATABASE_ROOT/GTDB"
```

Make sure that the returned path points to the intended GTDB-Tk database release.

#### 3.5. Specify the Database Path in PhaARG-Risk

The --database parameter is mandatory when running the PhaARG-Risk analytical workflow. The software automatically locates the required reference databases within the specified database root directory.

Specifically, the geNomad and GTDB-Tk databases are automatically located under geNomad/ and GTDB/, respectively.

Specify the database root directory using the following parameter when executing the workflow:

```shell
--database "$DATABASE_ROOT"
```

**Important:** The --database parameter is required. PhaARG-Risk does not provide a default database path. Users must explicitly specify the database root directory when running the analytical workflow.

Separate --genomad-db and --gtdbtk-db options are not supported in the current implementation. PhaARG-Risk automatically identifies and locates these databases within the specified database root directory.

## Analytical Workflow

PhaARG-Risk consists of six interconnected analytical modules coordinated through a unified command-line interface (CLI), forming an integrated bioinformatics workflow for the identification, characterization, and multidimensional risk assessment of virus-borne antibiotic resistance genes (ARGs) in metagenomic datasets. The workflow integrates viral and host genomic sequences, paired-end metagenomic sequencing data, reference genome databases, and clinically relevant information to support the systematic analysis of virus-associated ARGs.

The analytical workflow begins with the preprocessing of input viral and host genomic sequences, including sequence identifier standardization, coding sequence (CDS) prediction, and genomic information extraction. Subsequently, the host genome characterization and functional annotation modules identify relevant host genomic features and annotate ARGs, viral hallmark genes, bacterial virulence factors, and mobile genetic elements (MGEs). On this basis, the abundance quantification module processes metagenomic sequencing data to obtain abundance profiles of viral scaffolds and associated coding sequences across different environmental samples. The risk assessment module further integrates the preceding analytical results with clinically relevant information to perform multidimensional ARG risk assessment and quantify risk burdens at the environmental sample and viral scaffold levels. Finally, the result integration and reporting module consolidates the data generated throughout the workflow and produces standardized result tables and bilingual HTML reports.

The six modules are interconnected through standardized intermediate files and coordinated data processing, allowing analytical results generated at each stage to be transferred to subsequent modules. Each module performs a relatively independent set of functions while contributing to the integrated analytical workflow, collectively covering the entire process from genomic sequence processing to final risk assessment. The main functions of each module are summarized below.

| Module                                          | Description                                                  |
| ----------------------------------------------- | ------------------------------------------------------------ |
| **prepare (Sequence Preparation)**              | Standardizes viral and host genome sequences, predicts coding sequences (CDSs), and extracts nucleotide and protein sequences with genomic coordinates for downstream analyses. |
| **characterize (Host Genome Characterization)** | Identifies host genomic features, characterizes plasmid-associated sequences, classifies host MAGs, and evaluates their phylogenetic relationships with reference pathogens. |
| **annotate (Functional Annotation)**            | Identifies and annotates antibiotic resistance genes (ARGs), viral hallmark genes, bacterial virulence factors, and non-phage mobile genetic elements (MGEs) in viral and host genomes. |
| **abundance (Abundance Quantification)**        | Quantifies viral scaffold and CDS abundances across metagenomic samples and generates read count and TPM abundance profiles. |
| **risk (Risk Assessment)**                      | Integrates ARG annotations, host characteristics, clinical relevance, and abundance data to calculate and prioritize ARG risk scores at the subtype, sample, and viral scaffold levels. |
| **report (Result Integration and Reporting)**   | Integrates analytical results, restores original sequence identifiers, and generates standardized result tables and bilingual HTML reports. |

The six modules can be executed independently according to specific analytical requirements or coordinated through the unified `run` command to perform the complete analytical workflow, from input sequence preparation to final risk assessment and report generation. For detailed execution commands, input file formats, and parameter descriptions, refer to the **Usage** section.

## Usage

PhaARG-Risk provides a unified command-line interface (CLI) for executing the complete analytical workflow or individual analytical modules. Before running an analysis, ensure that the main Conda environment is activated, all required isolated environments have been installed, and the reference database has been downloaded and configured.

### **Run the Complete Workflow**

The complete analytical workflow can be executed using the `run` command. Set `DATABASE_ROOT` to your configured reference database directory before running the examples below.

```bash
# activate the main Conda environment
conda activate PhaARG-Risk
# Run the complete workflow
PhaARG-Risk run \
  --virus-fasta /path/to/viral_scaffolds.fasta \
  --host-list /path/to/host_genomes.tsv \
  --reads-table /path/to/reads.tsv \
  --database "$DATABASE_ROOT" \
  --outdir /data/PhaARG-Risk/results \
  --threads 16 \
  --task-count 4
```

### Input File Formats

The complete PhaARG-Risk workflow requires three input files: a viral scaffold FASTA file, a host genome list, and a paired-end sequencing read table.

**Viral Scaffold FASTA (--virus-fasta)**

A nucleotide FASTA file containing the viral scaffolds to be analyzed. Both standard FASTA and gzip-compressed FASTA files are supported.

```
>Viral_scaffold_1
ATGCGTACGTAGCTAGCTAG...
>Viral_scaffold_2
ATGCGTACGTAGCTAGCTAG...
```

**Host Genome List (--host-list)**

A tab-separated file specifying the host MAG genome FASTA files. Two input formats are supported. Separate columns with tabs in the two-column format. Relative paths are resolved relative to the directory containing the host genome list:

**Option 1. A single-column file containing genome FASTA paths:**

```
/path/to/MAG_001.fna
/path/to/MAG_002.fna
/path/to/MAG_003.fna
```

**Option 2. A two-column TSV file containing genome identifiers and corresponding FASTA paths:**

```
GenomeID	GenomePath
MAG_001	/path/to/MAG_001.fna
MAG_002	/path/to/MAG_002.fna
MAG_003	/path/to/MAG_003.fna
```

**Paired-end Sequencing Read Table (--reads-table)**

A tab-separated file specifying the paired-end metagenomic sequencing reads for each environmental sample. Separate columns with tabs. The file must contain exactly three columns with the following column names: `SampleID`, `ForwardRead`, and `ReverseRead`. Each sample must have a unique identifier and a corresponding forward and reverse read file. Relative read paths are resolved relative to the directory containing the read table.

**Raw FASTQ data quality control:** Before preparing the reads table, we recommend performing quality control on the raw FASTQ files using an appropriate FASTQ quality-control tool. This helps assess read quality, trim adapter sequences, and filter low-quality reads. Use the resulting quality-controlled paired-end FASTQ files as the forward and reverse reads in this table:

```
SampleID	ForwardRead	ReverseRead
Sample_1	/path/to/Sample_1_R1.fastq.gz	/path/to/Sample_1_R2.fastq.gz
Sample_2	/path/to/Sample_2_R1.fastq.gz	/path/to/Sample_2_R2.fastq.gz
Sample_3	/path/to/Sample_3_R1.fastq.gz	/path/to/Sample_3_R2.fastq.gz
```

### Command-line Parameters

The complete workflow supports the following command-line parameters:

| Parameter           | Description                                             | Default       |
| ------------------- | ------------------------------------------------------- | ------------- |
| --virus-fasta       | Input viral scaffold FASTA file                         | Required      |
| --host-list         | Host MAG genome path list or two-column TSV file        | Required      |
| --reads-table       | Paired-end sequencing read table                        | Required      |
| --database          | Reference database root directory                       | Required      |
| --arg-identity      | Minimum ARG sequence identity (%)                       | 60            |
| --arg-query-cover   | Minimum ARG query coverage (%)                          | 80            |
| --arg-subject-cover | Minimum ARG subject coverage (%)                        | 50            |
| -o, --outdir        | Root directory for workflow outputs                     | .             |
| -t, --threads       | Total CPU thread budget                                 | 16            |
| --task-count        | Maximum number of concurrent tasks                      | 4             |
| --tmpdir            | Optional temporary working directory for external tools | Not specified |

**Notes:**

- The --database parameter is mandatory. The database root must contain the required reference database directories.
- The three --arg-* parameters control the sequence identity and coverage thresholds used for ARG annotation. They can be adjusted according to analytical requirements.
- --threads specifies the total CPU thread budget, whereas --task-count controls the maximum number of concurrent tasks.
- --outdir specifies the root directory for all six analytical stages.
- --tmpdir can be used to specify an alternative temporary working directory when needed.

### Output Directory Structure

After successful execution, PhaARG-Risk automatically organizes the results into six numbered directories under the specified output directory.

```text
phaarg_results/
│
├── 01.prepare/
│   ├── Host_genomes/
│   ├── Host_genomes_coordinates.tsv
│   ├── Virous_scaffold_seq.fna
│   ├── Virous_scaffold_coordinates.tsv
│   ├── Host_genomic_map.tsv
│   └── Virous_scaffold_map.tsv
│
├── 02.characterize/
│   ├── Host_genomad_merged.tsv
│   ├── Host_mobsuite_merged.tsv
│   ├── Host_platon_merged.tsv
│   ├── gtdbtk.unrooted.tree
│   └── GTDBtk_Distance_Matrix.tsv
│
├── 03.annotate/
│   ├── Host_ARGs_Annotation.tsv
│   ├── Virous_ARGs_Annotation.tsv
│   ├── Host_Hallmark_Annotation.tsv
│   ├── Virous_Hallmark_Annotation.tsv
│   ├── Host_MGE_Annotation.tsv
│   └── Host_VFDB_Annotation.tsv
│
├── 04.abundance/
│   ├── ToTal_Genes_Counts.tsv
│   ├── ToTal_Genes_TPM.tsv
│   ├── Virous_Scaffold_Count.tsv
│   └── Virous_Scaffold_TPM.tsv
│
├── 05.risk/
│   ├── ARG_Nearby_Hallmarks.tsv
│   ├── ARG_Risk_Scores.tsv
│   ├── Sample_Risk_Scores.tsv
│   └── Viral_Risk_Scores.tsv
│
└── 06.report/
    ├── PhaARG_Risk_Report_en.html
    ├── PhaARG_Risk_Report_ch.html
    └── [Integrated result tables]
```

The main outputs of each stage are summarized below:

| Directory        | Main outputs                                                 |
| ---------------- | ------------------------------------------------------------ |
| 01.prepare/      | Standardized viral and host sequences, predicted CDSs, genomic coordinates, and original-to-standardized identifier mapping files. |
| 02.characterize/ | Host scaffold classification results, plasmid characterization results, phylogenetic trees, and distance matrices. |
| 03.annotate/     | ARG, viral hallmark, virulence factor, and MGE annotation tables. |
| 04.abundance/    | Gene-level and viral scaffold-level read counts and TPM-normalized abundance matrices. |
| 05.risk/         | ARG subtype risk scores, sample-level risk scores, viral scaffold-level risk scores, and nearby hallmark association results. |
| 06.report/       | Integrated result tables with restored original identifiers and bilingual HTML reports. |

**Important:** The six numbered directories correspond to the individual analytical stages. Do not rename these directories when running downstream modules independently, as subsequent stages use these directory names to locate intermediate results.

### Running Individual Modules

In addition to the complete run command, PhaARG-Risk supports independent execution of individual analytical modules. Users can run specific modules or rerun selected stages without repeating the entire workflow. Modules should be executed according to their data dependencies.

```shell
# Activate the main Conda environment
conda activate PhaARG-Risk

# Sequence preparation
PhaARG-Risk prepare \
  --virus-fasta /path/to/viral_scaffolds.fasta \
  --host-list /path/to/host_genomes.tsv \
  --outdir /data/PhaARG-Risk/results/01.prepare \
  --threads 16 \
  --task-count 4

# Host genome characterization
PhaARG-Risk characterize \
  --input-dir /data/PhaARG-Risk/results/01.prepare \
  --database "$DATABASE_ROOT" \
  --outdir /data/PhaARG-Risk/results/02.characterize \
  --threads 16 \
  --task-count 4

# Functional annotation
PhaARG-Risk annotate \
  --input-dir /data/PhaARG-Risk/results/01.prepare \
  --database "$DATABASE_ROOT" \
  --outdir /data/PhaARG-Risk/results/03.annotate \
  --threads 16

# Abundance quantification
PhaARG-Risk abundance \
  --input-dir /data/PhaARG-Risk/results \
  --reads-table /path/to/reads.tsv \
  --outdir /data/PhaARG-Risk/results/04.abundance \
  --threads 16 \
  --task-count 4

# Risk assessment
PhaARG-Risk risk \
  --input-dir /data/PhaARG-Risk/results \
  --database "$DATABASE_ROOT" \
  --outdir /data/PhaARG-Risk/results/05.risk

# Result integration and reporting
PhaARG-Risk report \
  --input-dir /data/PhaARG-Risk/results \
  --outdir /data/PhaARG-Risk/results/06.report
```

**Important:** When executing individual modules, ensure that all required outputs from preceding stages are available in the specified input directories. In particular:

- characterize and annotate require the output of prepare.
- abundance requires the workflow root containing 01.prepare/ and 03.annotate/.
- risk requires the outputs of 02.characterize/, 03.annotate/, and 04.abundance/, together with the reference database.
- report requires the preceding workflow results, including the identifier mapping files generated by prepare and the risk assessment results generated by risk.

All module-specific output directories should be specified explicitly using --outdir to maintain the expected workflow directory structure.

### Getting Command-line Help

PhaARG-Risk provides built-in help information for the main command and individual analytical modules. Use the following commands to view available options and check the installed software version.

```shell
# Activate the main Conda environment
conda activate PhaARG-Risk

# Display general command-line help
PhaARG-Risk --help

# Display help for individual commands
PhaARG-Risk run --help
PhaARG-Risk prepare --help
PhaARG-Risk characterize --help
PhaARG-Risk annotate --help
PhaARG-Risk abundance --help
PhaARG-Risk risk --help
PhaARG-Risk report --help

# Display the installed software version
PhaARG-Risk --version
```

## Example Analysis

This section demonstrates how to perform an integrated PhaARG-Risk analysis using the example dataset provided in the repository. The example includes viral scaffold sequences, host genome assemblies, and metagenomic sequencing data.

### Example Dataset

The example input files are provided in the example/ directory of the PhaARG-Risk repository:

```shell
example/
├── demo_virous.fna
├── demo_host.tsv
└── demo_sample.tsv
```

The three files are described below:

| File            | Description                   | Contents                            | Data Source                      |
| --------------- | ----------------------------- | ----------------------------------- | -------------------------------- |
| demo_virous.fna | Viral scaffold FASTA file     | 50 viral nucleotide sequences       | Provided in the repository       |
| demo_host.tsv   | Host genome accession list    | 29 NCBI GCA/GCF assembly accessions | NCBI Assembly Database           |
| demo_sample.tsv | Sequencing run accession list | 10 NCBI SRR accessions              | NCBI Sequence Read Archive (SRA) |

The viral FASTA file contains 50 sequences (Virous_001–Virous_050), with sequence lengths ranging from 6,036 to 105,603 bp and a total sequence length of 1,701,749 bp.

The demo_host.tsv file contains 29 unique NCBI genome assembly accessions, with one accession per line and no header. The corresponding host genome assemblies are obtained from the NCBI Assembly Database.

The demo_sample.tsv file contains 10 unique NCBI SRA run accessions, with one accession per line and no header. The corresponding metagenomic sequencing data are obtained from the NCBI Sequence Read Archive (SRA).

**Note:** The host genome and sequencing run accession lists identify the datasets used in this example. They are not directly used as the --host-list and --reads-table inputs. The corresponding genome FASTA files and paired-end sequencing reads must be available locally and organized into the required input formats before analysis.

### Prepare Input Files

The complete PhaARG-Risk workflow requires three input files: a viral scaffold FASTA file, a host genome list, and a paired-end sequencing read table.

**Viral Scaffold FASTA (--virus-fasta)**

The demo_virous.fna file can be used directly as the viral scaffold FASTA input. Both standard FASTA and gzip-compressed FASTA files are supported.

**Host Genome List (--host-list)**

A tab-separated file specifying the host genome FASTA files. Two input formats are supported. Separate columns with tabs in the two-column format.

**Option 1. A single-column file containing genome FASTA paths:**

```shell
/path/to/host_genomes/GCF_014635045.1.fna
/path/to/host_genomes/GCF_002902365.1.fna
/path/to/host_genomes/GCF_040739495.1.fna
...
```

Each line contains the path to one host genome FASTA file, without a header. Genome identifiers are automatically derived from the FASTA filenames.

**Option 2. A two-column TSV file containing genome identifiers and corresponding FASTA paths:**

```
GenomeID	GenomePath
GCF_014635045.1	/path/to/host_genomes/GCF_014635045.1.fna
GCF_002902365.1	/path/to/host_genomes/GCF_002902365.1.fna
GCF_040739495.1	/path/to/host_genomes/GCF_040739495.1.fna
...
```

The first column specifies genome identifiers, and the second column specifies the corresponding FASTA file paths.

Both formats are supported by PhaARG-Risk. Relative paths are resolved relative to the directory containing the host genome list.

**Paired-end Sequencing Read Table (--reads-table)**

A tab-separated file named reads.tsv specifying the paired-end metagenomic sequencing reads for each sample. Separate columns with tabs. The file must contain the following three columns: SampleID, ForwardRead, and ReverseRead.

**Raw FASTQ data quality control:** Before preparing `reads.tsv`, we recommend performing quality control on the raw FASTQ files using an appropriate FASTQ quality-control tool. This helps assess read quality, trim adapter sequences, and filter low-quality reads. Use the resulting quality-controlled paired-end FASTQ files in this table.

Example:

```shell
SampleID	ForwardRead	ReverseRead
SRR26937414	/path/to/reads/SRR26937414_1.fastq.gz	/path/to/reads/SRR26937414_2.fastq.gz
SRR18654547	/path/to/reads/SRR18654547_1.fastq.gz	/path/to/reads/SRR18654547_2.fastq.gz
SRR16308655	/path/to/reads/SRR16308655_1.fastq.gz	/path/to/reads/SRR16308655_2.fastq.gz
...
```

Each sample must have a unique identifier and a corresponding forward and reverse read file. Ensure that the sequencing runs used provide paired-end reads. Relative read paths are resolved relative to the directory containing the read table.

### Run the Complete Example Analysis

After preparing the three input files and configuring the reference database, activate the main Conda environment:

```shell
# Activate the main Conda environment
conda activate PhaARG-Risk

# Run the complete example analysis
PhaARG-Risk run \
  --virus-fasta /path/to/PhaARG-Risk/example/demo_virous.fna \
  --host-list /path/to/PhaARG-Risk/example/Host_Genomic_Path.tsv \
  --reads-table /path/to/PhaARG-Risk/example/reads.tsv \
  --database "$DATABASE_ROOT" \
  --outdir /path/to/PhaARG-Risk/example/example_results \
  --threads 16 \
  --task-count 4
```

Replace the example paths with the actual locations of the input files and reference database on your system. The --host-list parameter accepts either of the two supported host genome list formats described above.

The --database parameter specifies the reference database root directory, while --outdir specifies the root directory for all six analytical stages.

## References

This section provides citation information for the PhaARG-Risk companion reference database and the original publications describing the databases, methodological framework, and bioinformatics tools used in the workflow.

### Companion database

If you use the companion VirARG-Risk Reference Database v1.0, please cite its Zenodo record:

VirARG-Risk Reference Database v1.0. Zenodo. https://doi.org/10.5281/zenodo.24788240

### Reference databases

Cite the original publication(s) corresponding to the database resources included in or used with your analysis:

- Alcock BP, Huynh W, Chalil R, et al. CARD 2023: expanded curation, support for machine learning, and resistome prediction at the Comprehensive Antibiotic Resistance Database. *Nucleic Acids Research*. 2023;51(D1):D690-D699. https://doi.org/10.1093/nar/gkac920
- Yang Y, Jiang X, Chai B, et al. ARGs-OAP: online analysis pipeline for antibiotic resistance genes detection from metagenomic data using an integrated structured ARG-database. *Bioinformatics*. 2016;32(15):2346-2351. https://doi.org/10.1093/bioinformatics/btw136
- Yin X, Jiang XT, Chai B, et al. ARGs-OAP v2.0 with an expanded SARG database and Hidden Markov Models for enhancement characterization and quantification of antibiotic resistance genes in environmental metagenomes. *Bioinformatics*. 2018;34(13):2263-2270. https://doi.org/10.1093/bioinformatics/bty053
- Liu B, Zheng D, Zhou S, et al. VFDB 2022: a general classification scheme for bacterial virulence factors. *Nucleic Acids Research*. 2022;50(D1):D912-D917. https://doi.org/10.1093/nar/gkab1107
- Zhou S, Liu B, Zheng D, et al. VFDB 2025: an integrated resource for exploring anti-virulence compounds. *Nucleic Acids Research*. 2025;53(D1):D871-D877. https://doi.org/10.1093/nar/gkae968
- Brown CL, Mullet J, Hindi F, et al. mobileOG-db: a manually curated database of protein families mediating the life cycle of bacterial mobile genetic elements. *Applied and Environmental Microbiology*. 2022;88(18):e00991-22. https://doi.org/10.1128/aem.00991-22
- Nayfach S, Camargo AP, Schulz F, et al. CheckV assesses the quality and completeness of metagenome-assembled viral genomes. *Nature Biotechnology*. 2021;39:578-585. https://doi.org/10.1038/s41587-020-00774-7
- Camargo AP, Roux S, Schulz F, et al. Identification of mobile genetic elements with geNomad. *Nature Biotechnology*. 2024;42:1303-1312. https://doi.org/10.1038/s41587-023-01953-y
- Parks DH, Chuvochina M, Rinke C, et al. GTDB: an ongoing census of bacterial and archaeal diversity through a phylogenetically consistent, rank normalized and complete genome-based taxonomy. *Nucleic Acids Research*. 2022;50(D1):D785-D794. https://doi.org/10.1093/nar/gkab776
- GBD 2019 Antimicrobial Resistance Collaborators. Global mortality associated with 33 bacterial pathogens in 2019: a systematic analysis for the Global Burden of Disease Study 2019. *The Lancet*. 2022;400(10369):2221-2248. https://doi.org/10.1016/S0140-6736(22)02185-7

### Bioinformatics software and libraries

The following are the principal tools and libraries used in the PhaARG-Risk v1.0.0 workflow. Cite the publications for the tools used in your analysis. Software versions correspond to those specified in the repository's environment configuration and isolated software environments.

- Buchfink B, Reuter K, Drost HG. Sensitive protein alignments at tree-of-life scale using DIAMOND. *Nature Methods*. 2021;18:366-368. https://doi.org/10.1038/s41592-021-01101-x
- Robertson J, Nash JHE. MOB-suite: software tools for clustering, reconstruction and typing of plasmids from draft assemblies. *Microbial Genomics*. 2018;4(8):e000206. https://doi.org/10.1099/mgen.0.000206
- Robertson J, Bessonov K, Schonfeld J, et al. Universal whole-sequence-based plasmid typing and its utility to prediction of host range and epidemiological surveillance. *Microbial Genomics*. 2020;6(10):e000435. https://doi.org/10.1099/mgen.0.000435
- Schwengers O, Barth P, Falgenhauer L, et al. Platon: identification and characterization of bacterial plasmid contigs in short-read draft assemblies exploiting protein sequence-based replicon distribution scores. *Microbial Genomics*. 2020;6(10):e000398. https://doi.org/10.1099/mgen.0.000398
- Carattoli A, Zankari E, García-Fernández A, et al. In silico detection and typing of plasmids using PlasmidFinder and plasmid multilocus sequence typing. *Antimicrobial Agents and Chemotherapy*. 2014;58(7):3895-3903. https://doi.org/10.1128/AAC.02412-14
- Garcillán-Barcia MP, Redondo-Salvo S, Vielva L, de la Cruz F. MOBscan: automated annotation of MOB relaxases. *Methods in Molecular Biology*. 2020;2075:295-308. https://doi.org/10.1007/978-1-4939-9877-7_21
- Chaumeil PA, Mussig AJ, Hugenholtz P, Parks DH. GTDB-Tk v2: memory friendly classification with the genome taxonomy database. *Bioinformatics*. 2022;38(23):5315-5316. https://doi.org/10.1093/bioinformatics/btac672
- Larralde M, Zeller G. PyHMMER: a Python library binding to HMMER for efficient sequence analysis. *Bioinformatics*. 2023;39(5):btad214. https://doi.org/10.1093/bioinformatics/btad214
- Larralde M. Pyrodigal: Python bindings and interface to Prodigal, an efficient method for gene prediction in prokaryotes. *Journal of Open Source Software*. 2022;7(72):4296. https://doi.org/10.21105/joss.04296
- Hyatt D, Chen GL, LoCascio PF, et al. Prodigal: prokaryotic gene recognition and translation initiation site identification. *BMC Bioinformatics*. 2010;11:119. https://doi.org/10.1186/1471-2105-11-119
- Larralde M. Pyrodigal-gv: a Pyrodigal extension to predict genes in giant viruses and viruses with alternative genetic code [software]. GitHub. https://github.com/althonos/pyrodigal-gv
- Vasimuddin M, Misra S, Li H, Aluru S. Efficient architecture-aware acceleration of BWA-MEM for multicore systems. *2019 IEEE International Parallel and Distributed Processing Symposium (IPDPS)*. 2019:314-324. https://doi.org/10.1109/IPDPS.2019.00041
- Danecek P, Bonfield JK, Liddle J, et al. Twelve years of SAMtools and BCFtools. *GigaScience*. 2021;10(2):giab008. https://doi.org/10.1093/gigascience/giab008
- Aroney STN, Newell RJ, Nissen JN, et al. CoverM: read alignment statistics for metagenomics. *Bioinformatics*. 2025;41(4):btaf147. https://doi.org/10.1093/bioinformatics/btaf147
- Bray NL, Pimentel H, Melsted P, Pachter L. Near-optimal probabilistic RNA-seq quantification. *Nature Biotechnology*. 2016;34:525-527. https://doi.org/10.1038/nbt.3519
- Moreno MA, Holder MT, Sukumaran J. DendroPy 5: a mature Python library for phylogenetic computing. *Journal of Open Source Software*. 2024;9(101):6943. https://doi.org/10.21105/joss.06943
- Cock PJA, Antao T, Chang JT, et al. Biopython: freely available Python tools for computational molecular biology and bioinformatics. *Bioinformatics*. 2009;25(11):1422-1423. https://doi.org/10.1093/bioinformatics/btp163
- McKinney W. Data Structures for Statistical Computing in Python. *Proceedings of the 9th Python in Science Conference*. 2010:56-61. https://doi.org/10.25080/Majora-92bf1922-00a

The geNomad publication listed in the Reference databases section also describes the software and its marker-based classification framework. It is not repeated here.

### Methodological background

For the conceptual background of the multidimensional resistome risk assessment framework, see:

Li B, Jiang L, Johnson TA, et al. Global health risks lurking in livestock resistome. *Science Advances*. 2025;11(26):eadt8073. https://doi.org/10.1126/sciadv.adt8073

This methodological reference provides the conceptual foundation for the risk assessment framework adopted and extended by PhaARG-Risk. It does not replace citations to the specific databases and software tools used.

### Software manuscript status

The PhaARG-Risk software manuscript has not yet been published. When citing the implementation itself, identify the repository and the exact software version or Git commit used. Do not cite the software as a published journal article unless a corresponding publication becomes available.

PhaARG-Risk GitHub repository: https://github.com/xwhld/PhaARG-Risk.

## License

The original PhaARG-Risk software source code, scripts, and accompanying documentation owned by the copyright holder are distributed under the **VirARG-Risk Non-Commercial Software License, Version 1.0**.

The software is available for permitted non-commercial purposes, including academic and scientific research, education, teaching, and personal learning. Commercial use requires prior written authorization from the copyright holder.

See the [LICENSE](LICENSE) file for the complete terms.

Third-party software, reference databases, sequences, HMM profiles, database indexes, and annotations are **not** covered by the PhaARG-Risk software license. They remain subject to their respective original licenses, copyright notices, and terms of use. See the `THIRD_PARTY_LICENSES.txt` file provided with the Zenodo database record for third-party attribution and licensing information.

For commercial licensing inquiries concerning the original PhaARG-Risk software, please contact the project maintainers.
