# VirARG-Risk

**VirARG-Risk** is a Python-based bioinformatics workflow for assessing the relative risks associated with virus-associated antibiotic resistance genes (ARGs). It combines genomic context, ARG annotations, host-associated biological features, and sequencing abundance information.

> **Project status:** Source-code preparation version. The complete six-stage workflow has **not** yet been verified end-to-end in a reproducible environment. Risk scores are intended for relative prioritization, not direct estimates of transfer probability or clinical outcome.

## Workflow

1. **Prepare:** Normalize viral sequences and host metagenome-assembled genomes (MAGs); predict genes.
2. **Characterize:** Characterize host genomes and phylogenetic relationships.
3. **Annotate:** Annotate ARGs, viral hallmark genes, mobile genetic elements, and virulence factors.
4. **Abundance:** Quantify reads and summarize abundance across samples.
5. **Risk:** Calculate ARG mobility (`M`), clinical relevance (`C`), host-associated pathogenicity (`H`), and combined relative risk.
6. **Report:** Generate tabular results and report pages.

The risk assessment combines three dimensions:

```text
RiskScore = M * C * H
M = M1 + M2
H = H1 + H2
```

`M1` incorporates proximity to viral hallmark genes and competing evidence from non-phage MGEs; `M2` describes distribution between viral and host chromosomal ARG records. `H1` uses phylogenetic distances and reference pathogen burden; `H2` uses virulence-factor diversity. Clinical relevance is derived from reference ARG metadata.

## Repository layout

```text
VirARG-Risk/
├── varisk/                  # Python package and six pipeline stages
│   ├── cli.py              # Click command-line interface
│   ├── pipeline.py         # Workflow orchestration
│   ├── risk.py             # Risk-scoring logic
│   ├── report.py           # Report generation
│   └── report.html         # HTML report template
├── pyproject.toml          # Python packaging metadata
├── .gitignore              # Files excluded from version control
└── README.md
```

## Python requirements

The source code imports Python packages including `pandas`, `click`, `loguru`, `biopython`, `pyrodigal`, `pyrodigal-gv`, `pyhmmer`, and `dendropy`. The `pyproject.toml` lists these dependencies; compatibility across their versions still needs to be validated.

A Python environment using **Python 3.10 or later** is recommended because the source uses modern type annotations.

From the repository root, install the Python package in editable mode:

```bash
python -m pip install -e .
VirARG-Risk --help
VirARG-Risk run --help
```

**Important:** Python package installation alone is not sufficient to run the full workflow. External programs and reference databases must also be set up, including the ones required by the corresponding stages (e.g. DIAMOND, BWA-MEM2, Kallisto, SAMtools, geNomad, GTDB-Tk, Platon and MOB-suite). The current implementation expects some external tools in specifically named Conda environments (see `varisk/config.py`). These installation requirements have **not yet been automated**.

## Run the workflow

The CLI provides a `run` command and individual stage commands. To view the supported flags:

```bash
VirARG-Risk run --help
```

A command template (substitute actual paths and required reference databases):

```bash
VirARG-Risk run \
  --virus-fasta /path/to/viral_scaffolds.fasta \
  --host-list /path/to/host_MAGs.tsv \
  --reads-table /path/to/samples.tsv \
  --database /path/to/database \
  -o /path/to/results
```

The sample table must contain tab-separated columns `SampleID`, `ForwardRead`, `ReverseRead`. Use `VirARG-Risk run --help` for optional parameters such as external database paths and CPU threads.

## Data and outputs

Reference databases, raw sequence reads, and analysis outputs are **not included** in this repository. Source-code modules use project-relative database paths by default; you may specify `--database` to change the reference database root.

Typical risk output files include:

- `ARG_Risk_Scores.tsv`
- `Sample_Risk_Scores.tsv`
- `Viral_Risk_Scores.tsv`

Output formats may change during validation and development.

## Development notes

- The `--host-associations` option is present in the interface, but it is not currently incorporated into the `M × C × H` weighting in the supplied code.
- The Python source modules in this preparation package are copied unchanged from the provided source archive.
- Example inputs, automated tests, complete reference-database documentation, a validated environment lockfile, and a license have not yet been supplied.

## License

A license has **not yet been selected**. Please confirm the legal rights to distribute this software and select a license before making the repository public.
