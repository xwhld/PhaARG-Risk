# Supplementary Method 1. Multidimensional risk assessment of phage-borne antibiotic resistance genes

This section provides detailed descriptions of the multidimensional risk assessment methodology implemented in PhaARG-Risk, including the definitions and calculations of individual risk indicators, composite risk scoring and classification, and abundance-weighted risk quantification at the sample and phage levels. Implementation-specific details for PhaARG-Risk v1.0.0 are also provided.

## 1. Phage-mediated ARG mobility (M)

For each ARG type–subtype combination, we followed previously described approaches [2,3] to identify non-overlapping ARG–phage hallmark gene pairs located within 5 kb upstream or downstream of an ARG on the corresponding scaffold. Pairing was based on the annotated positions of ARGs, phage hallmark genes, and genes associated with non-phage mobile genetic elements (MGEs). If the nearest non-phage MGE-associated gene was closer to an ARG than the nearest phage hallmark gene, all pairs involving that ARG were excluded.

The number of valid pairs for each type–subtype combination was then normalized by the maximum number of non-overlapping pairs observed across all combinations before MGE-based exclusion:

```math
M_{1i} = \frac{\alpha_i}{\alpha_{\max}}
\qquad \text{(1)}
```

Here, $\alpha_i$ is the number of valid ARG–hallmark gene pairs remaining for ARG subtype $i$ after exclusion of non-phage MGE-associated pairs, and $\alpha_{\max}$ is the maximum pre-exclusion number of non-overlapping pairs across all ARG type–subtype combinations.

A second indicator, M2, describes the relative occurrence of each ARG subtype in phage sequences:

```math
M_{2i} = \frac{V_i}{CHR_i + V_i}
\qquad \text{(2)}
```

Here, $V_i$ denotes the number of detections of ARG subtype $i$ in phage sequences, whereas $CHR_i$ denotes its number of detections in non-plasmid-derived bacterial chromosome-like sequences. The v1.0.0 implementation handles a zero denominator as described in Section 6.1.

## 2. Clinical significance (C)

C is characterized by two indicators: the clinical criticality of the relevant antimicrobial class (C1) and its clinical use (C2).

For C1, antimicrobial classes associated with each ARG are classified according to the World Health Organization (WHO) List of Medically Important Antimicrobials for Human Medicine, following the scoring scheme of Li et al. [1]. The five categories—highest priority critically important, critically important, highly important, important, and generally important—are assigned scores of 1, 0.75, 0.50, 0.25, and 0, respectively.

C2 is derived from antimicrobial consumption data in the ResistanceMap database [4] and quantifies the proportion of total antimicrobial use attributable to classes associated with a given ARG:

```math
C_{2i} =
\frac{\displaystyle\sum_{j=1}^{n}\varepsilon_j}
{\varepsilon_{\mathrm{all}}}
\qquad \text{(3)}
```

Here, $n$ is the number of antimicrobial classes associated with ARG subtype $i$, $\varepsilon_j$ is the clinical consumption of the $j$-th associated antimicrobial class, and $\varepsilon_{\mathrm{all}}$ is the total clinical consumption across all antimicrobial classes.

## 3. Host pathogenic relevance (H)

H is assessed using the phylogenetic relatedness of predicted phage hosts to high-risk pathogens (H1) and the diversity of virulence factors in those hosts (H2).

For H1, a reference set of 46 pathogenic bacterial strains was assembled from the high-risk pathogen genomes reported by Li et al. [1] and additional pathogen genomes curated in this study (Supplementary Data 21). A phylogenetic tree comprising predicted phage-host metagenome-assembled genomes (MAGs) and the reference pathogens was inferred using 120 bacterial single-copy marker genes (bac120) [5].

Phylogenetic distances between host MAGs and reference pathogens were calculated and weighted using global mortality-burden estimates for bacterial pathogens [6]:

```math
D_{ij} = \frac{d_{ij}}{T_{ij}}
\qquad \text{(4)}
```

Here, $D_{ij}$ denotes the mortality-burden-weighted phylogenetic distance between host genome $i$ and reference pathogen $j$, $d_{ij}$ is their phylogenetic distance, and $T_{ij}$ is the mortality burden assigned to the corresponding reference pathogen.

These weighted distances were combined to derive an overall pathogenic-relevance index for each host genome:

```math
g_i = \frac{1}{\displaystyle\sum_{j=1}^{n}D_{ij}}
\qquad \text{(5)}
```

Here, $g_i$ is the composite pathogenic-relevance index for host genome $i$, and $n$ is the number of reference pathogens. Larger values of $g_i$ indicate stronger phylogenetic associations with pathogens contributing a greater mortality burden.

The index was then normalized to its maximum value across host genomes:

```math
G_i = \frac{g_i}{g_{\max}}
\qquad \text{(6)}
```

Here, $G_i$ denotes the normalized composite pathogenic-relevance index for host genome $i$, and $g_{\max}$ denotes the maximum value of $g$ across the host genomes evaluated.

When an ARG subtype was associated with multiple host genomes, the mean of their normalized indices was used as its H1 score:

```math
H_{1i} = \frac{1}{m}\sum_{j=1}^{m}G_{ij}
\qquad \text{(7)}
```

Here, $H_{1i}$ is the host phylogenetic pathogenic-relevance score of ARG subtype $i$, $G_{ij}$ is the normalized composite index for its $j$-th associated host genome, and $m$ is the number of associated host genomes.

H2 describes the diversity of virulence factors detected in predicted phage hosts. Annotations obtained from the Virulence Factor Database (VFDB) were mapped to genomic coordinates in host MAGs [7], and the number of distinct VFDB identifiers (VFIDs) was counted for each host. Based on ARG subtype–host associations, distinct virulence factors detected among the hosts associated with each ARG subtype were compiled. These counts were normalized by the maximum across all evaluated ARG subtypes:

```math
H_{2i} = \frac{\beta_i}{\beta_{\max}}
\qquad \text{(8)}
```

Here, $\beta_i$ is the number of distinct virulence factors detected among the host genomes associated with ARG subtype $i$, and $\beta_{\max}$ is the maximum corresponding number across ARG subtypes.

## 4. Composite risk scoring and classification

The two indicators within each dimension were summed to obtain the corresponding M, C, and H scores for ARG subtype $i$:

```math
M_i = M_{1i} + M_{2i}
\qquad \text{(9)}
```

```math
C_i = C_{1i} + C_{2i}
\qquad \text{(10)}
```

```math
H_i = H_{1i} + H_{2i}
\qquad \text{(11)}
```

The composite risk score (RS) for each ARG subtype was subsequently calculated using a multiplicative model:

```math
RS_i = M_i \times C_i \times H_i
\qquad \text{(12)}
```

Here, $M_i$, $C_i$, and $H_i$ represent the genetic mobility, clinical significance, and host pathogenic relevance scores, respectively, for ARG subtype $i$, and $RS_i$ denotes its composite risk score.

ARG type–subtype combinations with positive composite risk scores were assigned to three risk-priority categories based on their respective $RS_i$ values:

| Risk category | Risk priority | Score range |
|:---|:---|:---|
| R1 | High priority | $RS_i \geq 1$ |
| R2 | Intermediate priority | $0.2 \leq RS_i < 1$ |
| R3 | Low priority | $0 < RS_i < 0.2$ |

## 5. Risk quantification at the sample and phage levels

To quantify the aggregate risk burden associated with phage-borne ARGs across environmental samples, the composite risk score of each ARG subtype was weighted by its corresponding TPM-normalized abundance in each sample. The sample-level risk burden (SRB) was calculated as follows:

```math
SRB_k = \sum_{i=1}^{N} A_{ik} \times RS_i
\qquad \text{(13)}
```

Here, $SRB_k$ represents the composite risk burden of the $k$-th environmental sample; $A_{ik}$ denotes the TPM-normalized abundance of the $i$-th ARG subtype in sample $k$; $RS_i$ represents its composite risk score; and $N$ is the total number of ARG subtypes included in the assessment.

To identify individual phage genomes contributing most substantially to the estimated risk burden, the composite risk scores of all ARG subtypes carried by each phage genome were summed and weighted by the corresponding TPM-normalized phage abundance in each sample. The resulting abundance-weighted phage-level risk score was defined as:

```math
VBS_{jk} = A_{jk} \times \sum_{i \in I_j} RS_i
\qquad \text{(14)}
```

Here, $VBS_{jk}$ denotes the abundance-weighted risk score of the $j$-th ARG-carrying phage in sample $k$; $A_{jk}$ represents the TPM-normalized abundance of that phage genome in the corresponding sample; $I_j$ denotes the set of ARG subtypes carried by phage $j$; and $RS_i$ represents the composite risk score of the corresponding ARG subtype.

Phage genomes are subsequently ranked in descending order of the resulting phage-level risk score to prioritize those making the greatest estimated contributions to phage-associated ARG risk in different environmental samples.

## 6. Implementation-specific notes for PhaARG-Risk v1.0.0

The following details describe implementation-specific procedures in PhaARG-Risk v1.0.0. They clarify how selected indicators and abundance-weighted risk metrics are handled in the software and distinguish the implemented calculations from the general methodological formulations described above.

### 6.1. M2 special case

Let $V_i$ denote the number of detections of ARG subtype $i$ in phage sequences, and let $CHR_i$ denote its number of detections in retained non-plasmid, chromosome-like host scaffolds. In the v1.0.0 implementation, M2 is calculated as:

```math
M_{2i} =
\begin{cases}
\dfrac{V_i}{V_i + CHR_i}, & V_i + CHR_i > 0, \\
0, & V_i + CHR_i = 0.
\end{cases}
\qquad \text{(I1)}
```

Here, $V_i$ denotes the number of detections of ARG subtype $i$ in phage sequences, whereas $CHR_i$ denotes its number of detections in retained non-plasmid-derived, bacterial chromosome-like host sequences. When an ARG subtype is detected exclusively in phage sequences, M2 equals 1. For example, 5 detections in phage sequences and 0 in chromosome-like host sequences give $5 / (5 + 0) = 1$. When neither sequence category contains any detections, M2 is assigned zero.

### 6.2. Host pathogenic relevance

H1 and H2 are calculated from the supplied host MAGs carrying the corresponding ARG type–subtype combination. The current scoring implementation does not use explicit phage–host pair assignments for these H-score calculations.

### 6.3. Sample-level risk calculation

In the v1.0.0 implementation, the risk contribution of each phage ARG-encoding gene is calculated from its TPM-normalized abundance and the sum of the composite risk scores associated with its retained ARG annotations. The sample-level risk burden is therefore calculated as:

```math
SRB_k =
\sum_{g \in G_{\mathrm{ARG}}}
TPM_{gk}
\left(
\sum_{a \in A_g} RS_{s(a)}
\right)
\qquad \text{(I2)}
```

Here, $G_{\mathrm{ARG}}$ is the set of phage ARG-encoding genes with at least one valid retained risk annotation; $TPM_{gk}$ is the TPM-normalized abundance of gene $g$ in sample $k$; $A_g$ is the set of retained ARG type–subtype annotations assigned to gene $g$; and $RS_{s(a)}$ is the composite risk score of the subtype associated with annotation $a$. When a gene has multiple retained ARG annotations, their subtype-specific risk scores are summed before multiplication by the gene TPM.

### 6.4. Phage scaffold-level risk calculation

For phage scaffold $j$, the implementation sums its TPM-normalized abundance across all analyzed samples and weights this cumulative abundance by the sum of the risk scores for its retained gene-level ARG annotations:

```math
VRS_j =
\left(\sum_{k=1}^{K}A_{jk}\right)
\left(
\sum_{g \in G_j}
\sum_{a \in A_g}RS_{s(a)}
\right)
\qquad \text{(I3)}
```

Here, $A_{jk}$ is the TPM-normalized abundance of phage scaffold $j$ in sample $k$; $K$ is the number of analyzed samples; $G_j$ is the set of retained phage ARG-encoding genes on scaffold $j$; and $A_g$ is the set of retained ARG annotations assigned to gene $g$.

Each retained gene-level annotation contributes to the scaffold-level risk sum. Phage scaffolds are ranked by descending $VRS_j$.

### 6.5. Interpretation

The scores represent potential risk and relative prioritization rather than experimentally measured transfer rates, infectivity, or disease probabilities. Dataset-dependent normalization should be considered when comparing scores from independent analyses.

## References

1. Li B, Jiang L, Johnson TA, et al. Global health risks lurking in livestock resistome. *Science Advances*. 2025;11(26):eadt8073. https://doi.org/10.1126/sciadv.adt8073
2. Baker M, Zhang X, Maciel-Guerra A, et al. Machine learning and metagenomics reveal shared antimicrobial resistance profiles across multiple chicken farms and abattoirs in China. *Nature Food*. 2023;4:707–720. https://doi.org/10.1038/s43016-023-00814-w
3. Kant P, Petersen B, Sicheritz-Pontén T, Kondabagil K. On the low abundance of antibiotic resistance genes in bacteriophage genomes and their random acquisition via specialized transduction. *Genome Biology and Evolution*. 2026;18(5):evag079. https://doi.org/10.1093/gbe/evag079
4. One Health Trust. ResistanceMap: Antibiotic Use. 2026. https://resistancemap.onehealthtrust.org/AntibioticUse.php (accessed 27 October 2026).
5. Parks DH, Chuvochina M, Waite DW, et al. A standardized bacterial taxonomy based on genome phylogeny substantially revises the tree of life. *Nature Biotechnology*. 2018;36(10):996–1004. https://doi.org/10.1038/nbt.4229
6. GBD 2019 Antimicrobial Resistance Collaborators. Global mortality associated with 33 bacterial pathogens in 2019: a systematic analysis for the Global Burden of Disease Study 2019. *The Lancet*. 2022;400(10369):2221–2248. https://doi.org/10.1016/S0140-6736(22)02185-7
7. Zhou S, Liu B, Zheng D, Chen L, Yang J. VFDB 2025: an integrated resource for exploring anti-virulence compounds. *Nucleic Acids Research*. 2025;53(D1):D871–D877. https://doi.org/10.1093/nar/gkae968
