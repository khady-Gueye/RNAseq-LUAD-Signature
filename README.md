# RNA-seq Analysis of TCGA Lung Adenocarcinoma (LUAD)

## Overview

This project presents a complete RNA-seq analysis workflow designed to identify transcriptomic alterations associated with **lung adenocarcinoma (LUAD)**.

The analysis compares **primary lung tumor samples** with **solid normal lung tissues** using publicly available TCGA data accessed through the `recount3` framework.

The workflow includes:

- RNA-seq data acquisition and preprocessing
- gene expression filtering
- DESeq2 normalization and differential expression analysis
- exploratory analysis using PCA
- identification of differentially expressed genes
- visualization using Volcano plots and heatmaps
- Gene Ontology (GO) enrichment analysis
- KEGG pathway enrichment analysis
- Gene Set Enrichment Analysis (GSEA) using GO Biological Process and KEGG

The objective is to characterize the major transcriptional and biological processes distinguishing lung adenocarcinoma from normal lung tissue.

---

## Biological Question

**Which genes and biological pathways are differentially regulated between primary lung adenocarcinoma tumors and normal lung tissues?**

The project investigates whether the tumor transcriptome reveals characteristic alterations in processes related to:

- cell proliferation
- cell cycle regulation
- extracellular matrix organization
- immune processes
- vascular and endothelial biology
- signaling pathways
- lung tissue organization and function

---

## Dataset

RNA-seq data were obtained from the **TCGA Lung Adenocarcinoma (TCGA-LUAD)** cohort through `recount3`.

Two biological conditions were retained:

| Condition | Samples |
|---|---:|
| Primary Tumor | 540 |
| Solid Tissue Normal | 59 |
| **Total** | **599** |

The analysis therefore compares:

**Primary Tumor vs Solid Tissue Normal**

The normal tissue group was used as the reference condition in the DESeq2 design.

---

## Analysis Workflow

The project follows the workflow below:

```text
TCGA-LUAD / recount3
        |
        v
Sample selection
540 Primary Tumor
59 Solid Tissue Normal
        |
        v
Count transformation
        |
        v
Low-expression filtering
        |
        v
DESeq2 dataset
        |
        +--------------------+
        |                    |
        v                    v
VST transformation      Differential expression
        |                    |
        v                    v
       PCA              Volcano plot
                             |
                             v
                         Top genes
                             |
                             v
                          Heatmap
                             |
              +--------------+--------------+
              |              |              |
              v              v              v
             GO             KEGG           GSEA
                                           |
                                  +--------+--------+
                                  |                 |
                                  v                 v
                                GO BP              KEGG
```

---

# Methods

## 1. RNA-seq preprocessing

RNA-seq data were processed from the TCGA-LUAD cohort using `recount3`.

The recount3 count representation was transformed into count values suitable for downstream RNA-seq analyses.

Genes with very low expression were removed before statistical modeling to reduce noise and limit testing of uninformative features.

---

## 2. DESeq2 analysis

Differential expression analysis was performed using **DESeq2**.

The experimental design was:

```r
design = ~ condition
```

with:

```text
Reference = Solid Tissue Normal
Comparison = Primary Tumor
```

Therefore:

- positive `log2FoldChange` → higher expression in tumors
- negative `log2FoldChange` → lower expression in tumors

Genes were considered differentially expressed using:

```text
adjusted p-value < 0.05
|log2FoldChange| > 1
```

The adjusted p-value controls the false discovery rate associated with testing thousands of genes simultaneously.

---

# Exploratory Analysis

## Principal Component Analysis

Variance Stabilizing Transformation (VST) was applied before PCA to make the expression variance more suitable for exploratory visualization.

![PCA of TCGA-LUAD samples](results/figures/PCA_TCGA_LUAD.png)

The PCA reveals a global transcriptomic separation between primary tumor and normal lung samples.

PC1 explains approximately **15%** of the variance and PC2 approximately **9%**.

Although biological heterogeneity remains within the tumor group, the overall separation indicates that tumor status represents an important source of variation in the transcriptomic profiles.

---

# Differential Gene Expression

## Volcano Plot

![Volcano plot](results/figures/volcano_plot.png)

The Volcano plot summarizes both the magnitude and statistical significance of differential gene expression.

Genes are classified according to the thresholds:

```text
padj < 0.05
|log2FoldChange| > 1
```

Genes with positive log2 fold changes correspond to genes overexpressed in tumors, whereas negative values correspond to genes underexpressed in tumors.

This analysis demonstrates extensive transcriptional remodeling between lung adenocarcinoma and normal lung tissue.

---

## Heatmap of the Top 50 Differentially Expressed Genes

The 50 most statistically significant differentially expressed genes were selected and visualized after VST transformation and gene-wise standardization.

![Heatmap of top 50 differentially expressed genes](results/figures/heatmap_top50.png)

The heatmap highlights distinct expression patterns between tumor and normal samples.

Hierarchical clustering also illustrates the strong transcriptional differences associated with the tumor phenotype.

---

# Functional Enrichment Analysis

Differential expression provides a gene-level view of the disease.

Functional enrichment analyses were therefore performed to determine whether groups of altered genes participate in common biological processes or pathways.

Two complementary approaches were used:

1. **Over-representation analysis (ORA)** using significant up- and downregulated genes.
2. **Gene Set Enrichment Analysis (GSEA)** using the complete ranked gene list.

---

# Gene Ontology Enrichment

## Upregulated Genes

![GO enrichment of upregulated genes](results/functional_enrichment/GO/GO_BP_upregulated.png)

GO Biological Process enrichment of tumor-upregulated genes identifies coordinated biological programs altered in lung adenocarcinoma.

These results help move from individual differentially expressed genes toward biological processes potentially associated with the tumor phenotype.

---

## Downregulated Genes

![GO enrichment of downregulated genes](results/functional_enrichment/GO/GO_BP_downregulated.png)

The downregulated gene set contains enriched processes related to several aspects of normal tissue biology, including vascular, circulatory and cilia-associated processes.

These results suggest that LUAD involves not only activation of tumor-associated transcriptional programs but also loss or alteration of biological functions characteristic of normal lung tissue.

---

# KEGG Pathway Enrichment

## Upregulated Genes

![KEGG enrichment of upregulated genes](results/functional_enrichment/KEGG/KEGG_upregulated.png)

KEGG analysis highlights several pathways associated with genes overexpressed in tumor samples.

Importantly, **Cell cycle** appears among the enriched pathways.

Activation of cell-cycle-associated genes is biologically consistent with increased proliferation of cancer cells.

Genes involved in cell-cycle progression and mitosis can therefore contribute to the strong transcriptomic differences observed between LUAD tumors and normal tissues.

---

## Downregulated Genes

![KEGG enrichment of downregulated genes](results/functional_enrichment/KEGG/KEGG_downregulated.png)

KEGG enrichment of downregulated genes reveals additional pathways whose transcriptional activity is reduced in tumor samples relative to normal lung tissue.

KEGG pathway names should be interpreted as curated molecular gene sets rather than direct evidence that another disease represented by a pathway is present in the samples.

---

# Gene Set Enrichment Analysis

Unlike ORA, GSEA does not require selecting genes using a fixed differential-expression cutoff.

Instead, all mapped genes are ranked according to their differential expression signal.

After mapping Ensembl identifiers to Entrez identifiers and resolving duplicated mappings, the final ranked list contained:

**20,853 unique genes**

with:

```text
Duplicated Entrez IDs = 0
```

This ranked list was used for both GO and KEGG GSEA.

---

## GSEA — GO Biological Process

The GO Biological Process GSEA identified:

**1,345 enriched biological processes**

at the selected significance threshold.

![GSEA GO Biological Process](results/functional_enrichment/GSEA/GSEA_GO_dotplot.png)

The analysis detects biological programs enriched toward either end of the ranked gene list.

A positive enrichment score indicates enrichment toward genes with positive tumor-versus-normal log2 fold changes, whereas a negative enrichment score indicates enrichment toward genes with negative log2 fold changes.

This provides a pathway-level view of transcriptional alterations without restricting the analysis to genes passing an arbitrary fold-change threshold.

---

## GSEA — KEGG

The KEGG GSEA identified:

**119 enriched pathways**

at the selected significance threshold.

![GSEA KEGG](results/functional_enrichment/GSEA/GSEA_KEGG_dotplot.png)

The KEGG GSEA complements the over-representation analysis by identifying coordinated pathway-level expression changes across the complete ranked gene list.

---

# Biological Interpretation

Taken together, the analyses demonstrate substantial transcriptomic remodeling in lung adenocarcinoma.

Several major biological patterns emerge.

### Increased proliferative activity

The enrichment of cell-cycle-associated genes and pathways is consistent with increased proliferative activity in tumor tissue.

Cancer cells frequently deregulate mechanisms controlling cell-cycle progression, allowing sustained cell division.

### Remodeling of tissue organization

Alterations involving extracellular matrix, vascular and structural biological processes suggest major changes in tissue organization and tumor microenvironment biology.

### Alteration of normal lung functions

Processes enriched among genes expressed at lower levels in tumors may reflect partial loss of normal lung tissue functions and changes in cellular composition between tumor and normal samples.

### Immune and signaling alterations

Several enrichment results involve immune and signaling processes, suggesting modifications of interactions between tumor cells and their microenvironment.

Overall, the results support a model in which LUAD is characterized by both the **activation of tumor-associated transcriptional programs** and the **disruption of normal lung biological functions**.

---

# Project Structure

```text
RNAseq-LUAD-Signature/
│
├── data/
│   ├── metadata/
│   ├── processed/
│   └── raw/
│
├── logs/
│
├── results/
│   ├── figures/
│   │   ├── PCA_TCGA_LUAD.png
│   │   ├── volcano_plot.png
│   │   └── heatmap_top50.png
│   │
│   ├── functional_enrichment/
│   │   ├── GO/
│   │   ├── KEGG/
│   │   └── GSEA/
│   │
│   └── tables/
│
├── scripts/
│   ├── 01_Arborescence.R
│   ├── 02_download_data.R
│   ├── 03_filtering.R
│   ├── 04_quality_control.R
│   ├── 05_differential_expression.R
│   ├── 06_annotation_and_volcano.R
│   ├── 07_heatmap.R
│   ├── 08_GO_enrichment.R
│   ├── 09_KEGG_enrichment.R
│   └── 10_GSEA.R
│
├── .gitignore
├── README.md
└── RNAseq-LUAD-Signature.Rproj
```

Large raw and intermediate R objects are intentionally excluded from version control.

---

# Scripts

| Script | Description |
|---|---|
| `01_Arborescence.R` | Creation of the project directory structure |
| `02_download_data.R` | TCGA-LUAD data acquisition |
| `03_filtering.R` | Selection and preprocessing of samples |
| `04_quality_control.R` | Count transformation, filtering, DESeq2 object creation, VST and PCA |
| `05_differential_expression.R` | Differential expression analysis with DESeq2 |
| `06_annotation_and_volcano.R` | Gene annotation, top genes and Volcano plot |
| `07_heatmap.R` | Heatmap of the top 50 differentially expressed genes |
| `08_GO_enrichment.R` | GO Biological Process enrichment |
| `09_KEGG_enrichment.R` | KEGG pathway enrichment |
| `10_GSEA.R` | GSEA using GO Biological Process and KEGG |

---

# Main Tools and R Packages

The analysis was implemented in **R** using packages including:

- `recount3`
- `SummarizedExperiment`
- `DESeq2`
- `dplyr`
- `ggplot2`
- `ggrepel`
- `pheatmap`
- `AnnotationDbi`
- `org.Hs.eg.db`
- `clusterProfiler`
- `enrichplot`

---

# Reproducibility

Raw and large intermediate data files are not stored in the GitHub repository.

The analysis scripts document the workflow required to retrieve, preprocess and analyze the public data.

The scripts are numbered according to their intended execution order.

Session information generated during data acquisition is available in:

```text
logs/01_download_sessionInfo.txt
```

---

# Limitations

Several limitations should be considered when interpreting this analysis.

First, the number of tumor and normal samples is unbalanced (540 vs 59).

Second, this analysis primarily models tumor status and does not systematically adjust for additional clinical or technical covariates.

Third, bulk RNA-seq measures average expression across heterogeneous cell populations. Therefore, some observed differences may reflect changes in cellular composition in addition to transcriptional regulation within individual cell types.

Finally, functional enrichment analyses identify associations between gene sets and biological annotations but do not by themselves demonstrate causal mechanisms.

Future analyses could integrate clinical variables, survival information, independent cohorts, single-cell RNA-seq or other omics layers.

---

# Conclusion

This project demonstrates an end-to-end RNA-seq workflow for investigating transcriptomic alterations in lung adenocarcinoma.

The comparison of **540 primary tumors and 59 normal lung samples** reveals strong transcriptional differences between the two conditions.

Differential expression, PCA, clustering, GO/KEGG enrichment and GSEA collectively highlight alterations involving proliferation, cell-cycle regulation, tissue organization, vascular biology, immune processes and signaling.

The project illustrates how large-scale public cancer transcriptomic datasets can be transformed into biologically interpretable results using reproducible bioinformatics workflows.

---

## Author

**Khadidiatou Sall Gueye**

Bioinformatics — Transcriptomics — RNA-seq — Cancer Genomics — Data Analysis