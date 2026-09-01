# RNA-seq Analysis of TCGA Lung Adenocarcinoma (LUAD)

## Overview

This project explores transcriptomic differences between primary lung adenocarcinoma (LUAD) tumors and normal lung tissue using publicly available TCGA RNA-seq data.

In this project, I performed an RNA-seq analysis ranging from data retrieval and preprocessing to differential expression analysis and functional interpretation. 

The main goal was to identify genes and biological pathways that differ between tumor and normal lung samples and to understand the biological processes underlying these differences.

The analysis combines differential expression with exploratory and functional analyses, including PCA, Gene Ontology (GO), KEGG pathway enrichment and Gene Set Enrichment Analysis (GSEA).

This work represents a first step toward identifying transcriptomic signatures associated with the LUAD tumor phenotype.
---

## At a Glance

- **Dataset:** TCGA-LUAD RNA-seq data accessed through `recount3`
- **Samples:** 599 (540 primary tumors and 59 normal lung tissues)
- **Comparison:** Primary Tumor vs Solid Tissue Normal
- **Differential expression:** `DESeq2`
- **Functional analysis:** GO, KEGG and GSEA using `clusterProfiler`
- **Significance thresholds:** adjusted p-value < 0.05 and |log2FoldChange| > 1
- **Differentially expressed genes:** 7,760

---

# ## Key Results
# 
# Using the selected differential-expression thresholds, **7,760 genes were differentially expressed** between primary tumors and normal lung tissues:
# 
# - **5,247 genes were upregulated** in tumor samples
# - **2,513 genes were downregulated** in tumor samples
# 
# The PCA showed an overall transcriptomic separation between tumor and normal samples.
# 
# Functional enrichment analyses highlighted several biological patterns:
# 
# - **Cell-cycle and proliferation-related processes** were strongly represented among genes expressed at higher levels in tumors.
# - Several **vascular, circulatory and cilia-associated processes** were associated with genes expressed at lower levels in tumors.
# - GSEA identified coordinated changes across the ranked gene list, with **1,345 significant GO Biological Processes** and **119 significant KEGG pathways**.
# 
# Together, these results suggest that LUAD tumors are characterized by both activation of tumor-associated transcriptional programs and alteration of biological functions normally present in lung tissue.

---

## Biological Question

The main question addressed in this project was:

**Which genes and biological pathways are differentially regulated between primary lung adenocarcinoma tumors and normal lung tissues?**

Beyond identifying individual differentially expressed genes, I wanted to determine whether the observed transcriptional changes were associated with broader biological processes, particularly those related to cell proliferation, cell-cycle regulation, tissue organization, vascular biology, immune processes and signaling.

---

## Dataset

RNA-seq data from the **TCGA Lung Adenocarcinoma (TCGA-LUAD)** project [1] were accessed through `recount3` [2].

Two sample groups were retained:

| Condition | Samples |
|---|---:|
| Primary Tumor | 540 |
| Solid Tissue Normal | 59 |
| **Total** | **599** |

The final comparison was:

**Primary Tumor vs Solid Tissue Normal**

Normal lung tissue was used as the reference condition for the DESeq2 [3] analysis.

---

## Analysis Workflow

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

## 1. RNA-seq Preprocessing

TCGA-LUAD RNA-seq data were retrieved using `recount3` [2].

The recount3 count representation was transformed into count values suitable for downstream analysis.

Genes with very low expression were removed before statistical modeling to reduce noise and avoid testing genes with insufficient information.

---

## 2. Differential Expression Analysis

Differential expression analysis was performed using **DESeq2** [3].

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

- positive `log2FoldChange` = higher expression in tumors
- negative `log2FoldChange` = lower expression in tumors

Genes were considered differentially expressed when they met both criteria:

```text
adjusted p-value < 0.05
|log2FoldChange| > 1
```

Using these thresholds, **7,760 genes** were identified as differentially expressed, including **5,247 upregulated** and **2,513 downregulated** genes in tumors.

---

# Exploratory Analysis

## Principal Component Analysis (PCA) [9]

Variance Stabilizing Transformation (VST) from DESeq2 [3] was applied before PCA.

![PCA of TCGA-LUAD samples](results/figures/PCA_TCGA_LUAD.png)

The PCA shows an overall separation between primary tumor and normal lung samples.

PC1 explains approximately **15%** of the variance and PC2 approximately **9%**.

Tumor samples show greater dispersion than normal samples, reflecting substantial heterogeneity within the tumor group. Despite this variability, the overall separation indicates that tumor status is an important source of transcriptomic variation in the dataset.

---

# Differential Gene Expression

## Volcano Plot

![Volcano plot](results/figures/volcano_plot.png)

The Volcano plot summarizes the differential expression results using the selected thresholds:

```text
padj < 0.05
|log2FoldChange| > 1
```

A total of **7,760 differentially expressed genes** were identified:

- **5,247 upregulated genes**
- **2,513 downregulated genes**

The large number of differentially expressed genes highlights extensive transcriptional differences between LUAD tumors and normal lung tissue.

---

## Heatmap of the Top 50 Differentially Expressed Genes

The 50 most statistically significant differentially expressed genes were selected and visualized using VST-transformed expression values standardized by gene.

![Heatmap of top 50 differentially expressed genes](results/figures/heatmap_top50.png)

The heatmap shows distinct expression patterns between tumor and normal samples.

Hierarchical clustering further illustrates the strong transcriptional differences between the two groups.

---

# Functional Enrichment Analysis

Differential expression identifies individual genes that change between tumor and normal samples. I also wanted to determine whether these genes were involved in common biological functions.

Functional enrichment analyses were therefore performed using `clusterProfiler` [4].

Two complementary approaches were used:

1. **Over-representation analysis (ORA)** on significant upregulated and downregulated genes.
2. **Gene Set Enrichment Analysis (GSEA)** [7] using the complete ranked gene list.

---

# Gene Ontology Enrichment

## Upregulated Genes

![GO enrichment of upregulated genes](results/functional_enrichment/GO/GO_BP_upregulated.png)

Gene Ontology (GO) Biological Process enrichment [5] was used to identify biological processes represented among genes expressed at higher levels in tumors.

This analysis allowed individual differential-expression results to be grouped into broader biological functions associated with the tumor phenotype.

---

## Downregulated Genes

![GO enrichment of downregulated genes](results/functional_enrichment/GO/GO_BP_downregulated.png)

Among genes expressed at lower levels in tumors, several enriched processes were related to vascular, circulatory and cilia-associated functions.

These results suggest that LUAD involves not only activation of tumor-associated programs but also changes in biological functions characteristic of normal lung tissue.

---

# KEGG Pathway Enrichment

## Upregulated Genes

![KEGG enrichment of upregulated genes](results/functional_enrichment/KEGG/KEGG_upregulated.png)

KEGG pathway analysis [6] identified several pathways associated with genes expressed at higher levels in tumors.

Among the enriched pathways, **Cell cycle** stood out as an important signal.

This is consistent with increased proliferative activity in cancer cells [8]. Genes involved in cell-cycle progression and mitosis may therefore contribute to the strong transcriptomic differences observed between LUAD tumors and normal lung tissue.

---

## Downregulated Genes

![KEGG enrichment of downregulated genes](results/functional_enrichment/KEGG/KEGG_downregulated.png)

The analysis of genes expressed at lower levels in tumors identified additional pathways that differed from normal lung tissue.

KEGG pathway names represent curated molecular gene sets. A disease-related pathway appearing in an enrichment result should therefore not be interpreted as evidence that the corresponding disease is present in the samples.

---

# Gene Set Enrichment Analysis

The ORA analyses rely on predefined significance thresholds. To complement this approach, I performed **GSEA** [7] using the complete ranked gene list.

Genes were ranked according to their `log2FoldChange`.

After mapping Ensembl identifiers to Entrez identifiers and resolving duplicated mappings, the final ranked list contained:

**20,853 unique genes**

with:

```text
Duplicated Entrez IDs = 0
```

The same ranked list was used for GO Biological Process and KEGG GSEA.

---

## GSEA — GO Biological Process

The GO Biological Process GSEA identified:

**1,345 enriched biological processes**

at the selected significance threshold.

![GSEA GO Biological Process](results/functional_enrichment/GSEA/GSEA_GO_dotplot.png)

Biological processes were enriched at both ends of the ranked gene list.

A positive enrichment score corresponds to processes enriched toward genes with positive tumor-versus-normal log2 fold changes, whereas a negative score corresponds to processes enriched toward genes with negative log2 fold changes.

This analysis allowed me to examine coordinated biological changes across the full ranked gene list, including genes that did not pass the fold-change threshold used for ORA.

---

## GSEA — KEGG

The KEGG GSEA identified:

**119 enriched pathways**

at the selected significance threshold.

![GSEA KEGG](results/functional_enrichment/GSEA/GSEA_KEGG_dotplot.png)

The KEGG GSEA complements the over-representation analysis by identifying coordinated pathway-level changes across the full ranked gene list.

---

# Biological Interpretation

By comparing the differential expression and functional enrichment results, several biological patterns emerge.

### Increased Proliferative Activity

One of the clearest signals is the enrichment of genes and pathways related to the **cell cycle**.

This is consistent with increased proliferative activity in tumor tissue and with the known deregulation of mechanisms controlling cell-cycle progression in cancer [8].

### Changes in Tissue Organization

Several enrichment results involve extracellular matrix, vascular and structural processes.

These changes may reflect remodeling of tissue organization and the tumor microenvironment [8].

### Alteration of Normal Lung Functions

Several processes associated with genes expressed at lower levels in tumors are related to functions normally found in lung tissue, particularly vascular and cilia-associated processes.

This may reflect both changes in normal lung functions and differences in cellular composition between tumor and normal tissue.

### Immune and Signaling Processes

Immune and signaling-related processes also appear among the enrichment results.

These findings suggest that the transcriptional differences are not restricted to tumor-cell proliferation and may also involve interactions between tumor cells and their surrounding microenvironment [8].

Overall, two broad patterns emerge from the analysis: **activation of tumor-associated transcriptional programs** and **alteration of biological functions characteristic of normal lung tissue**.

---

# Limitations and Perspectives

Several limitations should be considered when interpreting these results.

First, the two groups are unbalanced, with **540 tumor samples and 59 normal samples**.

Second, the current analysis mainly models tumor status. Additional clinical or technical variables were not systematically included as covariates in the differential expression model.

Another limitation comes from the use of bulk RNA-seq. Expression values represent an average across heterogeneous cell populations, meaning that some differences between tumor and normal tissue may reflect changes in cellular composition as well as transcriptional regulation within individual cell types [10].

Finally, enrichment analyses identify associations between groups of genes and biological annotations. They help generate and interpret biological hypotheses but do not by themselves demonstrate causal mechanisms [11].

Possible extensions of this work include:

- integration of clinical and survival data;
- validation in an independent LUAD cohort;
- selection and validation of candidate transcriptomic signatures;
- comparison with single-cell RNA-seq data;
- integration of additional omics layers.

---

# Reproducibility

Raw data and large intermediate R objects are not stored directly in this repository.

The analysis scripts document the steps used to retrieve, preprocess and analyze the publicly available TCGA-LUAD data.

Scripts are numbered according to their intended execution order.

Session information generated during data acquisition is available in:

```text
logs/01_download_sessionInfo.txt
```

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

The analysis was performed in **R** using:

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

# References

1. The Cancer Genome Atlas Research Network. Comprehensive molecular profiling of lung adenocarcinoma. *Nature*. 2014;511:543–550. doi:10.1038/nature13385.

2. Wilks C, Zheng SC, Chen FY, Charles R, Solomon B, Ling JP, et al. recount3: summaries and queries for large-scale RNA-seq expression and splicing. *Genome Biology*. 2021;22:323. doi:10.1186/s13059-021-02533-6.

3. Love MI, Huber W, Anders S. Moderated estimation of fold change and dispersion for RNA-seq data with DESeq2. *Genome Biology*. 2014;15:550. doi:10.1186/s13059-014-0550-8.

4. Yu G, Wang LG, Han Y, He QY. clusterProfiler: an R package for comparing biological themes among gene clusters. *OMICS*. 2012;16(5):284–287. doi:10.1089/omi.2011.0118.

5. Gene Ontology Consortium, Aleksander SA, Balhoff J, Carbon S, et al. The Gene Ontology knowledgebase in 2023. *Genetics*. 2023;224(1):iyad031. doi:10.1093/genetics/iyad031.

6. Kanehisa M, Furumichi M, Sato Y, Matsuura Y, Ishiguro-Watanabe M. KEGG: biological systems database as a model of the real world. *Nucleic Acids Research*. 2025;53(D1):D672–D677. doi:10.1093/nar/gkae909.

7. Subramanian A, Tamayo P, Mootha VK, et al. Gene set enrichment analysis: a knowledge-based approach for interpreting genome-wide expression profiles. *Proceedings of the National Academy of Sciences of the United States of America*. 2005;102(43):15545–15550. doi:10.1073/pnas.0506580102.

8. Hanahan D. Hallmarks of Cancer: New Dimensions. *Cancer Discovery*. 2022;12(1):31–46. doi:10.1158/2159-8290.CD-21-1059.

9. Pearson K. On Lines and Planes of Closest Fit to Systems of Points in Space. *Philosophical Magazine*. 1901;2(11):559–572. doi:10.1080/14786440109462720.

10. Wang X, Park J, Susztak K, Zhang NR, Li M. Bulk tissue cell type deconvolution with multi-subject single-cell expression reference. *Nature Communications*. 2019;10:380. doi:10.1038/s41467-018-08023-x.

11. Khatri P, Sirota M, Butte AJ. Ten Years of Pathway Analysis: Current Approaches and Outstanding Challenges. *PLoS Computational Biology*. 2012;8(2):e1002375. doi:10.1371/journal.pcbi.1002375.

---

## Author

**Khadidiatou Sall Gueye**

Bioinformatics — Transcriptomics — RNA-seq — Cancer Genomics — Data Analysis