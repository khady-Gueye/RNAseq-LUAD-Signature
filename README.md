# RNA-seq Analysis of TCGA Lung Adenocarcinoma (LUAD)

## Overview

This project explores transcriptomic differences between primary lung adenocarcinoma (LUAD) tumors and normal lung tissue using publicly available TCGA RNA-seq data.

I developed this analysis as an end-to-end RNA-seq project, from data retrieval and preprocessing to differential expression and functional interpretation. My main goal was to identify genes and biological pathways that differ between tumor and normal lung samples, and then understand what these changes may represent biologically.

The analysis includes:

- RNA-seq data retrieval and preprocessing
- filtering of low-expressed genes
- normalization and differential expression analysis with DESeq2
- exploratory analysis using PCA
- visualization of differentially expressed genes with a Volcano plot and heatmap
- Gene Ontology (GO) enrichment
- KEGG pathway enrichment
- Gene Set Enrichment Analysis (GSEA)

---

## Biological Question

The main question I wanted to address was:

**Which genes and biological pathways are differentially regulated between primary lung adenocarcinoma tumors and normal lung tissues?**

Beyond identifying individual differentially expressed genes, I was particularly interested in determining whether the observed changes were associated with biological processes such as cell proliferation, cell cycle regulation, tissue organization, immune processes, vascular biology and signaling.

---

## Dataset

RNA-seq data from the **TCGA Lung Adenocarcinoma (TCGA-LUAD)** project [1] were accessed through `recount3` [2].

I retained two sample groups for the analysis:

| Condition | Samples |
|---|---:|
| Primary Tumor | 540 |
| Solid Tissue Normal | 59 |
| **Total** | **599** |

The final comparison was therefore:

**Primary Tumor vs Solid Tissue Normal**

Normal lung tissue was used as the reference condition for the DESeq2 [3] analysis.

---

## Analysis Workflow

The main steps of the analysis were:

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

The TCGA-LUAD RNA-seq data were retrieved using `recount3`.

The recount3 count representation was transformed into count values that could be used for the downstream RNA-seq analysis.

Before creating the DESeq2 dataset, I removed genes with very low expression. This filtering step reduces the number of genes carrying little information and avoids testing genes with insufficient counts.

---

## 2. Differential expression with DESeq2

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

With this comparison:

- a positive `log2FoldChange` indicates higher expression in tumor samples;
- a negative `log2FoldChange` indicates lower expression in tumor samples.

For this project, I considered a gene differentially expressed when it met both of the following criteria:

```text
adjusted p-value < 0.05
|log2FoldChange| > 1
```

The adjusted p-value was used to account for multiple testing across the large number of genes analyzed.

---

# Exploratory Analysis

## Principal Component Analysis (PCA) [9]

Before performing PCA, I applied the Variance Stabilizing Transformation (VST) implemented in DESeq2 [3].

![PCA of TCGA-LUAD samples](results/figures/PCA_TCGA_LUAD.png)

The PCA shows a clear overall separation between primary tumor and normal lung samples.

PC1 explains approximately **15%** of the variance and PC2 approximately **9%**.

The tumor samples remain more heterogeneous than the normal samples, which is expected given the biological variability between tumors. However, the overall separation suggests that tumor status is an important source of transcriptomic variation in this dataset.

---

# Differential Gene Expression

## Volcano Plot

![Volcano plot](results/figures/volcano_plot.png)

The Volcano plot provides an overview of the differential expression results by combining the magnitude of expression change with statistical significance.

The thresholds used were:

```text
padj < 0.05
|log2FoldChange| > 1
```

Genes on the positive side of the log2 fold-change axis are expressed at higher levels in tumors, while genes on the negative side are expressed at lower levels in tumors.

A large number of genes show substantial differences between the two groups, indicating broad transcriptional changes between LUAD tumors and normal lung tissue.

---

## Heatmap of the Top 50 Differentially Expressed Genes

To visualize some of the strongest expression differences, I selected the 50 most statistically significant differentially expressed genes.

Expression values were obtained from the VST-transformed data and standardized by gene before visualization.

![Heatmap of top 50 differentially expressed genes](results/figures/heatmap_top50.png)

The heatmap shows distinct expression patterns between tumor and normal samples.

The clustering also illustrates that many of these highly significant genes have markedly different expression profiles between the two conditions.

---

# Functional Enrichment Analysis

Differential expression identifies individual genes that change between tumor and normal samples, but I also wanted to understand whether these genes were involved in common biological functions.

I therefore performed functional enrichment analyses using `clusterProfiler` [4].

I used two complementary approaches:

1. **Over-representation analysis (ORA)** on significant upregulated and downregulated genes.
2. **Gene Set Enrichment Analysis (GSEA)** [7] using the complete ranked gene list.

---

# Gene Ontology Enrichment

## Upregulated Genes

![GO enrichment of upregulated genes](results/functional_enrichment/GO/GO_BP_upregulated.png)

Gene Ontology (GO) Biological Process enrichment [5] was used to examine the biological functions associated with genes expressed at higher levels in tumors.

Rather than interpreting each differentially expressed gene separately, this analysis helped identify groups of genes participating in related biological processes.

---

## Downregulated Genes

![GO enrichment of downregulated genes](results/functional_enrichment/GO/GO_BP_downregulated.png)

Among genes expressed at lower levels in tumors, several enriched processes were related to vascular, circulatory and cilia-associated functions.

These results suggest that the differences between LUAD tumors and normal lung tissue involve not only the activation of tumor-associated programs, but also changes in biological functions normally present in lung tissue.

---

# KEGG Pathway Enrichment

## Upregulated Genes

![KEGG enrichment of upregulated genes](results/functional_enrichment/KEGG/KEGG_upregulated.png)

KEGG pathway analysis [6] identified several pathways associated with genes expressed at higher levels in tumor samples.

One result that particularly stood out was the enrichment of the **Cell cycle** pathway.

This is biologically consistent with increased proliferative activity in cancer cells [8]. Genes involved in cell-cycle progression and mitosis may therefore contribute to some of the strong transcriptomic differences observed between LUAD tumors and normal lung tissue [8].

---

## Downregulated Genes

![KEGG enrichment of downregulated genes](results/functional_enrichment/KEGG/KEGG_downregulated.png)

The analysis of genes expressed at lower levels in tumors identified additional KEGG pathways that differ between tumor and normal lung samples.

An important point when interpreting these results is that KEGG pathway names represent curated molecular gene sets. The presence of a disease-related pathway name in an enrichment result does not mean that the corresponding disease is present in the samples.

---

# Gene Set Enrichment Analysis

The ORA analyses above depend on a predefined significance threshold. I therefore also performed **GSEA** [7], which uses the complete ranked gene list rather than only genes passing the differential-expression cutoffs.

Genes were ranked according to their `log2FoldChange`.

After mapping Ensembl identifiers to Entrez identifiers and removing duplicated mappings, the final ranked list contained:

**20,853 unique genes**

with:

```text
Duplicated Entrez IDs = 0
```

I used the same ranked list for both GO Biological Process and KEGG GSEA.

---

## GSEA — GO Biological Process

The GO Biological Process GSEA identified:

**1,345 enriched biological processes**

at the selected significance threshold.

![GSEA GO Biological Process](results/functional_enrichment/GSEA/GSEA_GO_dotplot.png)

The results include biological processes enriched at both ends of the ranked gene list.

A positive enrichment score corresponds to processes enriched toward genes with positive tumor-versus-normal log2 fold changes. A negative score corresponds to processes enriched toward genes with negative log2 fold changes.

This analysis allowed me to examine coordinated biological changes across the full ranked gene list, including genes that did not pass the fold-change threshold used for the ORA analysis.

---

## GSEA — KEGG

The KEGG GSEA identified:

**119 enriched pathways**

at the selected significance threshold.

![GSEA KEGG](results/functional_enrichment/GSEA/GSEA_KEGG_dotplot.png)

These results complement the previous KEGG over-representation analysis by looking for coordinated pathway-level changes across all ranked genes rather than only the significant subset.

---

# Biological Interpretation

Looking at the differential expression and enrichment results together, several biological patterns emerge from the tumor-versus-normal comparison.

### Increased proliferative activity

One of the clearest findings is the enrichment of genes and pathways related to the cell cycle.

This is consistent with increased proliferative activity in tumor tissue and with the known deregulation of mechanisms controlling cell-cycle progression in cancer [8].

### Changes in tissue organization

Several enrichment results involve extracellular matrix, vascular and structural processes.

These changes may reflect remodeling of tissue organization and the tumor microenvironment [8].

### Alteration of normal lung functions

Some of the processes associated with genes expressed at lower levels in tumors are linked to functions normally found in lung tissue, including vascular and cilia-associated processes.

This may reflect both changes in normal lung functions and differences in cellular composition between tumor and normal tissue.

### Immune and signaling processes

Immune and signaling-related processes also appear among the enrichment results.

These findings suggest that the transcriptomic differences are not restricted to tumor-cell proliferation and may also involve changes in interactions between tumor cells and their surrounding microenvironment [8].

Overall, the results point to two broad patterns: activation of transcriptional programs associated with the tumor phenotype and alteration of biological functions characteristic of normal lung tissue.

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

# Reproducibility

The raw data and large intermediate R objects are not stored directly in this repository.

Instead, the scripts document the different steps used to retrieve and process the public TCGA-LUAD data. They are numbered according to the order in which the analysis was performed.

Session information generated during data acquisition is available in:

```text
logs/01_download_sessionInfo.txt
```

---

# Limitations

There are several limitations to keep in mind when interpreting these results.

First, the two groups are unbalanced, with **540 tumor samples compared with 59 normal samples**.

Second, the current analysis focuses mainly on tumor status. Other clinical and technical variables were not systematically included as covariates in the differential expression model.

Another important limitation comes from the use of bulk RNA-seq. The expression measured in each sample represents an average across heterogeneous cell populations. Some of the differences observed between tumor and normal tissue may therefore reflect changes in cellular composition as well as transcriptional regulation within individual cell types [10].

Finally, enrichment analyses identify associations between groups of genes and biological annotations. They are useful for generating and interpreting biological hypotheses, but they do not by themselves demonstrate causal mechanisms [11].

Possible extensions of this project include integrating clinical and survival data, validating the results in an independent cohort, and comparing the bulk RNA-seq results with single-cell or other omics data.

---

# Conclusion

This project allowed me to build and apply a complete RNA-seq analysis workflow to a large public cancer dataset, from data preprocessing to biological interpretation.

The comparison of **540 primary LUAD tumors and 59 normal lung samples** showed clear transcriptomic differences between the two groups. Differential expression and functional enrichment highlighted changes involving cell proliferation, the cell cycle, tissue organization, vascular biology, immune processes and signaling.

Beyond identifying differentially expressed genes, an important part of this project was learning how to connect statistical RNA-seq results with their biological meaning while keeping the limitations of bulk transcriptomic data in mind.

---

## References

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