# ============================================================
# Projet : Pipeline RNA-seq TCGA-LUAD
# Script : 04_quality_control.R
#
# Objectifs :
# - transformer les comptages recount3 ;
# - filtrer les gènes faiblement exprimés ;
# - créer l'objet DESeq2 ;
# - estimer les facteurs de taille ;
# - produire l'objet VST pour le PCA et les heatmaps.
# ============================================================


# Chargement des packages

library(recount3)
library(SummarizedExperiment)
library(DESeq2)
library(ggplot2)
library(dplyr)


# Chargement de l'objet contenant les 599 échantillons 

luad_filtered <- readRDS(
  "data/processed/luad_filtered.rds"
)

dim(luad_filtered)

table(
  colData(luad_filtered)$tcga.gdc_cases.samples.sample_type
)


# Transformation des comptages recount3 

# Les raw_counts de recount3 représentent une couverture
# en bases. transform_counts() les convertit en comptages
# utilisables pour les analyses en aval.

assay(luad_filtered, "counts") <- transform_counts(
  luad_filtered,
  by = "auc",
  round = TRUE
)

assayNames(luad_filtered)

counts_transformed <- assay(
  luad_filtered,
  "counts"
)

dim(counts_transformed)

counts_transformed[1:5, 1:5]


# 4. Filtrer les gènes faiblement exprimés

min_samples <- min(
  table(
    colData(luad_filtered)$tcga.gdc_cases.samples.sample_type
  )
)

min_samples

keep_genes <- rowSums(
  counts_transformed >= 10
) >= min_samples

table(keep_genes)

luad_ready <- luad_filtered[
  keep_genes,
]

dim(luad_ready)


# Création de la variable expérimentale 

# Le premier niveau est la référence.
# Les résultats seront donc interprétés comme :
# Primary Tumor versus Solid Tissue Normal.

colData(luad_ready)$condition <- factor(
  colData(luad_ready)$tcga.gdc_cases.samples.sample_type,
  levels = c(
    "Solid Tissue Normal",
    "Primary Tumor"
  )
)

levels(
  colData(luad_ready)$condition
)

table(
  colData(luad_ready)$condition
)


#  Créer l'objet DESeq2 

dds <- DESeqDataSetFromMatrix(
  countData = assay(
    luad_ready,
    "counts"
  ),
  colData = as.data.frame(
    colData(luad_ready)
  ),
  design = ~ condition
)

dds


#  Vérifier les tailles de bibliothèques 

library_size <- colSums(
  counts(dds)
)

summary(library_size)

boxplot(
  library_size,
  horizontal = TRUE,
  main = "Taille des bibliothèques avant normalisation",
  xlab = "Somme des comptages transformés"
)


#  Estimer les facteurs de taille 

dds <- estimateSizeFactors(dds)

summary(
  sizeFactors(dds)
)

sizeFactors(dds)[1:10]


#  Transformation VST 

# La VST est utilisée pour les analyses exploratoires :
# PCA, clustering et heatmaps.

vsd <- vst(
  dds,
  blind = TRUE
)

vsd


#  Sauvegarder les objets 

dir.create(
  "data/processed",
  recursive = TRUE,
  showWarnings = FALSE
)

saveRDS(
  luad_ready,
  "data/processed/luad_ready_for_deseq2.rds"
)

saveRDS(
  dds,
  "data/processed/dds.rds"
)

saveRDS(
  vsd,
  "data/processed/vsd.rds"
)

#### vérifications 

table(keep_genes)

dim(luad_ready)

levels(colData(luad_ready)$condition)

summary(library_size)

summary(sizeFactors(dds))


###############.PCA #########

# Création des données du PCA 

# Extraire les coordonnées PCA à partir de l'objet VST
pca_data <- plotPCA(
  vsd,
  intgroup = "condition",
  returnData = TRUE
)

# Pourcentage de variance expliqué par chaque composante
percent_var <- round(
  100 * attr(pca_data, "percentVar")
)

percent_var

# Graphique 
# pca_plot <- ggplot(
#   pca_data,
#   aes(
#     x = PC1,
#     y = PC2,
#     color = condition,
#     shape = condition
#   )
# ) +
#   geom_point(
#     size = 3,
#     alpha = 0.8
#   ) +
#   scale_color_manual(
#     values = c(
#       "Solid Tissue Normal" = "#2E8B57",   # Vert
#       "Primary Tumor" = "#D73027"          # Rouge
#     )
#   ) +
#   xlab(
#     paste0(
#       "PC1 (",
#       percent_var[1],
#       "%)"
#     )
#   ) +
#   ylab(
#     paste0(
#       "PC2 (",
#       percent_var[2],
#       "%)"
#     )
#   ) +
#   labs(
#     title = "PCA des échantillons TCGA-LUAD",
#     color = "Condition",
#     shape = "Condition"
#   ) +
#   theme_classic(base_size = 14) +
#   theme(
#     plot.title = element_text(
#       hjust = 0.5,
#       face = "bold"
#     ),
#     legend.position = "right"
#   )


################ Meilleur version du plot #############
pca_plot <- ggplot(
  pca_data,
  aes(
    x = PC1,
    y = PC2,
    color = condition
  )
) +
  geom_point(
    size = 3.5,
    alpha = 0.85
  ) +
  scale_color_manual(
    values = c(
      "Solid Tissue Normal" = "#1B9E77",
      "Primary Tumor" = "#D95F02"
    )
  ) +
  labs(
    title = "Principal Component Analysis (TCGA-LUAD)",
    x = paste0("PC1 (", percent_var[1], "%)"),
    y = paste0("PC2 (", percent_var[2], "%)"),
    color = "Condition"
  ) +
  theme_classic(base_size = 16) +
  theme(
    plot.title = element_text(
      hjust = 0.5,
      face = "bold"
    ),
    legend.position = "right"
  )

pca_plot

percent_var


# Sauvegarde de la PCA

dir.create(
  "results/figures",
  recursive = TRUE,
  showWarnings = FALSE
)

ggsave(
  "results/figures/PCA_TCGA_LUAD.png",
  plot = pca_plot,
  width = 10,
  height = 7,
  dpi = 300
)

ggsave(
  "results/figures/PCA_TCGA_LUAD.pdf",
  plot = pca_plot,
  width = 10,
  height = 7
)




class(pca_plot)


list.files("results/figures")


