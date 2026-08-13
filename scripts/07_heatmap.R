############################################################
# Heatmap des gènes différentiellement exprimés
# Projet RNA-seq TCGA-LUAD
######################################################

library(DESeq2)
library(dplyr)
library(pheatmap)
library(org.Hs.eg.db)
library(AnnotationDbi)

# Chargement des objets
dds <- readRDS("data/processed/dds.rds")
vsd <- readRDS("data/processed/vsd.rds")

# readRDS("data/processed/dds.rds")
 class(dds)
class(vsd)

# Récupération des résultats DESeq2
res <- results(
  dds,
  contrast = c(
    "condition",
    "Primary Tumor",
    "Solid Tissue Normal"
  )
)

res_df <- as.data.frame(res)

# Conserver l'identifiant Ensembl avec sa version
res_df$ENSEMBL_VERSION <- rownames(res_df)

# Retirer la version Ensembl
# Exemple : ENSG00000131747.15 devient ENSG00000131747
res_df$ENSEMBL <- sub(
  "\\..*$",
  "",
  res_df$ENSEMBL_VERSION
)

# Annotation Ensembl vers symbole HGNC
res_df$SYMBOL <- mapIds(
  org.Hs.eg.db,
  keys = res_df$ENSEMBL,
  keytype = "ENSEMBL",
  column = "SYMBOL",
  multiVals = "first"
)

# Supprimer uniquement les lignes sans résultat statistique
# On ne supprime pas les gènes sans symbole
res_df <- res_df %>%
  filter(
    !is.na(padj),
    !is.na(log2FoldChange)
  )

# Sélection des gènes significatifs
res_sig <- res_df %>%
  filter(
    padj < 0.05,
    abs(log2FoldChange) > 1
  ) %>%
  arrange(padj)

# Vérifier qu'il existe au moins 50 gènes
nrow(res_sig)

# Sélection des 50 gènes les plus significatifs
top50 <- head(res_sig$ENSEMBL_VERSION, 50)

# Extraction de la matrice VST
# Ligne = gène ; colonne = échantillon
mat <- assay(vsd)[top50, ]

# Récupération des symboles correspondant aux 50 gènes
gene_symbols <- res_sig$SYMBOL[
  match(top50, res_sig$ENSEMBL_VERSION)
]

# Pour les gènes sans symbole, conserver l'identifiant Ensembl
gene_symbols[is.na(gene_symbols) | gene_symbols == ""] <-
  top50[is.na(gene_symbols) | gene_symbols == ""]

# Éviter les noms de lignes dupliqués
gene_symbols <- make.unique(gene_symbols)

# Remplacer les identifiants Ensembl par les symboles
rownames(mat) <- gene_symbols

# Standardisation de l'expression par gène
# Chaque gène est centré et réduit indépendamment
mat <- t(scale(t(mat)))

# Vérifier qu'aucune valeur NA n'a été produite
sum(is.na(mat))

# Préparation de l'annotation des échantillons
annotation_col <- data.frame(
  Condition = colData(vsd)$condition
)

rownames(annotation_col) <- colnames(mat)

# Vérifier que l'ordre des annotations correspond aux colonnes
identical(
  rownames(annotation_col),
  colnames(mat)
)

# Génération de la heatmap
heatmap_plot <- pheatmap(
  mat,
  annotation_col = annotation_col,
  show_rownames = TRUE,
  show_colnames = FALSE,
  clustering_distance_rows = "euclidean",
  clustering_distance_cols = "euclidean",
  clustering_method = "complete",
  scale = "none",
  fontsize_row = 8,
  border_color = NA,
  main = paste0(
    "Heatmap des 50 gènes les plus différentiellement exprimés\n",
    "TCGA-LUAD : tumeur primaire vs tissu pulmonaire normal"
  )
)

############################################################
# Sauvegarde de la heatmap


dir.create(
  "results/figures",
  recursive = TRUE,
  showWarnings = FALSE
)

png(
  "results/figures/heatmap_top50.png",
  width = 3000,
  height = 2200,
  res = 300
)

grid::grid.newpage()
grid::grid.draw(heatmap_plot$gtable)

dev.off()

pdf(
  "results/figures/heatmap_top50.pdf",
  width = 10,
  height = 8
)

grid::grid.newpage()
grid::grid.draw(heatmap_plot$gtable)

dev.off()

list.files("results/figures")
