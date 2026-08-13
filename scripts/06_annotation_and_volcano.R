#################################################
# Annotation des résultats DESeq2
# et préparation du Volcano Plot
#################################################

library(DESeq2)
library(dplyr)
library(org.Hs.eg.db)
library(AnnotationDbi)
library(ggplot2)
library(ggrepel)
#Comme nous avons sauvegardé l'objet dds après DESeq(), nous pouvons récupérer directement les résultats.
dds <- readRDS("data/processed/dds.rds")

res <- results(
  dds,
  contrast = c(
    "condition",
    "Primary Tumor",
    "Solid Tissue Normal"
  )
)

res_df <- as.data.frame(res)

# Nous allons essayer de conserver l'identifiant Ensembl puis aprés supprimer les noms des lignes 
res_df$ENSEMBL_VERSION <- rownames(res_df)

#Nous allons aussi supprimer le nulméro de version 

res_df$ENSEMBL <- sub(
  "\\..*$",
  "",
  res_df$ENSEMBL_VERSION
)
# Ajout du symbole du gène 
res_df$SYMBOL <- mapIds(
  org.Hs.eg.db,
  keys = res_df$ENSEMBL,
  keytype = "ENSEMBL",
  column = "SYMBOL",
  multiVals = "first"
)

# Tri des résultats par p-value ajustée
res_df <- res_df[
  order(res_df$padj),
]

head(
  res_df[
    ,
    c(
      "ENSEMBL_VERSION",
      "ENSEMBL",
      "SYMBOL",
      "log2FoldChange",
      "padj"
    )
  ]
)

# Création des catégories

res_df$category <- "Non significatif"

res_df$category[
  !is.na(res_df$padj) &
    res_df$padj < 0.05 &
    res_df$log2FoldChange > 1
] <- "Sur-exprimé"


res_df$category[
  !is.na(res_df$padj) &
    res_df$padj < 0.05 &
    res_df$log2FoldChange < -1
] <- "Sous-exprimé"

table(res_df$category)

write.csv(
  res_df,
  "results/tables/deseq2_results_annotated.csv",
  row.names = FALSE
)
####### Exploration des gènes les plus significatifs. ########
# Sélection des gènes sur-exprimés 
# Gènes sur-exprimés

top_up <- res_df |>
  filter(category == "Sur-exprimé") |>
  arrange(padj) |>
  slice_head(n = 10)

top_up[
  ,
  c(
    "SYMBOL",
    "log2FoldChange",
    "padj"
  )
]

# Gènes sous-exprimés

top_down <- res_df |>
  filter(category == "Sous-exprimé") |>
  arrange(padj) |>
  slice_head(n = 10)

top_down[
  ,
  c(
    "SYMBOL",
    "log2FoldChange",
    "padj"
  )
]

write.csv(
  top_up,
  "results/tables/top10_upregulated_genes.csv",
  row.names = FALSE
)

write.csv(
  top_down,
  "results/tables/top10_downregulated_genes.csv",
  row.names = FALSE
)


top_up[
  ,
  c(
    "SYMBOL",
    "log2FoldChange",
    "padj"
  )
]

top_down[
  ,
  c(
    "SYMBOL",
    "log2FoldChange",
    "padj"
  )
]

# Construction du Volcano Plot
# Transformation de la p-value ajustée

res_df$minusLog10Padj <- -log10(res_df$padj)

#Nous allons annoter :
# les 10 gènes sur-exprimés les plus significatifs ;
# les 10 gènes sous-exprimés les plus significatifs.

top_up <- res_df |>
  filter(category == "Sur-exprimé") |>
  arrange(padj) |>
  slice_head(n = 10)

top_down <- res_df |>
  filter(category == "Sous-exprimé") |>
  arrange(padj) |>
  slice_head(n = 10)

genes_to_label <- bind_rows(top_up, top_down)
# Construction du vocano plot 

volcano <-
  ggplot(
    res_df,
    aes(
      x = log2FoldChange,
      y = minusLog10Padj,
      color = category
    )
  ) +
  
  geom_point(
    alpha = 0.5,
    size = 1.2
  ) +
  
  scale_color_manual(
    values = c(
      "Sur-exprimé" = "#D73027",
      "Sous-exprimé" = "#4575B4",
      "Non significatif" = "grey75"
    )
  ) +
  
  geom_vline(
    xintercept = c(-1,1),
    linetype = "dashed"
  ) +
  
  geom_hline(
    yintercept = -log10(0.05),
    linetype = "dashed"
  ) +
  
  ggrepel::geom_text_repel(
    data = genes_to_label,
    aes(label = SYMBOL),
    size = 3.5,
    max.overlaps = Inf,
    box.padding = 0.4
  ) +
  
  labs(
    title = "Differential gene expression in TCGA-LUAD",
    x = expression(log[2]~Fold~Change),
    y = expression(-log[10]~adjusted~italic(P))
  ) +
  
  theme_minimal(base_size = 14)

# Affichage 
volcano 

dir.create(
  "results/figures",
  recursive = TRUE,
  showWarnings = FALSE
)

ggsave(
  "results/figures/volcano_plot.png",
  volcano,
  width = 10,
  height = 8,
  dpi = 300
)

ggsave(
  "results/figures/volcano_plot.pdf",
  volcano,
  width = 10,
  height = 8
)


names(top_up)











