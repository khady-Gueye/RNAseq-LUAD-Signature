############################################################
# Analyse d'enrichissement KEGG
######################################################

#######################################################
# Objectif scientifique
####################################################

# Après avoir identifié les gènes différentiellement exprimés
# et les processus biologiques enrichis (Gene Ontology),
# nous cherchons maintenant à identifier les voies
# moléculaires (KEGG pathways) significativement enrichies
# chez les patients atteints d'un adénocarcinome pulmonaire
# (TCGA-LUAD).
#
# L'objectif est de déterminer quelles voies de signalisation
# sont les plus perturbées dans les cellules tumorales
# par rapport aux tissus pulmonaires normaux.

###################################################
library(DESeq2)
library(dplyr)

library(clusterProfiler)
library(org.Hs.eg.db)
library(AnnotationDbi)

library(enrichplot)
library(ggplot2)

dds <- readRDS(
  "data/processed/dds.rds"
)

res <- results(dds)

res_df <- as.data.frame(res)


# Préparation des identifiants

res_df$ENSEMBL_VERSION <- rownames(res_df)

res_df$ENSEMBL <- sub(
  "\\..*$",
  "",
  res_df$ENSEMBL_VERSION
)

res_df <- res_df %>%
  filter(
    !is.na(padj),
    !is.na(log2FoldChange)
  )

res_df$ENTREZID <- mapIds(
  org.Hs.eg.db,
  keys = res_df$ENSEMBL,
  keytype = "ENSEMBL",
  column = "ENTREZID",
  multiVals = "first"
)

# Création des listes de gènes sur-exprimés, sous-exprimés et l'univers de référence (qui permet d'obtenir un test d'enrichissement statistiquement correct )

genes_up <- res_df %>%
  filter(
    padj < 0.05,
    log2FoldChange > 1,
    !is.na(ENTREZID)
  ) %>%
  pull(ENTREZID) %>%
  unique()

genes_down <- res_df %>%
  filter(
    padj < 0.05,
    log2FoldChange < -1,
    !is.na(ENTREZID)
  ) %>%
  pull(ENTREZID) %>%
  unique()

gene_universe <- res_df %>%
  filter(!is.na(ENTREZID)) %>%
  pull(ENTREZID) %>%
  unique()

length(genes_up)
length(genes_down)
length(gene_universe)

############################################################
# Analyse KEGG

kegg_up <- enrichKEGG(
  gene = genes_up,
  organism = "hsa",
  universe = gene_universe,
  pAdjustMethod = "BH",
  pvalueCutoff = 0.05,
  qvalueCutoff = 0.05
)

kegg_down <- enrichKEGG(
  gene = genes_down,
  organism = "hsa",
  universe = gene_universe,
  pAdjustMethod = "BH",
  pvalueCutoff = 0.05,
  qvalueCutoff = 0.05
)

# Vérification des résultats 

kegg_up_df <- as.data.frame(kegg_up)
kegg_down_df <- as.data.frame(kegg_down)

nrow(kegg_up_df)
nrow(kegg_down_df)

head(kegg_up_df)
head(kegg_down_df)

#######Figure 

kegg_up_plot <- dotplot(
  kegg_up,
  showCategory = 15,
  title = "KEGG — Gènes sur-exprimés"
)

kegg_down_plot <- dotplot(
  kegg_down,
  showCategory = 15,
  title = "KEGG — Gènes sous-exprimés"
)

kegg_up_plot
kegg_down_plot


# Sauvegarde des résultats KEGG


write.csv(
  kegg_up_df,
  "results/functional_enrichment/KEGG/KEGG_upregulated.csv",
  row.names = FALSE
)

write.csv(
  kegg_down_df,
  "results/functional_enrichment/KEGG/KEGG_downregulated.csv",
  row.names = FALSE
)

saveRDS(
  kegg_up,
  "results/functional_enrichment/KEGG/kegg_up.rds"
)

saveRDS(
  kegg_down,
  "results/functional_enrichment/KEGG/kegg_down.rds"
)

ggsave(
  "results/functional_enrichment/KEGG/KEGG_upregulated.png",
  plot = kegg_up_plot,
  width = 9,
  height = 7,
  dpi = 300
)

ggsave(
  "results/functional_enrichment/KEGG/KEGG_downregulated.png",
  plot = kegg_down_plot,
  width = 9,
  height = 7,
  dpi = 300
)

#Résumé du script
cat("\n")
cat("=====================================================\n")
cat("Analyse KEGG terminée\n")
cat("=====================================================\n")
cat("Gènes sur-exprimés analysés :", length(genes_up), "\n")
cat("Gènes sous-exprimés analysés :", length(genes_down), "\n")
cat("Voies KEGG enrichies — sur-exprimés :", nrow(kegg_up_df), "\n")
cat("Voies KEGG enrichies — sous-exprimés :", nrow(kegg_down_df), "\n")
cat("Résultats enregistrés dans :\n")
cat("results/functional_enrichment/KEGG/\n")
cat("=====================================================\n")





