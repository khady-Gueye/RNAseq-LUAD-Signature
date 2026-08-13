#########################################################
# Gene Set Enrichment Analysis (GSEA)
# Projet RNA-seq TCGA-LUAD
###########################################################

############################################################
# Objectif scientifique
###########################################################

# Contrairement aux analyses GO et KEGG par surreprésentation,
# la GSEA utilise l'ensemble des gènes classés selon leur
# log2FoldChange.
#
# Elle permet d'identifier des processus biologiques ou des
# voies moléculaires globalement enrichis vers les gènes
# sur-exprimés ou sous-exprimés, sans dépendre d'un seuil
# arbitraire de sélection.

#####################################################


library(DESeq2)
library(dplyr)
library(clusterProfiler)
library(org.Hs.eg.db)
library(AnnotationDbi)
library(enrichplot)
library(ggplot2)

#  Chargement des résultats DESeq2


dds <- readRDS(
  "data/processed/dds.rds"
)

res <- results(
  dds,
  contrast = c(
    "condition",
    "Primary Tumor",
    "Solid Tissue Normal"
  )
)

res_df <- as.data.frame(res)


# Préparation des identifiants

# On conserve l'identifiant Ensembl avec sa version
res_df$ENSEMBL_VERSION <- rownames(res_df)

# Retrait de la version Ensembl
# Exemple :
# ENSG00000131747.14 -> ENSG00000131747

res_df$ENSEMBL <- sub(
  "\\..*$",
  "",
  res_df$ENSEMBL_VERSION
)
res_df <- res_df %>%
  filter(
    !is.na(log2FoldChange)
  )

# Conversion Ensembl -> Entrez ID
res_df$ENTREZID <- mapIds(
  org.Hs.eg.db,
  keys = res_df$ENSEMBL,
  keytype = "ENSEMBL",
  column = "ENTREZID",
  multiVals = "first"
)

# Suppression des gènes sans identifiant Entrez
res_df <- res_df %>%
  filter(
    !is.na(ENTREZID)
  )

#####################################################
# Gestion des identifiants Entrez dupliqués
############################

# Plusieurs identifiants Ensembl peuvent parfois correspondre
# au même Entrez ID.
#
# La GSEA doit utiliser un seul score par gène.
# Pour chaque Entrez ID dupliqué, on conserve ici le gène
# présentant la plus grande variation absolue de log2FC.

res_gsea <- res_df %>%
  group_by(ENTREZID) %>%
  slice_max(
    order_by = abs(log2FoldChange),
    n = 1,
    with_ties = FALSE
  ) %>%
  ungroup()

# Vérifications
nrow(res_df)
nrow(res_gsea)

sum(
  duplicated(res_gsea$ENTREZID)
)


#  Création de la liste classée

geneList <- res_gsea$log2FoldChange

names(geneList) <- res_gsea$ENTREZID

geneList <- sort(
  geneList,
  decreasing = TRUE
)

# Vérifications
length(geneList)

head(geneList)

tail(geneList)

sum(
  duplicated(names(geneList))
)

#####################################################
# Résumé de la préparation
##################################

cat("\n")
cat("=============================================\n")
cat("Préparation de la GSEA terminée\n")
cat("=============================================\n")
cat(
  "Nombre total de gènes classés :",
  length(geneList),
  "\n"
)
cat(
  "Nombre d'identifiants dupliqués :",
  sum(duplicated(names(geneList))),
  "\n"
)
cat("=============================================\n")

############################################################
# GSEA GO Biological Process
############################################################

gsea_go <- gseGO(
  geneList = geneList,
  OrgDb = org.Hs.eg.db,
  ont = "BP",
  keyType = "ENTREZID",
  minGSSize = 10,
  maxGSSize = 500,
  pvalueCutoff = 0.05,
  pAdjustMethod = "BH",
  verbose = FALSE
)

gsea_go_df <- as.data.frame(
  gsea_go
)

# Vérifications
nrow(gsea_go_df)

head(gsea_go_df)


#  Figure GSEA GO


gsea_go_plot <- dotplot(
  gsea_go,
  showCategory = 8,
  split = ".sign",
  font.size = 10
) +
  facet_grid(
    . ~ .sign
  ) +
  labs(
    title = "GSEA GO Biological Process"
  )

gsea_go_plot

#####################################################
#  GSEA KEGG
###############################

gsea_kegg <- gseKEGG(
  geneList = geneList,
  organism = "hsa",
  minGSSize = 10,
  maxGSSize = 500,
  pvalueCutoff = 0.05,
  pAdjustMethod = "BH",
  verbose = FALSE
)

gsea_kegg_df <- as.data.frame(
  gsea_kegg
)

# Vérifications
nrow(gsea_kegg_df)

head(gsea_kegg_df)


#  Figure GSEA KEGG


gsea_kegg_plot <- dotplot(
  gsea_kegg,
  showCategory = 10,
  split = ".sign",
  font.size = 10
) +
  facet_grid(
    . ~ .sign
  ) +
  labs(
    title = "GSEA KEGG"
  )

gsea_kegg_plot


#  Création du dossier de résultats

dir.create(
  "results/functional_enrichment/GSEA",
  recursive = TRUE,
  showWarnings = FALSE
)


#  Sauvegarde GSEA GO


write.csv(
  gsea_go_df,
  "results/functional_enrichment/GSEA/GSEA_GO_results.csv",
  row.names = FALSE
)

saveRDS(
  gsea_go,
  "results/functional_enrichment/GSEA/gsea_go.rds"
)

ggsave(
  "results/functional_enrichment/GSEA/GSEA_GO_dotplot.png",
  plot = gsea_go_plot,
  width = 11,
  height = 7,
  dpi = 300
)

ggsave(
  "results/functional_enrichment/GSEA/GSEA_GO_dotplot.pdf",
  plot = gsea_go_plot,
  width = 11,
  height = 7
)

#Sauvegarde GSEA KEGG

write.csv(
  gsea_kegg_df,
  "results/functional_enrichment/GSEA/GSEA_KEGG_results.csv",
  row.names = FALSE
)

saveRDS(
  gsea_kegg,
  "results/functional_enrichment/GSEA/gsea_kegg.rds"
)

ggsave(
  "results/functional_enrichment/GSEA/GSEA_KEGG_dotplot.png",
  plot = gsea_kegg_plot,
  width = 11,
  height = 7,
  dpi = 300
)

ggsave(
  "results/functional_enrichment/GSEA/GSEA_KEGG_dotplot.pdf",
  plot = gsea_kegg_plot,
  width = 11,
  height = 7
)

############################################################
#  Résumé final
###############################

cat("\n")
cat("=====================================================\n")
cat("Analyses GSEA terminées\n")
cat("=====================================================\n")

cat(
  "Nombre de processus GO :",
  nrow(gsea_go_df),
  "\n"
)

cat(
  "Nombre de voies KEGG :",
  nrow(gsea_kegg_df),
  "\n"
)

cat(
  "Nombre de gènes utilisés :",
  length(geneList),
  "\n"
)

cat("\n")
cat("Résultats enregistrés dans :\n")
cat(
  "results/functional_enrichment/GSEA/\n"
)

cat("=====================================================\n")


list.files(
  "results/functional_enrichment/GSEA"
)
