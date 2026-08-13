#########################################################
# Analyse d'enrichissement Gene Ontology
# Projet RNA-seq TCGA-LUAD
############################################################

library(DESeq2)
library(dplyr)
library(clusterProfiler)
library(org.Hs.eg.db)
library(AnnotationDbi)
library(enrichplot)
library(ggplot2)
BiocManager::install(c(
  "clusterProfiler",
  "org.Hs.eg.db",
  "enrichplot"
))

dds <- readRDS("data/processed/dds.rds")

res <- results(dds)

res_df <- as.data.frame(res)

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

# Conversion des identifiants Ensembl en identifiants Entrez
# Pour enrichGO(), nous utiliserons les identifiants ENTREZID.

res_df$ENTREZID <- mapIds(
  org.Hs.eg.db,
  keys = res_df$ENSEMBL,
  keytype = "ENSEMBL",
  column = "ENTREZID",
  multiVals = "first"
)

head(
  res_df[, c(
    "ENSEMBL_VERSION",
    "ENSEMBL",
    "ENTREZID",
    "log2FoldChange",
    "padj"
  )]
)

table(is.na(res_df$ENTREZID))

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


length(genes_up)
length(genes_down)

head(genes_up)
head(genes_down)
#Cr&ation de l'univers de référence

gene_universe <- res_df %>%
  filter(!is.na(ENTREZID)) %>%
  pull(ENTREZID) %>%
  unique()

length(gene_universe)

#Nous pouvons maintenant lancer l'analyse GO
#Gènes sur-exprimés

ego_up <- enrichGO(
  gene          = genes_up,
  universe      = gene_universe,
  OrgDb         = org.Hs.eg.db,
  keyType       = "ENTREZID",
  ont           = "BP",
  pAdjustMethod = "BH",
  pvalueCutoff  = 0.05,
  qvalueCutoff  = 0.05,
  readable      = TRUE
)

#Gènes sous-exprimés

ego_down <- enrichGO(
  gene          = genes_down,
  universe      = gene_universe,
  OrgDb         = org.Hs.eg.db,
  keyType       = "ENTREZID",
  ont           = "BP",
  pAdjustMethod = "BH",
  pvalueCutoff  = 0.05,
  qvalueCutoff  = 0.05,
  readable      = TRUE
)

nrow(as.data.frame(ego_up))
nrow(as.data.frame(ego_down))

head(as.data.frame(ego_up))
head(as.data.frame(ego_down))

#Premiere figure 

dotplot(
  ego_up,
  showCategory = 15,
  title = "GO Biological Process - Gènes sur-exprimés"
)


dotplot(
  ego_down,
  showCategory = 15,
  title = "GO Biological Process - Gènes sous-exprimés"
)


# Simplification des termes GO
#Pour les gènes sur-exprimés 
ego_up_simplified <- simplify(
  ego_up,
  cutoff = 0.7,
  by = "p.adjust",
  select_fun = min
)
# sous-exprimés 
ego_down_simplified <- simplify(
  ego_down,
  cutoff = 0.7,
  by = "p.adjust",
  select_fun = min
)

nrow(as.data.frame(ego_up))
nrow(as.data.frame(ego_up_simplified))

nrow(as.data.frame(ego_down))
nrow(as.data.frame(ego_down_simplified))

# Générer les nouveaux dotplots
#Pour les gènes sur-exprimés 

dotplot(
  ego_up_simplified,
  showCategory = 15,
  title = "GO Biological Process - Gènes sur-exprimés (simplifié)"
) 
# sous-exprimés 
dotplot(
  ego_down_simplified,
  showCategory = 15,
  title = "GO Biological Process - Gènes sous-exprimés (simplifié)"
)


# Sauvegarde des tableaux GO


go_up_df <- as.data.frame(ego_up_simplified)
go_down_df <- as.data.frame(ego_down_simplified)

write.csv(
  go_up_df,
  "results/functional_enrichment/GO/GO_BP_upregulated.csv",
  row.names = FALSE
)

write.csv(
  go_down_df,
  "results/functional_enrichment/GO/GO_BP_downregulated.csv",
  row.names = FALSE
)


# Sauvegarde des objets R

saveRDS(
  ego_up_simplified,
  "results/functional_enrichment/GO/ego_up.rds"
)

saveRDS(
  ego_down_simplified,
  "results/functional_enrichment/GO/ego_down.rds"
)



# Figure GO Up


png(
  "results/functional_enrichment/GO/GO_BP_upregulated.png",
  width = 2200,
  height = 1800,
  res = 300
)

dotplot(
  ego_up_simplified,
  showCategory = 15,
  title = "GO Biological Process - Upregulated genes"
)

dev.off()


# Figure GO Down


png(
  "results/functional_enrichment/GO/GO_BP_downregulated.png",
  width = 2200,
  height = 1800,
  res = 300
)

dotplot(
  ego_down_simplified,
  showCategory = 15,
  title = "GO Biological Process - Downregulated genes"
)

dev.off()

list.files(
  "results/functional_enrichment/GO"
)


############################################################
# Résumé de l'étape
############################################################

cat("\n")
cat("=====================================================\n")
cat("Analyse GO terminée\n")
cat("=====================================================\n")
cat("Nombre de termes GO (sur-exprimés) :", nrow(go_up_df), "\n")
cat("Nombre de termes GO (sous-exprimés) :", nrow(go_down_df), "\n")
cat("Résultats enregistrés dans :\n")
cat("results/functional_enrichment/GO/\n")
cat("=====================================================\n")
