library(DESeq2)
library(ggplot2)
library(dplyr)

dds <- readRDS("data/processed/dds.rds")

# Analyse différentielle
dds <- DESeq(dds)
res <- results(dds)

# Trie par p-value ajustée
res <- res[order(res$padj), ]

summary(res)

# Nombre de gènes significatifs
sum(res$padj < 0.05, na.rm = TRUE)

# Nombre de gènes avec |log2FC| > 1
sum(
  res$padj < 0.05 &
    abs(res$log2FoldChange) > 1,
  na.rm = TRUE
)

# Aperçu des premiers gènes
head(res)


# Sauvegarder le dds après DESeq()
saveRDS(
  dds,
  "data/processed/dds.rds"
)

# Sauvegarder les résultats

res_df <- as.data.frame(res)

dir.create(
  "results/tables",
  recursive = TRUE,
  showWarnings = FALSE
)

write.csv(
  res_df,
  "results/tables/deseq2_results.csv"
)





