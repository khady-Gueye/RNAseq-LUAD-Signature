# Chargement des données 
###################
library(SummarizedExperiment)

luad_filtered <- readRDS("data/processed/luad_filtered.rds")

counts <- assay(luad_filtered, "raw_counts")
dim(counts)
summary(rowSums(counts)== 0)
table(
  colData(luad_filtered)$tcga.gdc_cases.samples.sample_type
)
### Choix du seuil de filtrage 
# On va choisi et conservé les gènes ayant un comptage >= 10


min_samples
# Création du filtre 
min_samples <- min(
  table(
    colData(luad_filtered)$tcga.gdc_cases.samples.sample_type
  )
)

min_samples
keep_genes <- rowSums(counts >= 10) >= min_samples
table(keep_genes)

luad_filtered_genes <- luad_filtered[keep_genes, ]
dim(luad_filtered_genes)
# Sauvegarde
dir.create(
  "data/processed",
  recursive = TRUE,
  showWarnings = FALSE
)

saveRDS(
  luad_filtered_genes,
  "data/processed/luad_filtered_genes.rds"
)

