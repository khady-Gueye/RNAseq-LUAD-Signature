# Création de l'arborescence du projet 
dir.create("data/raw", recursive = TRUE, showWarnings = FALSE)
dir.create("data/metadata", recursive = TRUE, showWarnings = FALSE)
dir.create("data/processed", recursive = TRUE, showWarnings = FALSE)
dir.create("results/tables", recursive = TRUE, showWarnings = FALSE)
dir.create("results/figures", recursive = TRUE, showWarnings = FALSE)
dir.create("scripts", recursive = TRUE, showWarnings = FALSE)
dir.create("logs", recursive = TRUE, showWarnings = FALSE)               

directories <- c(
  "results/heatmap",
  "results/functional_enrichment/GO",
  "results/functional_enrichment/KEGG",
  "results/functional_enrichment/GSEA",
  "reports"
)

for (directory in directories) {
  dir.create(
    directory,
    recursive = TRUE,
    showWarnings = FALSE
  )
}

list.dirs(
  path = ".",
  recursive = TRUE
)
