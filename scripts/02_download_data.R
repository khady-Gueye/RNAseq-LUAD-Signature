# ============================================================
# Projet : Pipeline RNA-seq pour l'identification
#          de signatures biologiques dans TCGA-LUAD
#
# Script : 02_download_data.R
# Auteur : Khadidiatou Sall Gueye
#
# Objectif :
# Interroger le Genomic Data Commons, télécharger les données
# RNA-seq STAR-Counts de TCGA-LUAD et créer un objet
# SummarizedExperiment reproductible.
#
# Entrée :
# Données publiques TCGA-LUAD accessibles via le GDC
#
# Sorties :
# data/raw/tcga_luad_star_counts.rds
# data/metadata/gdc_query_results.csv
# logs/01_download_sessionInfo.txt
# ============================================================

# Installatiion de recount3

BiocManager::install("recount3") 
library(recount3)
library(SummarizedExperiment)
library(dplyr)

# Trouver le projet pulmonaire TCGA 

human_projects <- available_projects()

tcga_projects <- human_projects |>
  filter(
    file_source == "tcga",
    project_type == "data_sources"
  )

tcga_projects

# Recherche pulmonaire avec 
lung_project <- tcga_projects |>
  filter(project == "LUAD")

lung_project


# Création de l'objet contenant les données RNA-seq du projet LUAD

  luad_rse <- create_rse(
    lung_project,
    type = "gene"
  )
  
  # Première vérification de l'objet récupéré
  
dim(luad_rse)
assayNames(luad_rse)


# Recherche des colonnes de métadonnées qui peuvent être utiles
# pour identifier les échantillons et leurs types

  grep(
    "project|disease|sample|type|cancer",
    colnames(colData(luad_rse)),
    value = TRUE,
    ignore.case = TRUE
  )
  
  #Sauvegarde de l’objet :

  dir.create("data/raw", recursive = TRUE, showWarnings = FALSE)
  
  saveRDS(
    luad_rse,
    "data/raw/tcga_luad_recount3.rds"
  )
  
  # Vérification des tumeurs priamaires et tissus normaux 
  sample_info <- as.data.frame(colData(luad_rse))
  
  table(sample_info$tcga.gdc_cases.samples.sample_type)
  
  # Vérification des identifiants d'échantillons
  
    head(sample_info$tcga.gdc_cases.samples.submitter_id)
    
    #Puis recherche des éventuels doublons :
    
      sum(duplicated(sample_info$tcga.gdc_cases.samples.submitter_id))
      
# Ensuite, création d'une table simplifiée :
      
      metadata_luad <- sample_info |>
      dplyr::transmute(
        sample_id = tcga.gdc_cases.samples.submitter_id,
        sample_type = tcga.gdc_cases.samples.sample_type,
        project = tcga.gdc_cases.project.project_id
      )
 # Vérification de la table obtenue
      
      head(metadata_luad)
      table(metadata_luad$sample_type)
      table(metadata_luad$project)
      
      # sauvegarde :
write.csv(
  metadata_luad,
  "data/metadata/tcga_luad_metadata.csv",
  row.names = FALSE
)

# Maintenant vérifions quels sont les 601  échantillons que nous avons téléchargés  
# Résumer les métadonnées
sample_info <- as.data.frame(colData(luad_rse))

cat("Nombre d'échantillons :", nrow(sample_info), "\n")
cat("Nombre de variables :", ncol(sample_info), "\n")

#  Vérification des groupes biologiques
table(sample_info$tcga.gdc_cases.samples.sample_type)
table(sample_info$tcga.gdc_cases.project.project_id)

# Vérification des doublons et les identifiants 
sum(duplicated(sample_info$tcga.gdc_cases.samples.submitter_id))
head(sample_info$tcga.gdc_cases.samples.submitter_id)
# table de travail 

metadata_luad <- sample_info |>
  dplyr::transmute(
    sample_id = tcga.gdc_cases.samples.submitter_id,
    sample_type = tcga.gdc_cases.samples.sample_type,
    project = tcga.gdc_cases.project.project_id
  )
# Controle 

head(metadata_luad)

table(metadata_luad$sample_type)

table(metadata_luad$project)
write.csv(
  metadata_luad,
  "data/metadata/tcga_luad_metadata.csv",
  row.names = FALSE
)

###############
table(sample_info$tcga.gdc_cases.samples.sample_type)

table(sample_info$tcga.gdc_cases.project.project_id)

sum(duplicated(sample_info$tcga.gdc_cases.samples.submitter_id))

head(metadata_luad)

#####

#Filtre des groupes
luad_filtered <- luad_rse[
  ,
  colData(luad_rse)$tcga.gdc_cases.samples.sample_type %in%
    c("Primary Tumor",
      "Solid Tissue Normal")
]
# Vérification
  table(
    colData(luad_filtered)$tcga.gdc_cases.samples.sample_type
  )
  
##########
# Vérifier les dimensions
  dim(luad_filtered)
  
  # Sauvegarde
  saveRDS(
    luad_filtered,
    "data/processed/luad_filtered.rds"
  )
# VÉRIFIcation des patiens dupliqués 
  metadata_luad$patient_id <- substr(
    metadata_luad$sample_id,
    1,
    12
  )
  table_patient <- table(metadata_luad$patient_id)
  
  sum(table_patient > 1)
table_patient[
    table_patient > 1
  ]
# Vérification du nombre d'échantillons conservés dans chaque groupe

metadata_luad |>
  dplyr::filter(
    patient_id %in%
      names(table_patient[table_patient > 1])
  ) |>
  arrange(patient_id)

counts <- assay(luad_filtered, "raw_counts")
dim(counts)
counts[1:5,1:5]
sum(is.na(counts))
sum(counts < 0)
sum(rowSums(counts) ==0)

saveRDS(
  counts,
  "data/processed/raw_counts_matrix.rds"
)

write.csv(
  metadata_luad,
  "data/processed/metadata_luad.csv",
  row.names = FALSE
)


