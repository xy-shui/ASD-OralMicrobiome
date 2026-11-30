#===============================================================================
# Script: Pathways maaslin analysis
#===============================================================================
library(Maaslin2)
library(tidyverse)
library(data.table)
library(openxlsx)

path_feature <- fread("maaslin_input_path.tsv", sep = "\t", data.table = FALSE) %>%
  column_to_rownames("SampleID")
metadata_maaslin <- fread("maaslin_input_metadata.csv", sep = ",", data.table = FALSE) %>%
  column_to_rownames("SampleID")

valid_pathways <- colnames(path_feature)[!grepl("UNINTEGRATED|UNMAPPED", colnames(path_feature))]
path_feature <- path_feature[, valid_pathways, drop = FALSE]


metadata_maaslin$batch <- relevel(factor(metadata_maaslin$batch), ref = "WGS1")
metadata_maaslin$sex <- relevel(factor(metadata_maaslin$sex), ref = "Male")
metadata_maaslin$Group <- relevel(factor(metadata_maaslin$Group), ref = "NT")

fit_out <- Maaslin2(
  input_data = path_feature,
  input_metadata = metadata_maaslin,
  output = "MaAsLin2_Results",
  fixed_effects = c("age_y", "Group", "sex", "PC2", "batch"),
  random_effects = c("sfid"),
  normalization = "NONE",
  transform = "LOG"
)

# ---- Identify pathways associated with both age and Group ----
results <- fread("MaAsLin2_Results/all_results.tsv", data.table = FALSE)

age_sig <- results %>% filter(metadata == "age_y", qval < 0.05) %>% pull(feature)
group_sig <- results %>% filter(metadata == "Group", qval < 0.05) %>% pull(feature)
core_pathways <- intersect(age_sig, group_sig)
