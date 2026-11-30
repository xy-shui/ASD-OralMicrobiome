# ============================================================================
# Script: EFig5b_Venn_species
# ============================================================================
rm(list = ls())
library(dplyr)
library(tidyr)
library(VennDiagram)
library(grid)

# ----------------------------------------------------------------------------
# 1. File paths
# ----------------------------------------------------------------------------
file_paths <- list(meta_NT = "NT cohort.csv",meta_asd = "ASD cohort.csv",
  species_NT = "NT_filtered_species.csv",species_asd = "ASD_filtered_species.csv")
# ----------------------------------------------------------------------------
# 2. Data loading
# ----------------------------------------------------------------------------
meta_NT <- read.csv(file_paths$meta_NT, stringsAsFactors = FALSE)
meta_asd <- read.csv(file_paths$meta_asd, stringsAsFactors = FALSE)
species_NT <- read.csv(file_paths$species_NT, row.names = 1, stringsAsFactors = FALSE)
species_asd <- read.csv(file_paths$species_asd, row.names = 1, stringsAsFactors = FALSE)

# ----------------------------------------------------------------------------
# 3. Species lists from row names
# ----------------------------------------------------------------------------
NT_species <- rownames(species_NT)
asd_species <- rownames(species_asd)

# ----------------------------------------------------------------------------
# 4. Pairwise Venn diagram (NT left, ASD right)
# ----------------------------------------------------------------------------
venn_plot <- draw.pairwise.venn(
  area1 = length(NT_species),
  area2 = length(asd_species),
  cross.area = length(intersect(NT_species, asd_species)),
  category = c("NT", "ASD"),
  fill = c("#a9ceea", "#e1a7bb"),
  col = "white",
  alpha = 0.7,
  lwd = 1.5,
  lty = "solid",
  cat.pos = c(190, 350),
  cat.dist = 0.07,
  cat.cex = 1.2,
  cex = 1.1,
  label.col = "black"
)

grid.newpage()
grid.draw(venn_plot)
