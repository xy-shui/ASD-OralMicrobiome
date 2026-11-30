# ============================================================================
# Script: Venn plot 
# ============================================================================
library(dplyr)
library(VennDiagram)
library(grid)

df1 <- read.csv("age_sig.csv", stringsAsFactors = FALSE)
df2 <- read.csv("ASD_sig.csv", stringsAsFactors = FALSE)
df3 <- read.csv("inter_sig.csv", stringsAsFactors = FALSE)

species_age <- df1$species
species_asd <- df2$species
species_interaction <- df3$species

venn_list <- list(
  "Age" = species_age,
  "ASD" = species_asd,
  "Age:ASD" = species_interaction
)

# 
venn_plot <- venn.diagram(
  x = venn_list,
  euler.d = FALSE,       
  scaled = FALSE,         
  filename = NULL,       
  fill = c("#94c2e5", "#ffeda4", "#e06666"),
  alpha = 0.8,
  cex = 1.5,
  cat.cex = 1.2
)
grid.newpage()        
grid.draw(venn_plot)    