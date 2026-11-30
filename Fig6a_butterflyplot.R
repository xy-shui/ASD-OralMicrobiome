# ============================================================================
# Script:  Fig6a_butterflyplot
# ============================================================================
library(tidyverse)
library(data.table)
library(stringr)
library(ggplot2)

plot_data_grouped <- read.csv("key_pathways_maaslin.csv",stringsAsFactors = FALSE)
target_5_species <- c("Prevotella_melaninogenica","Prevotella_pallens","Streptococcus_sanguinis","Streptococcus_mitis","Gemella_haemolysans")

plot_data_grouped <- plot_data_grouped %>%
  mutate(
    Direction = case_when(
      metadata == "Group" & coef > 0 ~ "ASD",
      metadata == "Group" & coef < 0 ~ "NT",
      metadata == "age_y" & coef > 0 ~ "Age+",
      metadata == "age_y" & coef < 0 ~ "Age-"
    ),
    Pathway_Short = str_trunc(as.character(feature), width = 45),
    Combined_Label = paste0(Species, " | ", Pathway_Short)
  )

target_species_ordered_for_plot <- rev(target_5_species)
label_mapping <- plot_data_grouped %>%
  filter(metadata == "Group") %>%
  select(Species, Combined_Label) %>%
  distinct() %>%
  mutate(Species = factor(Species, levels = target_species_ordered_for_plot)) %>%
  arrange(Species)

plot_data_grouped$Combined_Label <- factor(plot_data_grouped$Combined_Label,
                                           levels = label_mapping$Combined_Label)

# ---- Plot ----
morandi_grouped_colors <- c("ASD" = "#b33951","NT" = "#427aa1","Age+" = "#fcdada","Age-" = "#d0e1f9")

p_grouped <- ggplot(plot_data_grouped, aes(x = coef, y = Combined_Label, fill = Direction)) +
  geom_vline(xintercept = 0, linetype = "dashed", color = "#727171", linewidth = 0.5) +
  geom_col(position = position_dodge(width = 0.7), width = 0.5, linewidth = 5) +
  scale_fill_manual(values = morandi_grouped_colors) +
  labs(
    x = "Coef. (by MaAsLin2)",
    y = NULL,
    fill = ""
  ) +
  theme_classic(base_size = 14) +
  theme(
    axis.text.y = element_text(size = 11, color = "black", face = "italic"),
    axis.text.x = element_text(color = "black", size = 11),
    axis.title.x = element_text(face = "bold", size = 12),
    plot.title = element_text(face = "bold", hjust = 0, size = 14),
    legend.position = "bottom",
    legend.title = element_text(face = "bold", size = 11),
    legend.text = element_text(size = 10),
    panel.grid.major.y = element_line(color = "gray95"),
    panel.border = element_blank(),
    axis.line = element_line(color = "black", linewidth = 0.8)
  ) +
  guides(fill = guide_legend(ncol = 2, byrow = TRUE))

print(p_grouped)
