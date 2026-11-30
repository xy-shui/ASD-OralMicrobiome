# ============================================================================
# Script: EFig4ab_alpha diversity 
# ============================================================================
rm(list=ls())
library(ggplot2)
alpha2<-read.csv("alpha_diversity_G1.csv",row.names = 1)
#alpha2<-read.csv("alpha_diversity_G2.csv",row.names = 1)

alpha2$age_group <- factor(alpha2$age_group, 
                           levels = c("0-6", "6-12", "12-18", "18-40", "40-60", "60+"))
# ---- Custom theme ----
custom_theme <- theme(
  plot.title = element_text(hjust = 0.5, size = 15),
  panel.background = element_blank(),
  panel.border = element_rect(color = "black", fill = NA, linewidth = 0.5),
  axis.ticks = element_line(colour = "black", linewidth = 0.5),
  axis.text.x = element_text(size = 12, colour = "black", angle = 45, hjust = 1, face = "bold"),
  axis.text.y = element_text(size = 12, colour = "black", angle = 90, hjust = 1, face = "bold"),
  axis.title.x = element_text(size = 12, colour = "black", face = "bold"),
  axis.title.y = element_text(size = 14, colour = "black", face = "bold"),
  legend.position = "right",
  legend.title = element_text(size = 12),
  legend.text = element_text(size = 10),
  legend.direction = "vertical"
)

# ---- Colors and age labels ----
custom_colors <- c("0-6" = "#1f6ed4", "6-12" = "#55B7E6", "12-18" = "#a6cf9a", "18-40" = "#fce38a", "40-60" = "#F09739", "60+" = "#c72228")
age_labels <- c("0-6" = "early childhood", "6-12" = "middle childhood", "12-18" = "adolescence", "18-40" = "young", "40-60" = "adult", "60+" = "elderly")
simpson_plot <- ggplot(alpha2, aes(x = age_group, y = Simpson)) +
  geom_point(data = alpha2, alpha = 0.5, aes(colour = age_group),
             shape = 16, size = 1, position = position_jitter(width = 0.18, height = 0)) +
  geom_boxplot(aes(fill = age_group), alpha = 0.75, outlier.shape = NA,
               linewidth = 0.45, width = 0.65) +
  labs(x = "", y = "Simpson") +
  scale_fill_manual(values = custom_colors, name = "Age Group") +
  scale_color_manual(values = custom_colors, name = "Age Group") +
  scale_x_discrete(labels = age_labels) +
  scale_y_continuous(limits = c(0.83, NA), breaks = seq(0.8, 1, 0.05)) +
  custom_theme
simpson_plot

richness_plot <- ggplot(alpha2, aes(x = age_group, y = Richness)) +
  geom_point(data = alpha2, alpha = 0.5, aes(colour = age_group),
             shape = 16, size = 1, position = position_jitter(width = 0.18, height = 0)) +
  geom_boxplot(aes(fill = age_group), alpha = 0.75, outlier.shape = NA,
               linewidth = 0.45, width = 0.65) +
  labs(x = "", y = "Richness") +
  scale_fill_manual(values = custom_colors, name = "Age Group") +
  scale_color_manual(values = custom_colors, name = "Age Group") +
  scale_x_discrete(labels = age_labels) +
  scale_y_continuous(limits = c(25, NA), breaks = seq(25, 120, 20)) +
  custom_theme
richness_plot
