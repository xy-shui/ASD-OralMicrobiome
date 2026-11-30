# ==============================================================================
# Script: Fig1b_PERMANOVA
# ==============================================================================
rm(list=ls())
library(ggplot2)
library(dplyr)
library(ggpubr)
library(tibble)
library(ggbreak)

permanova_df <- read.csv("permanova.csv",row.names = 1)
rownames(permanova_df)<-permanova_df$Factor
plot_data <- as.data.frame(permanova_df) %>%
  rownames_to_column("X") %>%
  filter(!X %in% c("Residual", "Total")) %>%
  mutate(R2_percent = R2 * 100) %>%
  mutate(Significant = case_when(
    FDR < 0.001 ~ "***",
    FDR < 0.01  ~ "**",
    FDR < 0.05  ~ "*",
    TRUE        ~ ""
  )) %>%
  arrange(R2_percent) %>%
  mutate(Factor = factor(X, levels = X))

# Custom colours
var_colors <- c(
  "#A98CCC", "#6BCF7F", "#8DD3C7", "#FFED6F", "#CCEBC5",
  "#55B7E6", "#D9D9D9", "#FCCDE5", "#B3DE69", "#FDB462",
  "#80B1D3", "#FB8072", "#BEBADA", "#fad583", "#aed3f1"
)

# Plot
p <- ggplot(plot_data, aes(x = R2_percent, y = Factor, fill = Factor)) +
  geom_col(width = 0.7) +
  geom_text(aes(label = Significant), hjust = -0.2, size = 4, color = "black") +
  scale_fill_manual(values = var_colors) +
  scale_x_continuous(
    expand = expansion(mult = c(0, 0.15)),
    sec.axis = dup_axis(name = NULL, labels = NULL)
  ) +
  scale_y_discrete(sec.axis = dup_axis(name = NULL, labels = NULL)) +
  theme_pubr() +
  theme(
    axis.text.y = element_text(size = 12, color = "black"),
    axis.text.x = element_text(size = 12, color = "black"),
    panel.border = element_blank(),
    axis.line = element_line(color = "black", linewidth = 0.8),
    axis.ticks.x.top = element_blank(),
    axis.ticks.y.right = element_blank(),
    legend.title = element_blank(),
    legend.position = "none",
    plot.title = element_blank(),
    plot.subtitle = element_blank()
  ) +
  labs(x = "R2 (%)", y = "") +
  scale_x_break(breaks = c(0.5, 2.5), scales = 0.2, space = 0.25)

print(p)
