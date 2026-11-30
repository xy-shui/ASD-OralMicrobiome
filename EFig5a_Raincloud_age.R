# ============================================================================
# Script: EFig5a_Raincloud_age
# ============================================================================
rm(list = ls())
library(ggplot2)
library(dplyr)
library(gghalves)
library(ggnewscale)
# ----------------------------------------------------------------------------
# 1. Data loading
# ----------------------------------------------------------------------------
file_paths <- list(meta_NT = "NT cohort.csv",meta_asd = "ASD cohort.csv",
  species_NT = "NT_filtered_species.csv",species_asd = "ASD_filtered_species.csv")

meta_NT <- read.csv(file_paths$meta_NT, stringsAsFactors = FALSE)
meta_asd <- read.csv(file_paths$meta_asd, stringsAsFactors = FALSE)
species_NT <- read.csv(file_paths$species_NT, row.names = 1, stringsAsFactors = FALSE)
species_asd <- read.csv(file_paths$species_asd, row.names = 1, stringsAsFactors = FALSE)

NT_cols <- colnames(species_NT)
asd_cols <- colnames(species_asd)

meta_NT$cohort <- "NT"
meta_asd$cohort <- "ASD"
meta_combined_temp <- rbind(meta_NT, meta_asd)

if (!"age_y" %in% colnames(meta_combined_temp)) {
  stop("Column 'age_y' not found; please check the age column name.")
}

meta_combined <- meta_combined_temp %>%
  filter(!is.na(age_y), age_y >= 0, age_y <= 18) %>%
  mutate(cohort = factor(cohort, levels = c("NT", "ASD")))
# ----------------------------------------------------------------------------
# 2. Color palette
# ----------------------------------------------------------------------------
my_colors <- c("NT" = "#a9ceea", "ASD" = "#e1a7bb")
my_colors_dark <- c("NT" = "#5b90bf", "ASD" = "#c46785")
my_point_colors <- c("NT" = "#a9ceea", "ASD" = "#e1a7bb")
# ----------------------------------------------------------------------------
# 3. Wilcoxon rank-sum test
# ----------------------------------------------------------------------------
p_value <- wilcox.test(age_y ~ cohort, data = meta_combined)$p.value
stars <- case_when(
  p_value < 0.0001 ~ "****",
  p_value < 0.001 ~ "***",
  p_value < 0.01 ~ "**",
  p_value < 0.05 ~ "*",
  TRUE ~ "ns"
)
p_label <- ifelse(stars == "ns", paste0("p = ", round(p_value, 3)), stars)
y_max <- max(meta_combined$age_y, na.rm = TRUE)
# ----------------------------------------------------------------------------
# 4. Raincloud plot
# ----------------------------------------------------------------------------
p_raincloud <- ggplot(meta_combined, aes(x = cohort, y = age_y, fill = cohort)) +
  geom_half_violin(
    side = "r",
    position = position_nudge(x = 0.25, y = 0),
    width = 0.5,
    color = NA,
    alpha = 0.8
  ) +
  scale_fill_manual(values = my_colors) +
  geom_boxplot(
    aes(color = cohort),
    fill = "white",
    width = 0.12,
    linewidth = 0.6,
    outlier.shape = NA,
    position = position_nudge(x = 0.25, y = 0)
  ) +
  scale_color_manual(values = my_colors_dark) +
  new_scale_color() +
  geom_point(
    aes(x = as.numeric(cohort) - 0.01, color = cohort),
    shape = 16,
    size = 0.5,
    alpha = 0.8,
    position = position_jitter(width = 0.06, height = 0, seed = 123)
  ) +
  scale_color_manual(values = my_point_colors) +
  scale_x_discrete(expand = expansion(add = c(0.4, 0.7))) +
  scale_y_continuous(
    breaks = seq(0, 18, by = 2),
    limits = c(0, y_max * 1.08)
  ) +
  labs(y = "Age (years)", x = NULL, title = "Age distribution of NT and ASD cohorts") +
  annotate(
    "segment",
    x = 1, xend = 2, y = y_max * 1.05, yend = y_max * 1.05,
    linewidth = 0.6, color = "black"
  ) +
  annotate(
    "text",
    x = 1.5, y = y_max * 1.08, label = p_label,
    size = ifelse(stars == "ns", 4.5, 7),
    fontface = ifelse(stars == "ns", "italic", "bold"),
    color = "black"
  ) +
  theme_classic() +
  theme(
    legend.position = "none",
    axis.title.y = element_text(size = 14, color = "black", face = "bold"),
    axis.text = element_text(size = 12, color = "black"),
    axis.text.x = element_text(size = 14, face = "bold"),
    plot.title = element_text(size = 16, hjust = 0.5, face = "bold"),
    axis.line = element_line(linewidth = 0.8, color = "black"),
    axis.ticks = element_line(linewidth = 0.8, color = "black")
  )
print(p_raincloud)
