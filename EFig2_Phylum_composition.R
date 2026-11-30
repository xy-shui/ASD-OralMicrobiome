# ============================================================================
# Script: EFig2_Phylum_composition
# ============================================================================
library(tidyverse)
library(gridExtra)
library(grid)

# ---- Data loading ----
G1_abundance <- read.csv("G1_filtered_phylum.csv", row.names = 1)
G2_abundance <- read.csv("G2_filtered_phylum.csv", row.names = 1)
G1_metadata <- read.csv("G1 cohort.csv")
G2_metadata <- read.csv("G2 cohort.csv")

# ---- Reshape abundance to long format ----
G1_long <- G1_abundance %>%
  mutate(Phylum = rownames(.)) %>%
  pivot_longer(-Phylum, names_to = "spid", values_to = "Abundance") %>%
  mutate(Cohort = "G1")
G2_long <- G2_abundance %>%
  mutate(Phylum = rownames(.)) %>%
  pivot_longer(-Phylum, names_to = "spid", values_to = "Abundance") %>%
  mutate(Cohort = "G2")
combined_abundance <- bind_rows(G1_long, G2_long)

# ---- Process metadata with age groups ----
process_metadata <- function(metadata) {
  metadata %>%
    mutate(
      age_group = case_when(
        age_y >= 0 & age_y < 6 ~ "early childhood",
        age_y >= 6 & age_y < 12 ~ "middle childhood",
        age_y >= 12 & age_y < 18 ~ "adolescence",
        age_y >= 18 & age_y < 40 ~ "young",
        age_y >= 40 & age_y < 60 ~ "adult",
        age_y >= 60 ~ "elderly"
      ),
      age_group = factor(age_group, levels = c("early childhood", "middle childhood", "adolescence", "young", "adult", "elderly"))
    )
}
G1_metadata_processed <- process_metadata(G1_metadata) %>% mutate(Cohort = "G1")
G2_metadata_processed <- process_metadata(G2_metadata) %>% mutate(Cohort = "G2")
combined_metadata <- bind_rows(G1_metadata_processed, G2_metadata_processed)

# ---- Merge abundance with metadata ----
full_data <- combined_abundance %>%
  left_join(combined_metadata, by = c("spid", "Cohort")) %>%
  filter(!is.na(age_group))

# ---- Define top 5 phyla and colour scheme ----
phylum_abundance <- full_data %>%
  group_by(Phylum) %>%
  summarise(Mean_Abundance = mean(Abundance, na.rm = TRUE)) %>%
  arrange(desc(Mean_Abundance))
top_phyla <- phylum_abundance$Phylum[1:5]
dominant_phylum <- top_phyla[1]
phylum_colors <- c(
  setNames("#AAD1F0", dominant_phylum),
  setNames("#F9D076", setdiff(top_phyla, dominant_phylum)[1]),
  setNames("#E8DDB5", setdiff(top_phyla, dominant_phylum)[2]),
  setNames("#8BD3C7", setdiff(top_phyla, dominant_phylum)[3]),
  setNames("#99C3A7", setdiff(top_phyla, dominant_phylum)[4]),
  "Others" = "#ECECEC"
)

# ---- Group non-top-5 as "Others" ----
processed_data <- full_data %>%
  mutate(Phylum_Grouped = ifelse(Phylum %in% top_phyla, Phylum, "Others"))

# ---- Pie charts (faceted by cohort and age_group) ----
plot_data <- processed_data %>%
  group_by(Cohort, age_group, Phylum_Grouped) %>%
  summarise(Mean_Abundance = mean(Abundance, na.rm = TRUE), .groups = "drop") %>%
  group_by(Cohort, age_group) %>%
  mutate(Norm_Abundance = Mean_Abundance / sum(Mean_Abundance) * 100) %>%
  ungroup()

ggplot(plot_data, aes(x = 1, y = Norm_Abundance, fill = Phylum_Grouped)) +
  geom_bar(stat = "identity", width = 0.5) +
  facet_grid(Cohort ~ age_group) +
  coord_polar("y", start = 0) +
  theme_void() +
  theme(legend.title = element_blank(), legend.position = "bottom",
        legend.text = element_text(size = 10),
        strip.text = element_text(size = 12, face = "bold"),
        plot.title = element_text(hjust = 0.5, size = 16, face = "bold")) +
  scale_fill_manual(values = phylum_colors)

# ---- Line plots with error bars (sample-level normalisation) ----
sample_level_norm <- processed_data %>%
  group_by(spid, Cohort) %>%
  mutate(Norm_Abundance_Sample = Abundance / sum(Abundance) * 100) %>%
  ungroup()

top5_data_with_sd <- sample_level_norm %>%
  filter(Phylum_Grouped != "Others") %>%
  group_by(Phylum_Grouped, Cohort, age_group) %>%
  summarise(
    Mean_Abundance = mean(Norm_Abundance_Sample, na.rm = TRUE),
    SD_Abundance = sd(Norm_Abundance_Sample, na.rm = TRUE),
    .groups = "drop"
  ) %>%
  mutate(Cohort = factor(Cohort, levels = c("G1", "G2")),
         age_group = factor(age_group, levels = c("early childhood", "middle childhood", "adolescence", "young", "adult", "elderly")))

# Helper colour functions (preserve saturation)
adjust_color_hsv <- function(color, sat_factor = 1.5, v_factor = 1.0) {
  col_hsv <- rgb2hsv(col2rgb(color))
  col_hsv["s", ] <- pmin(col_hsv["s", ] * sat_factor, 1)
  col_hsv["v", ] <- pmin(col_hsv["v", ] * v_factor, 1)
  return(hsv(h = col_hsv["h", ], s = col_hsv["s", ], v = col_hsv["v", ]))
}
darken_color <- function(color, dark_factor = 0.8, sat_factor = 2) {
  adjust_color_hsv(color, sat_factor = sat_factor, v_factor = dark_factor)
}
lighten_color <- function(color, light_factor = 1.1, sat_factor = 1.5) {
  adjust_color_hsv(color, sat_factor = sat_factor, v_factor = light_factor)
}

# Generate individual plots
plot_list <- lapply(top_phyla, function(phylum) {
  base_color <- phylum_colors[phylum]
  dark_color <- darken_color(base_color)
  light_color <- lighten_color(base_color)
  phylum_data <- top5_data_with_sd %>% filter(Phylum_Grouped == phylum)
  
  ggplot(phylum_data, aes(x = age_group, y = Mean_Abundance, group = Cohort)) +
    geom_line(aes(linetype = Cohort, color = Cohort), linewidth = 0.8) +
    geom_point(aes(shape = Cohort, color = Cohort), size = 1.5) +
    geom_errorbar(aes(ymin = Mean_Abundance - SD_Abundance,
                      ymax = Mean_Abundance + SD_Abundance,
                      color = Cohort),
                  width = 0.2, linewidth = 0.65) +
    scale_color_manual(values = c("G1" = dark_color, "G2" = light_color)) +
    scale_linetype_manual(values = c("G1" = "solid", "G2" = "dashed")) +
    scale_shape_manual(values = c("G1" = 16, "G2" = 18)) +
    labs(title = phylum, x = "", y = "Relative Abundance (%)") +
    theme_minimal(base_size = 14) +
    theme(
      plot.title = element_text(hjust = 0.5, face = "bold", size = 16),
      axis.title = element_text(face = "bold"),
      axis.text.x = element_text(angle = 45, hjust = 1),
      legend.position = "bottom",
      legend.title = element_blank(),
      panel.grid.major = element_blank(),
      panel.grid.minor = element_blank(),
      axis.line = element_line(color = "black", linewidth = 0.8),
      axis.ticks = element_line(color = "black", linewidth = 0.6),
      axis.ticks.length = unit(0.2, "cm"),
      panel.background = element_rect(fill = "white", color = NA),
      plot.background = element_rect(fill = "white", color = NA)
    ) +
    ylim(0, max(phylum_data$Mean_Abundance + phylum_data$SD_Abundance) * 1.1)
})

grid.arrange(grobs = plot_list, nrow = 2, ncol = 3)

