# ============================================================================
# Script: EFig3ab_Genus level
# ============================================================================
rm(list=ls())
library(dplyr)
library(ggplot2)
library(RColorBrewer)
library(ggpubr)
library(patchwork)
library(scales)
library(tidyr)
library(openxlsx)

# ---- Data loading (G1 and G2 cohorts) ----
dis_s <- read.csv("G1_filtered_species.csv", row.names = 1, header = TRUE)
rep_s <- read.csv("G2_filtered_species.csv", row.names = 1, header = TRUE)

# ---- Helper function: process genus data ----
process_genus_prevalence <- function(data) {
  required_cols <- c("Kingdom", "Phylum", "Class", "Order", "Family", "Genus", "Species")
  missing_cols <- setdiff(required_cols, colnames(data))
  if (length(missing_cols) > 0) {
    stop("Missing annotation columns: ", paste(missing_cols, collapse = ", "))
  }
  
  species_position <- match("Species", colnames(data))
  if (is.na(species_position) || species_position >= ncol(data)) {
    stop("Unable to identify sample abundance columns after Species.")
  }
  sample_cols <- colnames(data)[seq.int(species_position + 1, ncol(data))]
  
  numeric_check <- vapply(data[, sample_cols, drop = FALSE], is.numeric, logical(1))
  if (!all(numeric_check)) {
    stop("The following sample columns are not numeric: ",
         paste(sample_cols[!numeric_check], collapse = ", "))
  }
  
  abundance_matrix <- as.matrix(data[, sample_cols, drop = FALSE])
  if (anyNA(abundance_matrix)) {
    stop("Abundance matrix contains NA values. NA values are not automatically replaced by zero.")
  }
  if (any(!is.finite(abundance_matrix))) stop("Abundance matrix contains non-finite values.")
  if (any(abundance_matrix < 0)) stop("Abundance matrix contains negative values.")
  
  genus_data <- data %>%
    select(Genus, all_of(sample_cols)) %>%
    mutate(Genus = as.character(Genus)) %>%
    filter(!is.na(Genus), trimws(Genus) != "") %>%
    group_by(Genus) %>%
    summarise(across(all_of(sample_cols), ~ sum(.x)), .groups = "drop")
  
  genus_abundance_matrix <- as.matrix(genus_data[, sample_cols, drop = FALSE])
  data.frame(
    Genus = genus_data$Genus,
    Prevalence = rowMeans(genus_abundance_matrix > 0),
    stringsAsFactors = FALSE
  )
}

# ---- Genus-level summary across prevalence gradients ----
g1_genus_prevalence <- process_genus_prevalence(dis_s)
g2_genus_prevalence <- process_genus_prevalence(rep_s)
pct_vector <- seq(0.1, 1, by = 0.1)

result_summary <- data.frame(
  Percentage = paste0(pct_vector * 100, "%"),
  G1_Count = integer(length(pct_vector)),
  G2_Count = integer(length(pct_vector)),
  Intersection_Count = integer(length(pct_vector)),
  Order = 1:length(pct_vector),
  stringsAsFactors = FALSE
)

for (i in seq_along(pct_vector)) {
  current_threshold <- pct_vector[i]
  dis_taxa <- g1_genus_prevalence %>% filter(Prevalence >= current_threshold) %>% pull(Genus)
  rep_taxa <- g2_genus_prevalence %>% filter(Prevalence >= current_threshold) %>% pull(Genus)
  genus_intersection <- intersect(dis_taxa, rep_taxa)
  
  result_summary$G1_Count[i] <- length(dis_taxa)
  result_summary$G2_Count[i] <- length(rep_taxa)
  result_summary$Intersection_Count[i] <- length(genus_intersection)
}
# ---- Genus-level Spearman correlation (100% prevalence) ----
process_genus_data <- function(data, pct) {
  annot <- data[, 1:7, drop = FALSE]
  abund <- data[, 8:ncol(data), drop = FALSE]
  
  genus_data <- cbind(annot, abund) %>%
    group_by(Genus) %>%
    summarise(across(all_of(colnames(abund)), ~ sum(., na.rm = TRUE)), .groups = "drop")
  
  total_genus_count <- nrow(genus_data)
  genus_data$total_abundance <- rowSums(genus_data[, colnames(abund)], na.rm = TRUE)
  genus_sorted <- genus_data[order(genus_data$total_abundance, decreasing = TRUE), ]
  
  top_n <- min(ceiling(total_genus_count * pct), total_genus_count)
  top_genera_names <- as.character(genus_sorted$Genus[1:top_n])
  
  list(
    total_genus_count = total_genus_count,
    top_genera_count = length(top_genera_names),
    top_genera_names = top_genera_names,
    full_sorted_genus = genus_sorted
  )
}
dis_100 <- process_genus_data(dis_s, 1)
rep_100 <- process_genus_data(rep_s, 1)
intersect_genera <- intersect(dis_100$full_sorted_genus$Genus, rep_100$full_sorted_genus$Genus)
dis_sample_count <- ncol(dis_s) - 7
rep_sample_count <- ncol(rep_s) - 7

dis_intersect <- dis_100$full_sorted_genus %>%
  filter(Genus %in% intersect_genera) %>%
  select(Genus, total_abundance_dis = total_abundance) %>%
  mutate(avg_abundance_dis = total_abundance_dis / dis_sample_count)

rep_intersect <- rep_100$full_sorted_genus %>%
  filter(Genus %in% intersect_genera) %>%
  select(Genus, total_abundance_rep = total_abundance) %>%
  mutate(avg_abundance_rep = total_abundance_rep / rep_sample_count)

combined_data <- inner_join(
  dis_intersect %>% select(Genus, avg_abundance_dis, total_abundance_dis),
  rep_intersect %>% select(Genus, avg_abundance_rep, total_abundance_rep),
  by = "Genus"
)

cor_test_result_avg <- cor.test(
  combined_data$avg_abundance_dis,
  combined_data$avg_abundance_rep,
  method = "spearman",
  exact = FALSE
)

# ---- Scatter plot (genus) ----
scatter_plot_avg <- ggplot(combined_data,aes(x = avg_abundance_dis, y = avg_abundance_rep)) +
  geom_point(alpha = 1, color = "#A6D1F7", size = 2) +
  geom_smooth(method = "lm", se = TRUE, color = "black", linetype = "solid", linewidth = 0.8) +
  labs(
    x = "Mean Abundance (G1, log10)",
    y = "Mean Abundance (G2, log10)"
  ) +
  scale_x_log10(labels = scales::comma) +
  scale_y_log10(labels = scales::comma) +
  theme_bw(base_size = 12) +
  theme(
    plot.title = element_blank(),
    axis.title = element_text(face = "bold"),
    panel.grid.minor = element_blank(),
    panel.grid.major = element_blank()
  ) +
  annotate(
    "text",
    x = quantile(combined_data$avg_abundance_dis, 0.7),
    y = quantile(combined_data$avg_abundance_rep, 0.2),
    label = paste0(
      "Spearman's ρ = ", round(as.numeric(cor_test_result_avg$estimate), 4),
      "\n",
      "p = ", format(cor_test_result_avg$p.value, scientific = TRUE, digits = 3)
    ),
    size = 5, color = "black", fontface = "bold", hjust = 0
  )
print(scatter_plot_avg)
# ---- Dual-axis bar-line plot (genus) ----
plot_data2 <- result_summary %>%
  mutate(
    Percentage = factor(Percentage, levels = unique(Percentage)),
    Order = 1:n(),
    Intersection_Percentage = ifelse(
      G1_Count > 0,
      Intersection_Count / G1_Count * 100,
      NA_real_
    )
  )
bar_data <- plot_data2 %>%
  select(Percentage, Order, G1_Count, G2_Count) %>%
  pivot_longer(
    cols = c(G1_Count, G2_Count),
    names_to = "Cohort",
    values_to = "Genus_Count"
  ) %>%
  mutate(
    Cohort = case_when(
      Cohort == "G1_Count" ~ "G1 Cohort",
      Cohort == "G2_Count" ~ "G2 Cohort"
    ),
    Cohort = factor(Cohort, levels = c("G1 Cohort", "G2 Cohort"))
  )

bar_colors <- c("G1 Cohort" = "#A6D1F7", "G2 Cohort" = "#A8E0C9")

p_main <- ggplot() +
  geom_bar(
    data = bar_data,
    aes(x = Percentage, y = Genus_Count, fill = Cohort),
    stat = "identity",
    position = position_dodge(width = 0.8),
    width = 0.7,
    alpha = 1
  ) +
  scale_fill_manual(values = bar_colors) +
  labs(x = "Prevalence", y = "Count (Genus-Level)", fill = "Cohort") +
  theme_bw(base_size = 12) +
  theme(
    axis.title = element_text(face = "bold"),
    axis.text.x = element_text(angle = 45, hjust = 1, size = 10),
    axis.text.y = element_text(size = 9),
    legend.title = element_text(face = "bold", size = 11),
    legend.text = element_text(size = 10),
    legend.position = "top",
    panel.grid.major.x = element_blank(),
    panel.grid.minor = element_blank(),
    plot.margin = margin(10, 10, 15, 10)
  ) +
  scale_y_continuous(expand = expansion(mult = c(0, 0.1)))

max_bar <- max(plot_data2$G1_Count, plot_data2$G2_Count)
max_line <- max(plot_data2$Intersection_Percentage, na.rm = TRUE)
scaling_factor <- max_bar / max_line

p_final <- p_main +
  geom_line(
    data = plot_data2,
    aes(x = Percentage, y = Intersection_Percentage * scaling_factor, group = 1),
    color = "#e74c3c", linewidth = 1.2, alpha = 0.8
  ) +
  geom_point(
    data = plot_data2,
    aes(x = Percentage, y = Intersection_Percentage * scaling_factor),
    color = "#e74c3c", size = 2.6, shape = 19
  ) +
  geom_text(
    data = plot_data2,
    aes(x = Percentage, y = Intersection_Percentage * scaling_factor,
        label = paste0(round(Intersection_Percentage, 1), "%")),
    color = "#e74c3c", size = 3.5, vjust = -1, fontface = "bold"
  ) +
  scale_y_continuous(
    name = "Count (Genus-level)",
    sec.axis = sec_axis(~ . / scaling_factor, name = "Percentage (%)", breaks = seq(0, 100, by = 20)),
    expand = expansion(mult = c(0, 0.1))
  ) +
  theme(
    axis.title.y.right = element_text(color = "black", face = "bold"),
    axis.text.y.right = element_text(color = "black"),
    axis.line.y.right = element_line(color = "black"),
    axis.ticks.y.right = element_line(color = "black"),
    panel.grid = element_blank()
  )

combined_plot <- p_final + scatter_plot_avg +
  plot_layout(ncol = 2, widths = c(2, 1))
print(combined_plot)
