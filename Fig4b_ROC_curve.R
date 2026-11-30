# ============================================================================
# Script: ROC curves for 100 repeated Random Forest ASD classifiers
# ============================================================================
library(dplyr)
library(tidyr)
library(ggplot2)

roc_interp <- read.csv("ROC_interpolated_100_repeats.csv", stringsAsFactors = FALSE)
roc_raw    <- read.csv("ROC_coordinates_raw_100_repeats.csv", stringsAsFactors = FALSE)
auc_results <- read.csv("AUC_results_100_repeats.csv", stringsAsFactors = FALSE)

model_map <- c("Covariates" = "Baseline", "33 species" = "Microbial", "Combined"   = "Combined")

roc_interp$Model <- model_map[roc_interp$Model]
roc_raw$Model    <- model_map[roc_raw$Model]

model_order <- c("Baseline", "Microbial", "Combined")

roc_interp$Model <- factor(roc_interp$Model, levels = model_order)
roc_raw$Model    <- factor(roc_raw$Model,    levels = model_order)

# ---- AUC summary across repeats ----
auc_long <- auc_results %>%
  transmute(
    repeat_id  = dataset_id,
    Baseline   = covariates_pooled_CV_AUC,
    Microbial  = species33_pooled_CV_AUC,
    Combined   = combined_pooled_CV_AUC
  ) %>%
  pivot_longer(
    cols      = -repeat_id,
    names_to  = "Model",
    values_to = "AUC"
  ) %>%
  mutate(Model = factor(Model, levels = model_order))

auc_summary <- auc_long %>%
  group_by(Model) %>%
  summarise(
    mean_AUC   = mean(AUC,   na.rm = TRUE),
    median_AUC = median(AUC, na.rm = TRUE),
    sd_AUC     = sd(AUC,     na.rm = TRUE),
    CI95_lower = quantile(AUC, 0.025, na.rm = TRUE),
    CI95_upper = quantile(AUC, 0.975, na.rm = TRUE),
    .groups    = "drop"
  )

# ---- Legend labels: mean AUC with 95% CI ----
legend_labels <- auc_summary %>%
  mutate(
    label = paste0(
      Model,
      ": mean AUC = ", sprintf("%.3f", mean_AUC),
      " (95% CI ",
      sprintf("%.3f", CI95_lower),
      "\u2013",
      sprintf("%.3f", CI95_upper),
      ")"
    )
  )

legend_vector <- setNames(legend_labels$label, as.character(legend_labels$Model))

# ---- Model colors ----
model_colors <- c(
  "Baseline"  = "#a9ceea",
  "Microbial" = "#f5da79",
  "Combined"  = "#eb9a9a"
)

# ---- Plot ----
p <- ggplot() +
  # Individual ROC curves across repeats (faint lines)
  geom_line(
    data = roc_raw,
    aes(x = FPR, y = TPR, group = interaction(Model, dataset_id), color = Model),
    linewidth = 0.35,alpha     = 0.08) +
  # Chance diagonal
  geom_abline(
    slope = 1,intercept = 0,linetype  = "dashed",linewidth = 0.6,color = "grey50") +
  geom_ribbon(
    data = roc_mean,
    aes(x = FPR, ymin = TPR_lower, ymax = TPR_upper, fill = Model),
    alpha = 0.10,color = NA) +
  # Mean ROC curves
  geom_line(
    data = roc_mean,
    aes(x = FPR, y = TPR_mean, color = Model),
    linewidth = 1.4
  ) +
  scale_color_manual(values = model_colors, labels = legend_vector) +
  scale_fill_manual(values = model_colors, guide = "none") +
  scale_x_continuous(
    limits = c(0, 1),
    breaks = seq(0, 1, 0.2),
    expand = c(0, 0)
  ) +
  scale_y_continuous(
    limits = c(0, 1),
    breaks = seq(0, 1, 0.2),
    expand = c(0, 0)
  ) +
  labs(
    x     = "1 \u2212 Specificity",
    y     = "Sensitivity",
    color = NULL
  ) +
  theme_classic(base_size = 14) +
  theme(
    axis.title       = element_text(size = 14, face = "bold"),
    axis.text        = element_text(size = 12, color = "black"),
    legend.position  = c(0.68, 0.23),
    legend.background = element_blank(),
    legend.key       = element_blank(),
    legend.text      = element_text(size = 10),
    panel.border     = element_rect(color = "black", fill = NA, linewidth = 0.7)
  )

print(p)