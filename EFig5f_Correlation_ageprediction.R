# ============================================================================
# Script: EFig5f_Correlation_ageprediction
# ============================================================================
# ASD correlations
asd_corr <- cor.test(asd_results$TrueAge, asd_results$PredictedAge, method = "pearson")

format_p <- function(p_val) {
  if (is.na(p_val)) {
    return("NA")
  } else if (p_val < 1e-16) {
    return("<1e-16")
  } else if (p_val < 0.001) {
    return(sprintf("%.2e", p_val))
  } else {
    return(sprintf("%.4f", p_val))
  }
}
cat("Pearson r:", round(asd_corr$estimate, 3), "(p:", format_p(asd_corr$p.value), ")\n")

# NT results (training + test)
NT_train_results <- data.frame(
  SampleID = rownames(df_train),
  TrueAge = y_train,
  PredictedAge = oof_xgb,
  Cohort = "NT_Train"
)
NT_test_results <- data.frame(
  SampleID = rownames(df_test),
  TrueAge = y_test,
  PredictedAge = rowMeans(preds_test_xgb, na.rm = TRUE),
  Cohort = "NT_Test"
)
NT_results <- rbind(NT_train_results, NT_test_results)

# NT correlations
NT_corr <- cor.test(NT_results$TrueAge, NT_results$PredictedAge, method = "pearson")
NT_train_corr <- cor.test(NT_train_results$TrueAge, NT_train_results$PredictedAge, method = "pearson")
NT_test_corr <- cor.test(NT_test_results$TrueAge, NT_test_results$PredictedAge, method = "pearson")

# ---- Correlation plot: NT vs ASD ----
library(ggplot2)
library(ggnewscale)

asd_plot_data <- data.frame(
  TrueAge = asd_results$TrueAge,
  PredictedAge = asd_results$PredictedAge,
  Group = "ASD"
)
NT_plot_data <- data.frame(
  TrueAge = NT_results$TrueAge,
  PredictedAge = NT_results$PredictedAge,
  Group = "NT"
)
combined_results <- rbind(asd_plot_data, NT_plot_data)

global_max_age <- max(c(combined_results$TrueAge, combined_results$PredictedAge), na.rm = TRUE)
global_max_age_ceil <- ceiling(global_max_age)

p_combined <- ggplot(combined_results, aes(x = TrueAge, y = PredictedAge)) +
  geom_abline(slope = 1, intercept = 0, color = "black", linetype = "dashed") +
  geom_point(aes(color = Group, alpha = Group), shape = 16, size = 0.8) +
  scale_color_manual(values = c("NT" = "#bad8ee", "ASD" = "#f2d8e1")) +
  scale_alpha_manual(values = c("NT" = 0.4, "ASD" = 0.5)) +
  ggnewscale::new_scale_color() +
  geom_smooth(aes(color = Group), method = "lm", se = TRUE) +
  scale_color_manual(values = c("NT" = "#5499C7", "ASD" = "#d787a3")) +
  labs(
    x = "Chronological age (year)",
    y = "Predicted age (year)",
    title = "",
    subtitle = paste0(
      "ASD: r = ", round(asd_corr$estimate, 3), ", p = ", format_p(asd_corr$p.value),
      "    NT: r = ", round(NT_corr$estimate, 3), ", p = ", format_p(NT_corr$p.value)
    )
  ) +
  scale_x_continuous(limits = c(0, global_max_age_ceil), breaks = seq(0, global_max_age_ceil, by = 2)) +
  scale_y_continuous(limits = c(0, global_max_age_ceil), breaks = seq(0, global_max_age_ceil, by = 2)) +
  theme_bw() +
  theme(
    plot.title = element_text(hjust = 0.5, face = "bold"),
    plot.subtitle = element_text(hjust = 0.5),
    panel.grid = element_blank(),
    legend.position = "none"
  )

print(p_combined)

