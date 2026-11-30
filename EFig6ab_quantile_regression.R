# ============================================================================
# Script:  Quantile regression
# ============================================================================
library(quantreg)
library(ggplot2)
library(dplyr)
library(patchwork)
library(splines)

healthy_combined <- read.csv("NT_results_xgb.csv")
asd_results <- read.csv("ASD_results_xgb.csv")

# ---- Fit 10th-percentile quantile regression in NT ----
qr_model <- rq(Residual ~ bs(TrueAge, df = 3, Boundary.knots = c(0, 18)), data = healthy_combined, tau = 0.1)

# ---- Predict QR reference for ASD ----
asd_reference <- predict(qr_model, newdata = data.frame(TrueAge = asd_results$TrueAge))
asd_results <- asd_results %>% mutate(QR_Reference = asd_reference, QR_Distance = Residual - QR_Reference, QR_Delayed = Residual < QR_Reference)

# ---- Colors ----
colors <- list(
  healthy_above = "#BAD8EE", 
  healthy_below = "#78BBE6", 
  qr_curve = "#807694", 
  asd_above = "#F0C3D0", 
  asd_below = "#E06262", 
  reference_line = "#78909C")

# ---- Plotting ranges ----
x_range <- range(healthy_combined$TrueAge, asd_results$TrueAge, na.rm = TRUE)
y_range <- range(healthy_combined$Residual, asd_results$Residual, na.rm = TRUE)

# ---- Generate NT data with QR reference ----
healthy_combined_with_qr <- healthy_combined %>% mutate(QR_Reference = predict(qr_model, newdata = data.frame(TrueAge = TrueAge)))

# ---- Generate QR curve for plotting ----
qr_age_range <- seq(min(healthy_combined$TrueAge, na.rm = TRUE), max(healthy_combined$TrueAge, na.rm = TRUE), length.out = 1000)
qr_curve <- data.frame(TrueAge = qr_age_range, QR_10th = predict(qr_model, newdata = data.frame(TrueAge = qr_age_range)))

# ---- NT plot ----
p_nt <- ggplot() +
  geom_point(data = healthy_combined_with_qr, aes(x = TrueAge, y = Residual, color = (Residual >= QR_Reference), 
                                                  size = (Residual >= QR_Reference), alpha = (Residual >= QR_Reference)), shape = 16) +
  geom_line(data = qr_curve, aes(x = TrueAge, y = QR_10th), color = colors$qr_curve, linewidth = 0.8, linetype = "solid") +
  geom_hline(yintercept = 0, linetype = "dashed", color = colors$reference_line, linewidth = 0.6) +
  coord_cartesian(xlim = x_range, ylim = y_range) +
  labs(x = "Chronological age (year)", y = "Predict age - Chronological age") +
  scale_color_manual(values = c("FALSE" = colors$healthy_below, "TRUE" = colors$healthy_above)) +
  scale_size_manual(values = c("FALSE" = 0.8, "TRUE" = 0.8)) +
  scale_alpha_manual(values = c("FALSE" = 0.9, "TRUE" = 0.5), guide = "none") +
  theme_classic() +
  theme(axis.title = element_text(size = 11), axis.text = element_text(size = 9), panel.grid = element_blank(), legend.position = "bottom")

p_asd <- ggplot() +
  geom_line(data = qr_curve, aes(x = TrueAge, y = QR_10th), color = colors$qr_curve, linewidth = 0.8, linetype = "solid") +
  geom_hline(yintercept = 0, linetype = "dashed", color = colors$reference_line, linewidth = 0.6) +
  geom_point(data = asd_results, aes(x = TrueAge, y = Residual, color = !QR_Delayed, size = !QR_Delayed, alpha = !QR_Delayed), shape = 16) +
  coord_cartesian(xlim = x_range, ylim = y_range) +
  labs(x = "Chronological age (year)", y = "Predict age - Chronological age") +
  scale_color_manual(values = c("FALSE" = colors$asd_below, "TRUE" = colors$asd_above)) +
  scale_size_manual(values = c("FALSE" = 0.8, "TRUE" = 0.8)) +
  scale_alpha_manual(values = c("FALSE" = 0.7, "TRUE" = 0.3), guide = "none") +
  theme_classic() +
  theme(axis.title = element_text(size = 11), axis.text = element_text(size = 9), panel.grid = element_blank(), legend.position = "bottom")

# Combine panels
combined_plot <- p_nt + p_asd +
  plot_annotation(tag_levels = "a", tag_suffix = ")") &
  theme(plot.tag = element_text(size = 12, face = "bold"))
