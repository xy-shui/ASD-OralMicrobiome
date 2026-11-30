# ============================================================================
# Script: Fig2cd_ageprediction
# ============================================================================
create_model_performance_plot <- function() {
  # ---- Prepare data ----
  df_training <- data.frame(True = y_train, Predicted = oof_xgb, Cohort = "Training")
  df_test <- data.frame(True = y_test, Predicted = rowMeans(preds_test_xgb, na.rm = TRUE), Cohort = "Test")
  df_asd <- data.frame(True = y_asd, Predicted = asd_preds_xgb_final, Cohort = "ASD")
  
  # ---- Performance metrics ----
  calculate_metrics <- function(true_vals, pred_vals) {
    valid <- complete.cases(true_vals, pred_vals)
    true_vals <- true_vals[valid]
    pred_vals <- pred_vals[valid]
    r2 <- 1 - sum((true - pred)^2) /
      sum((true - mean(true))^2)
    mae <- mean(abs(true_vals - pred_vals))
    rmse <- sqrt(mean((true_vals - pred_vals)^2))
    return(data.frame(R2 = r2, MAE = mae, RMSE = rmse))
  }
  metrics_training <- calculate_metrics(y_train, oof_xgb)
  metrics_test <- calculate_metrics(y_test, rowMeans(preds_test_xgb, na.rm = TRUE))
  metrics_asd <- calculate_metrics(y_asd, asd_preds_xgb_final)
  
  # ---- Common axis limits ----
  all_values <- c(df_training$True, df_training$Predicted, df_test$True, df_test$Predicted,
                  df_asd$True, df_asd$Predicted)
  all_values <- all_values[is.finite(all_values)]
  max_age <- max(all_values, na.rm = TRUE)
  x_limits <- c(0, max_age)
  y_limits <- c(0, max_age)
  
  # ---- Colours ----
  point_colors <- c("Training" = "#bad8ee", 
                    "Test"      = "#1F78B4", 
                    "ASD"       = "#f2d8e1")  
  
  line_colors <- c("Training" = "#5FA2CE",
                   "Test"     = "#0C4B75",   
                   "ASD"      = "#d787a3")   
  
  # ---- HC panel (Training + Test) ----
  hc_data <- rbind(df_training, df_test)
  hc_data$Cohort <- factor(hc_data$Cohort, levels = c("Training", "Test"))
  
  p_hc <- ggplot(hc_data, aes(x = True, y = Predicted, color = Cohort)) +
    geom_point(alpha = 0.35, shape = 16, size = 1.2) +
    geom_smooth(data = subset(hc_data, Cohort == "Training"), method = "lm", formula = y ~ x,
                se = TRUE, level = 0.90, color = line_colors["Training"],
                fill = line_colors["Training"], linewidth = 0.7, alpha = 0.20) +
    geom_smooth(data = subset(hc_data, Cohort == "Test"), method = "lm", formula = y ~ x,
                se = TRUE, level = 0.90, color = line_colors["Test"],
                fill = line_colors["Test"], linewidth = 0.8, alpha = 0.20) +
    scale_color_manual(values = point_colors[c("Training", "Test")],
                       breaks = c("Training", "Test")) +
    coord_cartesian(xlim = x_limits, ylim = y_limits) +
    scale_x_continuous(expand = c(0, 0)) +
    scale_y_continuous(expand = c(0, 0)) +
    labs(x = "Chronological Age (year)", y = "Predicted Age (year)", color = NULL) +
    theme_classic() +
    theme(
      legend.position = "top",
      legend.direction = "horizontal",
      legend.justification = "center",
      legend.text = element_text(size = 11),
      legend.key.width = unit(1.2, "cm"),
      axis.title = element_text(size = 14, face = "bold"),
      axis.text = element_text(size = 12, color = "black"),
      axis.line = element_line(color = "black", linewidth = 0.6),
      panel.grid.major = element_blank(),
      panel.grid.minor = element_blank(),
      panel.border = element_blank(),
      plot.margin = margin(10, 10, 10, 10)
    )
  
  # HC annotations
  training_label <- paste0("Training\nR² = ", sprintf("%.3f", metrics_training$R2),
                           "\nMAE = ", sprintf("%.3f", metrics_training$MAE),
                           "\nRMSE = ", sprintf("%.3f", metrics_training$RMSE))
  test_label <- paste0("Test\nR² = ", sprintf("%.3f", metrics_test$R2),
                       "\nMAE = ", sprintf("%.3f", metrics_test$MAE),
                       "\nRMSE = ", sprintf("%.3f", metrics_test$RMSE))
  p_hc <- p_hc +
    annotate("text", x = max_age * 0.04, y = max_age * 0.96,
             label = training_label, hjust = 0, vjust = 1,
             size = 3.5, color = line_colors["Training"], fontface = "bold") +
    annotate("text", x = max_age * 0.04, y = max_age * 0.72,
             label = test_label, hjust = 0, vjust = 1,
             size = 3.5, color = line_colors["Test"], fontface = "bold")
  
  # ---- ASD panel ----
  p_asd <- ggplot(df_asd, aes(x = True, y = Predicted)) +
    geom_point(color = point_colors["ASD"], alpha = 0.35, shape = 16, size = 1.2) +
    geom_smooth(method = "lm", formula = y ~ x, se = TRUE, level = 0.90,
                color = line_colors["ASD"], fill = line_colors["ASD"],
                linewidth = 0.8, alpha = 0.20) +
    coord_cartesian(xlim = x_limits, ylim = y_limits) +
    scale_x_continuous(expand = c(0, 0)) +
    scale_y_continuous(expand = c(0, 0)) +
    labs(x = "Chronological Age (years)", y = "Predicted Age (years)") +
    theme_classic() +
    theme(
      axis.title = element_text(size = 14, face = "bold"),
      axis.text = element_text(size = 12, color = "black"),
      axis.line = element_line(color = "black", linewidth = 0.6),
      panel.grid.major = element_blank(),
      panel.grid.minor = element_blank(),
      panel.border = element_blank(),
      plot.margin = margin(10, 10, 10, 10)
    )
  
  asd_label <- paste0("ASD\nR² = ", sprintf("%.3f", metrics_asd$R2),
                      "\nMAE = ", sprintf("%.3f", metrics_asd$MAE),
                      "\nRMSE = ", sprintf("%.3f", metrics_asd$RMSE))
  p_asd <- p_asd + annotate("text", x = max_age * 0.04, y = max_age * 0.96,
                            label = asd_label, hjust = 0, vjust = 1,
                            size = 3.5, color = line_colors["ASD"], fontface = "bold")
  
  # ---- Combine panels ----
  combined_plot <- wrap_plots(p_hc, p_asd, ncol = 2)
  print(combined_plot)
  invisible(combined_plot)
}