# ============================================================================
# Script: Heatmap cluster 
# ============================================================================
plot_cluster_trajectory <- function(sp_list, cluster_name) {
  nt_mean_z <- rowMeans(as.matrix(healthy_agg_z[, sp_list, drop = FALSE]), na.rm = TRUE)
  asd_mean_z <- rowMeans(as.matrix(asd_agg_z[, sp_list, drop = FALSE]), na.rm = TRUE)
  delta_z <- asd_mean_z - nt_mean_z
  
  midpoints <- seq_along(ordered_bins)
  
  df_lines <- data.frame(
    x = rep(midpoints, 2),
    Abundance_Z = c(nt_mean_z, asd_mean_z),
    Group = rep(c("NT", "ASD"), each = length(midpoints))
  )
  
  df_bars <- data.frame(
    x = midpoints,
    Delta_Z = delta_z
  )
  
  max_z <- max(abs(df_lines$Abundance_Z), na.rm = TRUE)
  max_delta <- max(abs(df_bars$Delta_Z), na.rm = TRUE)
  coeff <- max_z / ifelse(max_delta == 0, 1, max_delta)
  y_limit <- max_z * 1.2
  
  p <- ggplot() +
    geom_col(data = df_bars, aes(x = x, y = Delta_Z * coeff),
             fill = "grey60", alpha = 0.6, width = 0.6) +
    geom_line(data = df_lines, aes(x = x, y = Abundance_Z, color = Group),
              linewidth = 1, linetype = "solid") +
    geom_point(data = df_lines, aes(x = x, y = Abundance_Z, color = Group),
               size = 2.5, shape = 16) +
    geom_hline(yintercept = 0, linetype = "dashed", color = "black", linewidth = 0.6) +
    scale_x_continuous(breaks = midpoints, labels = ordered_bins) +
    scale_y_continuous(
      name = "Mean abundance (Z-score)",
      limits = c(-y_limit, y_limit),
      sec.axis = sec_axis(~ . / coeff, name = expression(bold(Delta * " Z-score (ASD - NT)")))
    ) +
    scale_color_manual(values = c("ASD" = "#df96af", "NT" = "#94c2e5")) +
    theme_bw() +
    theme(
      axis.text.x = element_text(angle = 45, hjust = 1, size = 9),
      axis.title.y.left = element_text(face = "bold", size = 11),
      axis.title.y.right = element_text(face = "bold", size = 11),
      panel.grid.minor = element_blank(),
      axis.title.x = element_blank(),
      plot.title = element_text(hjust = 0.5, size = 12, face = "bold")
    ) +
    labs(title = cluster_name, subtitle = NULL, color = "Group")
  return(p)
}

p1 <- plot_cluster_trajectory(cluster1_sp, "Cluster 1")
p2 <- plot_cluster_trajectory(cluster2_sp, "Cluster 2")
print(p1)
print(p2)
