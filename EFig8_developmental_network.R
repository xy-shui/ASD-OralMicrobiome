# ============================================================================
# Script: developmental_network
# ============================================================================
library(igraph)
library(dplyr)
library(tidyr)
library(ggplot2)
library(patchwork)

# ---- Define age bins and paths ----
bins_0_6 <- paste0("Age_", seq(0, 5.5, by = 0.5), "-", seq(0.5, 6, by = 0.5), "y")
bins_6_18 <- c("Age_6-8y", "Age_8-10y", "Age_10-12y", "Age_12-14y", "Age_14-16y", "Age_16-18y")
age_levels <- c(bins_0_6, bins_6_18)
groups <- c("NT", "ASD")

# ---- Function to compute topology for one group-age bin ----
calc_topology <- function(group, age_bin) {
  prefix <- paste0(group, "_", age_bin)
  node_file <- paste0(base_dir, group, "/", prefix, "_network.node_list.csv")
  edge_file <- paste0(base_dir, group, "/", prefix, "_network.edge_list.csv")
  
  empty_res <- data.frame(
    Group = group, AgeBin = age_bin, Number_of_edges = 0,
    Number_of_positive_edges = 0, Number_of_negative_edges = 0,
    Number_of_vertices = 0, Average_degree = 0, Average_path_length = 0,
    Clustering_coefficient = 0, Centralization_degree = 0,
    Modularity = 0, Number_of_modules = 0
  )
  
  if (!file.exists(node_file) || !file.exists(edge_file)) {
    cat(sprintf("Missing files for %s %s, returning zeros.\n", group, age_bin))
    return(empty_res)
  }
  
  nodes <- tryCatch(read.csv(node_file), error = function(e) NULL)
  edges <- tryCatch(read.csv(edge_file), error = function(e) NULL)
  if (is.null(nodes) || is.null(edges) || nrow(nodes) == 0 || nrow(edges) == 0) return(empty_res)
  
  g <- graph_from_data_frame(edges, directed = FALSE, vertices = nodes)
  if (vcount(g) == 0 || ecount(g) == 0) return(empty_res)
  
  cor_vals <- if ("sparcc" %in% edge_attr_names(g)) {
    E(g)$sparcc
  } else if ("cor" %in% edge_attr_names(g)) {
    E(g)$cor
  } else {
    E(g)$weight
  }
  
  set.seed(123)
  comm <- cluster_fast_greedy(g, weights = NA)
  membership_vec <- membership(comm)
  
  avg_path <- tryCatch(
    mean_distance(g, directed = FALSE, weights = NA, unconnected = TRUE),
    error = function(e) NA_real_
  )
  clustering <- tryCatch(transitivity(g, type = "average"), error = function(e) NA_real_)
  centralization <- tryCatch(
    centr_degree(g, mode = "all", loops = FALSE, normalized = TRUE)$centralization,
    error = function(e) NA_real_
  )
  modularity_value <- tryCatch(
    modularity(g, membership_vec, weights = NA),
    error = function(e) NA_real_
  )
  n_modules <- length(unique(membership_vec))
  
  res <- data.frame(
    Group = group, AgeBin = age_bin, Number_of_edges = ecount(g),
    Number_of_positive_edges = sum(cor_vals > 0, na.rm = TRUE),
    Number_of_negative_edges = sum(cor_vals < 0, na.rm = TRUE),
    Number_of_vertices = vcount(g), Average_degree = mean(degree(g, mode = "all")),
    Average_path_length = avg_path, Clustering_coefficient = clustering,
    Centralization_degree = centralization, Modularity = modularity_value,
    Number_of_modules = n_modules
  )
  
  numeric_cols <- vapply(res, is.numeric, logical(1))
  res[numeric_cols] <- lapply(res[numeric_cols], function(x) {
    x[!is.finite(x)] <- NA_real_
    x
  })
  return(res)
}

# ---- Compute for all 36 combinations ----
all_results_list <- list()
for (grp in groups) {
  for (age in age_levels) {
    all_results_list[[paste0(grp, "_", age)]] <- calc_topology(grp, age)
  }
}
topo_results_full <- bind_rows(all_results_list)
topo_results_full$AgeBin <- factor(topo_results_full$AgeBin, levels = age_levels)
topo_results_full$Group <- factor(topo_results_full$Group, levels = c("NT", "ASD"))

# ---- Reshape for plotting ----
plot_data <- topo_results_full %>%
  pivot_longer(
    cols = Number_of_edges:Number_of_modules,
    names_to = "Metric",
    values_to = "Value"
  )
plot_data$Metric <- gsub("_", " ", plot_data$Metric)

target_metrics <- c(
  "Average degree",
  "Centralization degree",
  "Number of vertices",
  "Number of edges",
  "Number of negative edges",
  "Number of positive edges",
  "Clustering coefficient",
  "Average path length",
  "Number of modules"
)

plot_data_clean <- plot_data %>%
  filter(Metric %in% target_metrics) %>%
  mutate(Metric = factor(Metric, levels = target_metrics))

age_mapping <- data.frame(AgeBin = age_levels, x_index = 1:length(age_levels))
plot_data_clean <- plot_data_clean %>% left_join(age_mapping, by = "AgeBin")

plot_data_clean <- plot_data_clean %>% filter(x_index > 3)

# ---- Re-index age bins for plotting ----
age_levels_plot <- age_levels[4:length(age_levels)]
age_mapping_plot <- data.frame(AgeBin = age_levels_plot, x_index = 1:length(age_levels_plot))
plot_data_clean <- plot_data_clean %>%
  select(-x_index) %>%
  left_join(age_mapping_plot, by = "AgeBin")

# ---- Generate 9 plots and combine ----
plot_list <- list()
for (m in target_metrics) {
  tmp_data <- plot_data_clean %>% filter(Metric == m)
  
  p <- ggplot(tmp_data, aes(x = x_index, y = Value, color = Group, group = Group)) +
    geom_line(linewidth = 1) +
    geom_point(size = 1.8, shape = 21, fill = "white", stroke = 1.5) +
    scale_color_manual(values = c("NT" = "#5499c7", "ASD" = "#d787a3")) +
    scale_x_continuous(breaks = age_mapping_plot$x_index, labels = age_mapping_plot$AgeBin) +
    theme_classic() +
    labs(title = NULL, x = NULL, y = m) +
    theme(
      axis.title.y = element_text(size = 11, face = "bold"),
      axis.text.x = element_text(angle = 45, hjust = 1, vjust = 1, size = 9),
      axis.text.y = element_text(size = 9),
      legend.position = "none"
    )
  plot_list[[m]] <- p
}

final_plot <- wrap_plots(plot_list, ncol = 3) +
  plot_layout(guides = "collect") &
  theme(legend.position = "top", legend.title = element_blank())

print(final_plot)