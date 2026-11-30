# ============================================================================
# Script: SparCC_plot
# ============================================================================
library(SpiecEasi)
library(openxlsx)
library(dplyr)
library(igraph)
library(doParallel)
library(foreach)
library(doSNOW)

network_adj <- read.delim('network.adj.txt', row.names = 1, sep = '\t', check.names = FALSE)

g <- graph_from_adjacency_matrix(as.matrix(network_adj), mode = 'undirected',
                                 weighted = TRUE, diag = FALSE)

E(g)$sparcc <- E(g)$weight
E(g)$weight <- abs(E(g)$weight)
E(g)$cor <- ifelse(E(g)$sparcc > 0, 1, -1)

taxonomy <- read.csv("ASD_filtered_species.csv")
taxonomy <- taxonomy[, c(1:7)]
rownames(taxonomy) <- taxonomy$Species
taxonomy <- taxonomy[as.character(V(g)$name), ]

V(g)$phylum <- taxonomy$Phylum
V(g)$class <- taxonomy$Class
V(g)$order <- taxonomy$Order
V(g)$family <- taxonomy$Family
V(g)$genus <- taxonomy$Genus
V(g)$species <- taxonomy$Species

# Remove isolated nodes
g <- delete.vertices(g, names(degree(g)[degree(g) == 0]))

# ---- Export edge and node tables ----
edge <- data.frame(as_edgelist(g))
edge_list <- data.frame(
  source = edge[[1]],
  target = edge[[2]],
  weight = E(g)$weight,
  sparcc = E(g)$sparcc,
  cor = E(g)$cor,
  pval = pvals[cbind(edge[[1]], edge[[2]])],
  fdr = fdr_mat[cbind(edge[[1]], edge[[2]])]
)
write.table(edge_list, 'network.edge_list.txt', sep = '\t', row.names = FALSE, quote = FALSE)

node_list <- data.frame(
  id = V(g)$name,
  label = V(g)$name,
  degree = degree(g),
  phylum = V(g)$phylum,
  class = V(g)$class,
  order = V(g)$order,
  family = V(g)$family,
  genus = V(g)$genus,
  species = V(g)$species
)
write.table(node_list, 'network.node_list.txt', sep = '\t', row.names = FALSE, quote = FALSE)


# Network layouts and visual attributes were adjusted in Cytoscape.
# Node colors represent phylum-level taxonomy, and node sizes are proportional to node degree.
# Positive and negative associations are represented by red and green edges.

for (group_name in groups) {
  edge_file <- file.path(base_dir,group_name,"network.edge_list.csv")
  node_file <- file.path(base_dir,group_name,"network.node_list.csv")
  
  if (!file.exists(edge_file)) stop("Edge file not found: ", edge_file)
  if (!file.exists(node_file)) stop("Node file not found: ", node_file)
  
  edges <- read.csv(edge_file,check.names = FALSE,stringsAsFactors = FALSE)
  nodes <- read.csv(node_file,check.names = FALSE,stringsAsFactors = FALSE)
  
  required_edge_cols <- c("source","target","weight","sparcc")
  required_node_cols <- c("id", "genus","phylum")
  
  if (!all(required_edge_cols %in% colnames(edges))) stop(group_name, ": missing required edge columns.")
  if (!all(required_node_cols %in% colnames(nodes))) stop(group_name, ": missing required node columns.")
  
  if (nrow(edges) == 0) stop(group_name, ": edge list is empty.")
  if (nrow(nodes) == 0) stop(group_name, ": node list is empty.")
  
  if (anyNA(edges[, required_edge_cols])) stop(group_name, ": missing values in edge list.")
  if (anyDuplicated(nodes$id) > 0) stop(group_name, ": duplicated node IDs detected.")
  
  if (!isTRUE(all.equal(as.numeric(edges$weight),abs(as.numeric(edges$sparcc)),tolerance = 1e-8))) {
    stop(group_name, ": edge weights do not match absolute SparCC values.")
  }
  
  g_net <- graph_from_data_frame(edges[, c("source", "target", "weight", "sparcc")],directed = FALSE)
  
  if (!is_simple(g_net)) stop(group_name, ": duplicated edges or self-loops detected.")
  if (!setequal(V(g_net)$name,as.character(nodes$id))) stop(group_name, ": node IDs do not match edge-list vertices.")
  
  n_nodes <- vcount(g_net)
  n_edges <- ecount(g_net)
  n_positive <- sum(E(g_net)$sparcc > 0)
  n_negative <- sum(E(g_net)$sparcc < 0)
  deg <- degree(g_net,loops = FALSE)
  avg_degree <- mean(deg)
  total_degree <- sum(deg)
  
  if (total_degree != 2 * n_edges) stop(group_name, ": total degree does not equal 2 × edges.")
  if (n_positive + n_negative != n_edges) stop(group_name, ": positive and negative edge counts do not match.")
  
  clustering <- transitivity(g_net,type = "average")
  if (!is.finite(clustering)) clustering <- NA_real_
  
  avg_path <- tryCatch(mean_distance(g_net,directed = FALSE,weights = NA,unconnected = TRUE),error = function(e) NA_real_)
  if (!is.finite(avg_path)) avg_path <- NA_real_
  
  centralization <- centr_degree(g_net,mode = "all",loops = FALSE,normalized = TRUE)$centralization
  fc <- cluster_fast_greedy(g_net,weights = NA)
  modularity_value <- modularity(g_net,membership(fc),weights = NA)
  n_modules <- length(unique(membership(fc)))
  
  degree_table <- data.frame(id = names(deg),degree_calc = as.numeric(deg),stringsAsFactors = FALSE)
  nodes_updated <- nodes %>% left_join(degree_table,by = "id")
  if (anyNA(nodes_updated$degree_calc)) stop(group_name, ": failed to match node degrees.")
  
  if ("degree" %in% colnames(nodes)) {
    if (!all(as.numeric(nodes$degree) == nodes_updated$degree_calc)) {
      warning(group_name, ": saved node degrees differ from recalculated degrees.")
    }
  }
  
  top_genus <- nodes_updated %>%
    mutate(genus = as.character(genus)) %>%
    filter(!is.na(genus),trimws(genus) != "") %>%
    group_by(genus) %>%
    summarise(total_deg = sum(degree_calc, na.rm = TRUE),.groups = "drop") %>%
    arrange(desc(total_deg),genus) %>%
    slice(1)
  top_genus_name <- if (nrow(top_genus) > 0) as.character(top_genus$genus[1]) else NA_character_
  top_genus_degree <- if (nrow(top_genus) > 0) top_genus$total_deg[1] else NA_real_
  
  top_phylum <- nodes_updated %>%
    mutate(phylum = as.character(phylum)) %>%
    filter(!is.na(phylum),trimws(phylum) != "") %>%
    group_by(phylum) %>%
    summarise(total_deg = sum(degree_calc, na.rm = TRUE),.groups = "drop") %>%
    arrange(desc(total_deg),phylum) %>%
    slice(1)
  top_phylum_name <- if (nrow(top_phylum) > 0) as.character(top_phylum$phylum[1]) else NA_character_
  top_phylum_degree <- if (nrow(top_phylum) > 0) top_phylum$total_deg[1] else NA_real_
  
  current_summary <- data.frame(
    Group = group_name,Nodes = n_nodes,Edges = n_edges,Positive_Edges = n_positive,Negative_Edges = n_negative,
    Total_Degree = total_degree,Average_Degree = avg_degree,Clustering_Coefficient = clustering,
    Average_Path_Length = avg_path,Centralization = centralization,Modularity = modularity_value,
    Number_of_Modules = n_modules,Top_Genus = top_genus_name,Top_Genus_Degree = top_genus_degree,
    Top_Phylum = top_phylum_name,Top_Phylum_Degree = top_phylum_degree,
    stringsAsFactors = FALSE
  )
  network_summary <- bind_rows(network_summary,current_summary)
  
  cat("Nodes:", n_nodes, "\n")
  cat("Edges:", n_edges, "\n")
  cat("Positive edges:", n_positive, "\n")
  cat("Negative edges:", n_negative, "\n")
  cat("Average degree:", avg_degree, "\n")
  cat("Average clustering:", clustering, "\n")
  cat("Averglobaage path length:", avg_path, "\n")
  cat("Centralization:", centralization, "\n")
  cat("Modularity:", modularity_value, "\n")
  cat("Number of modules:", n_modules, "\n")
}

