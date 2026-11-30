# ============================================================================
# Script: ECplot
# ============================================================================
library(tidyverse)
library(data.table)
library(readxl)
library(patchwork)
library(ggridges)
library(openxlsx)

target_ec <- "4.2.1.28"
box_colors <- c("NT" = "#94c2e5", "ASD" = "#f0c3d0")
top_n <- 5

metadata <- fread("maaslin_input_metadata.csv", sep = ",", data.table = FALSE) %>% select(SampleID, Group) %>%
  mutate(Group = factor(Group, levels = c("NT", "ASD")))

ec_total_raw <- fread("ec_total.tsv", sep = "\t", data.table = FALSE)
df_box_raw <- ec_total_raw %>% filter(EC == target_ec)
if ("Group" %in% colnames(df_box_raw)) {df_box_raw <- df_box_raw %>% select(-Group)}
df_box <- df_box_raw %>%
  inner_join(metadata, by = "SampleID") %>%
  mutate(log10_abund = log10(total_abundance + 1e-6))

raw_excel_data <- read.xlsx("maaslin_pathways_bothsig.xlsx",sheet = "SS",colNames = TRUE,startRow = 2)
parsed_data <- raw_excel_data %>%
  filter(!is.na(Enzyme)) %>%
  separate(Enzyme, into = c("EC", "species_raw"), sep = "\\|", extra = "merge", fill = "right") %>%
  filter(EC == target_ec) %>%
  filter(!is.na(species_raw)) %>%
  mutate(label = case_when(
    species_raw == "unclassified" ~ "unclassified",
    TRUE ~ gsub(".*s__", "", species_raw)
  )) %>%
  pivot_longer(cols = c("NT", "ASD"), names_to = "Group", values_to = "mean_abund") %>%
  mutate(
    Group = factor(Group, levels = c("NT", "ASD")),
    mean_abund = as.numeric(mean_abund)
  )

top_NT <- parsed_data %>% filter(label != "unclassified", Group == "NT") %>%
  arrange(desc(mean_abund)) %>% slice_head(n = top_n) %>% pull(label)
top_ASD <- parsed_data %>% filter(label != "unclassified", Group == "ASD") %>%
  arrange(desc(mean_abund)) %>% slice_head(n = top_n) %>% pull(label)
top_species_pool <- unique(c(top_NT, top_ASD))
sp_ranking <- parsed_data %>% filter(label %in% top_species_pool) %>% group_by(label) %>%
  summarise(asd_abund = sum(mean_abund[Group == "ASD"], na.rm = TRUE),.groups = "drop") %>%
  arrange(desc(asd_abund)) %>% pull(label)

plot_data <- parsed_data %>% mutate(show_label = case_when(
    label %in% top_species_pool ~ label,
    label == "unclassified" ~ "unclassified",
    TRUE ~ "Others")) %>% group_by(Group, show_label) %>%
  summarise(abundance = sum(mean_abund, na.rm = TRUE), .groups = "drop") %>%
  group_by(Group) %>% mutate(layer_type = case_when(
    show_label == "Others" ~ 3,
    show_label == "unclassified" ~ 2,
    TRUE ~ 1)) %>%
  arrange(Group, layer_type, desc(abundance)) %>% mutate(plot_order = factor(row_number())) %>% ungroup()

target_levels <- c(sp_ranking, "unclassified", "Others")
label_levels <- target_levels[target_levels %in% unique(plot_data$show_label)]
plot_data <- plot_data %>%
  mutate(show_label = factor(show_label, levels = label_levels))

highlight_cols <- c("#4a90e2", "#efa4a0", "#ffe0a1")
muted_cols <- c("#97c8ef", "#f2b89a", "#9FD9B9", "#D198C5", "#F2D099", "#99D1D1", "#DDA0DD")
current_colors <- c()
muted_idx <- 1

for (sp in label_levels) {
  if (sp == "unclassified") {
    current_colors[sp] <- "#cccccc"
  } else if (sp == "Others") {
    current_colors[sp] <- "#FFFFFF"
  } else {
    rank_idx <- which(sp_ranking == sp)
    if (length(rank_idx) > 0 && rank_idx <= 3) {
      current_colors[sp] <- highlight_cols[rank_idx]
    } else {
      current_colors[sp] <- muted_cols[muted_idx]
      muted_idx <- ifelse(muted_idx < length(muted_cols), muted_idx + 1, 1)
    }
  }
}


df_box_ec <- df_box %>% filter(EC == target_ec)
max_left <- max(df_box_ec$log10_abund, na.rm = TRUE) * 1.05
max_d_ec <- max(sapply(split(df_box_ec$log10_abund, df_box_ec$Group), function(x) {
  if (length(na.omit(x)) < 2) return(1)
  max(density(x, na.rm = TRUE)$y)
}))

med_df <- df_box_ec %>% group_by(Group) %>%
  summarise(med = median(log10_abund, na.rm = TRUE),
    dens_at_med = approx(density(log10_abund, na.rm = TRUE)$x,
                         density(log10_abund, na.rm = TRUE)$y,
                         xout = median(log10_abund, na.rm = TRUE))$y,
                        .groups = "drop") %>% mutate(
    y_start = as.numeric(Group), y_end = y_start + (dens_at_med / max_d_ec) * 1.2)

max_right <- plot_data %>% group_by(Group) %>%
  summarise(tot = sum(abundance, na.rm = TRUE), .groups = "drop") %>% pull(tot) %>% max(na.rm = TRUE) * 1.05

# ---- Left panel: ridge plot ----
p_left <- ggplot(df_box_ec, aes(x = log10_abund, y = Group, fill = Group)) +
  geom_density_ridges(scale = 1.2, rel_min_height = 0.01,   # scale 直接写 1.2
                      alpha = 0.85, color = "black", linewidth = 0.3,
                      show.legend = FALSE) +
  geom_segment(data = med_df, aes(x = med, xend = med, y = y_start, yend = y_end),
               inherit.aes = FALSE, linetype = "solid", linewidth = 0.5, color = "black") +
  geom_vline(xintercept = -0.5, color = "black", linewidth = 0.8) +  # 直接写 -0.5
  scale_fill_manual(values = box_colors) +
  scale_x_reverse(limits = c(max_left, -0.5), expand = c(0, 0)) +   # 直接写 -0.5
  labs(x = expression(Log[10] ~ "(Total CPM)"), y = NULL) +
  theme_classic(base_size = 11) +
  theme(
    legend.position = "none",
    axis.text.y = element_blank(),
    axis.ticks.y = element_blank(),
    axis.line.y = element_blank(),
    axis.title.x = element_text(face = "bold", margin = margin(t = 5)),
    plot.margin = margin(t = 4, r = 0, b = 4, l = 5)
  )

# ---- Right panel: stacked barplot ----
p_right <- ggplot(plot_data, aes(x = abundance, y = Group, fill = show_label, group = plot_order)) +
  geom_col(orientation = "y", position = position_stack(reverse = TRUE),
           width = 0.45, color = "black", linewidth = 0.2) +
  scale_fill_manual(values = current_colors) +
  scale_x_continuous(limits = c(0, max_right), expand = expansion(mult = c(0, 0.05))) +
  labs(x = "Mean CPM", y = NULL, fill = NULL) +
  theme_classic(base_size = 11) +
  theme(
    axis.text.y = element_blank(),
    axis.ticks.y = element_blank(),
    axis.line.y = element_line(color = "black", linewidth = 0.8),
    axis.title.x = element_text(face = "bold", margin = margin(t = 5)),
    legend.position = "right",
    legend.background = element_blank(),
    legend.key.size = unit(0.35, "cm"),
    legend.text = element_text(size = 8, face = "italic"),
    plot.margin = margin(t = 4, r = 5, b = 4, l = 0)
  ) +
  guides(fill = guide_legend(ncol = 1, keywidth = 0.8, keyheight = 0.8))

# ---- Combine panels ----
final_plot <- p_left + plot_spacer() + p_right +
  plot_layout(widths = c(1, 0.05, 1.2))
