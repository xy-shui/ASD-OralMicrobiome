# ============================================================================
# Script: Fig6_Pathways_stackplot
# ============================================================================
library(tidyverse)
library(data.table)
library(ggplot2)

path_long <- fread("path_long_plot.tsv", sep = "\t", data.table = FALSE) %>%
  mutate(
    Pathway = str_trim(Pathway),
    Group = factor(str_trim(Group), levels = c("NT", "ASD")),
    Species = str_trim(Species)
  )

target_pathway <- path_long %>% 
  filter( Species == "Gemella_haemolysans", str_detect(Pathway, "^GLCMANNANAUT")) %>%
  distinct(Pathway) %>%
  pull(Pathway) %>%
  first()

# ---- Compute top 6 species for the selected pathway ----
species_rank <- path_long %>%
  filter(Pathway == target_pathway) %>%
  mutate(
    Species = if_else(is.na(Species) | Species == "", "unclassified", Species)
  ) %>%
  filter(Species != "unclassified") %>%
  group_by(Species) %>%
  summarise(total_abund = sum(Abundance, na.rm = TRUE), .groups = "drop") %>%
  arrange(desc(total_abund))

current_top6 <- species_rank$Species[1:min(6, nrow(species_rank))]

# ---- Prepare sample-level abundance data ----
df_raw <- path_long %>%
  filter(Pathway == target_pathway) %>%
  group_by(SampleID, Group, Species) %>%
  summarise(abundance = sum(Abundance, na.rm = TRUE), .groups = "drop") %>%
  mutate(Species = if_else(is.na(Species) | Species == "", "unclassified", Species))

# ---- Group non-top species as Others ----
plot_df_raw <- df_raw %>%
  mutate(
    label = case_when(
      Species %in% current_top6 ~ Species,
      Species == "unclassified" ~ "unclassified",
      TRUE ~ "Others"
    )
  ) %>%
  group_by(SampleID, Group, label) %>%
  summarise(abundance = sum(abundance), .groups = "drop")

label_levels <- c(current_top6, "Others", "unclassified")
actual_levels <- label_levels[label_levels %in% unique(plot_df_raw$label)]

plot_df <- plot_df_raw %>%
  mutate(show_label = factor(label, levels = actual_levels))

# ---- Order samples within each group ----
sample_order <- plot_df %>%
  group_by(Group, SampleID) %>%
  summarise(total_abund = sum(abundance), .groups = "drop") %>%
  group_by(Group) %>%
  arrange(desc(total_abund), .by_group = TRUE) %>%
  mutate(Ordered_Index = row_number()) %>%
  ungroup()

# ---- Complete missing species with zero abundance ----
plot_df_complete <- plot_df %>%
  left_join(sample_order %>% select(SampleID, Ordered_Index), by = "SampleID") %>%
  complete(show_label, nesting(SampleID, Group, Ordered_Index),
           fill = list(abundance = 0))

# ---- Calculate cumulative abundance ----
stacked_data <- plot_df_complete %>%
  arrange(Group, Ordered_Index, desc(show_label)) %>%
  group_by(Group, Ordered_Index) %>%
  mutate(
    Cumulative_Abundance = cumsum(abundance),
    Lower_Bound = Cumulative_Abundance - abundance
  ) %>%
  ungroup()


n_points <- 1000
smooth_list <- lapply(unique(stacked_data$Group), function(grp) {
  group_data <- stacked_data %>% filter(Group == grp)
  x_vals <- unique(group_data$Ordered_Index)
  if (length(x_vals) < 2) return(NULL)
  x_new <- seq(min(x_vals), max(x_vals), length.out = n_points)
  lapply(levels(stacked_data$show_label), function(lbl) {
    lbl_data <- group_data %>%
      filter(show_label == lbl) %>%
      arrange(Ordered_Index)
    spline_lower <- suppressWarnings(spline(lbl_data$Ordered_Index, lbl_data$Lower_Bound, xout = x_new, method = "natural"))
    spline_upper <- suppressWarnings(spline(lbl_data$Ordered_Index, lbl_data$Cumulative_Abundance, xout = x_new, method = "natural"))
    data.frame(Group = grp,Ordered_Index = x_new,Lower_Bound = spline_lower$y,Upper_Bound = spline_upper$y,show_label = lbl)}) %>% bind_rows()}) %>% bind_rows()


smooth_df <- smooth_list %>%
  mutate(
    Lower_Bound = pmax(0, Lower_Bound),
    Upper_Bound = pmax(Lower_Bound, Upper_Bound)
  ) %>%
  mutate(show_label = factor(show_label, levels = actual_levels))

rank_palette <- c("#335FE5", "#3E7ABF", "#9D8EBF", "#FFD700", "#2CA02C", "#7BB3BB")
species_colors <- setNames(rank_palette[1:length(current_top6)], current_top6)
current_colors_full <- c(species_colors, "Others" = "#B3B3B3", "unclassified" = "#E6E6E6")
current_colors <- current_colors_full[actual_levels]

p <- ggplot() +
  geom_ribbon(
    data = smooth_df,
    aes(x = Ordered_Index, ymin = Lower_Bound, ymax = Upper_Bound, fill = show_label),
    linewidth = 0.1,
    alpha = 0.9
  ) +
  geom_vline(
    data = data.frame(Group = factor("ASD", levels = c("NT", "ASD"))),
    aes(xintercept = 1),
    color = "black",
    linewidth = 0.6,
    linetype = "solid"
  ) +
  scale_fill_manual(values = current_colors) +
  facet_grid(~Group, scales = "free_x", space = "free_x") +
  scale_x_continuous(name = "Samples", expand = c(0, 0)) +
  scale_y_continuous(name = "Abundance (CPM)", expand = c(0, 0)) +
  labs(title = str_wrap(target_pathway, width = 60), fill = "") +
  theme_classic(base_size = 13) +
  theme(
    panel.border = element_blank(),
    panel.background = element_blank(),
    axis.line = element_line(color = "black", linewidth = 0.5),
    strip.background = element_blank(),
    axis.text.x = element_blank(),
    axis.ticks.x = element_blank(),
    axis.text.y = element_text(color = "black", size = 10),
    axis.title.x = element_text(face = "bold", margin = margin(t = 10)),
    axis.title.y = element_text(face = "bold"),
    strip.text = element_text(face = "bold", size = 12),
    plot.title = element_text(hjust = 0.5, size = 13, face = "bold", margin = margin(b = 15)),
    legend.key.size = unit(0.4, "cm"),
    legend.text = element_text(size = 9, face = "italic"),
    legend.position = "right",
    panel.spacing = unit(0, "lines")
  ) +
  guides(fill = guide_legend(ncol = 1, reverse = FALSE))
print(p)
