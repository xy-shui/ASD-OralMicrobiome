# ============================================================================
# Script: Fig3_development milestones
# ============================================================================
library(tidyverse)
library(readxl)
library(ggpubr)
library(openxlsx)
library(patchwork)

dm_ASD_delay <- read.csv("xgb_dm_ASD_delay_888.csv")
dm_ASD_nodelay <- read.csv("xgb_dm_ASD_nodelay_888.csv")
dm_sibling <- read_excel("SPARK_milestone_sibling_888.xlsx")

event_cols <- setdiff(names(dm_ASD_delay), c("subject_sp_id", "Group"))

dm_ASD_delay <- dm_ASD_delay %>% mutate(Group = "dASD")
dm_ASD_nodelay <- dm_ASD_nodelay %>% mutate(Group = "tASD")
dm_sibling <- dm_sibling %>% mutate(Group = "NT")

combined_data <- bind_rows(dm_ASD_delay, dm_ASD_nodelay, dm_sibling) %>%
  mutate(across(all_of(event_cols), as.numeric))

event_cols <- setdiff(names(combined_data), c("subject_sp_id", "Group"))

long_data <- combined_data %>%
  pivot_longer(cols = all_of(event_cols), names_to = "Event", values_to = "Age_Months") %>%
  filter(!is.na(Age_Months)) %>%
  mutate(Event = factor(Event, levels = event_cols),
         Age_Years = Age_Months / 12) %>%
  select(-Age_Months)

# ---- Event name mapping (for plot titles) ----
event_titles <- c(
  "smiled_age_mos_pro" = "Smiling",
  "sat_wo_support_age_mos_pro" = "Sitting upright",
  "crawled_age_mos_pro" = "Crawling",
  "walked_age_mos_pro" = "Walking",
  "fed_self_spoon_age_mos_pro" = "Spoon-feeding self",
  "bladder_trained_age_mos_pro" = "Attaining bladder control",
  "bowel_trained_age_mos_pro" = "Attaining bowel control",
  "used_words_age_mos_pro" = "Speaking first word",
  "combined_words_age_mos_pro" = "Speaking with combined word",
  "combined_phrases_age_mos_pro" = "Speaking first phrase"
)

ordered_events <- c(
  "smiled_age_mos_pro",
  "sat_wo_support_age_mos_pro",
  "crawled_age_mos_pro",
  "walked_age_mos_pro",
  "fed_self_spoon_age_mos_pro",
  "used_words_age_mos_pro",
  "combined_words_age_mos_pro",
  "combined_phrases_age_mos_pro",
  "bladder_trained_age_mos_pro",
  "bowel_trained_age_mos_pro"
)

# ---- Boxplot function ----
group_colors <- c("dASD" = "#e68181", "tASD" = "#efc3d0", "NT" = "#94c2e5")

create_boxplot <- function(event_name, buffer_ratio = 0.1) {
  plot_data <- long_data %>%
    filter(Event == event_name) %>%
    mutate(Group = factor(Group, levels = c("NT", "tASD", "dASD")))
  
  group_stats <- plot_data %>%
    group_by(Group) %>%
    summarise(
      Q1 = quantile(Age_Years, 0.25, na.rm = TRUE),
      Q3 = quantile(Age_Years, 0.75, na.rm = TRUE),
      IQR = Q3 - Q1,
      upper_non_outlier = Q3 + 1.5 * IQR,
      lower_non_outlier = Q1 - 1.5 * IQR,
      .groups = "drop"
    )
  
  y_max_effective <- max(group_stats$upper_non_outlier, na.rm = TRUE)
  y_min_effective <- 0
  age_range <- y_max_effective - y_min_effective
  buffer <- ifelse(age_range == 0, 1, age_range * buffer_ratio)
  
  y_lim_min <- max(0, y_min_effective - buffer)
  y_lim_max <- y_max_effective + buffer 
  
  plot_title <- event_titles[event_name]
  if (is.na(plot_title)) plot_title <- event_name
  
  p <- ggplot(plot_data, aes(x = Group, y = Age_Years, fill = Group)) +
    geom_boxplot(alpha = 1, width = 0.45, outlier.shape = NA,
                 position = position_dodge(0.8), linewidth = 0.3) +
    scale_fill_manual(values = group_colors) +
    labs(title = plot_title, y = "Age (Years)", x = "") +
    theme_minimal(base_size = 12) +
    theme(
      panel.grid.major = element_blank(),
      panel.grid.minor = element_blank(),
      axis.line = element_line(color = "black", size = 0.3),
      legend.position = "none",
      plot.title = element_text(size = 10, face = "bold", hjust = 0.01, color = "black"),
      axis.text.x = element_text(angle = 0, hjust = 1, size = 10, face = "bold", color = "black"),
      axis.title.y = element_text(size = 11, face = "bold")
    ) +
    coord_cartesian(ylim = c(y_lim_min, y_lim_max))
  
  return(p)
}

plot_list <- map(ordered_events, create_boxplot)
combined_plot <- wrap_plots(plot_list, ncol = 5, nrow = 2) +
  plot_layout(guides = "collect") &
  theme(legend.position = "none")
print(combined_plot)

