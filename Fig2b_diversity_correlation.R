# ============================================================================
# Script: Fig2b_diversity_correlation 
# ============================================================================
library(vegan)
library(dplyr)
library(ggplot2)
library(ggpubr)
library(ggnewscale)

# ---- calculate alpha diversity----
calc_alpha <- function(meta_path, species_path) {
  metadisc <- read.csv(meta_path, header = TRUE)
  df <- read.csv(species_path, row.names = 1)
  target_spids <- metadisc$spid %>% na.omit() %>% as.character()
  df <- df[, intersect(target_spids, colnames(df)), drop = FALSE]
  Shannon <- diversity(df, index = "shannon", MARGIN = 2)
  Simpson <- diversity(df, index = "simpson", MARGIN = 2)
  Richness <- specnumber(df, MARGIN = 2)
  alpha <- data.frame(SPID = names(Shannon),
                      Shannon = Shannon,
                      Simpson = Simpson,
                      Richness = Richness)
  meta_part <- metadisc[, c("spid", "age_y")]
  alpha2 <- merge(alpha, meta_part, by.x = "SPID", by.y = "spid")
  return(alpha2)
}

# ---- Process NT and ASD cohorts ----
NT_alpha <- calc_alpha( meta_path = "NT cohort.csv", species_path = "NT_filtered_species.csv")
NT_alpha$group <- "NT"
asd_alpha <- calc_alpha( meta_path = "ASD cohort.csv", species_path = "ASD_filtered_species.csv")
asd_alpha$group <- "ASD"

alpha_all <- rbind(NT_alpha, asd_alpha)
write.csv(alpha_all,"alpha_diversity_NTASD.csv")


# ---- Plot ----
rm(list=ls())
alpha_all<-read.csv("alpha_diversity_NTASD.csv")
plot_alpha_vs_age <- function(data, y_var, y_label,
                              point_colors = c("NT" = "#bad8ee", "ASD" = "#f2d8e1"),
                              line_colors = c("NT" = "#5499C7", "ASD" = "#d787a3")) {
  x_min <- min(data$age_y, na.rm = TRUE)
  x_max <- max(data$age_y, na.rm = TRUE)
  y_max <- max(data[[y_var]], na.rm = TRUE)
  y_min <- min(data[[y_var]], na.rm = TRUE)
  x_range <- x_max - x_min
  y_range <- y_max - y_min
  
  p <- ggplot(data, aes(x = age_y, y = .data[[y_var]])) +
    geom_point(aes(color = group, alpha = group), shape = 16, size = 0.8) +
    scale_color_manual(values = point_colors) +
    scale_alpha_manual(values = c("HC" = 0.4, "ASD" = 0.5)) +
    ggnewscale::new_scale_color() +
    geom_smooth(aes(color = group), method = "lm", se = TRUE) +
    scale_color_manual(values = line_colors) +
    coord_cartesian(ylim = c(2, NA)) +
    labs(x = "Age (years)", y = y_label) +
    theme_bw() +
    theme(
      plot.title = element_blank(),
      panel.grid = element_blank(),
      panel.border = element_rect(color = "black", linewidth = 0.8, fill = NA),
      axis.line = element_blank(),
      panel.background = element_rect(fill = "white"),
      axis.text = element_text(size = 10),
      axis.title = element_text(size = 11),
      legend.position = "none"
    ) 
    
  
  return(p)
}
p1 <- plot_alpha_vs_age(alpha_all, "Shannon", "Shannon")
p1
