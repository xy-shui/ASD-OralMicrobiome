# ============================================================================
# Script: EFig5e_Beta dispersion association with age in NT and ASD groups
# ============================================================================
rm(list=ls())
library(vegan)
library(ggplot2)
library(dplyr)
library(tidyr)
library(ggpubr)
library(ggnewscale)

species <- read.csv("all_filtered_species18.csv", row.names = 1, check.names = FALSE)
meta <- read.csv("all cohort18.csv", check.names = FALSE, stringsAsFactors = FALSE)

# ---- Prepare species matrix ----
species <- as.data.frame(t(species))
rownames(species) <- as.character(rownames(species))
species <- species[meta$spid, , drop = FALSE]
stopifnot(identical(rownames(species), meta$spid))

# ---- Prepare metadata ----
meta$age_y <- as.numeric(meta$age_y)
meta$Group <- factor(meta$Group, levels = c("NT", "ASD"))
species <- as.matrix(species)
mode(species) <- "numeric"

# ---- Bray-Curtis and beta-dispersion ----
bray_dist <- vegdist(species, method = "bray")
disp <- betadisper(bray_dist, group = meta$Group, type = "centroid")
meta$beta_dispersion <- disp$distances

# ---- Linear regression per group ----
fit_linear <- function(data) {
  lm_fit <- lm(beta_dispersion ~ age_y, data = data)
  age_seq <- seq(min(data$age_y), max(data$age_y), length.out = 200)
  newdata <- data.frame(age_y = age_seq)
  pred <- predict(lm_fit, newdata, interval = "confidence", level = 0.95)
  newdata$fit <- pred[, "fit"]
  newdata$lwr <- pred[, "lwr"]
  newdata$upr <- pred[, "upr"]
  list(model = lm_fit, prediction = newdata)
}

NT_data <- filter(meta, Group == "NT")
asd_data <- filter(meta, Group == "ASD")
NT_fit <- fit_linear(NT_data)
asd_fit <- fit_linear(asd_data)

# ---- Prediction data for plotting ----
NT_pred <- NT_fit$prediction %>% mutate(Group = "NT")
asd_pred <- asd_fit$prediction %>% mutate(Group = "ASD")
pred_all <- bind_rows(NT_pred, asd_pred)
plot_data <- meta %>% select(spid, age_y, Group, beta_dispersion)

# ---- Colors ----
point_colors <- c("NT" = "#bad8ee", "ASD" = "#f2d8e1")
line_colors <- c("NT" = "#5499C7", "ASD" = "#d787a3")

p_linear <- ggplot(plot_data, aes(x = age_y, y = beta_dispersion)) +
  geom_point(aes(color = Group, alpha = Group), shape = 16, size = 0.8) +
  scale_color_manual(values = point_colors) +
  scale_alpha_manual(values = c("NT" = 0.4, "ASD" = 0.5)) +
  new_scale_color() +
  geom_ribbon(data = pred_all, aes(x = age_y, ymin = lwr, ymax = upr, fill = Group),
              alpha = 0.2, color = NA, inherit.aes = FALSE) +
  scale_fill_manual(values = line_colors) +
  geom_line(data = pred_all, aes(x = age_y, y = fit, color = Group),
            linewidth = 1.2, inherit.aes = FALSE) +
  scale_color_manual(values = line_colors) +
  stat_cor(data = subset(plot_data, Group == "NT"),
           aes(label = paste("NT ", ..r.label.., ..p.label.., sep = "~")),
           method = "spearman", cor.coef.name = "rho",
           label.x = min(plot_data$age_y) + 0.05 * diff(range(plot_data$age_y)),
           label.y = max(plot_data$beta_dispersion) * 0.9,
           size = 4, color = "black") +
  stat_cor(data = subset(plot_data, Group == "ASD"),
           aes(label = paste("ASD ", ..r.label.., ..p.label.., sep = "~")),
           method = "spearman", cor.coef.name = "rho",
           label.x = min(plot_data$age_y) + 0.4 * diff(range(plot_data$age_y)),
           label.y = max(plot_data$beta_dispersion) * 0.9,
           size = 4, color = "black") +
  labs(x = "Age (years)", y = "\u03b2-dispersion") +
  theme_bw(base_size = 14) +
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
p_linear