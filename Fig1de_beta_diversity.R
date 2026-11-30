# ============================================================================
# Script: Fig1d_beta diversity
# ============================================================================
library(vegan)   
library(ggplot2)   
library(dplyr)    
library(ape)
library(plot3D)
library(princurve)
library(viridis)

microbiome_data <- read.csv("G1_filtered_species.csv", row.names = 1, header = TRUE)
#microbiome_data <- read.csv("G2_filtered_species.csv", row.names = 1, header = TRUE)
microbiome_data <- microbiome_data[, -(1:6)]         
rownames(microbiome_data) <- microbiome_data$Species
microbiome_data$Species <- NULL
otu_raw <- microbiome_data
otu <- t(otu_raw)                                    

# Bray-Curtis distance
otu.distance <- vegdist(otu, method = "bray")
otu.distance <- as.matrix(round(otu.distance, digits = 3))

# Metadata and age groups
meta <- read.csv("G1 cohort.csv", header = TRUE)
#meta <- read.csv("G2 cohort.csv", header = TRUE)
rownames(meta) <- meta$spid
meta <- meta %>%
  mutate(
    age_group = case_when(
      age_y >= 0 & age_y < 6 ~ "0-6Y",
      age_y >= 6 & age_y < 12 ~ "6-12Y",
      age_y >= 12 & age_y < 18 ~ "12-18Y",
      age_y >= 18 & age_y < 40 ~ "18-40Y",
      age_y >= 40 & age_y < 60 ~ "40-60Y",
      age_y >= 60 ~ "≥60Y"
    ),
    age_group = factor(age_group, levels = c("0-6Y", "6-12Y", "12-18Y", "18-40Y", "40-60Y", "≥60Y"))
  )
meta2 <- meta[colnames(otu_raw), , drop = FALSE]

# PCoA ordination
pcoa <- pcoa(otu.distance, correction = "none")
pc12 <- pcoa$vectors[, 1:2] 
pc <- round(pcoa$values$Relative_eig[1:2] * 100, digits = 1)
pc12 <- as.data.frame(pc12)
colnames(pc12) <- c("V1", "V2")  
pc12$samples <- rownames(pc12)
group <- meta2[, c("spid", "age_group"), drop = FALSE]
colnames(group) <- c("samples", "age_group")
df <- merge(pc12, group, by = "samples")


# PCoA plot with 95% confidence ellipses
p <- ggplot(df, aes(x = V1, y = V2, color = age_group, fill = age_group)) +
  geom_point(size = 0.5, alpha = 0.5) +
  stat_ellipse(level = 0.95, type = "norm", geom = "polygon",
               alpha = 0.05, show.legend = FALSE, linewidth = 0.2) +
  theme_bw() +
  labs(x = paste0("PCo1 (", pc[1], "%)"),
       y = paste0("PCo2 (", pc[2], "%)")) +
  scale_color_manual(values = c('#1f6ed4','#55B7E6','#a6cf9a','#fce38a','#F09739','#c72228'),
                     guide = "none") +
  scale_fill_manual(values = c('#1f6ed4','#55B7E6','#a6cf9a','#fce38a','#F09739','#c72228'),
                    guide = "none") +
  theme(
    panel.background = element_blank(),
    panel.border = element_rect(color = "black", fill = NA, size = 1),
    axis.ticks = element_line(size = 0.3, colour = "black"),
    axis.text = element_text(size = 12, colour = "black"),
    axis.title = element_text(size = 14),
    panel.grid.major = element_blank(),
    panel.grid.minor = element_blank()
  )

print(p)

# ============================================================================
# Script: Fig1e_beta diversity
# ============================================================================
library(vegan)
library(plot3D)
library(dplyr)
library(princurve)
library(viridis)
library(ape)

microbiome_data <- read.csv("G1_filtered_species.csv", row.names = 1, header = TRUE)
#microbiome_data <- read.csv("G2_filtered_species.csv", row.names = 1, header = TRUE)
microbiome_data <- microbiome_data[, -(1:6)]
rownames(microbiome_data) <- microbiome_data$Species
microbiome_data$Species <- NULL
otu <- microbiome_data

meta <- read.csv("G1 cohort.csv", header = TRUE)
#meta <- read.csv("G2 cohort.csv", header = TRUE)
rownames(meta) <- meta$spid

# Match and order samples by age
common_samples <- intersect(colnames(otu), rownames(meta))
otu <- otu[, common_samples]
meta <- meta[common_samples, ]
age_order <- order(meta$age_y)
meta <- meta[age_order, ]
otu <- otu[, age_order]

# Continuous age colour gradient
color_palette <- colorRampPalette(c("#1f6ed4", "#fff5a5", "#c72228"))(100)
age_percentiles <- cut(meta$age_y, breaks = quantile(meta$age_y, probs = seq(0, 1, 0.01), na.rm = TRUE),
                       labels = FALSE, include.lowest = TRUE)
meta$color <- color_palette[age_percentiles]

# Bray-Curtis distance and PCoA
bray_dist <- vegdist(t(otu), method = "bray")
pcoa_result <- pcoa(bray_dist, correction = "none")
pcoa_scores <- pcoa_result$vectors[, 1:3]
rownames(pcoa_scores) <- rownames(meta)

# Principal curve
set.seed(123)
pc_fit <- principal_curve(pcoa_scores, smoother = "smooth.spline", df = 4, maxit = 100)
pc_order <- order(pc_fit$lambda)
pc_smooth <- pc_fit$s[pc_order, ]

# Calculate overall age trajectory direction
calc_overall_direction <- function() {
  n_samples <- nrow(meta)
  n_window <- max(5, floor(n_samples * 0.1))
  young_pos <- colMeans(pcoa_scores[1:n_window, ])
  old_pos <- colMeans(pcoa_scores[(n_samples - n_window + 1):n_samples, ])
  direction <- old_pos - young_pos
  norm_factor <- sqrt(sum(direction^2))
  if (norm_factor > 1e-6) direction / norm_factor else c(0, 0, 1)
}
direction <- calc_overall_direction()

# Arrow position (midpoint of principal curve)
mid_idx <- floor(nrow(pc_smooth) / 2)
arrow_start <- pc_smooth[mid_idx, ]
arrow_length <- 0.05 * max(diff(range(pcoa_scores[, 1])),
                           diff(range(pcoa_scores[, 2])),
                           diff(range(pcoa_scores[, 3])))
arrow_end <- arrow_start + direction * arrow_length

# Variance explained
pc1_var <- round(pcoa_result$values$Relative_eig[1] * 100, 1)
pc2_var <- round(pcoa_result$values$Relative_eig[2] * 100, 1)
pc3_var <- round(pcoa_result$values$Relative_eig[3] * 100, 1)

# 3D scatter plot
scatter3D(
  x = pcoa_scores[, 1], y = pcoa_scores[, 2], z = pcoa_scores[, 3],
  pch = 16, col = meta$color, cex = 0.4, bg = meta$color,
  ticktype = "detailed", bty = "b",
  theta = -35, phi = 50, d = 10,
  colkey = FALSE, main = "",
  xlab = paste0("PCo1 (", pc1_var, "%)"),
  ylab = paste0("PCo2 (", pc2_var, "%)"),
  zlab = paste0("PCo3 (", pc3_var, "%)"),
  cex.axis = 0.9, cex.lab = 1.1
)

lines3D(x = pc_smooth[, 1], y = pc_smooth[, 2], z = pc_smooth[, 3],
        col = "#1F1F1F", lwd = 1, add = TRUE)
arrows3D(x0 = arrow_start[1], y0 = arrow_start[2], z0 = arrow_start[3],
         x1 = arrow_end[1], y1 = arrow_end[2], z1 = arrow_end[3],
         col = "#D62728", lwd = 2, length = 0.1, add = TRUE)

