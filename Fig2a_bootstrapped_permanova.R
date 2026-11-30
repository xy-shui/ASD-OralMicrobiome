# ============================================================================
# Script: Fig2a_bootstrapped PERMANOVA 
# ============================================================================
library(dplyr)
library(ggplot2)
library(purrr)
library(vegan)
library(tidyr)
library(foreach)
library(doParallel)

species_data <- read.csv("ASD_filtered_species.csv",row.names = 1, header = TRUE)
metadata <- read.csv("ASD cohort.csv", header = TRUE)
metadata <- metadata[, c("spid", "age_y")]
target_spids <- metadata$spid %>% na.omit() %>% as.character()
species_data <- species_data[, intersect(target_spids, colnames(species_data)), drop = FALSE]

species_t <- as.data.frame(t(species_data))
species_t$spid <- rownames(species_t)
dat_combined <- merge(metadata, species_t, by.x = "spid", by.y = "spid")
cat("Data dimensions:", dim(dat_combined), "\n")

cl <- makeCluster(detectCores() - 10)
registerDoParallel(cl)
n_iter <- 1000
clusterSetRNGStream(cl, iseed = 123)

boot_results <- foreach(i = 1:n_iter, .combine = rbind, .packages = c("vegan", "dplyr")) %dopar% {
  idx <- sample(1:nrow(dat_combined), size = nrow(dat_combined), replace = TRUE)
  dat_sub <- dat_combined[idx, ]
  otu_sub <- dat_sub[, -which(names(dat_sub) %in% c("spid", "age_y"))]
  bray_sub <- vegdist(otu_sub, method = "bray")
  res <- adonis2(bray_sub ~ age_y, data = dat_sub, permutations = 999)
  age_res <- res[rownames(res) == "Model", ]
  data.frame(
    Iteration = i,
    Factor = "age_y",
    R2 = age_res$R2,
    P_value = age_res$`Pr(>F)`
  )
}
stopCluster(cl)
write.csv(boot_results, "ASD_bootstrap_permanova.csv")

# ----------------------------------------------------------------------------
# bootstrapped permanova plot
# ----------------------------------------------------------------------------
file_paths <- list(
  NT = "NT_bootstrap_permanova.csv",
  ASD = "ASD_bootstrap_permanova.csv"
)
combined_data <- purrr::map_dfr(file_paths, ~ read.csv(.x, row.names = 1), .id = "Cohort")
combined_data$Cohort <- factor(combined_data$Cohort, levels = c("NT", "ASD"))

p_summary <- combined_data %>%
  group_by(Cohort) %>%
  summarise(
    Median_P = median(P_value, na.rm = TRUE),
    Mean_P = mean(P_value, na.rm = TRUE),
    P_lower = quantile(P_value, 0.025, na.rm = TRUE),
    P_upper = quantile(P_value, 0.975, na.rm = TRUE),
    Median_R2 = median(R2, na.rm = TRUE),
    Mean_R2 = mean(R2, na.rm = TRUE),
    R2_lower = quantile(R2, 0.025, na.rm = TRUE),
    R2_upper = quantile(R2, 0.975, na.rm = TRUE),
    Prop_significant = mean(P_value < 0.05, na.rm = TRUE) * 100,
    .groups = "drop"
  )

cohort_colors <- c("NT" = "#94c2e5", "ASD" = "#df96af")
max_r2 <- max(combined_data$R2, na.rm = TRUE)
p_labels <- p_summary %>%
  mutate(label = sprintf("Mean p = %.3f\nSig. Prop. = %.1f%%\nMean R² = %.4f",
                         Mean_P, Prop_significant, Mean_R2))

p <- ggplot(combined_data, aes(x = Cohort, y = R2, fill = Cohort)) +
  geom_violin(width = 0.8, scale = "width", trim = FALSE, alpha = 0.8) +
  geom_boxplot(width = 0.15, alpha = 1, outlier.shape = NA, color = "black") +
  scale_fill_manual(values = cohort_colors, guide = "none") +
  labs(x = "Cohort", y = "Bootstrapped R² Distribution (%)", title = "", subtitle = "") +
  theme_classic(base_size = 14) +
  theme(
    axis.text.x = element_text(face = "bold", size = 12),
    axis.text.y = element_text(size = 12),
    plot.title = element_text(hjust = 0.5, face = "bold", size = 16),
    plot.subtitle = element_text(hjust = 0.5, size = 14),
    plot.margin = margin(10, 10, 20, 10)
  ) +
  scale_y_continuous(labels = function(x) x * 100, limits = c(0.03, max_r2 * 1.1))
print(p)
