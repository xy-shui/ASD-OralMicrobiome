# ==============================================================================
# Script: Fig1a_PhylumStack
# ==============================================================================
library(dplyr)
library(tidyr)
library(ggplot2)
data<-read.csv("phylum_12515.csv",row.names = 1)
sample_cols <- colnames(data)[2:ncol(data)]

# Reshape to long format
long_data <- data %>%
  select(Phylum, all_of(sample_cols)) %>%
  pivot_longer(cols = all_of(sample_cols), names_to = "Sample_ID", values_to = "Relative_Abundance") %>%
  mutate(Sample_Number = as.numeric(gsub("^SP", "", Sample_ID)))

# Identify top 5 phyla by total abundance, and the dominant (top 1)
top_phyla <- long_data %>%
  group_by(Phylum) %>%
  summarise(Total_Abundance = sum(Relative_Abundance)) %>%
  arrange(desc(Total_Abundance)) %>%
  head(5) %>%
  pull(Phylum)
dominant_phylum <- top_phyla[1]

# Collapse non-top-5 phyla into "Others"
long_data <- long_data %>%
  mutate(Phylum = ifelse(Phylum %in% top_phyla, as.character(Phylum), "Others"))

# Order samples by abundance of the dominant phylum (descending)
sample_order <- long_data %>%
  filter(Phylum == dominant_phylum) %>%
  arrange(desc(Relative_Abundance)) %>%
  pull(Sample_ID)
long_data$Ordered_Index <- match(long_data$Sample_ID, sample_order)

# Determine stacking order by mean abundance (Others last)
phylum_order <- long_data %>%
  group_by(Phylum) %>%
  summarise(Mean_Abundance = mean(Relative_Abundance)) %>%
  arrange(desc(Mean_Abundance)) %>%
  pull(Phylum)
phylum_order <- c(phylum_order[phylum_order != "Others"], "Others")
long_data <- long_data %>% mutate(Phylum = factor(Phylum, levels = phylum_order))

# Compute cumulative abundances (lower and upper bounds)
stacked_data <- long_data %>%
  arrange(Ordered_Index, Phylum) %>%
  group_by(Ordered_Index) %>%
  mutate(Cumulative_Abundance = cumsum(Relative_Abundance),
         Lower_Bound = Cumulative_Abundance - Relative_Abundance) %>%
  ungroup()

# Average duplicate entries (if any) for each phylum per Ordered_Index
unique_stacked_data <- stacked_data %>%
  group_by(Ordered_Index, Phylum) %>%
  summarise(Lower_Bound = mean(Lower_Bound, na.rm = TRUE),
            Cumulative_Abundance = mean(Cumulative_Abundance, na.rm = TRUE),
            .groups = "drop")

# Prepare smooth interpolation grid
x_vals <- unique(unique_stacked_data$Ordered_Index)
x_new <- seq(min(x_vals), max(x_vals), length.out = 1000)

# Generate smooth curves for each phylum
smooth_list <- lapply(levels(unique_stacked_data$Phylum), function(phylum) {
  phylum_data <- unique_stacked_data %>% filter(Phylum == phylum) %>% arrange(Ordered_Index)
  if(nrow(phylum_data) < 4) {
    return(phylum_data %>% select(Ordered_Index, Lower_Bound, Cumulative_Abundance, Phylum) %>%
             mutate(Upper_Bound = Cumulative_Abundance))
  }
  spline_lower <- suppressWarnings(spline(phylum_data$Ordered_Index, phylum_data$Lower_Bound, xout = x_new, method = "natural"))
  spline_upper <- suppressWarnings(spline(phylum_data$Ordered_Index, phylum_data$Cumulative_Abundance, xout = x_new, method = "natural"))
  data.frame(Ordered_Index = x_new, Lower_Bound = spline_lower$y, Upper_Bound = spline_upper$y, Phylum = phylum)
})
smooth_df <- bind_rows(smooth_list) %>%
  mutate(Lower_Bound = pmax(0, pmin(100, Lower_Bound)),
         Upper_Bound = pmax(0, pmin(100, Upper_Bound)))

# Define colours for the top 5 phyla and Others
phylum_colors <- c(
  setNames("#AAD1F0", dominant_phylum),
  setNames("#F9D076", setdiff(top_phyla, dominant_phylum)[1]),
  setNames("#E8DDB5", setdiff(top_phyla, dominant_phylum)[2]),
  setNames("#8BD3C7", setdiff(top_phyla, dominant_phylum)[3]),
  setNames("#99C3A7", setdiff(top_phyla, dominant_phylum)[4]),
  "Others" = "#ECECEC"
)

# Plot stacked area chart
p <- ggplot() +
  geom_ribbon(data = smooth_df %>% filter(Phylum != dominant_phylum),
              aes(x = Ordered_Index, ymin = Lower_Bound, ymax = Upper_Bound, fill = Phylum),
              size = 0.15, alpha = 0.9) +
  geom_ribbon(data = smooth_df %>% filter(Phylum == dominant_phylum),
              aes(x = Ordered_Index, ymin = Lower_Bound, ymax = Upper_Bound, fill = Phylum),
              color = NA, alpha = 0.95) +
  scale_x_continuous(name = "Individual ID", expand = c(0, 0),
                     breaks = seq(0, max(smooth_df$Ordered_Index), by = 2000)) +
  scale_y_continuous(name = "Relative Abundance (%)", limits = c(0, 100), expand = c(0, 0)) +
  scale_fill_manual(values = phylum_colors, breaks = levels(unique_stacked_data$Phylum)) +
  theme_minimal(base_size = 14) +
  theme(plot.title = element_text(size = 18, face = "bold", hjust = 0.5, margin = margin(b=15)),
        axis.title = element_text(size = 14, face = "bold"),
        axis.title.x = element_text(margin = margin(t=10)),
        axis.title.y = element_text(margin = margin(r=10)),
        axis.text = element_text(size = 11, color = "black"),
        axis.text.x = element_text(angle = 0, vjust = 0.5),
        legend.title = element_text(size = 12, face = "bold"),
        legend.text = element_text(size = 10),
        legend.position = "right",
        legend.key.size = unit(0.8, "cm"),
        panel.grid = element_blank(),
        panel.border = element_blank(),
        plot.margin = margin(20, 20, 20, 20)) +
  guides(fill = guide_legend(ncol = 1, title.position = "top"))
p
