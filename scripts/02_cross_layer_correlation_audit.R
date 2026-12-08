library(tidyverse)

dir.create("results", showWarnings = FALSE)

bundle <- readRDS("results/paired_omics_raw_bundle.rds")
rna_m <- bundle$rna_raw
prot_m <- bundle$prot_raw

# Impute column medians for correlation screening only
impute_col_median <- function(mat) {
  for (j in seq_len(ncol(mat))) {
    med_j <- median(mat[, j], na.rm = TRUE)
    if (is.na(med_j)) med_j <- 0
    mat[is.na(mat[, j]), j] <- med_j
  }
  mat
}

rna_imp <- impute_col_median(rna_m)
prot_imp <- impute_col_median(prot_m)

# Cross-layer correlation matrix between top 30 variable RNA and top 30 variable PROT features
rna_top <- colnames(rna_imp)[order(apply(rna_imp, 2, var), decreasing = TRUE)[1:30]]
prot_top <- colnames(prot_imp)[order(apply(prot_imp, 2, var), decreasing = TRUE)[1:30]]

cross_cor <- cor(rna_imp[, rna_top, drop = FALSE], prot_imp[, prot_top, drop = FALSE], method = "pearson")

pairs_df <- as_tibble(cross_cor, rownames = "rna_feature") %>%
  pivot_longer(cols = -rna_feature, names_to = "prot_feature", values_to = "pearson_r") %>%
  mutate(abs_r = abs(pearson_r)) %>%
  arrange(desc(abs_r))

write_csv(slice_head(pairs_df, n = 50L), "results/cross_layer_top50_correlations.csv")
print(head(pairs_df, 10))

p_xcor <- ggplot(pairs_df, aes(x = prot_feature, y = rna_feature, fill = pearson_r)) +
  geom_tile() +
  scale_fill_gradient2(
    low = "#2b5c8f",
    mid = "#f7f7f7",
    high = "#d95f02",
    midpoint = 0,
    limits = c(-0.7, 0.7),
    oob = scales::squish
  ) +
  labs(
    title = "Cross-Omics Feature Correlation Matrix (Top 30 RNA vs. Top 30 PROT)",
    subtitle = "Pearson correlation across matched samples after median imputation",
    x = "Proteomic / Metabolomic Feature",
    y = "Transcriptomic Feature",
    fill = "Pearson r"
  ) +
  theme_minimal(base_size = 9.5) +
  theme(
    axis.text.x = element_text(angle = 90, hjust = 1, vjust = 0.5, size = 6.5),
    axis.text.y = element_text(size = 6.5),
    panel.grid = element_blank()
  )

ggsave("results/cross_layer_correlation_heatmap.png", plot = p_xcor, width = 8.5, height = 7.5, dpi = 300)
