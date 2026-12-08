library(tidyverse)
library(glmnet)

dir.create("results", showWarnings = FALSE)
set.seed(42)

bundle <- readRDS("results/paired_omics_raw_bundle.rds")
X_all <- cbind(bundle$rna_raw, bundle$prot_raw)
y_vec <- bundle$outcome_score

# Median imputation across full matrix only for bootstrap stability ranking
for (j in seq_len(ncol(X_all))) {
  med_j <- median(X_all[, j], na.rm = TRUE)
  if (is.na(med_j)) med_j <- 0
  X_all[is.na(X_all[, j]), j] <- med_j
}

n_obs <- nrow(X_all)
n_boot <- 100L
feat_names <- colnames(X_all)
sel_counts <- setNames(integer(length(feat_names)), feat_names)

for (b in seq_len(n_boot)) {
  idx_b <- sample(seq_len(n_obs), size = n_obs, replace = TRUE)
  Xb <- X_all[idx_b, , drop = FALSE]
  yb <- y_vec[idx_b]

  sd_b <- apply(Xb, 2, sd)
  sd_b[sd_b == 0 | is.na(sd_b)] <- 1
  Xb_sc <- scale(Xb, center = colMeans(Xb), scale = sd_b)

  cv_l <- cv.glmnet(x = Xb_sc, y = yb, alpha = 1, nfolds = 5)
  coefs <- as.numeric(coef(cv_l, s = "lambda.min"))[-1]
  nz <- which(abs(coefs) > 0)
  if (length(nz) > 0) {
    sel_counts[nz] <- sel_counts[nz] + 1L
  }
}

stab_tbl <- tibble(
  feature = feat_names,
  layer = if_else(startsWith(feat_names, "RNA_"), "RNA", "PROT"),
  selection_freq = round(sel_counts / n_boot, 3),
  n_selected = as.integer(sel_counts)
) %>%
  arrange(desc(selection_freq), feature)

write_csv(stab_tbl, "results/multi_omics_bootstrap_stability.csv")
print(head(stab_tbl, 12))

p_top <- stab_tbl %>%
  slice_head(n = 15L) %>%
  ggplot(aes(x = reorder(feature, selection_freq), y = selection_freq * 100, fill = layer)) +
  geom_col(width = 0.62) +
  geom_text(aes(label = sprintf("%.0f%%", selection_freq * 100)), hjust = -0.15, size = 3.3) +
  coord_flip(ylim = c(0, 112)) +
  labs(
    title = "Top 15 Multi-Omics Features by Bootstrap Lasso Selection Frequency",
    subtitle = sprintf("Across %d bootstrap resamples on concatenated RNA + PROT matrix", n_boot),
    x = "Feature",
    y = "Selection Frequency (%)",
    fill = "Omics Layer"
  ) +
  theme_minimal(base_size = 11) +
  theme(legend.position = "bottom")

ggsave("results/multi_omics_top15_stability.png", plot = p_top, width = 8.0, height = 5.0, dpi = 300)
