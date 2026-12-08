library(tidyverse)
library(glmnet)

dir.create("results", showWarnings = FALSE)
set.seed(42)

bundle <- readRDS("results/paired_omics_raw_bundle.rds")
y_vec <- bundle$outcome_score
n_obs <- length(y_vec)

impute_fit_apply <- function(X_tr, X_te) {
  for (j in seq_len(ncol(X_tr))) {
    med_j <- median(X_tr[, j], na.rm = TRUE)
    if (is.na(med_j)) med_j <- 0
    X_tr[is.na(X_tr[, j]), j] <- med_j
    X_te[is.na(X_te[, j]), j] <- med_j
  }
  mu <- colMeans(X_tr)
  sd_v <- apply(X_tr, 2, sd)
  sd_v[sd_v == 0 | is.na(sd_v)] <- 1
  list(
    train = scale(X_tr, center = mu, scale = sd_v),
    test  = scale(X_te, center = mu, scale = sd_v)
  )
}

k_folds <- 5L
folds <- sample(rep(seq_len(k_folds), length.out = n_obs))

eval_layer_matrix <- function(X_full, label_str) {
  oof_pred <- numeric(n_obs)
  for (f in seq_len(k_folds)) {
    tr <- which(folds != f)
    te <- which(folds == f)
    sc <- impute_fit_apply(X_full[tr, , drop = FALSE], X_full[te, , drop = FALSE])
    cv_m <- cv.glmnet(x = sc$train, y = y_vec[tr], alpha = 0.5, nfolds = 5)
    oof_pred[te] <- as.numeric(predict(cv_m, newx = sc$test, s = "lambda.min"))
  }
  rmse_v <- sqrt(mean((y_vec - oof_pred)^2))
  r2_v   <- 1 - sum((y_vec - oof_pred)^2) / sum((y_vec - mean(y_vec))^2)
  tibble(
    feature_set = label_str,
    n_features = ncol(X_full),
    oof_rmse = round(rmse_v, 4),
    oof_r2 = round(r2_v, 4)
  )
}

X_concat <- cbind(bundle$rna_raw, bundle$prot_raw)

bench_tbl <- bind_rows(
  eval_layer_matrix(bundle$rna_raw, "RNA Only"),
  eval_layer_matrix(bundle$prot_raw, "PROT Only"),
  eval_layer_matrix(X_concat, "Concatenated (RNA + PROT)")
)

write_csv(bench_tbl, "results/single_vs_concatenated_cv.csv")
print(bench_tbl)

p_bench <- ggplot(bench_tbl, aes(x = reorder(feature_set, -oof_rmse), y = oof_rmse, fill = feature_set)) +
  geom_col(width = 0.52, show.legend = FALSE) +
  geom_text(aes(label = sprintf("%.3f (R2=%.2f)", oof_rmse, oof_r2)), hjust = -0.08, size = 3.5) +
  coord_flip(ylim = c(0, max(bench_tbl$oof_rmse) * 1.32)) +
  labs(
    title = "5-Fold CV Benchmark: Single Omics Layer vs. Concatenated Layers",
    subtitle = "Fold-isolated median imputation and standardization with elastic-net (alpha = 0.5)",
    x = NULL,
    y = "Out-of-Fold RMSE"
  ) +
  theme_minimal(base_size = 11)

ggsave("results/single_vs_concatenated_rmse.png", plot = p_bench, width = 8.0, height = 4.8, dpi = 300)
