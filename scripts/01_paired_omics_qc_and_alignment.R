library(tidyverse)

dir.create("results", showWarnings = FALSE)
set.seed(42)

# Simulate paired transcriptomic (Layer A, 120 features) and proteomic/metabolomic (Layer B, 80 features)
# across 160 matched samples with two batch/cohort strata and mild missingness
n_samples <- 160L
n_rna <- 120L
n_prot <- 80L

sample_ids <- sprintf("SMP_%03d", seq_len(n_samples))
batch_id <- rep(c("BATCH_1", "BATCH_2"), each = n_samples / 2L)
batch_shift_a <- if_else(batch_id == "BATCH_1", -0.35, 0.35)
batch_shift_b <- if_else(batch_id == "BATCH_1", 0.25, -0.25)

# Latent biological factor driving shared cross-layer signal + outcome y
latent_bio <- rnorm(n_samples, mean = 0, sd = 1)

rna_mat <- matrix(rnorm(n_samples * n_rna, sd = 1), nrow = n_samples, ncol = n_rna) +
  sweep(outer(latent_bio, c(rep(0.65, 10L), rep(0.05, n_rna - 10L))), 1, batch_shift_a, `+`)
colnames(rna_mat) <- sprintf("RNA_%03d", seq_len(n_rna))
rownames(rna_mat) <- sample_ids

prot_mat <- matrix(rnorm(n_samples * n_prot, sd = 1), nrow = n_samples, ncol = n_prot) +
  sweep(outer(latent_bio, c(rep(0.60, 8L), rep(0.05, n_prot - 8L))), 1, batch_shift_b, `+`)
colnames(prot_mat) <- sprintf("PROT_%03d", seq_len(n_prot))
rownames(prot_mat) <- sample_ids

# Inject ~3% missing values into each layer
na_rna <- sample(seq_len(length(rna_mat)), size = round(0.03 * length(rna_mat)))
na_prot <- sample(seq_len(length(prot_mat)), size = round(0.03 * length(prot_mat)))
rna_mat[na_rna] <- NA_real_
prot_mat[na_prot] <- NA_real_

outcome_score <- 1.4 * latent_bio + rnorm(n_samples, sd = 0.85)
binary_status <- if_else(outcome_score > median(outcome_score), 1L, 0L)

qc_summary <- tibble(
  layer = c("Transcriptomics (RNA)", "Proteomics / Metabolomics (PROT)"),
  n_samples = c(n_samples, n_samples),
  n_features = c(n_rna, n_prot),
  missing_pct = round(c(mean(is.na(rna_mat)) * 100, mean(is.na(prot_mat)) * 100), 2),
  mean_abs_batch_shift = round(c(mean(abs(batch_shift_a)), mean(abs(batch_shift_b))), 2)
)

write_csv(qc_summary, "results/multi_omics_qc_summary.csv")
print(qc_summary)

saveRDS(
  list(
    sample_ids = sample_ids,
    batch_id = batch_id,
    rna_raw = rna_mat,
    prot_raw = prot_mat,
    outcome_score = outcome_score,
    binary_status = binary_status
  ),
  "results/paired_omics_raw_bundle.rds"
)

p_qc <- ggplot(qc_summary, aes(x = layer, y = missing_pct, fill = layer)) +
  geom_col(width = 0.45, show.legend = FALSE) +
  geom_text(aes(label = sprintf("%.2f%%", missing_pct)), vjust = -0.35, size = 3.5) +
  scale_y_continuous(limits = c(0, max(c(qc_summary$missing_pct, 2)) * 1.35)) +
  labs(
    title = "Missingness Audit Across Paired Multi-Omics Layers",
    subtitle = sprintf("Matched cohort of n = %d samples across two acquisition batches", n_samples),
    x = NULL,
    y = "Missing Entries (%)"
  ) +
  theme_minimal(base_size = 11)

ggsave("results/multi_omics_missingness.png", plot = p_qc, width = 7.6, height = 4.6, dpi = 300)
