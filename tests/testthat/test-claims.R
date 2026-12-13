test_that("concatenating RNA and protein layers improves out-of-fold prediction", {
  d <- read_result("single_vs_concatenated_cv.csv")
  concat <- row_where(d, "feature_set", "Concatenated")
  singles <- d[!grepl("Concatenated", d$feature_set), ]
  expect_gt(concat$oof_r2, max(singles$oof_r2))
  expect_lt(concat$oof_rmse, min(singles$oof_rmse))
  expect_equal(concat$n_features, sum(singles$n_features))
})

test_that("cross-layer correlations, stability and QC values are valid", {
  cc <- read_result("cross_layer_top50_correlations.csv")
  expect_equal(cc$abs_r, abs(cc$pearson_r))
  expect_true(all(cc$abs_r <= 1))
  st <- read_result("multi_omics_bootstrap_stability.csv")
  expect_unit_interval(st$selection_freq)
  expect_setequal(unique(st$layer), c("RNA", "PROT"))
  qc <- read_result("multi_omics_qc_summary.csv")
  expect_true(all(qc$missing_pct >= 0 & qc$missing_pct <= 100))
})
