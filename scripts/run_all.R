pipeline_scripts <- c(
  "scripts/01_paired_omics_qc_and_alignment.R",
  "scripts/02_cross_layer_correlation_audit.R",
  "scripts/03_single_vs_concatenated_cv.R",
  "scripts/04_bootstrap_feature_stability_across_layers.R"
)

for (scr in pipeline_scripts) {
  message("=== Running: ", scr, " ===")
  t0 <- proc.time()
  status <- system2("Rscript", args = scr)
  elapsed <- (proc.time() - t0)[["elapsed"]]
  if (!identical(status, 0L)) {
    stop("Pipeline failed on script: ", scr, " (exit status ", status, ")", call. = FALSE)
  }
  message(sprintf("Completed %s in %.2fs\n", scr, elapsed))
}

message("All multi-omics integration and biomarker QC pipeline scripts completed successfully.")
