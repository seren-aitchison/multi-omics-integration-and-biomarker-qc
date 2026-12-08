# Multi-Omics Integration & Biomarker QC in R

Reproducible R pipeline for **paired multi-layer omics QC**, **cross-layer correlation profiling**, **single-layer vs. concatenated cross-validated prediction**, and **bootstrap feature selection stability** across transcriptomic (`RNA`) and proteomic/metabolomic (`PROT`) features.

## Scientific Focus & Key Takeaways

* **Paired Layer QC:** Audits missingness and batch shifts across matched samples before downstream modeling.
* **Cross-Omics Concordance:** Maps pairwise correlations across high-variance features from both layers to highlight shared biological covariation.
* **Integration vs. Feature Stability:** Compares out-of-fold RMSE and R-squared for single layers vs. concatenated matrices under fold-isolated preprocessing, and tracks bootstrap Lasso selection consistency across layers.

## Pipeline Modules

* `scripts/run_all.R` — Runs all multi-omics scripts sequentially with timing and error checks.
* `scripts/01_paired_omics_qc_and_alignment.R` — Generates matched RNA and PROT matrices with batch shifts and missingness and saves QC summaries (`results/multi_omics_qc_summary.csv`, `results/paired_omics_raw_bundle.rds`, `results/multi_omics_missingness.png`).
* `scripts/02_cross_layer_correlation_audit.R` — Computes cross-layer Pearson correlations across top-variable features (`results/cross_layer_top50_correlations.csv`, `results/cross_layer_correlation_heatmap.png`).
* `scripts/03_single_vs_concatenated_cv.R` — Benchmarks 5-fold CV elastic-net performance for RNA only, PROT only, and concatenated layers (`results/single_vs_concatenated_cv.csv`, `results/single_vs_concatenated_rmse.png`).
* `scripts/04_bootstrap_feature_stability_across_layers.R` — Evaluates bootstrap Lasso selection frequencies across concatenated features (`results/multi_omics_bootstrap_stability.csv`, `results/multi_omics_top15_stability.png`).

## Methodological Safeguards & Caveats

* Cross-validation imputation and scaling are fit inside training folds to prevent data leakage.
* Uses a structured multi-layer simulation with known shared latent signal to benchmark integration and stability workflows reproducibly.

## Reproducibility

    Rscript scripts/run_all.R
