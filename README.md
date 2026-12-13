# Multi-Omics Integration & Biomarker QC in R

[![Reproduce pipeline](https://github.com/seren-aitchison/multi-omics-integration-and-biomarker-qc/actions/workflows/reproduce.yml/badge.svg)](https://github.com/seren-aitchison/multi-omics-integration-and-biomarker-qc/actions/workflows/reproduce.yml)

Reproducible R pipeline for **paired multi-layer omics QC**, **cross-layer correlation profiling**, **single-layer vs. concatenated cross-validated prediction**, and **bootstrap feature selection stability** across transcriptomic (`RNA`) and proteomic/metabolomic (`PROT`) layers.

## Scientific Focus & Key Takeaways

* **Paired Layer QC:** Audits missingness rates and acquisition batch shifts across matched samples prior to integration.
* **Cross-Omics Concordance:** Profiles pairwise correlations between top-variable `RNA` and `PROT` features to expose shared latent variation.
* **Integration & Feature Stability:** Evaluates fold-isolated elastic-net CV performance for single layers vs. concatenated matrices and tracks bootstrap Lasso selection frequency across layers.

## Pipeline Modules

* `scripts/run_all.R` — Runs all multi-omics scripts sequentially with timing and non-zero exit checks.
* `scripts/01_paired_omics_qc_and_alignment.R` — Generates matched RNA and PROT matrices with batch shifts and missingness and exports QC summaries (`results/multi_omics_qc_summary.csv`, `results/paired_omics_raw_bundle.rds`, `results/multi_omics_missingness.png`).
* `scripts/02_cross_layer_correlation_audit.R` — Computes cross-layer Pearson correlations across top-variable features (`results/cross_layer_top50_correlations.csv`, `results/cross_layer_correlation_heatmap.png`).
* `scripts/03_single_vs_concatenated_cv.R` — Benchmarks 5-fold CV elastic-net performance for RNA only, PROT only, and concatenated layers (`results/single_vs_concatenated_cv.csv`, `results/single_vs_concatenated_rmse.png`).
* `scripts/04_bootstrap_feature_stability_across_layers.R` — Evaluates bootstrap Lasso selection frequencies across concatenated features (`results/multi_omics_bootstrap_stability.csv`, `results/multi_omics_top15_stability.png`).

## Methodological Safeguards & Caveats

* Imputation and scaling parameters are estimated strictly inside cross-validation training folds during predictive benchmarking.
* Uses a paired multi-layer synthetic cohort with shared latent signal to test integration and stability mechanics cleanly and reproducibly.

## Reproducibility

    Rscript scripts/run_all.R

## Tests

`tests/testthat/` checks the claims in this README against the regenerated `results/`: models beat their baselines, error-rate and uncertainty summaries are valid, and summary tables agree with the detailed tables they come from. CI runs these tests after every full pipeline run.

    Rscript tests/run_tests.R

## Licence

Code is released under the [MIT Licence](LICENSE). To cite this repository, use [`CITATION.cff`](CITATION.cff).

Third-party datasets used or bundled by this project (for example R package datasets such as survival::lung or ISLR2::NCI60) remain under their original licences and are not covered by this licence.
