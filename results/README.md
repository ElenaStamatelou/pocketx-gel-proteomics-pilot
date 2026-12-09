# Results

Summary-level results of the analyses (one row per protein × visit, or per clinical outcome). No participant-level
data are included. All files are produced by the scripts in `scripts/`.

## Primary analysis

| File | Content | Script |
|---|---|---|
| `lmm_results.csv` | Linear mixed model, all 92 proteins × 3 visits (T1–T3) | `02_proteomics_lmm.py` |
| `table4_significant.csv` | Proteins with p<sub>FDR</sub> < 0.05 (per visit) in the linear mixed model (Table 4) | `02_proteomics_lmm.py` |
| `table3_clinical_outcomes.csv` | Clinical outcomes, gel vs placebo, T0 to T3 (Table 3) | `04_clinical_outcomes.py` |
| `protein_detection_table.csv` | Limit of detection (LOD, NPX) and proportion of samples below the LOD (`MissingFreq`) per protein | `01_protein_detection.py` |

## Supplementary analyses

| File | Content | Script |
|---|---|---|
| `qc_sensitivity/lmm_without_qc_warnings.csv` | Linear mixed model without the samples flagged by Olink sample QC | `05_sensitivity_qc_warnings.py` |
| `qc_sensitivity/comparison_with_vs_without_qc.csv` | Side-by-side estimates with and without the QC-flagged samples | `05_sensitivity_qc_warnings.py` |
| `qc_sensitivity/volcano_comparison_with_vs_without_qc.html` | Interactive volcano plot of both analyses | `05_sensitivity_qc_warnings.py` |
| `paired_difference/paired_difference_results.csv` | Paired-difference regression and exact sign-flip permutation, all 92 proteins × 3 visits | `06_paired_difference.py` |
| `paired_difference/proteins_raw_p_below_0.01.xlsx` | Proteins with unadjusted p < 0.01 in either model, both models side by side | `06_paired_difference.py` |
| `paired_difference/volcano_lmm_vs_paired_difference.html` | Interactive volcano plots: both models, FDR per visit and across all visits | `06_paired_difference.py` |

## Column definitions

| Column | Definition |
|---|---|
| `protein`, `timepoint` | Olink assay; visit (T1 = 1 week, T2 = 3 weeks, T3 = 6 weeks) |
| `n_persons` / `n_pairs` | Number of patients in the model (paired model: patients with both sites at the visit and at T0) |
| `n_obs` | Number of sites (observations) in the mixed model |
| `beta_group` | Gel − placebo difference in NPX (log2 scale), adjusted for baseline; positive = higher at gel sites |
| `beta_group_ci_lower`, `beta_group_ci_upper` | 95% confidence interval of `beta_group` (Wald for the mixed model, t-distribution for the paired model) |
| `p_group` | Unadjusted p-value of `beta_group` (Wald z-test for the mixed model, t-test for the paired model) |
| `beta_baseline`, `p_baseline` | Coefficient of the baseline term (NPX at T0, or the T0 gel − placebo difference) and its p-value |
| `random_intercept_var` | Estimated between-patient variance (mixed model) |
| `p_perm` | Exact sign-flip permutation p-value (paired model) |
| `p_fdr_visit` | Benjamini–Hochberg adjusted p-value across the 92 proteins of the same visit |
| `p_fdr_all` | Benjamini–Hochberg adjusted p-value across all 276 tests (92 proteins × 3 visits) |
| `significant_fdr` | `p_fdr_visit` < 0.05 |
| `p_fdr_visit_perm`, `p_fdr_all_perm`, `significant_fdr_perm` | As above, applied to `p_perm` |
| `reference_group`, `comparison_group` | Placebo (reference) and Gel |
| suffix `_all` / `_noqc` | In `comparison_with_vs_without_qc.csv`: all samples / without QC-flagged samples |
| `logp_*`, `col_*` | Plotting helpers in `comparison_with_vs_without_qc.csv` (−log10 p; point colour) |

Table 3 columns: `PocketX` and `Placebo` give mean (SD) for continuous outcomes and n (%) for BI categories;
`Diff (PX-PL)` is the gel − placebo difference; `Test` is the paired test used; `Normal` is the Shapiro–Wilk result
for the paired differences.
