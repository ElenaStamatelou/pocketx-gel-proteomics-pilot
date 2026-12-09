"""Sensitivity analysis: the LMM without samples flagged by the Olink sample QC.

Repeats the baseline-adjusted LMM (script 02) after removing all samples with
SampleQC = WARN in the Olink export, and compares it with the analysis of all samples.
Models whose p-value is missing after the standard fit (patient variance at 0) are
refitted with other optimisers before the FDR correction.

Manuscript: sensitivity analysis (revision).
Inputs : Olink export and sample sheet (see data/README.md).
Outputs: results/qc_sensitivity/lmm_all_samples.csv
         results/qc_sensitivity/lmm_without_qc_warnings.csv
         results/qc_sensitivity/comparison_with_vs_without_qc.csv
         results/qc_sensitivity/volcano_with_qc_warnings.png
         results/qc_sensitivity/volcano_without_qc_warnings.png / .html
         results/qc_sensitivity/volcano_comparison_with_vs_without_qc.png / .html

Run from the repository root:  python scripts/06_sensitivity_qc_warnings.py
"""
import _paths  # noqa: F401  (makes config and pocketx importable)

import numpy as np
import pandas as pd

import config
from pocketx.data import load_olink_raw, load_proteomics, prepare_data_for_analysis
from pocketx.models import add_bonferroni, add_fdr, fit_lmm_baseline_adjusted, refit_missing_p
from pocketx.plots import save_figure, volcano_lmm, volcano_qc_comparison

OUT = config.RESULTS_DIR / "qc_sensitivity"
COLUMNS = ["protein", "timepoint", "n_obs", "n_persons", "beta_group", "beta_group_ci_lower",
           "beta_group_ci_upper", "p_group", "p_fdr_visit", "p_bonferroni_visit",
           "significant_fdr", "beta_baseline"]


def main():
    OUT.mkdir(parents=True, exist_ok=True)
    df, _ = load_proteomics()

    # Samples with an Olink QC warning
    raw = load_olink_raw()
    warn_ids = sorted(raw.loc[raw["SampleQC"] == "WARN", "SampleID"].unique())
    warn_in_data = df.index.isin(warn_ids)
    print(f"Samples with SampleQC = WARN: {int(warn_in_data.sum())} "
          f"(per visit: {df[warn_in_data]['tp'].value_counts().sort_index().to_dict()})")

    # All samples (= manuscript analysis)
    print("\n### ALL SAMPLES")
    long_all = prepare_data_for_analysis(df)
    res_all = fit_lmm_baseline_adjusted(long_all)
    assert res_all["p_group"].notna().all()
    res_all = add_bonferroni(add_fdr(res_all))

    # Without QC-warning samples
    print("\n### WITHOUT QC-WARNING SAMPLES")
    long_noqc = prepare_data_for_analysis(df[~warn_in_data])
    res_noqc = refit_missing_p(fit_lmm_baseline_adjusted(long_noqc), long_noqc)
    res_noqc = add_bonferroni(add_fdr(res_noqc))
    print(f"FDR-significant: {int(res_all['significant_fdr'].sum())} (all) vs "
          f"{int(res_noqc['significant_fdr'].sum())} (without QC warnings)")

    res_all[COLUMNS].to_csv(OUT / "lmm_all_samples.csv", index=False)
    res_noqc[COLUMNS].to_csv(OUT / "lmm_without_qc_warnings.csv", index=False)

    # Volcano plots with shared axes, so that the two can be compared by eye
    both = pd.concat([res_all, res_noqc])
    pad = (both["beta_group"].max() - both["beta_group"].min()) * 0.1
    x_range = [both["beta_group"].min() - pad, both["beta_group"].max() + pad]
    y_range = [0, max(float(np.nanmax(-np.log10(both["p_group"].astype(float)))) * 1.1, 2.0)]
    fig_all = volcano_lmm(res_all, "(all samples, with QC warnings)", x_range, y_range)
    fig_noqc = volcano_lmm(res_noqc, "(without QC-warning samples)", x_range, y_range)
    save_figure(fig_noqc, str(OUT / "volcano_without_qc_warnings"), html=False)
    save_figure(fig_all, str(OUT / "volcano_with_qc_warnings"), html=False)

    page = ("<!DOCTYPE html><html><head><meta charset='utf-8'>"
            "<title>Volcano plots: with vs without QC-warning samples</title>"
            "<style>body{font-family:Arial,sans-serif;max-width:1100px;margin:20px auto;color:#222}"
            "h2{margin:30px 0 0}p{font-size:14px}</style></head><body>"
            "<h1>LMM volcano plots: with and without Olink QC-warning samples</h1>"
            f"<p>{int(warn_in_data.sum())} samples with SampleQC = WARN are removed in the bottom plot. "
            "Both plots use the same axes.</p>"
            "<h2>A. All samples (with QC warnings), as in the manuscript</h2>"
            + fig_all.to_html(full_html=False, include_plotlyjs="cdn")
            + "<h2>B. Without QC-warning samples</h2>"
            + fig_noqc.to_html(full_html=False, include_plotlyjs=False)
            + "</body></html>")
    (OUT / "volcano_without_qc_warnings.html").write_text(page, encoding="utf-8")

    # Comparison volcano (both analyses in the same panels)
    fig_cmp, comparison = volcano_qc_comparison(res_all, res_noqc)
    comparison.to_csv(OUT / "comparison_with_vs_without_qc.csv", index=False)
    save_figure(fig_cmp, str(OUT / "volcano_comparison_with_vs_without_qc"))

    # Short text summary
    show = ["protein", "timepoint", "n_obs_all", "n_obs_noqc", "beta_group_all", "beta_group_noqc",
            "p_group_all", "p_group_noqc", "p_fdr_visit_all", "p_fdr_visit_noqc"]
    either = comparison[comparison["significant_fdr_all"] | comparison["significant_fdr_noqc"]]
    print("\nFDR-significant in either analysis:")
    print(either.sort_values(["timepoint", "p_group_noqc"])[show].round(4).to_string(index=False))
    for tp in config.POST_TIMEPOINTS:
        d = comparison[comparison["timepoint"] == tp]
        print(f"{tp}: beta correlation all vs no-QC r = {d['beta_group_all'].corr(d['beta_group_noqc']):.3f}; "
              f"nominal p<0.05: {(d['p_group_all'] < 0.05).sum()} vs {(d['p_group_noqc'] < 0.05).sum()}")
    print(f"\nSaved to {OUT}")


if __name__ == "__main__":
    main()
