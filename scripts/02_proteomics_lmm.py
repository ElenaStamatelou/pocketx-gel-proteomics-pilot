"""Baseline-adjusted linear mixed model for gel vs placebo, per protein and visit.

Model: NPX_Tx ~ Group + NPX_T0 + (1 | patient), reference group Placebo, REML.
For each of the 92 proteins at T1, T2 and T3. p-values adjusted with
Benjamini-Hochberg FDR per visit.

Manuscript: Figure 2 (volcano plot) and Table 4 (FDR-significant proteins).
Inputs : Olink export and sample sheet (see data/README.md).
Outputs: results/lmm_results.csv          (full results, every protein x visit)
         results/table4_significant.csv   (FDR-significant proteins, Table 4)
         results/figure2_volcano_lmm.html and .png

Run from the repository root:  python scripts/02_proteomics_lmm.py
"""
import _paths  # noqa: F401  (makes config and pocketx importable)

import numpy as np

import config
from pocketx.data import load_proteomics, prepare_data_for_analysis
from pocketx.models import add_bonferroni, add_fdr, fit_lmm_baseline_adjusted
from pocketx.plots import save_figure, volcano_lmm

TABLE4_COLUMNS = ["protein", "timepoint", "n_persons", "beta_group", "beta_group_ci_lower",
                  "beta_group_ci_upper", "p_group", "p_fdr_visit", "beta_baseline"]


def main():
    config.RESULTS_DIR.mkdir(exist_ok=True)
    df, _ = load_proteomics()
    df_long = prepare_data_for_analysis(df)

    results = fit_lmm_baseline_adjusted(df_long)
    assert results["p_group"].notna().all(), "some models returned no p-value"
    results = add_bonferroni(add_fdr(results))
    results.to_csv(config.RESULTS_DIR / "lmm_results.csv", index=False)

    print(f"FDR-significant (BH, per visit): {int(results['significant_fdr'].sum())}")
    print(f"Nominally significant (p < 0.05): {int((results['p_group'] < 0.05).sum())}")
    for tp in config.POST_TIMEPOINTS:
        sig = results[(results["timepoint"] == tp) & results["significant_fdr"]]
        if len(sig):
            p_max = sig["p_group"].max()
            print(f"  {tp}: {len(sig)} significant, largest raw p = {p_max:.6f} (-log10 = {-np.log10(p_max):.2f})")
        else:
            print(f"  {tp}: none significant")

    table4 = (results[results["significant_fdr"]]
              .sort_values(["timepoint", "p_fdr_visit"])[TABLE4_COLUMNS])
    table4.to_csv(config.RESULTS_DIR / "table4_significant.csv", index=False)
    print(table4[["protein", "timepoint", "beta_group", "p_fdr_visit"]].to_string(index=False))

    fig = volcano_lmm(results)
    save_figure(fig, str(config.RESULTS_DIR / "figure2_volcano_lmm"))


if __name__ == "__main__":
    main()
