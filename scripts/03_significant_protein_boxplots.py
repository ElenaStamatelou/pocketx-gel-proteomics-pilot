"""Box plots of the FDR-significant proteins, gel vs placebo at every visit.

Manuscript: Figure 3.
The significant proteins come from the baseline-adjusted LMM (BH-FDR per visit),
which is refitted here (same code as script 02).
Inputs : Olink export and sample sheet (see data/README.md).
Outputs: results/figure3_boxplots_significant.html and .png

Run from the repository root:  python scripts/03_significant_protein_boxplots.py
"""
import _paths  # noqa: F401  (makes config and pocketx importable)

import config
from pocketx.data import load_proteomics, prepare_data_for_analysis
from pocketx.models import add_fdr, fit_lmm_baseline_adjusted
from pocketx.plots import boxplots_significant_proteins, save_figure


def main():
    config.RESULTS_DIR.mkdir(exist_ok=True)
    df, missing_frequency = load_proteomics()
    df_long = prepare_data_for_analysis(df, verbose=False)
    results = add_fdr(fit_lmm_baseline_adjusted(df_long, verbose=False))

    fig = boxplots_significant_proteins(results, df_long, missing_frequency, lod_line=True)
    if fig is not None:
        save_figure(fig, str(config.RESULTS_DIR / "figure3_boxplots_significant"))
        print(f"Saved to {config.RESULTS_DIR}")


if __name__ == "__main__":
    main()
