"""Write the figures shown in the README to figures/ (PNG, scale 2, white background).

  figures/volcano_lmm.png                    Figure 2: LMM, BH-FDR per visit
  figures/volcano_paired.png                 paired-difference regression, BH-FDR per visit
  figures/boxplots_significant_proteins.png  Figure 3
  figures/clinical_outcomes.png              clinical outcomes (PPD, CAL, BOP)

Inputs : all three data files (see data/README.md).

Run from the repository root:  python scripts/make_readme_figures.py
"""
import _paths  # noqa: F401  (makes config and pocketx importable)

import numpy as np
import pandas as pd

import config
from pocketx.clinical import calculate_change_scores, load_clinical, reshape_clinical_data
from pocketx.data import load_proteomics, prepare_data_for_analysis
from pocketx.models import add_fdr, fit_lmm_baseline_adjusted, fit_paired_difference
from pocketx.plots import (boxplots_significant_proteins, clinical_outcomes_figure,
                           volcano_lmm, volcano_row)

SCALE = 2


def save_png(fig, name):
    fig.update_layout(template="plotly_white", paper_bgcolor="white")
    fig.write_image(config.FIGURES_DIR / f"{name}.png", scale=SCALE)


def main():
    config.FIGURES_DIR.mkdir(exist_ok=True)
    df, missing_frequency = load_proteomics()
    df_long = prepare_data_for_analysis(df, verbose=False)

    lmm = add_fdr(fit_lmm_baseline_adjusted(df_long, verbose=False))
    paired = add_fdr(fit_paired_difference(df_long))

    save_png(volcano_lmm(lmm), "volcano_lmm")

    # Row B of script 07, with the axes shared with the LMM
    both = pd.concat([lmm, paired])
    x_range = (both["beta_group"].min() - 0.1, both["beta_group"].max() + 0.1)
    y_max = max(-np.log10(both["p_group"].min()) * 1.1, 2)
    n_sig = {tp: int((paired.loc[paired.timepoint == tp, "p_fdr_visit"] < config.FDR_ALPHA).sum())
             for tp in config.POST_TIMEPOINTS}
    title = ("Paired-difference regression: (Gel \u2212 Placebo) ~ (Gel \u2212 Placebo at T0), "
             "t-test (n \u2212 2 df)<br>BH-FDR per visit (92 tests per visit); "
             f"FDR-significant: T1 = {n_sig['T1']}, T2 = {n_sig['T2']}, T3 = {n_sig['T3']}")
    save_png(volcano_row(paired, "p_fdr_visit", title, x_range, y_max), "volcano_paired")

    save_png(boxplots_significant_proteins(lmm, df_long, missing_frequency, lod_line=True),
             "boxplots_significant_proteins")

    change_df = calculate_change_scores(reshape_clinical_data(load_clinical()))
    save_png(clinical_outcomes_figure(change_df), "clinical_outcomes")
    print(f"Saved to {config.FIGURES_DIR}")


if __name__ == "__main__":
    main()
