"""Write the figures shown in the README to figures/ (PNG, scale 2, white background).

  figures/volcano_lmm.png                    Figure 2: LMM, BH-FDR per visit
  figures/boxplots_significant_proteins.png  Figure 3
  figures/clinical_outcomes.png              clinical outcomes (PPD, CAL, BOP)

Inputs : all three data files (see data/README.md).

Run from the repository root:  python scripts/make_readme_figures.py
"""
import _paths  # noqa: F401  (makes config and pocketx importable)

import config
from pocketx.clinical import calculate_change_scores, load_clinical, reshape_clinical_data
from pocketx.data import load_proteomics, prepare_data_for_analysis
from pocketx.models import add_fdr, fit_lmm_baseline_adjusted
from pocketx.plots import (boxplots_significant_proteins, clinical_outcomes_figure,
                           volcano_lmm)

SCALE = 2


def save_png(fig, name):
    fig.update_layout(template="plotly_white", paper_bgcolor="white")
    fig.write_image(config.FIGURES_DIR / f"{name}.png", scale=SCALE)


def main():
    config.FIGURES_DIR.mkdir(exist_ok=True)
    df, missing_frequency = load_proteomics()
    df_long = prepare_data_for_analysis(df, verbose=False)

    lmm = add_fdr(fit_lmm_baseline_adjusted(df_long, verbose=False))

    save_png(volcano_lmm(lmm), "volcano_lmm")

    save_png(boxplots_significant_proteins(lmm, df_long, missing_frequency, lod_line=True),
             "boxplots_significant_proteins")

    change_df = calculate_change_scores(reshape_clinical_data(load_clinical()))
    save_png(clinical_outcomes_figure(change_df), "clinical_outcomes")
    print(f"Saved to {config.FIGURES_DIR}")


if __name__ == "__main__":
    main()
