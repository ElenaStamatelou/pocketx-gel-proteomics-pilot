"""Clinical outcomes (PPD, CAL, BOP): PocketX gel vs placebo sites.

Change scores are T0 - T3 (positive = reduction). Continuous outcomes are compared
with a paired t-test or Wilcoxon signed-rank test (chosen by Shapiro-Wilk of the
paired differences); BOP change categories with a Wilcoxon signed-rank test.

Manuscript: Table 3 (clinical outcomes) and the clinical outcome figure.
Inputs : clinical file (see data/README.md).
Outputs: results/table3_clinical_outcomes.csv
         results/clinical_outcomes.html and .png

Run from the repository root:  python scripts/04_clinical_outcomes.py
"""
import _paths  # noqa: F401  (makes config and pocketx importable)

import pandas as pd

import config
from pocketx.clinical import (analyze_clinical_with_normality, calculate_change_scores,
                              load_clinical, reshape_clinical_data)
from pocketx.plots import clinical_outcomes_figure, save_figure


def main():
    config.RESULTS_DIR.mkdir(exist_ok=True)
    clinical_long = reshape_clinical_data(load_clinical())
    print(f"Clinical data shape: {clinical_long.shape}")
    change_df = calculate_change_scores(clinical_long)

    table3 = analyze_clinical_with_normality(change_df)
    table3.to_csv(config.RESULTS_DIR / "table3_clinical_outcomes.csv", index=False)
    with pd.option_context("display.width", 200, "display.max_columns", None):
        print(table3.to_string(index=False))

    fig = clinical_outcomes_figure(change_df)
    save_figure(fig, str(config.RESULTS_DIR / "clinical_outcomes"), scale=2)


if __name__ == "__main__":
    main()
