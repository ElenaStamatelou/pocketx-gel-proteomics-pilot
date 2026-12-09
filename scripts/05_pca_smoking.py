"""Exploratory PCA of the patient protein profiles, coloured by smoking status.

PCA (standardised features, mean NPX per patient and group) on
  (a) the 92 proteins only, and
  (b) the proteins plus the clinical features (T0 value, change and % change of PPD, CAL, BOP).
Each PCA is drawn twice: coloured by smoking status (current smoking status in the
clinical file) and, for reference, coloured by Gel / Placebo.
This analysis is exploratory.

Inputs : Olink export, sample sheet and clinical file (see data/README.md).
Outputs: results/pca_<proteins|proteins_clinical>_<smoking|group>.html and .png
         results/pca_<proteins|proteins_clinical>_loadings.csv

Run from the repository root:  python scripts/05_pca_smoking.py
"""
import _paths  # noqa: F401  (makes config and pocketx importable)

import config
from pocketx.clinical import (calculate_change_scores, load_clinical, reshape_clinical_data)
from pocketx.data import load_proteomics, prepare_data_for_analysis
from pocketx.pca import run_pca
from pocketx.plots import save_figure

SMOKING_COLUMN = "Current Smoking status"


def main():
    config.RESULTS_DIR.mkdir(exist_ok=True)
    df, _ = load_proteomics()
    df_long = prepare_data_for_analysis(df, verbose=False)

    clinical = load_clinical()
    change_df = calculate_change_scores(reshape_clinical_data(clinical))
    smoking = clinical.set_index("Patient ID")[SMOKING_COLUMN].map({0: "Non-smoker", 1: "Current smoker"})

    runs = {"proteins": dict(), "proteins_clinical": dict(change_df=change_df, include_clinical=True)}
    for name, kwargs in runs.items():
        print("=" * 70)
        by_smoking = run_pca(df_long, patient_labels=smoking, label_name="by smoking status", **kwargs)
        by_group = run_pca(df_long, **kwargs)
        save_figure(by_smoking["figure"], str(config.RESULTS_DIR / f"pca_{name}_smoking"), scale=2)
        save_figure(by_group["figure"], str(config.RESULTS_DIR / f"pca_{name}_group"), scale=2)
        by_group["loadings"].to_csv(config.RESULTS_DIR / f"pca_{name}_loadings.csv", index=False)
        print("Top 10 features driving PC1:")
        print(by_group["loadings"].head(10).to_string(index=False))


if __name__ == "__main__":
    main()
