"""Protein detection: NPX values per protein against the limit of detection (LOD).

Manuscript: protein detection / missingness (methods and results text).
Inputs : Olink export and sample sheet (see data/README.md).
Outputs: results/protein_detection_T0.html and .png  (NPX per protein at baseline, by group, with LOD)
         results/protein_detection_table.csv         (LOD and missing frequency per protein)

Run from the repository root:  python scripts/01_protein_detection.py
"""
import _paths  # noqa: F401  (makes config and pocketx importable)

import config
from pocketx.data import load_proteomics
from pocketx.detection import npx_mf_per_group
from pocketx.plots import save_figure


def main():
    config.RESULTS_DIR.mkdir(exist_ok=True)
    df, missing_frequency = load_proteomics()

    table = missing_frequency.rename_axis("protein").reset_index()
    table.to_csv(config.RESULTS_DIR / "protein_detection_table.csv", index=False)
    print(f"{len(table)} proteins; {(table['MissingFreq'] > 0).sum()} with missing frequency > 0")

    fig = npx_mf_per_group(df[df["tp"] == config.BASELINE], missing_frequency, "group")
    save_figure(fig, str(config.RESULTS_DIR / "protein_detection_T0"), scale=2)
    print(f"Saved to {config.RESULTS_DIR}")


if __name__ == "__main__":
    main()
