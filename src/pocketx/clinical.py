"""Clinical outcomes (PPD, CAL, BOP): reshaping, change scores and the gel vs placebo comparison.

Each patient has two sites, one treated with PocketX gel and one with placebo, so
the two groups are compared with paired tests.
"""
import numpy as np
import pandas as pd
from scipy import stats

import config


def load_clinical(data_dir=None):
    """Read the demographics / clinical measurements file (first sheet)."""
    data_dir = data_dir or config.DATA_DIR
    return pd.read_excel(data_dir / config.CLINICAL_FILE)


def reshape_clinical_data(clinical_df):
    """Wide clinical table -> long table with columns Patient ID, timepoint, group, measure, value.

    Values that are missing or marked "did not come" are skipped.
    """
    columns = {"PPD": "{tp} PPD mm({group})", "CAL": "{tp} CAL mm({group})", "BOP": "{tp} BOP ({group})"}
    records = []
    for _, row in clinical_df.iterrows():
        for tp in ["T0", "T3"]:
            for measure, template in columns.items():
                for group in config.CLINICAL_GROUPS:
                    value = row[template.format(tp=tp, group=group)]
                    if pd.notna(value) and value != "did not come":
                        try:
                            value = float(value)
                        except (ValueError, TypeError):
                            continue
                        records.append({"Patient ID": row["Patient ID"], "timepoint": tp,
                                        "group": group, "measure": measure, "value": value})
    return pd.DataFrame(records)


def calculate_change_scores(clinical_long):
    """Change scores per patient, group and measure.

    change     = T0 - T3                (positive = reduction = improvement)
    pct_change = (T0 - T3) / T0 * 100   (NaN when T0 = 0)

    Returns columns: Patient ID, group, measure, T0_value, T3_value, change, pct_change.
    Rows without a change value are dropped.
    """
    pivot_df = clinical_long.pivot_table(index=["Patient ID", "group", "measure"],
                                         columns="timepoint", values="value",
                                         aggfunc="first").reset_index()
    pivot_df["change"] = pivot_df["T0"] - pivot_df["T3"]
    pivot_df["pct_change"] = (pivot_df["T0"] - pivot_df["T3"]) / pivot_df["T0"] * 100
    pivot_df.columns.name = None
    pivot_df = pivot_df.rename(columns={"T0": "T0_value", "T3": "T3_value"})
    return pivot_df.dropna(subset=["change"])


def _paired_comparison(change_df, measure, value_col, outcome, fmt):
    """One row of Table 3 for a continuous outcome.

    Shapiro-Wilk on the paired differences; if normal (p > 0.05) a paired t-test is
    used, otherwise a Wilcoxon signed-rank test. fmt is the number format ("{:.2f}").
    """
    wide = change_df[change_df["measure"] == measure].pivot(
        index="Patient ID", columns="group", values=value_col).dropna()
    px, pl = wide["PocketX"].values, wide["Placebo"].values
    differences = px - pl

    _, shapiro_p = stats.shapiro(differences)
    is_normal = shapiro_p > 0.05
    if is_normal:
        test_used = "Paired T-test"
        _, p_value = stats.ttest_rel(px, pl)
    else:
        test_used = "Wilcoxon"
        _, p_value = stats.wilcoxon(px, pl)

    unit = "%" if value_col == "pct_change" else ""
    return {
        "Measure": measure,
        "Outcome": outcome,
        "Test": test_used,
        "Normal": "Yes" if is_normal else "No",
        "PocketX": f"{fmt.format(np.mean(px))}{unit} ({fmt.format(np.std(px, ddof=1))})",
        "Placebo": f"{fmt.format(np.mean(pl))}{unit} ({fmt.format(np.std(pl, ddof=1))})",
        "Diff (PX-PL)": f"{fmt.format(np.mean(differences))}{unit}",
        "p-value": np.round(p_value, 3),
        "Sig": "*" if p_value < 0.05 else "ns",
    }


def _wilcoxon_nonzero(px, pl):
    """Wilcoxon signed-rank test on the non-zero paired differences (p = 1 if all are zero)."""
    diff = px - pl
    non_zero = diff[diff != 0]
    if len(non_zero) > 0:
        return stats.wilcoxon(non_zero)[1]
    return 1.0


def analyze_clinical_with_normality(change_df):
    """Table 3: clinical outcomes, PocketX gel vs placebo.

    - PPD, CAL (continuous): change (T0-T3) and % change as mean (SD); paired t-test or
      Wilcoxon signed-rank test depending on Shapiro-Wilk of the paired differences.
    - BOP (ordinal): n (%) of sites per change category; Wilcoxon signed-rank test on
      the paired change scores (and on % change).
    """
    results = []

    for measure in ["PPD", "CAL"]:
        results.append(_paired_comparison(change_df, measure, "change", "Change (T0-T3)", "{:.2f}"))
    for measure in ["PPD", "CAL"]:
        results.append(_paired_comparison(change_df, measure, "pct_change", "% Change", "{:.1f}"))

    # --- BOP: absolute change categories ---
    bop_data = change_df[change_df["measure"] == "BOP"].copy()
    bop_data["change_int"] = bop_data["change"].astype(int)
    bop_wide = bop_data.pivot(index="Patient ID", columns="group", values="change_int").dropna()
    p_wilcox = _wilcoxon_nonzero(bop_wide["PocketX"].values, bop_wide["Placebo"].values)

    labels = {2: "Improved by 2", 1: "Improved by 1", 0: "No change"}
    px_group = bop_data[bop_data["group"] == "PocketX"]
    pl_group = bop_data[bop_data["group"] == "Placebo"]
    for change_val in [2, 1, 0]:   # most improvement to no change
        px_count = (px_group["change_int"] == change_val).sum()
        pl_count = (pl_group["change_int"] == change_val).sum()
        first = change_val == 2    # test shown once per block
        results.append({
            "Measure": "BOP",
            "Outcome": f"Change: {labels[change_val]}",
            "Test": "Wilcoxon" if first else "",
            "Normal": "N/A",
            "PocketX": f"{px_count} ({px_count / len(px_group) * 100:.1f}%)" if len(px_group) else "0 (0.0%)",
            "Placebo": f"{pl_count} ({pl_count / len(pl_group) * 100:.1f}%)" if len(pl_group) else "0 (0.0%)",
            "Diff (PX-PL)": "",
            "p-value": np.round(p_wilcox, 3) if first else "",
            "Sig": ("*" if p_wilcox < 0.05 else "ns") if first else "",
        })

    # --- BOP: percentage change categories ---
    def pct_category(pct):
        if pd.isna(pct):
            return "N/A"
        if pct == 100:
            return "100%"
        if pct >= 50:
            return "50-99%"
        if pct > 0:
            return "1-49%"
        return "0%"

    bop_pct = bop_data[["Patient ID", "group", "pct_change"]].copy()
    bop_pct["pct_cat"] = bop_pct["pct_change"].apply(pct_category)

    bop_pct_wide = change_df[change_df["measure"] == "BOP"].pivot(
        index="Patient ID", columns="group", values="pct_change").dropna()
    if len(bop_pct_wide) > 0:
        p_pct = _wilcoxon_nonzero(bop_pct_wide["PocketX"].values, bop_pct_wide["Placebo"].values)
    else:
        p_pct = 1.0

    px_group = bop_pct[bop_pct["group"] == "PocketX"]
    pl_group = bop_pct[bop_pct["group"] == "Placebo"]
    for i, cat in enumerate(["100%", "50-99%", "0%"]):
        px_count = (px_group["pct_cat"] == cat).sum()
        pl_count = (pl_group["pct_cat"] == cat).sum()
        px_share = (px_count / len(px_group) * 100) if len(px_group) > 0 else 0
        pl_share = (pl_count / len(pl_group) * 100) if len(pl_group) > 0 else 0
        results.append({
            "Measure": "BOP",
            "Outcome": f"% Change: {cat}",
            "Test": "Wilcoxon" if i == 0 else "",
            "Normal": "N/A",
            "PocketX": f"{px_count} ({px_share:.1f}%)",
            "Placebo": f"{pl_count} ({pl_share:.1f}%)",
            "Diff (PX-PL)": "",
            "p-value": np.round(p_pct, 3) if i == 0 else "",
            "Sig": ("*" if p_pct < 0.05 else "ns") if i == 0 else "",
        })

    return pd.DataFrame(results)
