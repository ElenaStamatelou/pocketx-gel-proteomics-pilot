"""Small-sample check of the gel vs placebo protein analysis.

Compares, for each protein (92) and post-treatment visit (T1, T2, T3):
  1. the manuscript's linear mixed model  NPX ~ Group + NPX_T0 + (1 | patient)  (Wald z-test)
  2. a paired-difference regression  d ~ d_T0  (OLS t-test, n - 2 df), with
     d = NPX(gel site) - NPX(placebo site) in the same patient, plus an exact
     sign-flip permutation test of the intercept (the gel effect).
BH-FDR is applied per visit (92 tests) and across all visits (276 tests), giving four
volcano rows: A = LMM per visit (as in the manuscript), B = paired per visit,
C = LMM across visits, D = paired across visits.

Manuscript: small-sample check (revision).
Inputs : Olink export and sample sheet (see data/README.md).
Outputs: results/paired_difference/lmm_results.csv
         results/paired_difference/paired_difference_results.csv
         results/paired_difference/proteins_raw_p_below_0.01.xlsx  (proteins with raw p < 0.01 in either model)
         results/paired_difference/volcano_lmm_vs_paired_difference.html      (the four volcano rows)
         results/paired_difference/volcano_<A|B|C|D>.png

Run from the repository root:  python scripts/06_paired_difference.py
"""
import _paths  # noqa: F401  (makes config and pocketx importable)

import numpy as np
import pandas as pd

import config
from pocketx.data import load_proteomics, prepare_data_for_analysis
from pocketx.models import add_fdr, fit_lmm_baseline_adjusted, fit_paired_difference
from pocketx.plots import save_figure, volcano_row

OUT = config.RESULTS_DIR / "paired_difference"
LMM_NAME = "Linear mixed model: NPX ~ Group + NPX_T0 + (1 | patient), Wald z-test"
PAIR_NAME = "Paired-difference regression: (Gel \u2212 Placebo) ~ (Gel \u2212 Placebo at T0), t-test (n \u2212 2 df)"
FDR_VISIT = "BH-FDR per visit (92 tests per visit)"
FDR_ALL = "BH-FDR across all visits (276 tests)"
LMM_COLUMNS = ["protein", "timepoint", "n_persons", "beta_group", "beta_group_ci_lower",
               "beta_group_ci_upper", "p_group", "beta_baseline"]


def volcano_axes(lmm, paired):
    """Axis ranges shared by all four rows."""
    both = pd.concat([lmm, paired])
    x_range = (both["beta_group"].min() - 0.1, both["beta_group"].max() + 0.1)
    y_max = max(-np.log10(both["p_group"].min()) * 1.1, 2)
    return x_range, y_max


def excel_table(lmm, paired):
    """Proteins with raw p < 0.01 in either model, as a formatted table."""
    cmp = lmm.merge(paired, on=["protein", "timepoint"], suffixes=("_lmm", "_pair"))
    top = cmp[(cmp.p_group_lmm < 0.01) | (cmp.p_group_pair < 0.01)].sort_values(["timepoint", "p_group_lmm"])
    return pd.DataFrame({
        "Protein": top.protein,
        "Visit": top.timepoint.map(config.TIMEPOINT_LABELS),
        "LMM: n patients": top.n_persons.astype(int),
        "LMM: beta_group": top.beta_group_lmm.round(2),
        "LMM: 95% CI lower": top.beta_group_ci_lower_lmm.round(2),
        "LMM: 95% CI upper": top.beta_group_ci_upper_lmm.round(2),
        "LMM: p (Wald z)": top.p_group_lmm,
        "LMM: p FDR per visit": top.p_fdr_visit_lmm,
        "LMM: p FDR all visits": top.p_fdr_all_lmm,
        "Paired: n patients": top.n_pairs.astype(int),
        "Paired: beta_group": top.beta_group_pair.round(2),
        "Paired: 95% CI lower": top.beta_group_ci_lower_pair.round(2),
        "Paired: 95% CI upper": top.beta_group_ci_upper_pair.round(2),
        "Paired: p (t-test)": top.p_group_pair,
        "Paired: p (permutation)": top.p_perm,
        "Paired: p FDR per visit": top.p_fdr_visit_pair,
        "Paired: p FDR all visits": top.p_fdr_all_pair,
    })


def write_excel(table, path):
    from openpyxl.styles import Alignment, Font
    with pd.ExcelWriter(path, engine="openpyxl") as writer:
        table.to_excel(writer, index=False, sheet_name="raw p < 0.01")
        ws = writer.sheets["raw p < 0.01"]
        for cell in ws[1]:
            cell.font = Font(bold=True)
            cell.alignment = Alignment(wrap_text=True, horizontal="center", vertical="center")
        ws.row_dimensions[1].height = 45
        for i, col in enumerate(table.columns, start=1):
            ws.column_dimensions[ws.cell(1, i).column_letter].width = 13 if i > 2 else 11
            if col.startswith(("LMM: p", "Paired: p")):
                for r in range(2, len(table) + 2):
                    ws.cell(r, i).number_format = "0.0000"
        ws.freeze_panes = "C2"


def main():
    OUT.mkdir(parents=True, exist_ok=True)
    df, _ = load_proteomics()
    df_long = prepare_data_for_analysis(df)

    lmm = fit_lmm_baseline_adjusted(df_long)
    assert lmm["p_group"].notna().all()
    paired = fit_paired_difference(df_long)

    lmm = add_fdr(lmm[LMM_COLUMNS])
    paired = add_fdr(add_fdr(paired), "p_perm", "_perm")
    lmm.to_csv(OUT / "lmm_results.csv", index=False)
    paired.to_csv(OUT / "paired_difference_results.csv", index=False)

    # Four volcano rows
    x_range, y_max = volcano_axes(lmm, paired)
    panels = [
        ("A", LMM_NAME, FDR_VISIT, lmm, "p_fdr_visit", "as in the manuscript"),
        ("B", PAIR_NAME, FDR_VISIT, paired, "p_fdr_visit", ""),
        ("C", LMM_NAME, FDR_ALL, lmm, "p_fdr_all", ""),
        ("D", PAIR_NAME, FDR_ALL, paired, "p_fdr_all", ""),
    ]
    figs = []
    print("\nFDR-significant proteins (T1 / T2 / T3):")
    for key, model, fdr, res, fdr_col, note in panels:
        n_sig = {tp: int((res.loc[res.timepoint == tp, fdr_col] < config.FDR_ALPHA).sum())
                 for tp in config.POST_TIMEPOINTS}
        print(f"  {key}: {fdr}: {n_sig}")
        title = (f"{key}. {model}<br>{fdr}{' \u2014 ' + note if note else ''}; "
                 f"FDR-significant: T1 = {n_sig['T1']}, T2 = {n_sig['T2']}, T3 = {n_sig['T3']}")
        fig = volcano_row(res, fdr_col, title, x_range, y_max)
        figs.append(fig)
        save_figure(fig, str(OUT / f"volcano_{key}"), html=False)

    table = excel_table(lmm, paired)
    write_excel(table, OUT / "proteins_raw_p_below_0.01.xlsx")
    print(f"  Excel rows (raw p < 0.01): {len(table)}")

    plots = "".join(f.to_html(full_html=False, include_plotlyjs=("cdn" if i == 0 else False))
                    for i, f in enumerate(figs))
    page = f"""<!DOCTYPE html><html><head><meta charset="utf-8">
<title>Volcano plots: linear mixed model vs paired-difference regression</title>
<style>body{{font-family:Arial,sans-serif;max-width:1150px;margin:30px auto;padding:0 20px;color:#222;line-height:1.5}}
h1{{font-size:20px}}</style></head><body>
<h1>Volcano plots: linear mixed model vs paired-difference regression</h1>
<p>Y-axis: &minus;log10 of the raw p-value of each model; colour: FDR significance under the correction named in the
title. Axes are the same in all rows. Hover over a point for &beta;, 95% CI and p-values.</p>
{plots}
</body></html>"""
    (OUT / "volcano_lmm_vs_paired_difference.html").write_text(page, encoding="utf-8")
    print(f"Saved to {OUT}")


if __name__ == "__main__":
    main()
