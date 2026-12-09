"""Figures: volcano plots, box plots of significant proteins and clinical outcome plots."""
import numpy as np
import pandas as pd
import plotly.graph_objects as go
from plotly.subplots import make_subplots

import config

COLOUR_GEL_HIGHER = "red"
COLOUR_PLACEBO_HIGHER = "darkgreen"
COLOUR_NS = "lightgray"


def save_figure(fig, path_stem, scale=3, html=True, png=True):
    """Write a plotly figure as <path_stem>.png and/or <path_stem>.html."""
    if html:
        fig.write_html(f"{path_stem}.html", include_plotlyjs="cdn")
    if png:
        fig.write_image(f"{path_stem}.png", scale=scale)


def _legend_entries():
    return [
        ("Higher in Gel (p<sub>FDR</sub> < 0.05)", COLOUR_GEL_HIGHER),
        ("Higher in Placebo (p<sub>FDR</sub> < 0.05)", COLOUR_PLACEBO_HIGHER),
        ("Not significant", COLOUR_NS),
    ]


# ---------------------------------------------------------------------------
# Figure 2: volcano plot of the baseline-adjusted LMM
# ---------------------------------------------------------------------------
def volcano_lmm(results_df, title_suffix="(LMM Baseline-Adjusted)", x_range=None, y_range=None):
    """Volcano plot of the LMM results, one panel per visit.

    X axis: group effect (beta, Gel vs Placebo). Y axis: -log10 of the raw p-value.
    Colour: significance after BH-FDR per visit (red = higher in gel,
    green = higher in placebo, grey = not significant). Significant proteins are labelled.
    x_range / y_range override the automatic shared axis ranges.
    """
    timepoints = sorted(results_df["timepoint"].unique())
    n_tp = len(timepoints)
    fig = make_subplots(rows=1, cols=n_tp, subplot_titles=list(timepoints),
                        horizontal_spacing=0.08, vertical_spacing=0.15)

    # Shared axis ranges
    effects = results_df["beta_group"].dropna()
    log_p_all = -np.log10(results_df["p_group"].replace(0, 1e-300))
    x_padding = (effects.max() - effects.min()) * 0.1 if effects.max() != effects.min() else 0.1
    x_min, x_max = effects.min() - x_padding, effects.max() + x_padding
    y_max = max(log_p_all.max() * 1.1, 2.0)
    if x_range is not None:
        x_min, x_max = x_range
    if y_range is not None:
        y_max = y_range[1]

    for col, tp in enumerate(timepoints, start=1):
        tp_data = results_df[results_df["timepoint"] == tp]
        log_p = -np.log10(tp_data["p_group"].replace(0, 1e-300))
        sig = tp_data[tp_data["significant_fdr"]]

        colours = []
        for is_sig, effect in zip(tp_data["significant_fdr"], tp_data["beta_group"]):
            if is_sig and effect > 0:
                colours.append(COLOUR_GEL_HIGHER)
            elif is_sig and effect < 0:
                colours.append(COLOUR_PLACEBO_HIGHER)
            else:
                colours.append(COLOUR_NS)

        hover = [(f"<b>{r['protein']}</b><br>Beta: {r['beta_group']:.2f}<br>"
                  f"p-value (raw): {r['p_group']:.4f}<br>p-value (FDR): {r['p_fdr_visit']:.4f}<br>"
                  f"Baseline coef: {r['beta_baseline']:.2f}<br>n = {r['n_obs']}")
                 for _, r in tp_data.iterrows()]

        fig.add_trace(go.Scatter(
            x=tp_data["beta_group"], y=log_p, mode="markers",
            marker=dict(color=colours, size=8, opacity=0.7, line=dict(width=0.5, color="black")),
            text=tp_data["protein"], hovertemplate="%{hovertext}<extra></extra>",
            hovertext=hover, showlegend=False), row=1, col=col)
        fig.add_vline(x=0, line_dash="dot", line_color="gray", opacity=0.3, row=1, col=col)

        for _, r in sig.iterrows():
            fig.add_annotation(x=r["beta_group"], y=-np.log10(max(r["p_group"], 1e-300)),
                               text=r["protein"], showarrow=False,
                               font=dict(size=9, color="black"), yshift=10, row=1, col=col)

        fig.update_xaxes(title_text="Beta", row=1, col=col, range=[x_min, x_max])
        fig.update_yaxes(title_text="-log10(p)" if col == 1 else "", row=1, col=col, range=[0, y_max])

    for name, colour in _legend_entries():
        fig.add_trace(go.Scatter(x=[None], y=[None], mode="markers", name=name, showlegend=True,
                                 marker=dict(color=colour, size=10, line=dict(width=0.5, color="black"))))

    n_sig = int(results_df["significant_fdr"].sum())
    fig.update_layout(
        title=(f"Linear Mixed Model: Baseline-Adjusted Treatment Effect {title_suffix}<br>"
               f"NPX ~ Group + NPX_T0 + (1|PersonID), FDR-significant: {n_sig}"),
        width=350 * n_tp, height=450, showlegend=True,
        legend=dict(orientation="h", yanchor="bottom", y=-0.25, xanchor="center", x=0.5))
    return fig


# ---------------------------------------------------------------------------
# Volcano rows of the small-sample check (LMM vs paired-difference regression)
# ---------------------------------------------------------------------------
def volcano_row(res, fdr_col, title, x_range, y_max):
    """One row of volcano plots (T1-T3) coloured by the significance of `fdr_col` < 0.05.

    Same style as Figure 2, white template. x_range = (min, max) and y_max are
    shared between rows so that the rows can be compared.
    """
    tps = config.POST_TIMEPOINTS
    fig = make_subplots(rows=1, cols=3, subplot_titles=[config.TIMEPOINT_LABELS[t] for t in tps],
                        horizontal_spacing=0.07)
    for c, tp in enumerate(tps, start=1):
        d = res[res["timepoint"] == tp]
        sig = d[fdr_col] < config.FDR_ALPHA
        colour = np.where(sig & (d["beta_group"] > 0), COLOUR_GEL_HIGHER,
                          np.where(sig & (d["beta_group"] < 0), COLOUR_PLACEBO_HIGHER, COLOUR_NS))
        hover = [f"<b>{r.protein}</b><br>Beta: {r.beta_group:.2f} "
                 f"[{r.beta_group_ci_lower:.2f}, {r.beta_group_ci_upper:.2f}]<br>"
                 f"p (raw): {r.p_group:.4f}<br>p (FDR): {getattr(r, fdr_col):.4f}"
                 for r in d.itertuples()]
        fig.add_trace(go.Scatter(
            x=d["beta_group"], y=-np.log10(d["p_group"]), mode="markers",
            marker=dict(color=colour, size=8, opacity=0.75, line=dict(width=0.5, color="black")),
            hovertext=hover, hovertemplate="%{hovertext}<extra></extra>", showlegend=False),
            row=1, col=c)
        fig.add_vline(x=0, line_dash="dot", line_color="gray", opacity=0.3, row=1, col=c)
        for r in d[sig].itertuples():
            fig.add_annotation(x=r.beta_group, y=-np.log10(r.p_group), text=r.protein,
                               showarrow=False, font=dict(size=9), yshift=10, row=1, col=c)
        fig.update_xaxes(title_text="Beta (Gel \u2212 Placebo, NPX)", range=list(x_range), row=1, col=c)
        fig.update_yaxes(title_text="\u2212log10(p)" if c == 1 else "", range=[0, y_max], row=1, col=c)
    for name, colr in _legend_entries():
        fig.add_trace(go.Scatter(x=[None], y=[None], mode="markers", name=name,
                                 marker=dict(color=colr, size=10, line=dict(width=0.5, color="black"))))
    fig.update_layout(title=dict(text=title, font=dict(size=14)), width=1100, height=470,
                      template="plotly_white", margin=dict(t=110),
                      legend=dict(orientation="h", yanchor="bottom", y=-0.3, xanchor="center", x=0.5))
    return fig


# ---------------------------------------------------------------------------
# Sensitivity analysis: volcano of all samples vs without QC-warning samples
# ---------------------------------------------------------------------------
def volcano_qc_comparison(res_all, res_noqc):
    """Volcano plot with both analyses in the same panels.

    Open circle = all samples, filled circle = without QC-warning samples,
    a grey line joins the two estimates of the same protein.
    Returns (figure, merged comparison table).
    """
    m = res_all.merge(res_noqc, on=["protein", "timepoint"], suffixes=("_all", "_noqc"))
    for s in ("_all", "_noqc"):
        m[f"logp{s}"] = -np.log10(m[f"p_group{s}"].replace(0, 1e-300))
        m[f"col{s}"] = np.where(~m[f"significant_fdr{s}"], COLOUR_NS,
                                np.where(m[f"beta_group{s}"] > 0, COLOUR_GEL_HIGHER, COLOUR_PLACEBO_HIGHER))

    tps = sorted(m["timepoint"].unique())
    xs = pd.concat([m["beta_group_all"], m["beta_group_noqc"]])
    pad = (xs.max() - xs.min()) * 0.1
    xr = [xs.min() - pad, xs.max() + pad]
    yr = [0, max(pd.concat([m["logp_all"], m["logp_noqc"]]).max() * 1.1, 2.0)]

    fig = make_subplots(rows=1, cols=len(tps), subplot_titles=tps, horizontal_spacing=0.08)
    for c, tp in enumerate(tps, start=1):
        d = m[m["timepoint"] == tp]
        # connecting lines (one trace, separated by None)
        lx, ly = [], []
        for _, r in d.iterrows():
            lx += [r["beta_group_all"], r["beta_group_noqc"], None]
            ly += [r["logp_all"], r["logp_noqc"], None]
        fig.add_trace(go.Scatter(x=lx, y=ly, mode="lines", hoverinfo="skip",
                                 line=dict(color="gray", width=0.6), opacity=0.5,
                                 showlegend=False), row=1, col=c)
        for s, label, symbol in (("_all", "All samples", "circle-open"),
                                 ("_noqc", "Without QC-warning samples", "circle")):
            hover = [f"<b>{r['protein']}</b> ({label})<br>Beta: {r['beta_group' + s]:.2f}<br>"
                     f"p-value (raw): {r['p_group' + s]:.4f}<br>"
                     f"p-value (FDR): {r['p_fdr_visit' + s]:.4f}<br>n = {r['n_obs' + s]}"
                     for _, r in d.iterrows()]
            if symbol == "circle":
                marker = dict(color=d["col" + s], size=8, opacity=0.7, line=dict(width=0.5, color="black"))
            else:
                marker = dict(symbol="circle-open", color=d["col" + s].replace(COLOUR_NS, "gray"),
                              size=8, opacity=0.8, line=dict(width=1.2))
            fig.add_trace(go.Scatter(x=d["beta_group" + s], y=d["logp" + s], mode="markers",
                                     marker=marker, hovertext=hover,
                                     hovertemplate="%{hovertext}<extra></extra>",
                                     showlegend=False), row=1, col=c)
        fig.add_vline(x=0, line_dash="dot", line_color="gray", opacity=0.3, row=1, col=c)
        # label proteins that are FDR-significant in either analysis (at the no-QC point)
        for _, r in d[d["significant_fdr_all"] | d["significant_fdr_noqc"]].iterrows():
            fig.add_annotation(x=r["beta_group_noqc"], y=r["logp_noqc"], text=r["protein"],
                               showarrow=False, font=dict(size=9, color="black"),
                               yshift=10, row=1, col=c)
        fig.update_xaxes(title_text="Beta", range=xr, row=1, col=c)
        fig.update_yaxes(title_text="-log10(p)" if c == 1 else "", range=yr, row=1, col=c)

    legend = [(name, dict(color=colour, size=10, line=dict(width=0.5, color="black")))
              for name, colour in _legend_entries()]
    legend += [("All samples", dict(symbol="circle-open", color="gray", size=10, line=dict(width=1.2))),
               ("Without QC-warning samples", dict(symbol="circle", color="gray", size=10,
                                                   line=dict(width=0.5, color="black")))]
    for name, marker in legend:
        fig.add_trace(go.Scatter(x=[None], y=[None], mode="markers", marker=marker, name=name))

    n_all, n_noqc = int(res_all["significant_fdr"].sum()), int(res_noqc["significant_fdr"].sum())
    fig.update_layout(
        title=(f"Linear Mixed Model: with vs without QC-warning samples<br>"
               f"NPX ~ Group + NPX_T0 + (1|PersonID), FDR-significant: {n_all} (all) vs {n_noqc} (without QC warnings)"),
        width=350 * len(tps), height=480, showlegend=True,
        legend=dict(orientation="h", yanchor="bottom", y=-0.35, xanchor="center", x=0.5))
    return fig, m


# ---------------------------------------------------------------------------
# Figure 3: box plots of the FDR-significant proteins
# ---------------------------------------------------------------------------
def boxplots_significant_proteins(results_df, df_long, missing_frequency=None, lod_line=False):
    """Gel vs Placebo box plots at every visit for each FDR-significant protein (3 per row)."""
    sig = results_df[results_df["significant_fdr"]].sort_values("p_fdr_visit")
    if len(sig) == 0:
        print("No FDR-significant proteins to plot")
        return None

    proteins = sig["protein"].unique().tolist()
    timepoints = sorted(df_long["tp"].unique())
    ncols = 3
    nrows = (len(proteins) + ncols - 1) // ncols

    fig = make_subplots(rows=nrows, cols=ncols, subplot_titles=proteins,
                        horizontal_spacing=0.1, vertical_spacing=0.1)
    fill = {"Gel": "rgba(255,0,0,0.5)", "Placebo": "rgba(0,0,255,0.5)"}
    line = {"Gel": "red", "Placebo": "blue"}
    lod_legend_shown = False

    for idx, protein in enumerate(proteins):
        r, c = idx // ncols + 1, idx % ncols + 1
        for group in ("Gel", "Placebo"):
            d = df_long[(df_long["Protein"] == protein) & (df_long["group"] == group)]
            fig.add_trace(go.Box(
                x=d["tp"], y=d["NPX"], name=group, marker_color=line[group],
                fillcolor=fill[group], boxpoints=False, line=dict(color="black", width=0.5),
                showlegend=(idx == 0), legendgroup=group, offsetgroup=group), row=r, col=c)

        if lod_line and missing_frequency is not None and protein in missing_frequency.index:
            fig.add_hline(y=missing_frequency.loc[protein, "LOD"],
                          line=dict(color="black", width=1.5, dash="dash"), row=r, col=c)
            if not lod_legend_shown:   # dummy trace for the legend entry (once)
                fig.add_trace(go.Scatter(x=[None], y=[None], mode="lines", name="LOD",
                                         line=dict(color="black", width=1.5, dash="dash"),
                                         legendgroup="LOD", showlegend=True))
                lod_legend_shown = True

        fig.update_xaxes(categoryorder="array", categoryarray=timepoints, row=r, col=c)
        fig.update_yaxes(title_text="NPX", row=r, col=c)

    fig.update_layout(
        title="FDR-Significant Proteins: Gel vs Placebo across All Timepoints",
        width=1000, height=350 * nrows, showlegend=True, boxmode="group",
        boxgroupgap=0.1, boxgap=0.5,
        legend=dict(orientation="h", yanchor="bottom", y=-0.15, xanchor="center", x=0.5))
    return fig


# ---------------------------------------------------------------------------
# Clinical outcomes
# ---------------------------------------------------------------------------
_GROUP_COLOUR = {"PocketX": "red", "Placebo": "blue"}


def _bop_pct_category(pct):
    """BOP percentage change: 100% = complete resolution, >= 50% partial, otherwise none."""
    if pd.isna(pct):
        return "N/A"
    if pct == 100:
        return "100%"
    if pct >= 50:
        return "50%"
    return "0%"


def _clinical_row(fig, change_df, row, value_col):
    """Fill one row of the clinical figure: box plots for PPD/CAL, bar plots for BOP."""
    for col, measure in enumerate(["PPD", "CAL", "BOP"], start=1):
        measure_data = change_df[change_df["measure"] == measure]
        groups = config.CLINICAL_GROUPS

        if measure == "BOP":
            # Horizontal bars: share of patients per change category
            if value_col == "change":
                categories = [0, 1, 2]
                labels = ["no change", "change of 1 unit", "change of 2 units"]
                data = measure_data[["Patient ID", "group", "change"]].copy()
                data["category"] = data["change"].astype(int)
                positions = categories
            else:
                categories = ["0%", "50%", "100%"]
                labels = ["no change", "partial resolution<br>(\u226550% reduction)",
                          "complete resolution<br>(100% reduction)"]
                data = measure_data[["Patient ID", "group", "pct_change"]].copy()
                data["category"] = data["pct_change"].apply(_bop_pct_category)
                positions = list(range(len(categories)))
            bar_width = 0.35

            for i, group in enumerate(groups):
                g = data[data["group"] == group]
                n_total = len(g)
                counts = [(g["category"] == cat).sum() for cat in categories]
                pcts = [(c / n_total * 100) if n_total > 0 else 0 for c in counts]
                fig.add_trace(go.Bar(
                    y=[p + (i - 0.5) * bar_width for p in positions], x=pcts, name=group,
                    marker_color=_GROUP_COLOUR[group], opacity=0.7, width=bar_width,
                    orientation="h", showlegend=(row == 1 and col == 1), legendgroup=group,
                    text=[f"{p:.0f}%" for p in pcts], textposition="outside",
                    textfont=dict(size=9)), row=row, col=col)
            fig.update_yaxes(tickmode="array", tickvals=positions, ticktext=labels, row=row, col=col)
            fig.update_xaxes(title_text="% of Patients", range=[0, 120], row=row, col=col)
        else:
            # Box plots, y range padded by 20%
            vals = measure_data[value_col].dropna()
            y_min, y_max = vals.min(), vals.max()
            y_span = y_max - y_min
            for i, group in enumerate(groups):
                g = measure_data[measure_data["group"] == group]
                fig.add_trace(go.Box(
                    y=g[value_col], x0=i, name=group, marker_color=_GROUP_COLOUR[group],
                    fillcolor=_GROUP_COLOUR[group], opacity=0.5, boxpoints=False,
                    line=dict(color="black", width=1.5), showlegend=(row == 1 and col == 1),
                    legendgroup=group, width=0.3), row=row, col=col)
            fig.update_xaxes(tickmode="array", tickvals=[0, 1], ticktext=groups, row=row, col=col)
            y_title = {"change": "Change (T0-T3)", "pct_change": "% Change"}[value_col]
            fig.update_yaxes(title_text=y_title if col == 1 else "",
                             range=[y_min - y_span * 0.2, y_max + y_span * 0.2], row=row, col=col)


def clinical_outcomes_figure(change_df):
    """Two rows x three columns: change scores (T0-T3, top) and percentage change (bottom)
    for PPD, CAL (box plots) and BOP (bar plots)."""
    row1 = ["\u0394PPD (mm)", "\u0394CAL (mm)", "\u0394BI"]
    row2 = ["\u0394PPD (%)", "\u0394CAL (%)", "\u0394BI (%)"]
    fig = make_subplots(rows=2, cols=3, subplot_titles=row1 + row2,
                        horizontal_spacing=0.16, vertical_spacing=0.18)
    _clinical_row(fig, change_df, 1, "change")
    _clinical_row(fig, change_df, 2, "pct_change")
    fig.update_layout(width=1200, height=800,
                      legend=dict(orientation="h", yanchor="bottom", y=-0.10, xanchor="center", x=0.5))
    return fig
