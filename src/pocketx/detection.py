"""Protein detection: NPX values per protein against the limit of detection (LOD)."""
import numpy as np
import pandas as pd
import plotly.graph_objects as go


def npx_mf_per_group(df, missing_frequency, class_var, lod_col="LOD", missing_col="MissingFreq",
                     title="Inflammatory Panel"):
    """Scatter plot of NPX values per protein, coloured by group, with the LOD as a red diamond.

    Parameters
    ----------
    df : wide DataFrame (samples as rows, proteins as columns) with a column `class_var`
        holding the two group labels.
    missing_frequency : DataFrame indexed by protein with the LOD and missing-frequency columns.
    class_var : name of the group column in `df`.
    lod_col, missing_col : column names in `missing_frequency`.
    title : name of the panel, used in the plot title.
    """
    fig = go.Figure()

    unique_classes = df[class_var].dropna().unique()
    class_0 = unique_classes[0] if len(unique_classes) > 0 else None
    class_1 = unique_classes[1] if len(unique_classes) > 1 else None

    # Protein columns = numeric columns
    protein_cols = [c for c in df.select_dtypes(include=[np.number]).columns if c != class_var]
    print(f"Plotting {len(protein_cols)} proteins")

    for idx, col in enumerate(protein_cols):
        values = df[col].dropna()
        class_values = df.loc[values.index, class_var]

        missing_val = None
        if col in missing_frequency.index and missing_col in missing_frequency.columns:
            missing_val = missing_frequency.loc[col, missing_col]

        # Group 1 in blue (offset left), group 2 in orange (offset right)
        for cls, colour, offset in ((class_0, "blue", -0.2), (class_1, "orange", 0.2)):
            mask = class_values == cls
            if mask.any():
                fig.add_trace(go.Scatter(
                    x=[idx + offset] * int(mask.sum()),
                    y=values[mask],
                    mode="markers",
                    marker=dict(opacity=0.7, color=colour, size=6),
                    showlegend=False,
                    name=f"{col}_{cls}",
                    customdata=[missing_val] * int(mask.sum()),
                    hovertemplate=("<b>" + col + "</b><br>NPX: %{y:.2f}<br>"
                                   f"{class_var}: {cls}<br>Missing Freq: %{{customdata}}"),
                ))

        # LOD of the protein (red diamond, centred)
        if col in missing_frequency.index and lod_col in missing_frequency.columns:
            lod_value = missing_frequency.loc[col, lod_col]
            if not pd.isna(lod_value):
                fig.add_trace(go.Scatter(
                    x=[idx], y=[lod_value],
                    mode="markers",
                    marker=dict(color="red", size=10, symbol="diamond"),
                    showlegend=False,
                    customdata=[missing_val],
                    hovertemplate=("<b>" + col + "</b><br>LOD: %{y:.2f}<br>Missing Freq: %{customdata}"),
                ))

    fig.update_layout(
        title=f"NPX Values with LOD for {title}",
        xaxis_title="Proteins",
        yaxis_title="NPX Values",
        width=2000,
        height=600,
        xaxis=dict(tickmode="array", tickvals=list(range(len(protein_cols))),
                   ticktext=protein_cols, tickangle=45),
    )
    return fig
