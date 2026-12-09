"""Exploratory principal component analysis (PCA) of the patient protein profiles."""
import pandas as pd
import plotly.graph_objects as go
from sklearn.decomposition import PCA
from sklearn.preprocessing import StandardScaler


def run_pca(df_long, change_df=None, include_clinical=False, patient_labels=None, label_name="Group"):
    """PCA on the protein profiles (mean NPX over visits per patient, group and protein).

    Parameters
    ----------
    df_long : long table with personID, group, Protein, NPX.
    change_df : clinical change scores (Patient ID, measure, T0_value, change, pct_change);
        only used when include_clinical is True.
    include_clinical : add the clinical features (T0 value, change, % change of PPD, CAL, BOP)
        to the protein features.
    patient_labels : optional Series indexed by personID. If given, points are coloured by
        this label (for example smoking status) instead of by Gel / Placebo.
    label_name : name of the colouring variable, used in the plot title.

    Features are standardised before the PCA.

    Returns
    -------
    dict with the fitted PCA model, scores, patient ids, groups, feature loadings and the figure.
    """
    # 1. Protein features: mean NPX per patient, group and protein (wide)
    prot = df_long.groupby(["personID", "group", "Protein"])["NPX"].mean().reset_index()
    prot_wide = prot.pivot_table(index=["personID", "group"], columns="Protein", values="NPX").reset_index()

    if include_clinical and change_df is not None:
        # 2. Clinical features per patient
        clinical = change_df.pivot_table(index="Patient ID", columns="measure",
                                         values=["T0_value", "change", "pct_change"], aggfunc="first")
        clinical.columns = [f"{val}_{meas}" for val, meas in clinical.columns]
        clinical = clinical.reset_index()
        merged = prot_wide.merge(clinical, left_on="personID", right_on="Patient ID", how="inner")
        merged = merged.drop("Patient ID", axis=1)
        n_clinical = clinical.shape[1] - 1
    else:
        merged = prot_wide
        n_clinical = 0

    groups = merged["group"].values
    patient_ids = merged["personID"].values
    features = merged.drop(["personID", "group"], axis=1)
    n_proteins = prot_wide.shape[1] - 2

    # 3. Standardise and fit the PCA
    X_scaled = StandardScaler().fit_transform(features.values)
    pca_model = PCA()
    X_pca = pca_model.fit_transform(X_scaled)

    label = "Proteomics + Clinical" if include_clinical else "Proteomics Only"
    print(f"{label}: {features.shape[1]} features ({n_proteins} proteins"
          + (f" + {n_clinical} clinical)" if include_clinical else ")"))
    print(f"PC1={pca_model.explained_variance_ratio_[0]:.1%}, PC2={pca_model.explained_variance_ratio_[1]:.1%}")

    # 4. Plot
    if patient_labels is None:
        colour_by, title_var = groups, "Gel vs Placebo"
    else:
        colour_by = pd.Series(patient_ids).map(patient_labels).astype(str).values
        title_var = label_name
    fig = go.Figure()
    for value in sorted(set(colour_by)):
        mask = colour_by == value
        fig.add_trace(go.Scatter(
            x=X_pca[mask, 0], y=X_pca[mask, 1], mode="markers+text",
            text=[f"P{p}" for p in patient_ids[mask]], name=str(value),
            marker=dict(size=11, opacity=0.7)))
    fig.update_layout(
        xaxis_title=f"PC1 ({pca_model.explained_variance_ratio_[0]:.1%})",
        yaxis_title=f"PC2 ({pca_model.explained_variance_ratio_[1]:.1%})",
        title=f"PCA: {label} ({title_var})", width=800, height=600)

    # 5. Feature loadings
    loadings = pd.DataFrame({
        "Feature": list(features.columns),
        "PC1_loading": pca_model.components_[0],
        "PC2_loading": pca_model.components_[1],
    }).sort_values("PC1_loading", key=abs, ascending=False)

    return {"model": pca_model, "scores": X_pca, "patient_ids": patient_ids,
            "groups": groups, "loadings": loadings, "figure": fig}
