"""Loading the Olink proteomics data and preparing it for analysis."""
import numpy as np
import pandas as pd

import config


def load_sample_groups(data_dir=None):
    """Read the sample sheet: one row per tube with patient, visit (tp) and group.

    Returns a DataFrame indexed by tubeID with columns personID, tp, group.
    """
    data_dir = data_dir or config.DATA_DIR
    samples = pd.read_excel(data_dir / config.SAMPLE_FILE, header=1)
    samples = samples.rename(columns={
        "Unique Sample ID \n(for letters standard A-Z only)": "personID",
        "Tube ID": "tubeID",
        "Variable 1": "tp",
        "Variable 3": "group",
    })
    samples = samples.set_index("tubeID")
    return samples[["personID", "tp", "group"]]


def load_olink_raw(data_dir=None):
    """Read the Olink export (long format: one row per sample x assay)."""
    data_dir = data_dir or config.DATA_DIR
    return pd.read_excel(data_dir / config.OLINK_FILE, header=0)


def missing_frequency_table(olink_long):
    """Missing frequency and limit of detection (LOD) per assay."""
    table = olink_long.groupby("Assay").agg({"MissingFreq": "first", "LODNPX": "first"})
    return table.rename(columns={"LODNPX": "LOD"})


def load_proteomics(data_dir=None):
    """Load the Olink data merged with patient, visit and group.

    Returns
    -------
    df : wide DataFrame, one row per tube (index tubeID), columns personID, tp,
        group and one column of NPX values per protein.
    missing_frequency : DataFrame indexed by protein with columns MissingFreq and LOD.
    """
    olink = load_olink_raw(data_dir)
    olink = olink[~olink["Assay"].isin(config.CONTROL_ASSAYS)]
    missing_frequency = missing_frequency_table(olink)

    # One row per tube, one column per assay
    npx = olink.pivot(index="SampleID", columns="Assay", values="NPX")
    npx.index.name = "tubeID"

    groups = load_sample_groups(data_dir)
    df = pd.merge(groups, npx, left_index=True, right_index=True)
    return df, missing_frequency


def prepare_data_for_analysis(df, verbose=True):
    """Convert the wide table to long format (personID, tp, group, Protein, NPX).

    Rows with a missing NPX or a missing group are dropped.
    """
    id_cols = ["personID", "tp", "group"]
    protein_cols = df.select_dtypes(include=[np.number]).columns.tolist()

    df_long = df.melt(id_vars=id_cols, value_vars=protein_cols,
                      var_name="Protein", value_name="NPX")
    df_long = df_long.dropna(subset=["NPX"])
    df_long = df_long.dropna(subset=["group"])

    if verbose:
        print(f"Long format data shape: {df_long.shape}")
        print(f"Number of unique proteins: {df_long['Protein'].nunique()}")
        print(f"Timepoints: {sorted(df_long['tp'].unique())}")
        print(f"Groups: {list(df_long['group'].unique())}")
    return df_long
