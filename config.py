"""Paths, input file names and labels shared by all scripts."""
import os
from pathlib import Path

REPO_ROOT = Path(__file__).resolve().parent

# Input data (not part of the repository, see data/README.md).
# Set the environment variable POCKETX_DATA_DIR to read the files from another folder.
DATA_DIR = Path(os.environ.get("POCKETX_DATA_DIR", REPO_ROOT / "data"))
RESULTS_DIR = REPO_ROOT / "results"
FIGURES_DIR = REPO_ROOT / "figures"

# Input files inside DATA_DIR
SAMPLE_FILE = "sample_sheet.xlsx"      # sample sheet: tube -> patient, visit, group
OLINK_FILE = "olink_npx.xlsx"          # Olink Target 96 Inflammation export (long format)
CLINICAL_FILE = "clinical.xlsx"        # demographics and clinical measurements

# Study design
BASELINE = "T0"
POST_TIMEPOINTS = ["T1", "T2", "T3"]
TIMEPOINT_LABELS = {"T0": "T0 (baseline)", "T1": "T1 (1 week)",
                    "T2": "T2 (3 weeks)", "T3": "T3 (6 weeks)"}

# Group labels differ between the two data sources
REFERENCE_GROUP = "Placebo"
GEL_GROUP = "Gel"                      # proteomics files
CLINICAL_GROUPS = ["PocketX", "Placebo"]   # clinical file (PocketX = gel)

# Olink assays that are controls, not proteins
CONTROL_ASSAYS = ["Inc Ctrl 1", "Ext Ctrl", "Inc Ctrl 2", "Det Ctrl"]

FDR_ALPHA = 0.05
