# Input data

The participant data are **not** part of this repository. Because of participant
privacy they are available from the authors on reasonable request.

To run the scripts, place the three Excel files below in this folder (`data/`), or set the
environment variable `POCKETX_DATA_DIR` to the folder that contains them. The file names
are set in `config.py`. Everything in `data/` except this file is ignored by git.

## Expected files

### `Arcadia samples.xlsx` (sample sheet)
- Sheet: first sheet (`Blad1`); the column names are in the second row (`header=1`).
- Required columns:
  - `Tube ID`
  - `Unique Sample ID \n(for letters standard A-Z only)` (patient identifier; the text contains a line break)
  - `Variable 1` (visit: T0, T1, T2, T3)
  - `Variable 3` (group: Gel or Placebo)

### `IV-ACTA_Extended_2025-11-12.xlsx` (Olink export, long format)
- Sheet: first sheet, one row per sample x assay.
- Required columns: `SampleID` (matches `Tube ID`), `Assay`, `NPX`, `LODNPX`, `MissingFreq`,
  `SampleQC` (only for the QC sensitivity analysis, script 06).
- Control assays (`Inc Ctrl 1`, `Inc Ctrl 2`, `Ext Ctrl`, `Det Ctrl`) are removed by the code.

### `PocketX_Demographics_Elena.xlsx` (demographics and clinical measurements)
- Sheet: first sheet (`PocketX Trial Demographics`), one row per patient.
- Required columns: `Patient ID` (same identifiers as in the sample sheet) and, for each
  visit `T0` and `T3` and each site `PocketX` / `Placebo`:
  `T0 PPD mm(PocketX)`, `T0 PPD mm(Placebo)`, `T0 CAL mm(PocketX)`, `T0 CAL mm(Placebo)`,
  `T0 BOP (PocketX)`, `T0 BOP (Placebo)` and the same six columns for `T3`.
  The value `did not come` is treated as missing.
- `Current Smoking status` is used only for the exploratory PCA (script 05).
