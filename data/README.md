# Input data

The participant data are **not** part of this repository. Because of participant privacy they are
available from the authors on reasonable request.

To run the scripts, place these three files in this folder (`data/`), or set the environment
variable `POCKETX_DATA_DIR` to the folder that contains them:

| File | Content |
|---|---|
| `sample_sheet.xlsx` | Which patient, visit (T0–T3) and site (gel or placebo) each sample belongs to |
| `olink_npx.xlsx` | Olink Target 96 Inflammation results (NPX values) for all samples |
| `clinical.xlsx` | Demographics and clinical measurements (PPD, CAL, bleeding) per patient |

The file names are set in `config.py`. Everything in `data/` except this file is ignored by git.
