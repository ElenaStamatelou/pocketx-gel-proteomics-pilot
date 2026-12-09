# Exploring a proteomic signature in the early healing phase of a thermosensitive hyaluronic acid gel as an adjunct to non-surgical periodontal treatment. A pilot study

Analysis code for the pilot study above.

**Manuscript:** in review. The link will be added here when the paper is published.

**Authors:** Iro-Konstantina Vragkali, Elena Stamatelou, Bruno G. Loos, Monique Danser
(Department of Periodontology, Academic Centre for Dentistry Amsterdam (ACTA), University of Amsterdam and
Vrije Universiteit Amsterdam, The Netherlands)

## The study in short

The trial is a randomized, double-blinded, split-mouth pilot study in 10 patients with stage III periodontitis who
received non-surgical periodontal treatment. In each patient, test sites received the adjunctive thermosensitive
hyaluronic acid gel (Pocket-X®) and control sites received a placebo. Sites were matched on tooth type and baseline
probing depth, and all had a probing depth of at least 6 mm with bleeding on probing. Gingival crevicular fluid (GCF)
was sampled at baseline (T0), 1 week (T1), 3 weeks (T2) and 6 weeks (T3) and analysed with the Olink® Target 96
Inflammation panel (92 proteins; values in NPX, log2 scale).
Clinical parameters were recorded at T0 and T3: probing pocket depth (PPD), clinical attachment level (CAL) and
bleeding index (BI).

For each protein and visit, the code compares gel and placebo sites within the same patients, adjusted for each site's
baseline value.

## Main figures

**Linear mixed model (Figure 2 of the manuscript).**
`NPX ~ Group + NPX_T0 + (1 | patient)`, Wald z-test, Benjamini–Hochberg FDR per visit (92 tests per visit).

![Volcano plots, linear mixed model](figures/volcano_lmm.png)

**Small-sample check: paired-difference regression.**
`(NPX_gel − NPX_placebo) ~ (NPX_gel − NPX_placebo at T0)`, ordinary least squares with a t-test on n − 2 degrees of
freedom, Benjamini–Hochberg FDR per visit. Subtracting the two sites of one patient removes the patient effect
exactly. The intercept is the gel effect adjusted for the baseline difference. An exact sign-flip permutation test
(all 2ⁿ swaps of the gel and placebo labels within patients) gives a p-value that does not assume normality.

![Volcano plots, paired-difference regression](figures/volcano_paired.png)

**Proteins that were FDR-significant at T2 in the linear mixed model (Figure 3).**

![Box plots of the significant proteins](figures/boxplots_significant_proteins.png)

**Clinical outcomes (T0 to T3).**

![Clinical outcomes](figures/clinical_outcomes.png)

## Repository structure

```
config.py                 file names, folders, visit and group labels
data/README.md            which input files are needed (data are not included)
src/pocketx/              analysis functions
    data.py                 load and reshape the Olink data
    detection.py            protein detection (limit of detection, missing frequency)
    models.py               linear mixed model, paired-difference regression, sign-flip permutation, FDR
    clinical.py             clinical outcomes (change scores, paired tests)
    pca.py                  exploratory principal component analysis
    plots.py                volcano plots, box plots, clinical figures
scripts/                  one script per analysis, run in this order
figures/                  the figures shown in this README
```

| Script | What it does | Manuscript |
|---|---|---|
| `01_protein_detection.py` | Detection of each protein above the limit of detection at baseline | Methods / Results |
| `02_proteomics_lmm.py` | Linear mixed model per protein and visit, BH-FDR per visit | Figure 2, Table 4 |
| `03_significant_protein_boxplots.py` | Box plots of the FDR-significant proteins | Figure 3 |
| `04_clinical_outcomes.py` | Change in PPD, CAL and BI from T0 to T3; paired t-test or Wilcoxon signed-rank test (normality of the differences checked with Shapiro–Wilk) | Table 3 |
| `05_pca_smoking.py` | Exploratory PCA of proteomic and clinical data, coloured by smoking status and by treatment | Results (smoking) |
| `06_sensitivity_qc_warnings.py` | Linear mixed model repeated without the samples flagged by Olink sample QC | Sensitivity analysis |
| `07_small_sample_check.py` | Paired-difference regression and exact sign-flip permutation; BH-FDR per visit and across all visits | Small-sample check |
| `make_readme_figures.py` | Writes the figures in `figures/` | – |

## How to run

Python 3.13. Install the packages:

```bash
pip install -r requirements.txt
```

Put the input files in `data/`, or point to another folder with the environment variable `POCKETX_DATA_DIR`.
Then run the scripts from the repository root, for example:

```bash
python scripts/02_proteomics_lmm.py
```

Results (tables as CSV/Excel, figures as HTML/PNG) are written to `results/`.

## Data availability

The participant data are not included, to protect participant privacy. They are available from the authors on
reasonable request. `data/README.md` lists the files and columns the code expects.

## Citation

Please cite the manuscript once it is published. The full reference will be added here.

## License

MIT, see [LICENSE](LICENSE).
