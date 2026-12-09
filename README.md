# Exploring a proteomic signature in the early healing phase of a thermosensitive hyaluronic acid gel as an adjunct to non-surgical periodontal treatment. A pilot study

Iro-Konstantina Vragkali, Elena Stamatelou, Bruno G. Loos, Monique Danser

Department of Periodontology, Academic Centre for Dentistry Amsterdam (ACTA), University of Amsterdam and
Vrije Universiteit Amsterdam, The Netherlands

**Manuscript:** under review. The reference and link will be added upon publication.

This repository contains the analysis code and the summary-level results of the study.

## Abstract

**Aim.** To evaluate early healing after adjunctive application of a thermosensitive hyaluronic acid gel
(Pocket-X® Gel) versus placebo following non-surgical periodontal treatment (NSPT), by comparing gingival crevicular
fluid (GCF) proteome changes during early periodontal healing. Secondary outcomes were changes in probing pocket
depth (PPD), bleeding index (BI) and clinical attachment level (CAL) from baseline to six weeks.

**Materials and methods.** In this prospective, randomized, double-blinded, split-mouth pilot study, 10 patients with
stage III periodontitis underwent NSPT. Test sites received the adjunctive gel; control sites received placebo. GCF
was sampled at baseline (T0) and at 1 (T1), 3 (T2) and 6 weeks (T3), and analysed by proximity extension assay
(Olink® Target 96 Inflammation panel; 92 proteins). PPD, CAL and BI were recorded at T0 and T3.

**Results.** Six proteins (SCF, TRANCE, TWEAK, IL-17C, IL-24, CD5), linked to immune regulation, tissue remodelling
and epithelial barrier function, were significantly higher at test than at control sites at T2. Clinical parameters
showed no significant between-group differences as percentage change from baseline, although gel-treated sites
showed a trend towards greater improvement.

**Conclusion.** Within the limitations of this study, adjunctive hyaluronic acid gel was associated with a molecular
pattern at 3 weeks suggestive of improved healing, together with a trend towards greater clinical improvement.
Larger studies with longer follow-up are warranted.

## Main results

### Proteomics: primary analysis

For each protein and post-treatment visit, a linear mixed model compared gel and placebo sites, adjusted for the
baseline value of each site and with a random intercept per patient to account for the split-mouth design:

`NPX ~ Group + NPX_T0 + (1 | patient)`

The Benjamini–Hochberg false discovery rate (FDR) was controlled across the 92 proteins at each visit.

**At 3 weeks (T2), the gel sites showed higher levels of six proteins than the placebo sites; no differences were
detected at 1 week (T1) or 6 weeks (T3).** All six differences were in the same direction, with gel-treated sites
roughly 1.5–1.9-fold higher on the linear scale (β = 0.54–0.92 NPX, log2 scale):

| Protein | β (NPX) [95% CI] | p<sub>FDR</sub> |
|---|---|---|
| SCF | 0.86 [0.48, 1.24] | < 0.001 |
| TRANCE | 0.91 [0.40, 1.42] | 0.019 |
| TWEAK | 0.68 [0.29, 1.07] | 0.019 |
| IL-17C | 0.75 [0.29, 1.21] | 0.028 |
| IL-24 | 0.54 [0.20, 0.87] | 0.028 |
| CD5 | 0.92 [0.34, 1.50] | 0.029 |

![Figure 2. Volcano plots of the linear mixed models at T1, T2 and T3](figures/volcano_lmm.png)

*Figure 2. Gel versus placebo per protein at each visit. x-axis: β (difference in NPX, adjusted for baseline);
y-axis: −log10 of the unadjusted p-value; red: higher at gel sites with p<sub>FDR</sub> < 0.05.*

![Figure 3. NPX values of the six proteins at T2](figures/boxplots_significant_proteins.png)

*Figure 3. NPX values at T2 of the six proteins with p<sub>FDR</sub> < 0.05, by treatment.*

### Clinical outcomes

From T0 to T3, gel-treated sites showed a greater absolute reduction in PPD than placebo sites (3.2 ± 0.7 mm vs
2.1 ± 1.1 mm; paired t-test, p = 0.040). Differences in CAL gain (2.7 ± 1.6 mm vs 1.3 ± 1.4 mm; p = 0.065) and in
the percentage change of PPD (p = 0.092) and CAL (p = 0.133) pointed in the same direction but were not statistically
significant. Changes in BI did not differ between treatments.

![Clinical outcomes from T0 to T3](figures/clinical_outcomes.png)

### Supplementary analyses

**The six-protein signal at T2 was consistent in direction and size across analyses; its statistical significance
depended on the model and on how the multiple-testing correction was defined.**

- *Exclusion of samples flagged by Olink sample QC.* Repeating the primary analysis without the QC-flagged samples
  retained all six proteins at T2 and identified additional ones (15 proteins at T2 and 2 at T3 with
  p<sub>FDR</sub> < 0.05), so the primary result was not driven by low-quality samples.
- *Small-sample analysis accounting for the pairing.* Within-patient differences (gel − placebo) at each visit were
  regressed on the corresponding baseline difference by ordinary least squares, with a t-test on n − 2 degrees of
  freedom (n = 9–10 patients); an exact sign-flip permutation test over all 2ⁿ label swaps gave p-values without
  a normality assumption. The effect estimates for the six proteins were nearly identical to those of the mixed model
  (β = 0.55–0.92), with unadjusted p = 0.005–0.021 (permutation p = 0.012–0.051), but none remained significant after
  FDR correction (p<sub>FDR</sub> = 0.25–0.32).
- *FDR controlled across all visits (276 tests).* With the mixed model, SCF at T2 remained significant
  (p<sub>FDR</sub> = 0.003); with the paired-difference regression, no protein did.

Because significance was reached only at T2 and visits were not compared directly, these results show that
differences were detected at 3 weeks; they do not establish a change of the treatment effect over time.

## Repository structure

```
config.py                 input file names, folders, visit and group labels
data/README.md            input files required (data are not included)
src/pocketx/              analysis functions
    data.py                 loading and reshaping of the Olink data
    detection.py            protein detection (limit of detection, missing frequency)
    models.py               linear mixed model, paired-difference regression, sign-flip permutation, FDR
    clinical.py             clinical outcomes (change scores, paired tests)
    plots.py                volcano plots, box plots, clinical figures
scripts/                  one script per analysis
results/                  summary-level results (see results/README.md)
figures/                  figures shown in this README
```

| Script | Analysis | Manuscript |
|---|---|---|
| `01_protein_detection.py` | Proportion of samples above the limit of detection per protein | Methods / Results |
| `02_proteomics_lmm.py` | Linear mixed model per protein and visit; BH-FDR per visit and across all visits | Figure 2, Table 4 |
| `03_significant_protein_boxplots.py` | NPX values of the FDR-significant proteins | Figure 3 |
| `04_clinical_outcomes.py` | Change in PPD, CAL and BI from T0 to T3; paired t-test or Wilcoxon signed-rank test, chosen by a Shapiro–Wilk test of the paired differences | Table 3 |
| `05_sensitivity_qc_warnings.py` | Primary analysis repeated without samples flagged by Olink sample QC | Supplementary material |
| `06_small_sample_check.py` | Paired-difference regression and exact sign-flip permutation; BH-FDR per visit and across all visits, for both models | Supplementary material |
| `make_readme_figures.py` | Figures in `figures/` | – |

## Reproducing the analyses

The analyses were run with Python 3.13 and the package versions in `requirements.txt`:

```bash
pip install -r requirements.txt
```

Place the input files in `data/` (or set the environment variable `POCKETX_DATA_DIR` to their folder) and run the
scripts from the repository root, for example:

```bash
python scripts/02_proteomics_lmm.py
```

## Data availability

Participant-level data are not publicly available in order to protect participant privacy; they are available from
the corresponding author on reasonable request. The `results/` folder contains summary-level results only.

## Citation

Please cite the article once published; the reference will be added here.

## License

MIT, see [LICENSE](LICENSE).
