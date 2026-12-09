"""Statistical models for the gel vs placebo protein comparison.

Two models are fitted for every protein at every post-treatment visit (T1, T2, T3):

1. Linear mixed model (manuscript analysis)
       NPX_Tx ~ Group + NPX_T0 + (1 | patient)
   Reference group Placebo, REML, Powell optimiser. The Wald z-test p-value of
   the group coefficient is used.

2. Paired-difference regression (small-sample check)
       d_Tx ~ d_T0     with d = NPX(gel site) - NPX(placebo site) in the same patient
   The intercept is the gel effect adjusted for the baseline difference
   (OLS t-test with n - 2 df), plus an exact sign-flip permutation test.

p-values are adjusted with Benjamini-Hochberg FDR per visit and across all visits.
"""
import itertools
import warnings

import numpy as np
import pandas as pd
import statsmodels.formula.api as smf
from statsmodels.stats.multitest import multipletests

import config

LMM_FORMULA = 'NPX ~ C(group, Treatment(reference="Placebo")) + NPX_T0'


# ---------------------------------------------------------------------------
# Linear mixed model
# ---------------------------------------------------------------------------
def fit_lmm_baseline_adjusted(df_long, verbose=True):
    """Fit NPX_Tx ~ Group + NPX_T0 + (1|patient) for every protein and post-treatment visit.

    Only patients with both a baseline (T0) and a visit-Tx sample are used, and at
    least two patients per group are required. Models that do not converge or fail
    are excluded (and counted).

    Returns one row per protein x visit with the group effect (Gel vs Placebo,
    beta_group) and its 95% CI, the Wald p-value, the baseline coefficient and the
    random-intercept variance. No multiple-testing correction is applied here,
    see add_fdr().
    """
    results = []
    proteins = df_long["Protein"].unique()
    n_convergence_issues = 0

    if verbose:
        print(f"Linear mixed model {LMM_FORMULA} + (1|personID)")
        print(f"Analysing {len(proteins)} proteins at {config.POST_TIMEPOINTS}")

    for protein in proteins:
        protein_data = df_long[df_long["Protein"] == protein]
        t0_data = protein_data[protein_data["tp"] == config.BASELINE][["personID", "group", "NPX"]]
        t0_data = t0_data.rename(columns={"NPX": "NPX_T0"})

        for tp in config.POST_TIMEPOINTS:
            tp_data = protein_data[protein_data["tp"] == tp][["personID", "group", "NPX"]]
            if len(tp_data) == 0:
                continue

            merged = tp_data.merge(t0_data, on=["personID", "group"], how="inner")

            # At least 2 patients per group with both T0 and Tx data
            n_per_group = merged.groupby("group")["personID"].nunique()
            if len(n_per_group) < 2 or n_per_group.min() < 2:
                continue

            n_persons = merged["personID"].nunique()
            n_obs = len(merged)

            try:
                with warnings.catch_warnings():
                    warnings.simplefilter("ignore")   # optimiser convergence warnings
                    model = smf.mixedlm(LMM_FORMULA, data=merged, groups=merged["personID"])
                    model = model.fit(reml=True, maxiter=200, method="powell")

                if not model.converged:
                    n_convergence_issues += 1
                    continue

                group_var = [v for v in model.params.index if "group" in v and "Gel" in v]
                if len(group_var) == 0:
                    continue
                group_var = group_var[0]

                ci = model.conf_int()
                random_var = model.cov_re.iloc[0, 0]

                results.append({
                    "protein": protein,
                    "timepoint": tp,
                    "n_obs": n_obs,
                    "n_persons": n_persons,
                    "reference_group": config.REFERENCE_GROUP,
                    "comparison_group": config.GEL_GROUP,
                    "beta_group": round(model.params[group_var], 4),
                    "beta_group_ci_lower": round(ci.loc[group_var, 0], 2),
                    "beta_group_ci_upper": round(ci.loc[group_var, 1], 2),
                    "p_group": model.pvalues[group_var],
                    "beta_baseline": round(model.params.get("NPX_T0", np.nan), 4),
                    "p_baseline": model.pvalues.get("NPX_T0", np.nan),
                    "random_intercept_var": round(random_var, 4) if not np.isnan(random_var) else np.nan,
                })
            except Exception:
                n_convergence_issues += 1
                continue

    results_df = pd.DataFrame(results)
    if verbose:
        print(f"Protein-visit combinations analysed: {len(results_df)}")
        print(f"Models excluded (no convergence or failure): {n_convergence_issues}")
    return results_df


def refit_missing_p(res, df_long, verbose=True):
    """Refit models whose p-value is missing, with other optimisers.

    Some fits "converge" with Powell but return no standard error (the patient
    random intercept sits at 0), so p = NaN, which makes BH-FDR NaN for the whole
    visit. Only those models are refitted, with the same formula, using other
    optimisers (and finally OLS, to which the model reduces when the patient
    variance is 0). Call add_fdr() afterwards.
    """
    res = res.copy()
    for i in res.index[res["p_group"].isna()]:
        prot, tp = res.at[i, "protein"], res.at[i, "timepoint"]
        d = df_long[df_long["Protein"] == prot]
        t0 = d[d["tp"] == config.BASELINE][["personID", "group", "NPX"]].rename(columns={"NPX": "NPX_T0"})
        merged = d[d["tp"] == tp][["personID", "group", "NPX"]].merge(t0, on=["personID", "group"])
        for method in ("lbfgs", "bfgs", "cg", "nm", "OLS"):
            try:
                with warnings.catch_warnings():
                    warnings.simplefilter("ignore")
                    if method == "OLS":
                        fit = smf.ols(LMM_FORMULA, data=merged).fit()
                        fit.converged = True
                    else:
                        fit = smf.mixedlm(LMM_FORMULA, data=merged, groups=merged["personID"]).fit(
                            reml=True, maxiter=500, method=method)
            except Exception:
                continue
            gv = [v for v in fit.params.index if "Gel" in v][0]
            if fit.converged and np.isfinite(fit.pvalues[gv]):
                ci = fit.conf_int()
                res.loc[i, ["beta_group", "beta_group_ci_lower", "beta_group_ci_upper",
                            "p_group", "beta_baseline"]] = [
                    round(fit.params[gv], 4), round(ci.loc[gv, 0], 2), round(ci.loc[gv, 1], 2),
                    fit.pvalues[gv], round(fit.params["NPX_T0"], 4)]
                if verbose:
                    print(f"  refit {prot} {tp}: optimizer {method}")
                break
        else:
            if verbose:
                print(f"  refit {prot} {tp}: still no p-value")
    return res


# ---------------------------------------------------------------------------
# Paired-difference regression + exact sign-flip permutation
# ---------------------------------------------------------------------------
def fit_paired_difference(df_long):
    """Paired-difference regression d_Tx ~ d_T0 for every protein and visit.

    d = NPX(Gel) - NPX(Placebo) in the same patient (the two sites of one mouth).
    The intercept is the gel effect adjusted for the baseline difference.
    p_group is the OLS t-test (n - 2 df); p_perm is an exact sign-flip permutation
    test (all 2^n sign flips) of the intercept. Visits with fewer than 4 pairs are skipped.
    """
    wide = df_long.pivot_table(index=["Protein", "personID", "tp"], columns="group",
                               values="NPX", aggfunc="mean").reset_index()
    wide["d"] = wide[config.GEL_GROUP] - wide[config.REFERENCE_GROUP]
    base = wide[wide["tp"] == config.BASELINE][["Protein", "personID", "d"]].rename(columns={"d": "d_T0"})

    rows = []
    for (prot, tp), g in wide[wide["tp"] != config.BASELINE].groupby(["Protein", "tp"]):
        m = g.merge(base, on=["Protein", "personID"]).dropna(subset=["d", "d_T0"])
        n = len(m)
        if n < 4:
            continue
        fit = smf.ols("d ~ d_T0", data=m).fit()
        ci = fit.conf_int()

        # Exact sign-flip permutation: swapping which site is "gel" flips d and d_T0
        y, x = m["d"].to_numpy(), m["d_T0"].to_numpy()
        signs = np.array(list(itertools.product([1, -1], repeat=n)))   # 2^n x n
        Y, Xd = signs * y, signs * x
        xm, ym = Xd.mean(1, keepdims=True), Y.mean(1, keepdims=True)
        slope = ((Xd - xm) * (Y - ym)).sum(1) / ((Xd - xm) ** 2).sum(1)
        intercepts = ym[:, 0] - slope * xm[:, 0]
        observed = fit.params["Intercept"]
        p_perm = np.mean(np.abs(intercepts) >= abs(observed) - 1e-12)

        rows.append(dict(protein=prot, timepoint=tp, n_pairs=n,
                         beta_group=fit.params["Intercept"],
                         beta_group_ci_lower=ci.loc["Intercept", 0],
                         beta_group_ci_upper=ci.loc["Intercept", 1],
                         p_group=fit.pvalues["Intercept"], p_perm=p_perm,
                         beta_baseline=fit.params["d_T0"]))
    return pd.DataFrame(rows)


# ---------------------------------------------------------------------------
# Multiple-testing correction
# ---------------------------------------------------------------------------
def add_fdr(res, pcol="p_group", tag=""):
    """Add Benjamini-Hochberg adjusted p-values.

    p_fdr_visit{tag}: BH-FDR within each visit (the correction used in the manuscript)
    p_fdr_all{tag}:   BH-FDR across all visits together
    significant_fdr{tag}: per-visit FDR < 0.05

    Rows with a missing p-value are left out of the correction.
    """
    res = res.copy()
    res[f"p_fdr_visit{tag}"] = np.nan
    res[f"significant_fdr{tag}"] = False
    valid = res[pcol].notna()
    for tp in res["timepoint"].unique():
        mask = (res["timepoint"] == tp) & valid
        if mask.sum() == 0:
            continue
        reject, p_adj, _, _ = multipletests(res.loc[mask, pcol], alpha=config.FDR_ALPHA, method="fdr_bh")
        res.loc[mask, f"p_fdr_visit{tag}"] = p_adj
        res.loc[mask, f"significant_fdr{tag}"] = reject
    res[f"p_fdr_all{tag}"] = np.nan
    res.loc[valid, f"p_fdr_all{tag}"] = multipletests(res.loc[valid, pcol], method="fdr_bh")[1]
    return res


def add_bonferroni(res, pcol="p_group"):
    """Add Bonferroni-adjusted p-values per visit (column p_bonferroni_visit)."""
    res = res.copy()
    res["p_bonferroni_visit"] = np.nan
    valid = res[pcol].notna()
    for tp in res["timepoint"].unique():
        mask = (res["timepoint"] == tp) & valid
        if mask.sum() > 0:
            res.loc[mask, "p_bonferroni_visit"] = multipletests(
                res.loc[mask, pcol], alpha=config.FDR_ALPHA, method="bonferroni")[1]
    return res
