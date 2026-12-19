# Appendix B: Evaluation, Verification, and Reflection

## 1. Independent Verification Strategy

All primary survival estimates were independently verified by executing a standalone base-R audit script (`scripts/verify_results.R`) separate from `gtsummary`, `broom`, and the Quarto rendering pipeline. The verification checked five dimensions:

| Verification Check | Independent Method | Source Result | Status |
|---|---|---|---|
| **Raw SPSS value labels** | Inspected `attr(x, "labels")` on `status`, `er`, `pr`, `ln_yesno` prior to factor conversion | `status`: `0 = Censored`, `1 = Died`; `er`/`pr`: `0 = Negative`, `1 = Positive`; `ln_yesno`: `0 = No`, `1 = Yes` | **PASS** |
| **Event indicator integrity** | `stopifnot(identical(as.integer(status_fac == "Died"), as.integer(as.numeric(status))))` | Identical across all 1,207 rows (72 events, 1,135 censored) | **PASS** |
| **Cohort totals & follow-up** | Direct `sum(time)`, `median(time)`, and reverse-KM `survfit(Surv(time, event == 0) ~ 1)` | 56,676.47 person-months; crude median 42.97 mo (IQR 22.55–65.58); reverse-KM 45.93 mo (95% CI: 43.10–47.87) | **PASS** |
| **KM survival & log-rank tests** | Re-computed `survfit()` at 12, 36, 60, 84, 120 mo and `pchisq(survdiff()$chisq, df, lower.tail = FALSE)` | 60-mo survival = 91.85% (89.78–93.96%); 120-mo = 86.08% (82.29–90.04%); median NR; `ln_yesno` p = 6.38×10⁻⁵; `pathscat` p = 6.84×10⁻⁸ | **PASS** |
| **Cox PH aHR & 95% CI** | Manual `exp(coef(fit))` and `exp(coef ± 1.96 × sqrt(diag(vcov)))` vs `summary(fit)$conf.int` | Max absolute difference = `0` (`< 1e-10`); `log(pathsize)` aHR = 3.361 (2.041–5.534); `log1p(lnpos)` aHR = 1.529 (1.145–2.041); C = 0.764; global PH p = 0.577 | **PASS** |

Additionally, the Quarto report was test-rendered in an **isolated temporary directory containing only the synthetic CSV (`data/breast_cancer_synthetic.csv`)** to prove end-to-end public reproducibility without `Breast cancer survival_AAA.sav`.

## 2. Errors, Coding Traps, and Data Anomalies Found & Fixed

| # | Issue Detected | Root Cause / Risk | Resolution Applied |
|---|---|---|---|
| 1 | **Partial SPSS value labels on `histgrad`** | Only code `4 = "Unknown"` carried a label; `1, 2, 3` lacked text labels. Naive `haven::as_factor()` leaves raw `"1"`, `"2"`, `"3"` strings mixed with `"Unknown"`. | Explicitly recoded numeric values `1, 2, 3, NA` to labelled R factors `Grade 1`, `Grade 2`, `Grade 3`, `Unknown` and verified cross-tabulation against raw numeric values. |
| 2 | **Unused SPSS labels (`0 cm`, `Unknown` code `2`)** | `pathscat` defines `0 = "0 cm"` (0 rows), and `er`/`pr` define `2 = "Unknown"` (0 rows). All missing ER/PR values were system-missing `NA` (338 and 356 rows, respectively). | Audited `pathsize == 0` (none found) and recoded system-missing `NA` in `er`, `pr`, and `histgrad` explicitly so sensitivity vs primary models are transparent. |
| 3 | **Severe ER–PR collinearity (`GVIF = 17.5` / `16.4`)** | 334 of 338 ER-Unknown patients (98.8%) were also PR-Unknown. Entering `er_unk` and `pr_unk` together inflated SEs (~0.91) and reversed point estimates (`ER Unknown` aHR 1.71 vs `PR Unknown` aHR 0.40). | Constructed clinically meaningful composite `hr_status` (`ER-/PR-`, `ER+ or PR+`, `Unknown`) for the primary multivariable Cox model (all GVIF ≤ 1.18, `ΔAIC = −3.9`), while reporting separate ER/PR and complete-case (`n = 660`) models as sensitivity checks. |
| 4 | **Nonlinearity in `lnpos` and `pathsize` (plus borderline `age`)** | Martingale/spline checks revealed diminishing marginal hazard at extreme node counts (`lnpos` quadratic LRT p = 0.0032) and tumor sizes (`pathsize` spline LRT p = 0.045; `log()` `ΔAIC = −5.27`), plus borderline U-shaped `age` (p = 0.050). | Applied `log(pathsize)` and `log1p(lnpos)` in the primary model (`AIC = 794.15`, C = 0.764 vs 805.51, C = 0.749 in untransformed model); evaluated `splines::ns(age, 3)` in sensitivity analysis (`C = 0.778`, LRT p = 0.055). |
| 5 | **ID gaps and status-block ordering** | 59 integers absent in `1–1266`; all 72 deaths occurred inside ID block `1101–1250`, indicating post-hoc sorting or batch appending prior to anonymization. | Confirmed `id` has zero duplicates, excluded `id` from all models, and documented the ordering artifact as a data-provenance limitation. |
| 6 | **High DFBETAS leverage on `Grade 1`** | Only 2 deaths occurred among 79 Grade 1 patients (the reference category), producing `max |DFBETAS| ≈ 0.65` on those two records and wide Grade 2/3 confidence intervals. | Explicitly flagged in residual diagnostics and cautioned readers against over-interpreting adjusted grade HRs. |
| 7 | **Differential follow-up by Unknown ER/PR** | Reverse-KM censoring times differed sharply across `hr_status` (p = 8.6×10⁻⁶): Unknown ER/PR patients had longer median follow-up (~50 mo vs ~41 mo), consistent with earlier diagnostic eras before routine receptor testing. | Documented under non-informative censoring assessment and study limitations as potential era-related confounding. |
| 8 | **Unavailable plotting packages (`survminer`, `ggsurvfit`)** | Not installed in the local R 4.6.1 library. | Built reusable, publication-grade `ggplot2` + `cowplot` KM/risk-table and diagnostic plot functions requiring zero extra package downloads. |

## 3. Self-Assessment Against 100-Mark Rubric

| Rubric Domain | Weight | Self-Score | Rationale / Evidence |
|---|---:|---:|---|
| **Reason** (Question, objectives, survival definitions, ≤1,000w) | 10 | 9.5 | Clear public health question, general + specific objectives, all 4 survival components mapped to variables; Part A verified under 1,000 words. |
| **Read** (SPSS import, factor checks, synthetic data, dictionary) | 10 | 9.5 | Explicit numeric-to-factor recoding caught partial `histgrad` labels and system-missing ER/PR; clean synthetic CSV + full 11-variable data dictionary. |
| **Explore** (QA, missingness, redundancy, plots, summaries) | 15 | 14.0 | Audited ID gaps/ordering, zero times, unused `0 cm` label, redundant pairs, continuous + categorical plots, Table 1, person-months, and reverse-KM follow-up. |
| **Assumptions** (PH, linearity, censoring, handling) | 15 | 14.0 | `cox.zph()` table, Schoenfeld plots, LML plots, Martingale residuals/splines, GVIF check, and reverse-KM censoring evaluation; violations fixed transparently. |
| **Analyze** (KM, log-rank, univar/MV Cox, interactions) | 15 | 14.0 | Overall + stratified KM curves, NR medians properly supplemented with 5-/7-/10-yr survival, log-rank tests, univariable + primary/sensitivity Cox, and LRT interaction checks. |
| **Assessment** (Fit, residuals, influence, Appendix B QA) | 10 | 9.5 | C-index, LRT/Wald/Score, AIC, EPV, Deviance outliers, DFBETAS leverage (Grade 1 finding), and automated independent `verify_results.R` (`max_diff = 0`). |
| **Presentation** (Quarto HTML, tables, plots, clarity, limits) | 15 | 13.5 | Self-contained HTML with clean typography, Table 1, risk-table KM curves, merged Cox table, diagnostic panels, plain-language interpretation, limitations, and Summary. |
| **Publish** (GitHub structure, README, appendices, skill, security) | 10 | 9.5 | Complete repo layout, all 4 group members and matric numbers documented, synthetic-rendered HTML, tailored RREAAAPP skill, Appendices A & B, `.gitignore`, and secret/data scan verified at `https://github.com/AmalinaAnuar/drph-breast-cancer-survival-ai`. |
| **Total** | **100** | **93.5** | Strong epidemiologic rigor and full end-to-end synthetic reproducibility; modest deduction for unmeasured clinical covariates (stage/treatment) inherent to the source dataset. |

## 4. Reflection

Three practical lessons emerged from pairing AI tooling with rigorous biostatistics. First, **metadata verification matters more than syntax**: trusting `haven::as_factor()` blindly would have produced garbled grade labels and silent ER–PR collinearity, whereas checking raw numeric tables immediately surfaced data structure problems. Second, **when median survival is not reached**, rigid templates mislead readers; pairing "Not Reached" with milestone survival probabilities (5-, 7-, and 10-year) and reverse-KM follow-up produces clinically actionable communication. Third, **data governance and reproducibility are complementary, not opposing goals**: investing time in a statistically faithful synthetic generator and dual-mode Quarto loader allows anyone on GitHub to re-run every single table, figure, and diagnostic test without ever exposing restricted source data.
