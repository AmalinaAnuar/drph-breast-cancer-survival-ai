---
name: RREAAAPP_survival_breast_cancer
description: End-to-end RREAAAPP workflow for reproducible breast cancer survival analysis in R and Quarto using SPSS (.sav) or synthetic CSV datasets.
author: Amalina Anuar (GitHub: AmalinaAnuar)
version: 1.0.0
---

# RREAAAPP Skill: Breast Cancer Survival Analysis in R

Use this skill to plan, audit, model, verify, report, and publish a reproducible time-to-event survival analysis for breast cancer cohorts using **R**, **Quarto**, and the **RREAAAPP** framework (**R**eason, **R**ead, **E**xplore, **A**ssumptions, **A**nalyze, **A**ssessment, **P**resentation, **P**ublish).

## 1. Reason (Study Framing & Survival Definition)
- State a concise public health research question, one general objective, and 3–4 specific objectives.
- Explicitly define all four survival components mapped to dataset columns:
  - **Outcome (Event):** All-cause mortality (`status`: `0 = Censored`, `1 = Died`).
  - **Time variable:** Follow-up duration in months (`time`).
  - **Time origin:** Date of diagnosis / baseline cohort entry.
  - **Censoring definition:** Right-censoring for patients alive at study close or lost to follow-up (`status == "Censored"`).
- Keep main narrative report (Part A) strictly within **1,000 words** (excluding tables, figures, captions, code, and references).

## 2. Read (Import, Clean & Governance)
- Load `.sav` using `haven::read_sav()` (or fallback `readr::read_csv()` for public synthetic reproducibility).
- Standardize column names via `janitor::clean_names()`.
- **Verify raw numeric codes and SPSS value labels BEFORE converting to factors:**
  - Confirm `status` maps `0 -> Censored` and `1 -> Died`.
  - Confirm `er` / `pr` map `0 -> Negative`, `1 -> Positive`, `2 -> Unknown` (and check whether unknowns are actually stored as system-missing `NA`).
  - Check `histgrad` for partial SPSS value labels (e.g., only `4 = Unknown` labelled while `1, 2, 3` remain unlabelled numerics).
  - Verify `pathscat` (`0 = 0 cm`, `1 = <= 2 cm`, `2 = 2–5 cm`, `3 = > 5 cm`) and `ln_yesno` (`0 = No`, `1 = Yes`).
  - Never rely blindly on `haven::as_factor()` without inspecting `table(raw_num, factor_var, useNA = "ifany")`.
- Set clinically meaningful reference levels explicitly (`Censored`, `No`, `<= 2 cm`, `Grade 1`, `Negative`, `ER-/PR-`).
- **Data Governance:** Never commit real patient `.sav` files to public GitHub. Exclude `*.sav` in `.gitignore`, generate a synthetic dataset (`data/breast_cancer_synthetic.csv`) preserving schema and statistical structure without copying records, and publish `data/data_dictionary.csv`.

## 3. Explore (Quality Audit & Summaries)
- Check `id` for duplicates, range, gaps, and any ordering anomaly relative to `status` (never use `id` as a predictor).
- Check `time` for zero, negative, or implausible durations.
- Audit missingness and unused SPSS metadata labels (`pathscat == 0` vs `pathsize == 0`; `er`/`pr` system `NA` vs code `2`; `histgrad` `NA` vs code `4`).
- Audit **redundant/collinear variable pairs** before modelling:
  - `pathsize` (continuous) vs `pathscat` (categorical)
  - `lnpos` (count) vs `ln_yesno` (binary)
  - `er` vs `pr` co-missingness when `Unknown` is retained as a level!
- Visualize continuous variables (`age`, `pathsize`, `lnpos`, `time`) with histograms/boxplots and categorical variables (`histgrad`, `er`, `pr`, `pathscat`, `ln_yesno`, `status`) with bar charts.
- Report: total `N`, deaths (`n`, `%`), censored (`n`, `%`), total person-months, crude median follow-up (IQR), and reverse-KM median follow-up (95% CI).

## 4. Assumptions (PH, Linearity & Censoring)
- **Proportional Hazards (PH):** Test globally and per covariate using `survival::cox.zph()` plus scaled Schoenfeld residual plots and log-minus-log (LML) plots (`log(-log(S(t)))` vs `log(t)`) for `ln_yesno`, `er`, `pr`, `histgrad`, and `pathscat`.
- **Linearity (Functional Form):** Inspect Martingale residuals and compare linear vs `splines::ns(..., df = 3)` / log transformations for `age`, `pathsize`, and `lnpos` (`log(pathsize)`, `log1p(lnpos)`).
- **Non-informative Censoring:** Compare censoring proportions, early censoring (<24 mo), and reverse-KM censoring time distributions across `histgrad`, `er`, `pr`, `pathscat`, and `ln_yesno`; interpret clinically (e.g., historical cohort era effects for missing receptor testing).
- Document every assumption violation or transformation decision explicitly, including fallback strategies (stratification `strata()`, time-interactions `tt()`, spline/log transforms, or joint hormone receptor phenotype `hr_status`).

## 5. Analyze (KM, Log-Rank & Cox PH)
- **Kaplan-Meier & Log-Rank:**
  - Fit overall `survfit(Surv(time, status == "Died") ~ 1)` and stratified curves across `ln_yesno`, `pathscat`, `histgrad`, `er`, `pr`, and `hr_status`.
  - Extract median survival (95% CI) — if >50% survive (`NA`), report **"Not Reached (NR)"** and provide milestone survival (12, 36, 60, 84, 120 months).
  - Compare groups using `survival::survdiff()` (log-rank test).
- **Cox PH Regression:**
  - Fit univariable Cox models for every candidate predictor.
  - Fit multivariable Cox models **excluding redundant pairs** (`pathsize` OR `pathscat`; `lnpos`/`log1p(lnpos)` OR `ln_yesno`).
  - Handle ER–PR co-missingness collinearity transparently (e.g., use composite `hr_status` in primary model; report separate ER/PR and complete-case models as sensitivity analyses).
  - Evaluate clinically plausible interactions (`er * pr`, `ln_yesno * pathsize`, `ln_yesno * pathscat`) via likelihood ratio tests (`anova()`).

## 6. Assessment (Fit, Diagnostics & Independent Verification)
- Report overall model performance: Concordance index (C-index, SE), Likelihood Ratio Test, Wald Test, Score (log-rank) Test, AIC, and Events Per Variable (EPV).
- Check multicollinearity with `car::vif()` (`GVIF^(1/(2*Df))`).
- Inspect residual diagnostics via `broom` and `survival::residuals()`:
  - **Martingale:** functional form before/after transformation.
  - **Deviance:** outliers (`|d| > 2.5` or `> 3.0`).
  - **DFBETAS / Score residuals:** influential observations (especially sparse reference-group events).
- Execute an independent verification script (`scripts/verify_results.R`) re-computing raw coding checks, KM estimates, log-rank p-values, and manual `exp(coef)` Wald CIs.

## 7. Presentation (Quarto Report)
- Render self-contained HTML (or PDF) from `.qmd` using `haven`, `tidyverse`, `janitor`, `survival`, `broom`, `gtsummary`, `gt`, and `cowplot`/`scales`.
- Required outputs:
  1. Table 1 (baseline characteristics stratified by `status`).
  2. Overall & stratified KM curves with number-at-risk tables, median survival (or NR), milestone survival, and log-rank p-value.
  3. Univariable & multivariable Cox PH table with aHR, 95% CI, p-values, and explicit reference groups.
  4. `cox.zph()` summary table + Schoenfeld and LML plots.
  5. Diagnostic plots (Martingale, Deviance, DFBETAS).
- Include plain-language clinical/public health interpretation, key limitations (censoring, unmeasured treatment/stage confounders, missing receptor/grade data, data-quality anomalies), and a concise Summary paragraph.

## 8. Publish (GitHub Governance & Security Gate)
- Publish to a public repository under `https://github.com/AmalinaAnuar/` containing:
  - `README.md` (team names/matric numbers, dataset description, synthetic reproduction guide)
  - Report `.qmd` and rendered `.html`/`.pdf`
  - `appendices/` (Appendix A AI workflow + transcripts; Appendix B evaluation/verification)
  - `skills/RREAAAPP_survival_breast_cancer.md`
  - `data/data_dictionary.csv` and `data/breast_cancer_synthetic.csv`
  - `scripts/` (synthetic generator & independent verification script)
- **Mandatory pre-push security check:** Verify `.gitignore` excludes `*.sav`, inspect `git status` and `git ls-files`, grep for tokens/passwords/API keys/real emails/names, and verify no real patient `.sav` or copied rows are staged.
