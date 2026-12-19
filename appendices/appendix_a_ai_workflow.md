# Appendix A: AI Workflow Documentation

## 1. Environment and Tooling

This breast cancer survival analysis was developed in a reproducible local environment on **macOS** running **R 4.6.1 (2026-06-24)** and **Quarto 1.10.18** (bundled with RStudio), with version control managed via **Git**. Core R packages used were `haven` (SPSS import), `janitor` (column standardization), `tidyverse` (`dplyr`, `ggplot2`, `readr`, `tibble`), `survival` (Kaplan–Meier, log-rank, Cox PH, Schoenfeld/Martingale/Deviance/DFBETAS residuals), `car` (generalized VIF), `splines` (nonlinearity checks), `broom` (tidy diagnostics), `gtsummary` and `gt` (publication tables), and `cowplot` / `scales` (multi-panel KM figures with aligned number-at-risk tables). Because `survminer` and `ggsurvfit` were not pre-installed locally, custom `ggplot2` + `cowplot` helper functions were authored so the entire report renders offline with zero fragile package dependencies.

AI assistance was conducted interactively using **Antigravity (Google DeepMind)** inside the workspace `/Users/amalinaanuar/Downloads/assignment Prof KIM survival ai`. All AI-generated code was executed directly in R, audited line-by-line, cross-checked against an independent base-R verification script (`scripts/verify_results.R`), and constrained by strict data-governance rules prohibiting any upload or commit of the raw SPSS file (`Breast cancer survival_AAA.sav`).

## 2. Analytical Context and Constraints

The analysis evaluates all-cause mortality and clinicopathologic prognostic factors in a breast cancer cohort (`N = 1,207`, 11 variables: `id`, `age`, `pathsize`, `lnpos`, `histgrad`, `er`, `pr`, `status`, `pathscat`, `ln_yesno`, `time`) under the **RREAAAPP** framework (**R**eason, **R**ead, **E**xplore, **A**ssumptions, **A**nalyze, **A**ssessment, **P**resentation, **P**ublish). Key project constraints guided every prompt:

1. **Strict word limit:** Keep Part A prose ≤ 1,000 words (excluding tables, figures, captions, code, and references).
2. **Factor-coding integrity:** Explicitly verify SPSS numeric coding (`0 = Censored`, `1 = Died`; ER/PR `0 = Negative`, `1 = Positive`, `2 = Unknown`) before survival modelling.
3. **Redundancy and assumption discipline:** Avoid entering paired variables (`pathsize` with `pathscat`; `lnpos` with `ln_yesno`) simultaneously; test PH, linearity, multicollinearity, interactions, outliers, and non-informative censoring.
4. **Public-repository privacy:** Exclude `Breast cancer survival_AAA.sav` via `.gitignore` and generate a synthetic CSV dataset plus data dictionary for end-to-end public reproducibility.

## 3. Summary of Key Prompts

Five structured stages drove the human–AI collaboration (full sanitized prompt records appear in `appendices/appendix_a_prompt_transcripts.md`):

1. **Schema & Audit Prompt (Read/Explore):** Instructed the AI to load the SPSS file, inspect raw numeric value labels before factor conversion, audit duplicate/missing IDs, check `time <= 0`, cross-check `pathscat` vs `pathsize` and `ln_yesno` vs `lnpos`, and compute cohort totals and missingness. This immediately revealed partial SPSS labels on `histgrad`, unused `0 cm`/`Unknown` labels, system-missing ER/PR coding, and the ID-ordering anomaly.
2. **KM, Log-Rank & Cox Strategy Prompt (Assumptions/Analyze):** Requested overall and stratified KM curves, reverse-KM median follow-up, univariable/multivariable Cox models, `cox.zph()` PH checks, spline/log linearity checks, `car::vif()` diagnostics, and clinically relevant interaction tests (`er * pr`, `ln_yesno * pathsize`, `ln_yesno * pathscat`). This surfaced severe ER–PR co-missingness collinearity (`GVIF > 16`) and statistically significant nonlinearity in `lnpos` and `pathsize`, leading to the composite `hr_status` phenotype and log-transformed primary model (`ΔAIC = −11.4`).
3. **Residual & Influence Diagnostics Prompt (Assessment):** Requested Martingale, Deviance, and DFBETAS diagnostics plus reverse-KM censoring tests by covariates. This pinpointed Grade 1's sparse event count (2 deaths) as the source of high DFBETAS leverage and identified differential follow-up duration by Unknown ER/PR status (historical testing era effect).
4. **Synthetic Data & Verification Prompt (Governance/QA):** Directed the AI to build a seeded Weibull-based synthetic generator (`scripts/generate_synthetic_data.R`) mirroring marginal distributions, co-missingness, and ~6% event rate without copying patient rows, plus an independent base-R checker (`scripts/verify_results.R`).
5. **Quarto Report & Pre-Push Security Prompt (Presentation/Publish):** Directed generation of a self-contained Quarto HTML report enforcing the ≤ 1,000-word Part A limit, dual-mode data loading (local `.sav` if present, otherwise `data/breast_cancer_synthetic.csv`), tailored RREAAAPP skill file, README, appendices, and a mandatory pre-push security audit.

## 4. Workflow Architecture

```mermaid
flowchart LR
    A["1. Reason<br/>Public health question &<br/>survival components"] --> B["2. Read<br/>haven::read_sav() / synthetic CSV<br/>Verify raw SPSS codes"]
    B --> C["3. Explore<br/>ID/time audit, missingness,<br/>redundancy & EDA plots"]
    C --> D["4. Assumptions<br/>cox.zph(), LML, Martingale,<br/>GVIF & reverse-KM censoring"]
    D --> E["5. Analyze<br/>KM + log-rank, univar Cox,<br/>MV Cox (primary + sensitivity)"]
    E --> F["6. Assessment<br/>C-index, LRT/Wald/Score,<br/>Deviance, DFBETAS & verify_results.R"]
    F --> G["7. Presentation<br/>Quarto .qmd → HTML<br/>Tables, figures & Part A ≤1000w"]
    G --> H["8. Publish<br/>Synthetic data + dictionary,<br/>.gitignore & security gate"]
```

## 5. Human Oversight and Quality Control

AI accelerated boilerplate R scripting, diagnostic exploration, and Quarto formatting, while human judgement governed every epidemiologic decision: retaining `"Unknown"` categories versus complete-case deletion (45% sample loss), combining ER/PR to remove artificial collinearity rather than dropping hormone receptors, reporting "Not Reached" median survival alongside 5- and 7-year milestone rates, and refusing to publish real patient records.
