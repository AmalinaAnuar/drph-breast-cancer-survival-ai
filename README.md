# DrPH Breast Cancer Survival Analysis — RREAAAPP Framework

Reproducible survival analysis of a breast cancer cohort (`N = 1,207`, 11 clinical and pathologic variables) conducted in **R** and **Quarto** using the **RREAAAPP** workflow (**R**eason, **R**ead, **E**xplore, **A**ssumptions, **A**nalyze, **A**ssessment, **P**resentation, **P**ublish).

## Group Members

| No. | Name | Matric Number |
|---:|---|---|
| 1 | Dr. Aidil Hasibuan bin Abd Rahman | 24203204 |
| 2 | Dr. Amalina binti Anuar (`@AmalinaAnuar`) | 24203205 |
| 3 | Dr. Yazreen Najihah binti Mohd Nor | 24203206 |
| 4 | Dr. Madiihah binti Mohamad Nasriff | 24203199 |

## Data Governance & Dataset Description

- **Private source file (excluded from repository):** `Breast cancer survival_AAA.sav` (`1,207` rows × `11` variables). Excluded via `.gitignore` to comply with data privacy rules — **never committed or pushed**.
- **Public synthetic mirror:** [`data/breast_cancer_synthetic.csv`](data/breast_cancer_synthetic.csv) (`1,207` rows × `11` variables), generated probabilistically via [`scripts/generate_synthetic_data.R`](scripts/generate_synthetic_data.R) to preserve the exact schema, missingness counts, variable relationships, ~6% event rate, and survival behaviour **without copying any real patient record**. The committed [`breast_cancer_survival_report.html`](breast_cancer_survival_report.html) is rendered directly from this synthetic dataset so every published table, figure, and statistic is 100% reproducible from the repository.
- **Data dictionary:** [`data/data_dictionary.csv`](data/data_dictionary.csv) documents all 11 variables (`id`, `age`, `pathsize`, `lnpos`, `histgrad`, `er`, `pr`, `status`, `pathscat`, `ln_yesno`, `time`), coding, reference levels, missingness, and quality notes.

## Repository Structure

```text
.
├── .gitignore                                # Excludes *.sav, secrets, caches
├── README.md                                 # Project overview & reproduction guide
├── breast_cancer_survival_report.qmd         # Quarto source (dual-mode: .sav or synthetic CSV)
├── breast_cancer_survival_report.html        # Self-contained rendered HTML report
├── data/
│   ├── breast_cancer_synthetic.csv           # Synthetic mirror dataset (safe for public GitHub)
│   └── data_dictionary.csv                   # Complete 11-variable data dictionary
├── scripts/
│   ├── generate_synthetic_data.R             # Reproducible Weibull-based synthetic generator
│   └── verify_results.R                      # Independent Appendix B verification script
├── appendices/
│   ├── appendix_a_ai_workflow.md             # AI workflow, context, prompts & Mermaid diagram
│   ├── appendix_a_prompt_transcripts.md      # Sanitized sub-appendix of prompt checkpoints
│   └── appendix_b_evaluation.md              # Verification, errors fixed, rubric & reflection
└── skills/
    └── RREAAAPP_survival_breast_cancer.md    # Tailored reusable RREAAAPP skill file
```

## Key Findings (Private Source Reference vs. Synthetic Mirror)

- **Private source reference (`Breast cancer survival_AAA.sav`, excluded from GitHub):** `N = 1,207`, `72` deaths (`6.0%`), `56,676.5` person-months; reverse-KM median follow-up `45.9` mo (95% CI: `43.1–47.9`); median survival **Not Reached** (5-yr `91.8%`, 10-yr `86.1%`); `log(pathsize)` doubling aHR `2.32` (95% CI: `1.64–3.27`), `log1p(lnpos)` aHR `1.53` (95% CI: `1.15–2.04`), C-index `0.764`, global PH p = `0.58`.
- **Published synthetic mirror (`data/breast_cancer_synthetic.csv`, rendered in `breast_cancer_survival_report.html`):** `N = 1,207`, `72` deaths (`6.0%`), `57,543.2` person-months; reverse-KM median follow-up `44.6` mo (95% CI: `42.4–45.9`); median survival **Not Reached** (5-yr `93.9%`, 10-yr `81.6%`); `log(pathsize)` doubling aHR `2.79` (95% CI: `1.95–3.99`), C-index `0.710`, global PH p = `0.84`.
- **Key QA discoveries:** Partial SPSS labels on `histgrad`; system-missing ER/PR coding (unused code `2`); zero `0 cm` records; severe ER–PR co-missingness collinearity (`GVIF > 16`) resolved via composite `hr_status`; nonlinearity in `pathsize`/`lnpos`; Grade 1 sparse-event DFBETAS leverage; ID ordering artifact (`1101–1250`) in the source file.

## Reproducing the Analysis from Synthetic Data

### Prerequisites

- **R** ≥ 4.2 (developed on R 4.6.1)
- **Quarto** ≥ 1.4 (developed on Quarto 1.10.18)
- R packages:

```r
install.packages(c(
  "haven", "tidyverse", "janitor", "survival",
  "broom", "car", "splines", "gtsummary", "gt",
  "cowplot", "scales", "readr"
))
```

### Step-by-Step Commands

```bash
# 1. Clone the repository
git clone https://github.com/AmalinaAnuar/drph-breast-cancer-survival-ai.git
cd drph-breast-cancer-survival-ai

# 2. (Optional) Regenerate the synthetic dataset & data dictionary
Rscript scripts/generate_synthetic_data.R

# 3. Run independent survival verification checks (Appendix B)
Rscript scripts/verify_results.R data/breast_cancer_synthetic.csv

# 4. Render the full Quarto HTML report end-to-end from synthetic data (default)
quarto render breast_cancer_survival_report.qmd

# (Optional, local only) Render from private .sav if present in project root
quarto render breast_cancer_survival_report.qmd -P use_synthetic:false
```

> By default (`use_synthetic: true`), `breast_cancer_survival_report.qmd` loads `data/breast_cancer_synthetic.csv` and renders end-to-end without error.
