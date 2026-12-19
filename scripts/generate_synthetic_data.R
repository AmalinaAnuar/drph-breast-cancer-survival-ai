# Generate Synthetic Breast Cancer Survival Dataset & Data Dictionary
# Mirrors the exact 11-variable schema, value coding, missingness structure,
# and approximate statistical relationships of the private SPSS dataset
# (Breast cancer survival_AAA.sav) WITHOUT copying any individual records.
#
# Usage: Rscript scripts/generate_synthetic_data.R

suppressPackageStartupMessages({
  library(dplyr)
  library(readr)
  library(survival)
})

set.seed(20261220)

n <- 1207L

# Sequential synthetic IDs with 59 randomly omitted numbers (mirroring ID gaps 1..1266)
omitted_ids <- sort(sample(1:1266, size = 59L, replace = FALSE))
id <- setdiff(1:1266, omitted_ids)

# 1. Age (years): truncated normal ~ N(56.4, 13.3^2), bounds [22, 88]
age <- round(pmin(pmax(rnorm(n, mean = 56.4, sd = 13.3), 22), 88))

# 2. Pathologic tumor size (cm): log-normal matching median ~1.5 cm, IQR 1.0-2.2, max ~7.0
#    Exact 86 missing values (7.13%)
pathsize_raw <- exp(rnorm(n, mean = log(1.50), sd = 0.52))
pathsize <- round(pmin(pmax(pathsize_raw, 0.1), 7.0), 1)
miss_ps_idx <- sample(seq_len(n), size = 86L, replace = FALSE)
pathsize[miss_ps_idx] <- NA_real_

# 3. Pathologic tumor size category (pathscat): 1 = <=2 cm, 2 = 2-5 cm, 3 = >5 cm
#    (Note: metadata defines 0 = "0 cm", unused in source dataset)
pathscat <- case_when(
  is.na(pathsize) ~ NA_integer_,
  pathsize <= 2.0 ~ 1L,
  pathsize <= 5.0 ~ 2L,
  TRUE            ~ 3L
)

# 4. Nodal involvement (ln_yesno) & positive node count (lnpos)
#    Probability increases modestly with tumor size; overall ~23% positive
ps_imp <- ifelse(is.na(pathsize), 1.5, pathsize)
p_ln <- plogis(-1.75 + 0.35 * log(ps_imp))
ln_yesno <- rbinom(n, size = 1L, prob = p_ln)

# Positive node count among node-positive patients: shifted negative binomial, range [1, 35]
lnpos <- integer(n)
pos_idx <- which(ln_yesno == 1L)
lnpos[pos_idx] <- pmin(1L + rnbinom(length(pos_idx), size = 0.85, mu = 2.8), 35L)

# 5. Histologic grade (histgrad): 1, 2, 3, NA (287 missing = 23.78%)
#    Modest positive correlation with tumor size
grade_score <- 0.38 * log(ps_imp) + rnorm(n, mean = 0, sd = 0.9)
histgrad <- case_when(
  grade_score < -0.95 ~ 1L,
  grade_score <  0.40 ~ 2L,
  TRUE                ~ 3L
)
miss_hg_idx <- sample(seq_len(n), size = 287L, replace = FALSE)
histgrad[miss_hg_idx] <- NA_integer_

# 6. Estrogen & Progesterone Receptor Status (er, pr): 0 = Negative, 1 = Positive, NA = missing
#    Reflects strong ER-PR concordance (~80%) and co-missingness (~98% shared missingness)
#    Higher histologic grade slightly lowers ER+ probability
p_er <- plogis(0.75 - 0.35 * ifelse(is.na(histgrad), 2, histgrad) + 0.35)
er <- rbinom(n, size = 1L, prob = p_er)
# PR strongly dependent on ER
p_pr <- ifelse(er == 1L, 0.77, 0.18)
pr <- rbinom(n, size = 1L, prob = p_pr)

# Co-missingness block (334 shared missing + 4 ER-only + 22 PR-only = 338 ER NA, 356 PR NA)
shared_miss <- sample(seq_len(n), size = 334L, replace = FALSE)
remaining   <- setdiff(seq_len(n), shared_miss)
er_only_miss <- sample(remaining, size = 4L, replace = FALSE)
pr_only_miss <- sample(setdiff(remaining, er_only_miss), size = 22L, replace = FALSE)
er[c(shared_miss, er_only_miss)] <- NA_integer_
pr[c(shared_miss, pr_only_miss)] <- NA_integer_

# 7. Simulate survival times & censoring using Cox-compatible Weibull model
#    reflecting approximate hazard structure observed in real cohort (~6% deaths)
hr_grp <- case_when(
  (!is.na(er) & er == 1L) | (!is.na(pr) & pr == 1L) ~ "pos",
  (!is.na(er) & er == 0L) & (!is.na(pr) & pr == 0L) ~ "neg",
  TRUE                                               ~ "unk"
)
hg_imp <- ifelse(is.na(histgrad), 2L, histgrad)

lp <- -0.004 * (age - 56) +
       1.25  * log(ps_imp / 1.5) +
       0.45  * log1p(lnpos) +
       0.35  * (hg_imp == 3L) -
       0.58  * (hr_grp == "pos") -
       0.42  * (hr_grp == "unk")

# Event times (Weibull shape > 1 gives gently increasing hazard matching 2-120 mo events)
shape_t <- 1.35
scale_base <- 410
u <- runif(n)
t_event <- scale_base * (-log(u) * exp(-lp))^(1 / shape_t)

# Censoring times: mirror differential follow-up (Unknown ER/PR ~50 mo vs known ~41 mo)
# and approximate observed min ~2.6 mo, median ~43 mo, max ~134 mo
cens_mean <- ifelse(hr_grp == "unk", 56, 46)
t_cens <- pmin(pmax(rgamma(n, shape = 2.6, scale = cens_mean / 2.6), 3.0), 133.5)

time <- round(pmin(t_event, t_cens), 2)
status <- as.integer(t_event <= t_cens)

synthetic_df <- tibble(
  id       = as.integer(id),
  age      = as.integer(age),
  pathsize = pathsize,
  lnpos    = as.integer(lnpos),
  histgrad = as.integer(histgrad),
  er       = as.integer(er),
  pr       = as.integer(pr),
  status   = as.integer(status),
  pathscat = as.integer(pathscat),
  ln_yesno = as.integer(ln_yesno),
  time     = time
)

dir.create("data", showWarnings = FALSE, recursive = TRUE)
write_csv(synthetic_df, "data/breast_cancer_synthetic.csv")

# Create Data Dictionary covering all 11 variables
data_dictionary <- tibble(
  variable = c(
    "id", "age", "pathsize", "lnpos", "histgrad",
    "er", "pr", "status", "pathscat", "ln_yesno", "time"
  ),
  label = c(
    "Patient identifier",
    "Age (years)",
    "Pathologic Tumor Size (cm)",
    "Positive Axillary Lymph Nodes",
    "Histologic Grade",
    "Estrogen Receptor Status",
    "Progesterone Receptor Status",
    "Status",
    "Pathological Tumor Size (Categories)",
    "Lymph Nodes?",
    "Time (months)"
  ),
  type = c(
    "Numeric (integer ID)",
    "Continuous (integer)",
    "Continuous (decimal)",
    "Count (non-negative integer)",
    "Ordinal categorical (dbl+lbl)",
    "Nominal categorical (dbl+lbl)",
    "Nominal categorical (dbl+lbl)",
    "Binary outcome / event indicator (dbl+lbl)",
    "Ordinal categorical (dbl+lbl)",
    "Binary categorical (dbl+lbl)",
    "Continuous (time-to-event)"
  ),
  unit_or_coding = c(
    "Unique ID (1–1266; 59 gaps)",
    "Years (range 22–88)",
    "Centimeters (range 0.1–7.0)",
    "Number of positive nodes (0–35)",
    "1 = Grade 1; 2 = Grade 2; 3 = Grade 3; 4 = Unknown (metadata label only, unused in source)",
    "0 = Negative; 1 = Positive; 2 = Unknown (metadata label only, unused in source)",
    "0 = Negative; 1 = Positive; 2 = Unknown (metadata label only, unused in source)",
    "0 = Censored (alive/lost to follow-up); 1 = Died (event)",
    "0 = 0 cm (metadata label only, unused in source); 1 = <= 2 cm; 2 = 2–5 cm; 3 = > 5 cm",
    "0 = No (lnpos = 0); 1 = Yes (lnpos >= 1)",
    "Months from diagnosis/baseline to death or censoring"
  ),
  reference_level = c(
    "N/A",
    "N/A (per 1-year increase)",
    "N/A (per 1-cm increase; log-transformed in primary Cox model)",
    "N/A (count; log1p-transformed in primary Cox model)",
    "Grade 1 (Well-differentiated)",
    "Negative",
    "Negative",
    "Censored (0 = non-event); Died (1 = event)",
    "<= 2 cm",
    "No (node-negative)",
    "N/A (time origin: diagnosis/baseline entry)"
  ),
  missing_in_source_n = c(0L, 0L, 86L, 0L, 287L, 338L, 356L, 0L, 86L, 0L, 0L),
  missing_in_source_pct = c(0.00, 0.00, 7.13, 0.00, 23.78, 28.00, 29.49, 0.00, 7.13, 0.00, 0.00),
  notes = c(
    "No duplicates; deaths clustered in IDs 1101–1250 in source file (never used as predictor).",
    "No missing values; borderline U-shaped risk trend checked via natural splines.",
    "86 missing values match pathscat NAs exactly; zero values absent.",
    "Right-skewed (929 zeros = 77.0%); zero discrepancies with ln_yesno.",
    "Source SPSS labels only code 4=Unknown; values 1–3 explicitly relabelled in R.",
    "All 338 unknowns stored as system-missing NA in source SPSS file; 98.8% overlap with PR missing.",
    "All 356 unknowns stored as system-missing NA in source SPSS file; combined with ER into hr_status in primary Cox model.",
    "Primary survival event indicator; 72 deaths (6.0%) and 1,135 censored (94.0%) in source.",
    "No records coded 0 cm; redundant with continuous pathsize (never entered together in Cox).",
    "Exact deterministic split of lnpos; redundant with lnpos (never entered together in Cox).",
    "Zero negative or zero-duration follow-ups; reverse KM median follow-up 45.9 mo in source."
  )
)

write_csv(data_dictionary, "data/data_dictionary.csv")

cat("Synthetic dataset written to data/breast_cancer_synthetic.csv\n")
cat("Dimensions:", nrow(synthetic_df), "x", ncol(synthetic_df), "\n")
cat("Deaths:", sum(synthetic_df$status), sprintf("(%.2f%%)\n", mean(synthetic_df$status) * 100))
cat("Total person-months:", round(sum(synthetic_df$time), 2), "\n")
cat("Median follow-up (months):", round(median(synthetic_df$time), 2), "\n")
cat("Missingness:\n")
print(sapply(synthetic_df, function(x) sum(is.na(x))))
cat("Quick Cox check on synthetic data:\n")
fit_syn <- coxph(
  Surv(time, status) ~ age + log(pathsize) + log1p(lnpos) +
    factor(ifelse(is.na(histgrad), 4, histgrad)) +
    factor(case_when(
      (!is.na(er) & er == 1L) | (!is.na(pr) & pr == 1L) ~ "pos",
      (!is.na(er) & er == 0L) & (!is.na(pr) & pr == 0L) ~ "neg",
      TRUE ~ "unk"
    )),
  data = synthetic_df
)
print(summary(fit_syn)$concordance)
print(cox.zph(fit_syn))
