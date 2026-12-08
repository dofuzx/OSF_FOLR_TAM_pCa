# ============================================================
# L1: Random-effects meta-analysis of adjusted HR (log scale)
#
# Architectural principle:
#   L1 does NOT read the CSV independently and does NOT de-duplicate
#   on its own. All data preparation is handled once in 00_setup.R.
#   L1 only fits the primary model on d_primary and writes the output.
#
#   This guarantees that the "primary analysis" is the SAME dataset and
#   the SAME inference settings used by downstream scripts
#   (publication_bias, sensitivity_analyses, three_branch_decision).
#
#   If the SAP requires a strict adjusted-only primary analysis, modify
#   the priority logic inside 00_setup.R so that d_primary contains only
#   adjusted records. Do NOT filter again inside this script, otherwise
#   the primary analysis will diverge from the downstream analyses.
#
# Runtime notes (verified on R 4.4.3 / meta 8.5-0):
#   - predict() has no applicable method for class c("metagen","meta")
#     in meta 8.5-0. Prediction-interval bounds are read directly from
#     summarize_fit(m1)$pi_low / pi_high.
#   - metainf() objects (class c("metainf","meta")) cannot be coerced
#     with as.data.frame(); the leave-one-out export is built manually
#     from the documented list elements.
#   - Run this script from the folder that contains 00_setup.R.
#     Do NOT use source(file.path(.SETUP_DIR, "00_setup.R")) here:
#     .SETUP_DIR is created inside 00_setup.R and does not exist yet
#     on a cold start.
# ============================================================

## ---- 0. Load the shared setup ----
source("00_setup.R")

if (!exists("d_primary")) {
  stop("00_setup.R did not provide d_primary; check that setup ran successfully.")
}

## ---- 1. Data-quality assertions on d_primary (relies on hr_valid) ----
stopifnot(
  "d_primary must not contain any row with hr_valid = FALSE" =
    all(d_primary$hr_valid %in% TRUE),
  "d_primary must not contain duplicated Study labels" =
    !any(duplicated(d_primary$Study)),
  "d_primary must have finite logHR and seHR" =
    all(is.finite(d_primary$logHR)) && all(is.finite(d_primary$seHR)),
  "d_primary must contain at least 2 studies" =
    nrow(d_primary) >= 2
)

cat(sprintf(
  "L1 dataset: k = %d studies (adjusted records: %d / %d, %.1f%%)\n",
  nrow(d_primary),
  sum(d_primary$adjusted_flag %in% TRUE),
  nrow(d_primary),
  100 * mean(d_primary$adjusted_flag %in% TRUE)
))

## ---- 2. Primary analysis (shares fit_l1 with downstream scripts) ----
m1 <- fit_l1(d_primary)
s1 <- summarize_fit(m1)

cat("\n=== Primary random-effects meta-analysis (REML + HK) ===\n")
cat(sprintf("Pooled HR = %.3f (95%% CI %.3f - %.3f)\n",
            s1$HR, s1$lower_HR, s1$upper_HR))
cat(sprintf("I2 = %.1f%%, tau2 = %.4f, k = %d\n",
            100 * s1$I2, s1$tau2, s1$k))
cat(sprintf("95%% prediction interval (HR scale): %.3f - %.3f\n",
            exp(s1$pi_low), exp(s1$pi_high)))

print(summary(m1))

# NOTE: print(predict(m1)) was removed. In meta 8.5-0, predict() has no
# method for class c("metagen","meta") and would abort the script before
# the CSV is written. The prediction interval is already computed by
# fit_l1(method.predict = "HK") and stored in s1$pi_low / s1$pi_high.
cat(sprintf("95%% prediction interval (log scale): %.3f - %.3f\n",
            s1$pi_low, s1$pi_high))

## ---- 3. Structured output (for report and downstream reference) ----
write.csv(s1, file.path(.OUT_DIR, "L1_primary_summary.csv"), row.names = FALSE)

## ---- 4. Sensitivity analyses (tau^2 estimator + leave-one-out) ----
cat("\n=== Sensitivity: tau^2 estimator (Paule-Mandel) ===\n")
m_pm <- update(m1, method.tau = "PM")
print(summary(m_pm))

cat("\n=== Sensitivity: leave-one-out ===\n")
mi <- metainf(m1)
print(mi)

# as.data.frame(metainf(...)) fails in meta 8.5-0 with
# "cannot coerce class 'metainf' to a data.frame".
# Build the export data frame explicitly from documented fields.
loo_df <- data.frame(
  study    = mi$studlab,
  logHR    = mi$TE,
  se_logHR = mi$seTE,
  lower    = mi$lower,
  upper    = mi$upper,
  pval     = mi$pval,
  I2       = mi$I2,
  tau2     = mi$tau2,
  stringsAsFactors = FALSE
)
write.csv(loo_df, file.path(.OUT_DIR, "L1_leave_one_out.csv"), row.names = FALSE)

## ---- 5. Optional strict adjusted-only sensitivity (NOT the primary analysis) ----
# Purpose: answer whether the conclusion changes when only adjusted HRs
# are included. Reported as a sensitivity analysis, not as the main result.
d_adj <- d_primary[d_primary$adjusted_flag %in% TRUE, , drop = FALSE]
if (nrow(d_adj) >= 2 && nrow(d_adj) < nrow(d_primary)) {
  m_adj <- fit_l1(d_adj)
  s_adj <- summarize_fit(m_adj)
  cat(sprintf(
    "\n=== Sensitivity: strict adjusted-only (k = %d) ===\n",
    s_adj$k
  ))
  cat(sprintf("Pooled HR = %.3f (95%% CI %.3f - %.3f)\n",
              s_adj$HR, s_adj$lower_HR, s_adj$upper_HR))
  write.csv(s_adj,
            file.path(.OUT_DIR, "L1_sensitivity_adjusted_only.csv"),
            row.names = FALSE)
} else if (nrow(d_adj) == nrow(d_primary)) {
  cat("\nAll d_primary records are adjusted; strict adjusted-only equals primary.\n")
} else {
  cat("\nFewer than 2 adjusted records; strict adjusted-only sensitivity skipped.\n")
}

## ---- 6. Version note ----
cat(sprintf("\nmeta version: %s\n", as.character(packageVersion("meta"))))
if (utils::compareVersion(as.character(packageVersion("meta")), "7.0-0") <= 0) {
  message(
    "Note: in meta <= 7.0-0, method.predict = \"HK\" corresponds to HK-PR. ",
    "Please confirm the prediction-interval method wording in the report."
  )
}
