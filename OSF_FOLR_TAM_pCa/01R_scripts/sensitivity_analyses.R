## Eight prespecified sensitivity / robustness checks for L1
## Requires: source("00_setup.R") first.
## Checks:
##   (1) leave-one-out
##   (2) DL vs REML
##   (3) HK vs classic CI (prediction interval held at HK)
##   (4) adjusted only
##   (5) low/moderate ROB only
##   (6) CRC only
##   (7) exclude derived/approximated effects
##   (8) complete-case vs available-case
##
## Notes:
##   - available-case = primary L1 analysis (baseline row).
##   - Complete-case restriction applies only to covariates that may be NA:
##     detection_layer, cancer_type, robins_i.
##     adjusted_flag / derived_flag are logical and never NA after 00_setup.R.
##   - All fits are wrapped in tryCatch so that small-k subsets return NA
##     rather than aborting the whole script.
##   - Check (3) changes ONLY method.random.ci. method.predict is kept at "HK"
##     because "classic" is not a valid value for method.predict; passing it
##     would silently fall back to the default and defeat the purpose of the
##     comparison.

if (!exists("d_primary")) stop("Run source('00_setup.R') first.")

# ---- Safe fit wrapper -------------------------------------------------------
fit_safe <- function(dat, label,
                     method.tau = "REML",
                     method.random.ci = "HK",
                     method.predict = "HK") {
  if (is.null(dat) || nrow(dat) == 0) {
    return(list(label = label, m = NULL, error = "empty dataset"))
  }
  args <- list(dat              = dat,
               method.tau       = method.tau,
               method.random.ci = method.random.ci)
  if ("method.predict" %in% names(formals(fit_l1))) {
    args$method.predict <- method.predict
  }
  m <- tryCatch(do.call(fit_l1, args), error = function(e) e)
  if (inherits(m, "error")) {
    return(list(label = label, m = NULL, error = conditionMessage(m)))
  }
  list(label = label, m = m, error = NULL)
}

# ---- Row summary ------------------------------------------------------------
row_summary <- function(label, m, error = NULL) {
  empty <- data.frame(
    analysis = label,
    k        = if (is.null(m)) 0L else length(m$studlab),
    estimate = NA_real_, lower_est = NA_real_, upper_est = NA_real_,
    HR       = NA_real_, lower_HR  = NA_real_, upper_HR  = NA_real_,
    I2       = NA_real_, tau2      = NA_real_,
    pi_low   = NA_real_, pi_high   = NA_real_,
    ci_excludes_null = NA, pi_crosses_null = NA,
    note = if (is.null(error) || !nzchar(error)) "" else error,
    stringsAsFactors = FALSE
  )
  if (is.null(m) || length(m$studlab) < 2 ||
      length(m$TE.random) != 1 || !is.finite(m$TE.random)) {
    return(empty)
  }
  s <- summarize_fit(m)
  data.frame(
    analysis = label,
    k        = s$k,
    estimate = s$estimate,
    lower_est = s$lower_est,
    upper_est = s$upper_est,
    HR       = s$HR, lower_HR  = s$lower_HR, upper_HR  = s$upper_HR,
    I2       = s$I2, tau2      = s$tau2,
    pi_low   = s$pi_low, pi_high = s$pi_high,
    ci_excludes_null = (s$lower_est > 0 | s$upper_est < 0),
    pi_crosses_null  = (s$pi_low <= 0 & s$pi_high >= 0),
    note = "",
    stringsAsFactors = FALSE
  )
}

# ============================================================================
# Check 1: leave-one-out (with safe fit)
# ============================================================================
loo <- lapply(seq_len(nrow(d_primary)), function(i) {
  fit_safe(d_primary[-i, , drop = FALSE],
           label = sprintf("excl_%s", d_primary$Study[i]))
})

loo_df <- do.call(rbind, lapply(seq_along(loo), function(i) {
  s <- row_summary("leave_one_out", loo[[i]]$m, loo[[i]]$error)
  s$excluded_study <- d_primary$Study[i]
  s
}))
write.csv(loo_df, file.path(.OUT_DIR, "sensitivity_leave_one_out.csv"),
          row.names = FALSE)

# ============================================================================
# Checks 2-8 (baseline + 7 checks)
# ============================================================================
res <- list()

# Baseline: available-case (identical to primary L1 analysis)
r <- fit_safe(d_primary, "primary")
res[[1]] <- row_summary("primary_REML_HK", r$m, r$error)

# (2) DL vs REML
r <- fit_safe(d_primary, "DL", method.tau = "DL")
res[[2]] <- row_summary("method.tau_DL", r$m, r$error)

# (3) HK vs classic CI
# IMPORTANT: "classic" is valid for method.random.ci but NOT for method.predict.
# Keep method.predict = "HK" so that only the CI method differs from the
# primary analysis; otherwise the comparison is confounded and the call may
# silently fall back to the default prediction-interval method.
r <- fit_safe(d_primary, "classic CI",
              method.random.ci = "classic",
              method.predict   = "HK")
res[[3]] <- row_summary("CI_classic", r$m, r$error)

# (4) adjusted only (records where the selected effect is adjusted)
adj <- d_primary[d_primary$adjusted_flag %in% TRUE, , drop = FALSE]
r <- fit_safe(adj, "adjusted only")
res[[4]] <- row_summary("adjusted_only", r$m, r$error)

# (5) low / moderate ROB only
rob_lv <- tolower(trimws(as.character(d_primary$robins_i)))
rob <- d_primary[!is.na(rob_lv) & rob_lv %in% c("low", "moderate"), , drop = FALSE]
r <- fit_safe(rob, "low/moderate ROB")
res[[5]] <- row_summary("low_moderate_robins", r$m, r$error)

# (6) CRC only
crc <- d_primary[d_primary$is_crc %in% TRUE, , drop = FALSE]
r <- fit_safe(crc, "CRC only")
res[[6]] <- row_summary("CRC_only", r$m, r$error)

# (7) exclude derived / approximated effects
nonder <- d_primary[!d_primary$derived_flag %in% TRUE, , drop = FALSE]
r <- fit_safe(nonder, "exclude derived")
res[[7]] <- row_summary("exclude_derived", r$m, r$error)

# (8) complete-case vs available-case
## Only covariates that can be NA are included in the complete-case filter.
mods <- intersect(c("detection_layer", "cancer_type", "robins_i"),
                  names(d_primary))
cc <- d_primary[complete.cases(d_primary[, mods, drop = FALSE]), , drop = FALSE]
r <- fit_safe(cc, "complete case")
res[[8]] <- row_summary("complete_case", r$m, r$error)

sens <- do.call(rbind, res)
write.csv(sens, file.path(.OUT_DIR, "sensitivity_summary.csv"),
          row.names = FALSE)

# ============================================================================
# Console summary
# ============================================================================
cat("\n=== Sensitivity summary (L1) ===\n")
print(sens[, c("analysis", "k", "HR", "lower_HR", "upper_HR",
               "I2", "tau2", "ci_excludes_null", "pi_crosses_null")],
      digits = 3, row.names = FALSE)

# Report complete-case attrition (selection bias indicator)
k_primary <- sens$k[1]
k_cc      <- sens$k[sens$analysis == "complete_case"]
if (length(k_cc) == 1L && !is.na(k_primary) && !is.na(k_cc)) {
  cat(sprintf("\nComplete-case attrition: k = %d (primary) -> %d (complete-case), lost %d study/studies.\n",
              k_primary, k_cc, k_primary - k_cc))
}

# Leave-one-out range and largest deviation
if (!is.na(sens$HR[1])) {
  hr_idx <- which(is.finite(loo_df$HR))
  if (length(hr_idx) > 0) {
    dev    <- abs(loo_df$HR[hr_idx] - sens$HR[1])
    i_max  <- hr_idx[which.max(dev)]
    cat(sprintf("\nLeave-one-out HR range: %.3f - %.3f\n",
                min(loo_df$HR[hr_idx]), max(loo_df$HR[hr_idx])))
    cat(sprintf("Largest deviation driven by excluding: %s (HR = %.3f, primary HR = %.3f)\n",
                loo_df$excluded_study[i_max], loo_df$HR[i_max], sens$HR[1]))
  } else {
    cat("\nLeave-one-out: no valid pooled estimates (subsets too small or fits failed).\n")
  }
}

# Surface any failed fits
failed <- sens$analysis[!is.na(sens$note) & nzchar(sens$note)]
if (length(failed) > 0) {
  cat("\nAnalyses that could not be fitted:\n")
  print(sens[sens$analysis %in% failed, c("analysis", "k", "note")],
        row.names = FALSE)
}