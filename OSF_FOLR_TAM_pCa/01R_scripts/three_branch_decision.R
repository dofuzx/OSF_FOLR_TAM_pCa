## Three-branch conclusion rule: pro-tumour / anti-tumour / context-dependent
## Requires: source("00_setup.R") first.
##
## SAP thresholds:
##   two-sided alpha = 0.05; minimal effect HR = 1.20 (|logHR| >= log(1.20));
##   direction concordant in >= 2 independent cancer types;
##   GRADE >= moderate; context triggers: 95% PI crosses null, I2 > 75%,
##   subgroup interaction p < 0.05, or any sensitivity branch flip.
##
## Notes:
##   - "Subgroup interaction p" is the BETWEEN-subgroup Q test
##     (pval.Q.b.random / pval.Q.b.fixed), NOT the overall Q (pval.Q).
##   - Concordance is assessed within cancer_type levels as coded in the
##     extraction matrix. If "colorectal" and "crc" both appear as separate
##     levels for the same cancer, harmonise them before running, otherwise
##     n_concordant may be overestimated.

if (!exists("d_primary")) stop("Run source('00_setup.R') first.")

m1 <- fit_l1(d_primary)
s  <- summarize_fit(m1)
te <- s$estimate
lo <- s$lower_est
up <- s$upper_est

# ============================================================================
# 1. Context flags
# ============================================================================
# --- 95% PI ---
pi_available <- is.finite(s$pi_low) && is.finite(s$pi_high)
pi_cross     <- pi_available && s$pi_low <= 0 && s$pi_high >= 0

# --- I2 ---
i2_available <- is.finite(s$I2)
i2_high      <- i2_available && s$I2 > 75

# --- Subgroup interaction: BETWEEN-subgroup Q test ---
pQ            <- NA_real_
n_subgroup    <- NA_integer_
subgroup_note <- ""
if ("cancer_type" %in% names(d_primary)) {
  ct_levels <- unique(d_primary$cancer_type[
    !is.na(d_primary$cancer_type) & nzchar(d_primary$cancer_type)])
  if (length(ct_levels) >= 2) {
    ms <- try(update(m1, subgroup = cancer_type), silent = TRUE)
    if (inherits(ms, "try-error")) {
      subgroup_note <- as.character(ms)
    } else {
      # Between-subgroup Q p-value; try random-effects field first, then fixed, then legacy
      pQ <- tryCatch(unname(ms$pval.Q.b.random), error = function(e) NA_real_)
      if (is.na(pQ)) pQ <- tryCatch(unname(ms$pval.Q.b.fixed),  error = function(e) NA_real_)
      if (is.na(pQ)) pQ <- tryCatch(unname(ms$pval.Q.b),        error = function(e) NA_real_)
      n_subgroup <- tryCatch(length(ms$studlab), error = function(e) NA_integer_)
      if (is.na(pQ)) {
        subgroup_note <- "between-subgroup Q p-value not found in meta object"
      }
    }
  } else {
    subgroup_note <- sprintf("fewer than two cancer_type levels (n = %d); subgroup test skipped",
                             length(ct_levels))
  }
} else {
  subgroup_note <- "cancer_type column absent"
}

# ============================================================================
# 2. Direction concordance across cancer types
# ============================================================================
cts <- unique(d_primary$cancer_type[
  !is.na(d_primary$cancer_type) & nzchar(d_primary$cancer_type)])

concordant_types <- if (!is.finite(te) || te == 0 || length(cts) == 0) {
  rep(FALSE, length(cts))
} else {
  vapply(cts, function(ct) {
    sub <- d_primary[d_primary$cancer_type == ct, , drop = FALSE]
    if (nrow(sub) < 2) return(FALSE)             # 单研究亚组无法独立判断方向
    msub <- try(fit_l1(sub), silent = TRUE)
    if (inherits(msub, "try-error") ||
        length(msub$TE.random) != 1 ||
        !is.finite(msub$TE.random) ||
        msub$TE.random == 0) return(FALSE)
    sign(msub$TE.random) == sign(te)
  }, logical(1))
}
n_concordant   <- sum(concordant_types)
n_types_tested <- length(cts)

# ============================================================================
# 3. GRADE (most conservative across primary records)
# ============================================================================
grade_vals <- d_primary$grade_level[!is.na(d_primary$grade_level)]
if (length(grade_vals)) {
  lv    <- c("very low", "low", "moderate", "high")
  idx   <- match(grade_vals, lv)
  idx   <- idx[!is.na(idx)]
  grade_final <- if (length(idx) == 0) NA_character_ else lv[min(idx)]
} else {
  grade_final <- NA_character_
}

# ============================================================================
# 4. Sensitivity branch flip (TRUE / FALSE / NA = not assessed)
# ============================================================================
flip         <- NA
flip_note    <- ""
sens_file    <- file.path(.OUT_DIR, "sensitivity_summary.csv")

if (file.exists(sens_file)) {
  sens <- tryCatch(read.csv(sens_file, stringsAsFactors = FALSE),
                   error = function(e) NULL)
  if (is.null(sens)) {
    flip_note <- "sensitivity_summary.csv unreadable"
    warning("Could not read ", sens_file, "; sensitivity flip not assessed.")
  } else {
    sens <- sens[!is.na(sens$ci_excludes_null) &
                 !is.na(sens$lower_est) &
                 !is.na(sens$upper_est), , drop = FALSE]
    if (nrow(sens) > 0 && is.finite(te) && is.finite(lo) && is.finite(up)) {
      primary_excl <- (lo > 0 | up < 0)
      sens_excl    <- (sens$lower_est > 0 | sens$upper_est < 0)
      flip         <- any(sens_excl != primary_excl, na.rm = TRUE)
      if (!flip) {
        flip_note <- sprintf("no flip across %d sensitivity analyses", nrow(sens))
      } else {
        flipped <- sens$analysis[sens_excl != primary_excl]
        flip_note <- sprintf("flip in: %s", paste(flipped, collapse = ", "))
      }
    } else {
      flip      <- FALSE
      flip_note <- "no usable sensitivity rows"
    }
  }
} else {
  flip_note <- "sensitivity_summary.csv not found"
  warning("sensitivity_summary.csv not found; run sensitivity_analyses.R first. ",
          "Sensitivity flip not assessed.")
}

# ============================================================================
# 5. Decision
# ============================================================================
min_effect <- log(1.20)

effect_ok <- is.finite(te) && abs(te) >= min_effect
types_ok  <- n_concordant >= 2
grade_ok  <- !is.na(grade_final) && grade_final %in% c("moderate", "high")
ci_pro    <- is.finite(lo) && lo > 0
ci_anti   <- is.finite(up) && up < 0
ci_excl   <- ci_pro || ci_anti

context_flag <- pi_cross || i2_high ||
  (!is.na(pQ) && pQ < 0.05) ||
  isTRUE(flip) || is.na(flip) ||
  !pi_available || !i2_available

reasons <- character(0)
if (!effect_ok)                 reasons <- c(reasons, "effect below HR 1.20 threshold or not estimable")
if (!types_ok)                  reasons <- c(reasons, sprintf("fewer than two concordant cancer types (n = %d)", n_concordant))
if (!grade_ok)                  reasons <- c(reasons, "GRADE below moderate or unavailable")
if (!ci_excl)                   reasons <- c(reasons, "95% CI includes null")
if (pi_cross)                   reasons <- c(reasons, "95% prediction interval crosses null")
if (!pi_available)              reasons <- c(reasons, "prediction interval not estimable")
if (i2_high)                    reasons <- c(reasons, "I2 > 75%")
if (!i2_available)              reasons <- c(reasons, "I2 not estimable")
if (!is.na(pQ) && pQ < 0.05)    reasons <- c(reasons, sprintf("subgroup interaction p < 0.05 (p = %.3f)", pQ))
if (isTRUE(flip))               reasons <- c(reasons, sprintf("sensitivity flip (%s)", flip_note))
if (is.na(flip))                reasons <- c(reasons, sprintf("sensitivity flip not assessed (%s)", flip_note))

branch <- "context-dependent/uncertain"
if (!context_flag && effect_ok && types_ok && grade_ok && ci_pro) {
  branch <- "pro-tumour"
} else if (!context_flag && effect_ok && types_ok && grade_ok && ci_anti) {
  branch <- "anti-tumour"
}

decision <- data.frame(
  branch                  = branch,
  pooled_HR               = s$HR,
  ci95_HR_low             = s$lower_HR,
  ci95_HR_high            = s$upper_HR,
  pi95_HR_low             = if (pi_available) exp(s$pi_low)  else NA_real_,
  pi95_HR_high            = if (pi_available) exp(s$pi_high) else NA_real_,
  pi_crosses_null         = pi_cross,
  pi_available            = pi_available,
  I2                      = s$I2,
  tau2                    = s$tau2,
  subgroup_pQ             = pQ,
  subgroup_n              = n_subgroup,
  subgroup_note           = subgroup_note,
  concordant_cancer_types = n_concordant,
  cancer_types_tested     = n_types_tested,
  GRADE                   = grade_final,
  sensitivity_flip        = flip,
  flip_note               = flip_note,
  reasons                 = if (length(reasons)) paste(reasons, collapse = "; ") else "all prespecified criteria met",
  stringsAsFactors        = FALSE
)
write.csv(decision, file.path(.OUT_DIR, "three_branch_decision.csv"), row.names = FALSE)
print(decision, row.names = FALSE)