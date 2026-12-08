## L2 / L3 pooled effects: logOR, logRR and Hedges' g
## Requires: source("00_setup.R") first.

if (!exists("d_primary")) stop("Run source('00_setup.R') first.")

# ---- Generic fit wrapper (sm-agnostic, same inference settings) -----------
fit_effect <- function(TE, seTE, studlab, sm,
                       method.tau = "REML",
                       method.random.ci = "HK",
                       method.predict = "HK") {
  metagen(TE = TE, seTE = seTE, studlab = studlab, sm = sm,
          common = FALSE, random = TRUE,
          method.tau = method.tau,
          method.random.ci = method.random.ci,
          method.predict = method.predict)
}

save_forest <- function(m, file, ...) {
  pdf(file, width = 8, height = max(4, 0.35 * length(m$studlab) + 2))
  on.exit(dev.off())
  forest(m, prediction = TRUE, ...)
}

# ---- Safe export of metainf() results -------------------------------------
# metainf() returns an object of class c("metainf", "meta") that does not
# reliably support as.data.frame(). We construct the data frame explicitly
# from the documented list elements to avoid version-dependent failures.
export_metainf <- function(m, file) {
  mi <- metainf(m)
  out <- data.frame(
    studlab = mi$studlab,
    TE      = mi$TE,
    seTE    = mi$seTE,
    lower   = mi$lower,
    upper   = mi$upper,
    pval    = mi$pval,
    I2      = mi$I2,
    tau2    = mi$tau2,
    stringsAsFactors = FALSE
  )
  write.csv(out, file, row.names = FALSE)
  invisible(out)
}

# ===========================================================================
# L2: binary outcomes
# Required columns: events_exp, n_exp, events_ctrl, n_ctrl
# Event must be an adverse outcome so that a positive logOR/logRR maps onto
# the pro-tumour direction.
# ===========================================================================
bin_cols <- c("events_exp", "n_exp", "events_ctrl", "n_ctrl")
if (all(bin_cols %in% names(d_primary))) {

  b_bin <- d_primary[complete.cases(d_primary[, bin_cols]), , drop = FALSE]

  # Sanity checks: n >= 1, 0 <= events <= n
  bad_n  <- b_bin$n_exp < 1 | b_bin$n_ctrl < 1
  bad_ev <- b_bin$events_exp < 0 | b_bin$events_exp > b_bin$n_exp |
            b_bin$events_ctrl < 0 | b_bin$events_ctrl > b_bin$n_ctrl
  if (any(bad_n)) {
    warning("L2: ", sum(bad_n), " record(s) with n < 1; dropped.")
    b_bin <- b_bin[!bad_n, , drop = FALSE]
  }
  if (any(bad_ev)) {
    warning("L2: ", sum(bad_ev), " record(s) with events > n or < 0; dropped.")
    b_bin <- b_bin[!bad_ev, , drop = FALSE]
  }

  if (nrow(b_bin) >= 2) {

    a  <- b_bin$events_exp
    bb <- b_bin$n_exp - a
    cc <- b_bin$events_ctrl
    dd <- b_bin$n_ctrl - cc

    # ---- Per-study continuity correction (only studies with a zero cell) ----
    has_zero <- (a == 0) | (bb == 0) | (cc == 0) | (dd == 0)
    ac  <- ifelse(has_zero, a  + 0.5, a)
    bc  <- ifelse(has_zero, bb + 0.5, bb)
    ccc <- ifelse(has_zero, cc + 0.5, cc)
    dc  <- ifelse(has_zero, dd + 0.5, dd)
    if (any(has_zero)) {
      warning("L2: 0.5 continuity correction applied to ",
              sum(has_zero), " study/studies with zero cells.")
    }

    # logOR: SE from corrected cells (standard)
    b_bin$logOR <- log((ac / bc) / (ccc / dc))
    b_bin$seOR  <- sqrt(1/ac + 1/bc + 1/ccc + 1/dc)

    # logRR: point estimate AND variance both use the corrected group totals.
    # ac + bc equals n_exp (+0.5) and ccc + dc equals n_ctrl (+0.5), so this
    # keeps the SE consistent with the continuity-corrected logRR.
    # For studies without zero cells the expression reduces to the usual
    # sqrt(1/a - 1/n_exp + 1/c - 1/n_ctrl).
    b_bin$logRR <- log((ac / (ac + bc)) / (ccc / (ccc + dc)))
    b_bin$seRR  <- sqrt(1/ac - 1/(ac + bc) + 1/ccc - 1/(ccc + dc))

    b_bin$zero_corrected <- has_zero

    # ---- Save per-study estimates for audit and reproducibility ----
    write.csv(
      b_bin[, c("Study",
                "events_exp", "n_exp", "events_ctrl", "n_ctrl",
                "logOR", "seOR", "logRR", "seRR", "zero_corrected")],
      file.path(.OUT_DIR, "L2_study_effects.csv"), row.names = FALSE
    )

    # ---- Pooled estimates ----
    m_or <- fit_effect(b_bin$logOR, b_bin$seOR, b_bin$Study, sm = "OR")
    m_rr <- fit_effect(b_bin$logRR, b_bin$seRR, b_bin$Study, sm = "RR")

    write.csv(summarize_fit(m_or),
              file.path(.OUT_DIR, "L2_OR_summary.csv"), row.names = FALSE)
    write.csv(summarize_fit(m_rr),
              file.path(.OUT_DIR, "L2_RR_summary.csv"), row.names = FALSE)

    save_forest(m_or, file.path(.OUT_DIR, "L2_OR_forest.pdf"))
    save_forest(m_rr, file.path(.OUT_DIR, "L2_RR_forest.pdf"))

    # ---- Leave-one-out sensitivity (safe export) ----
    export_metainf(m_or, file.path(.OUT_DIR, "L2_OR_leave1out.csv"))
    export_metainf(m_rr, file.path(.OUT_DIR, "L2_RR_leave1out.csv"))

    cat(sprintf("L2 OR: %.3f (%.3f, %.3f), k = %d\n",
                exp(m_or$TE.random), exp(m_or$lower.random),
                exp(m_or$upper.random), m_or$k))
    cat(sprintf("L2 RR: %.3f (%.3f, %.3f), k = %d\n",
                exp(m_rr$TE.random), exp(m_rr$lower.random),
                exp(m_rr$upper.random), m_rr$k))

  } else {
    warning("L2: fewer than 2 studies with valid binary data; ",
            "pooled estimate skipped.")
  }
} else {
  warning("L2 skipped: missing one or more of ",
          paste(bin_cols, collapse = ", "))
}

# ===========================================================================
# L3: continuous outcomes (Hedges' g, small-sample corrected SMD)
# Required columns: mean_exp, sd_exp, n1, mean_ctrl, sd_ctrl, n0
# Higher mean_exp must denote higher pro-tumour burden/score; otherwise recode.
# ===========================================================================
cont_cols <- c("mean_exp", "sd_exp", "n1", "mean_ctrl", "sd_ctrl", "n0")
if (all(cont_cols %in% names(d_primary))) {

  d_cont <- d_primary[complete.cases(d_primary[, cont_cols]), , drop = FALSE]

  # Sanity: n >= 2 and SD > 0
  bad_n  <- d_cont$n1 < 2 | d_cont$n0 < 2
  if (any(bad_n)) {
    warning("L3: ", sum(bad_n), " record(s) with n1 < 2 or n0 < 2; dropped.")
    d_cont <- d_cont[!bad_n, , drop = FALSE]
  }
  bad_sd <- !is.finite(d_cont$sd_exp) | !is.finite(d_cont$sd_ctrl) |
            d_cont$sd_exp <= 0 | d_cont$sd_ctrl <= 0
  if (any(bad_sd)) {
    warning("L3: ", sum(bad_sd),
            " record(s) with non-positive/non-finite SD; dropped.")
    d_cont <- d_cont[!bad_sd, , drop = FALSE]
  }

  if (nrow(d_cont) >= 2) {

    n_total <- d_cont$n1 + d_cont$n0
    df      <- n_total - 2
    s_pool  <- sqrt(
      ((d_cont$n1 - 1) * d_cont$sd_exp^2 +
       (d_cont$n0 - 1) * d_cont$sd_ctrl^2) / df
    )
    d_cont$d_raw <- (d_cont$mean_exp - d_cont$mean_ctrl) / s_pool

    # Hedges' J: approximation 1 - 3/(4*df - 1)
    J_approx <- 1 - 3 / (4 * df - 1)
    J_exact  <- exp(lgamma(df / 2) - 0.5 * log(df / 2) -
                    lgamma((df - 1) / 2))
    diff_J   <- abs(J_exact - J_approx) / J_approx
    if (any(diff_J > 0.01)) {
      warning("L3: approximation for J differs from exact value by > 1% in ",
              sum(diff_J > 0.01), " study/studies (small df).",
              " Consider exact J.")
    }

    d_cont$J    <- J_approx
    d_cont$g    <- d_cont$J * d_cont$d_raw
    d_cont$se_g <- sqrt(
      n_total / (d_cont$n1 * d_cont$n0) + d_cont$g^2 / (2 * n_total)
    )

    # ---- Direction sanity ----
    pos <- sum(d_cont$mean_exp > d_cont$mean_ctrl)
    neg <- sum(d_cont$mean_exp < d_cont$mean_ctrl)
    cat(sprintf(
      "L3 direction check: %d study/studies with mean_exp > mean_ctrl, %d with <.\n",
      pos, neg
    ))

    # ---- Save per-study estimates ----
    write.csv(
      d_cont[, c("Study",
                 "mean_exp", "sd_exp", "n1",
                 "mean_ctrl", "sd_ctrl", "n0",
                 "d_raw", "J", "g", "se_g")],
      file.path(.OUT_DIR, "L3_study_effects.csv"), row.names = FALSE
    )

    # ---- Pooled estimate ----
    m_g <- fit_effect(d_cont$g, d_cont$se_g, d_cont$Study, sm = "SMD")
    write.csv(summarize_fit(m_g),
              file.path(.OUT_DIR, "L3_SMD_summary.csv"), row.names = FALSE)
    save_forest(m_g, file.path(.OUT_DIR, "L3_SMD_forest.pdf"))

    # ---- Leave-one-out (safe export) ----
    export_metainf(m_g, file.path(.OUT_DIR, "L3_SMD_leave1out.csv"))

    cat(sprintf("L3 Hedges g: %.3f (%.3f, %.3f), k = %d\n",
                m_g$TE.random, m_g$lower.random,
                m_g$upper.random, m_g$k))

  } else {
    warning("L3: fewer than 2 studies with valid continuous data; ",
            "pooled estimate skipped.")
  }
} else {
  warning("L3 skipped: missing one or more of ",
          paste(cont_cols, collapse = ", "))
}