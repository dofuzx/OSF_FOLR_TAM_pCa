## Publication bias: contour-enhanced funnel plot + Egger regression test
## Requires: source("00_setup.R") first.
## SAP rule: Egger only when k >= 10; otherwise descriptive only.
## Notes:
##   - Egger is appropriate for logHR (SE-weighted regression).
##   - For OR/RR with rare events, prefer Peters' test in future runs.
##   - Trim-and-fill is exploratory only; never corrects the primary estimate.

if (!exists("d_primary")) stop("Run source('00_setup.R') first.")

m1 <- fit_l1(d_primary)
k  <- length(m1$studlab)

# ===========================================================================
# 1. Contour-enhanced funnel plot
#    In meta::funnel.meta, `contour` (not `level`) controls the significance
#    contours. A single call draws all requested contours.
# ===========================================================================
pdf(file.path(.OUT_DIR, "funnel_contour.pdf"), width = 7, height = 7)
on.exit(dev.off(), add = TRUE)

subtitle <- if (k >= 10) {
  "Egger test reported in egger_test.csv"
} else {
  sprintf("k = %d < 10; Egger test not performed (SAP)", k)
}

funnel(
  m1,
  contour      = c(0.90, 0.95, 0.99),
  col.contour  = c("grey70", "grey40", "darkgrey"),
  level        = 0.95,
  main         = "Contour-enhanced funnel plot (L1 logHR)",
  sub          = subtitle
)
legend(
  "topright",
  legend = c("p < 0.10", "p < 0.05", "p < 0.01"),
  fill   = c("grey70", "grey40", "darkgrey"),
  bty    = "n", cex = 0.8
)

dev.off()
on.exit()  # clear the on.exit hook since we closed the device explicitly

# ===========================================================================
# 2. Egger regression test (only when k >= 10, per SAP)
# ===========================================================================
run_egger <- function(m, k) {
  # Try new API first (meta >= 5.0), then fall back to old argument name.
  fit <- tryCatch(
    metabias(m, method.bias = "Egger", plotit = FALSE),
    error = function(e) NULL
  )
  if (is.null(fit)) {
    fit <- tryCatch(
      metabias(m, method = "Egger", plotit = FALSE),
      error = function(e) NULL
    )
  }
  if (is.null(fit)) {
    return(list(status = "not estimable",
                reason = "metabias() failed for both method.bias and method APIs"))
  }

  # Safe field extraction across versions
  bias    <- tryCatch(unname(fit$estimate["bias"]),    error = function(e) NA_real_)
  se_bias <- tryCatch(unname(fit$estimate["se.bias"]), error = function(e) NA_real_)
  if (is.na(bias))    bias    <- tryCatch(unname(fit$bias),    error = function(e) NA_real_)
  if (is.na(se_bias)) se_bias <- tryCatch(unname(fit$se.bias), error = function(e) NA_real_)
  t_val   <- tryCatch(unname(fit$statistic), error = function(e) NA_real_)
  df_val  <- tryCatch(unname(fit$df),        error = function(e) NA_real_)
  p_val   <- tryCatch(unname(fit$pval),      error = function(e) NA_real_)
  if (is.na(p_val)) p_val <- tryCatch(unname(fit$p.value), error = function(e) NA_real_)

  list(status = "ok", fit = fit,
       bias = bias, se_bias = se_bias,
       t = t_val, df = df_val, p_value = p_val)
}

if (k >= 10) {

  eg <- run_egger(m1, k)

  if (identical(eg$status, "ok")) {

    capture.output(print(eg$fit), file = file.path(.OUT_DIR, "egger_test.txt"))

    direction <- if (is.na(eg$bias)) {
      "unknown"
    } else if (eg$bias > 0) {
      "positive intercept: smaller studies report larger effects (suggestive of small-study effects)"
    } else if (eg$bias < 0) {
      "negative intercept: smaller studies report smaller effects"
    } else {
      "zero intercept"
    }

    egger_df <- data.frame(
      test       = "Egger regression",
      k          = k,
      intercept  = eg$bias,
      se_intercept = eg$se_bias,
      t          = eg$t,
      df         = eg$df,
      p_value    = eg$p_value,
      direction  = direction,
      stringsAsFactors = FALSE
    )
    write.csv(egger_df, file.path(.OUT_DIR, "egger_test.csv"), row.names = FALSE)

    cat(sprintf("Egger intercept = %.3f (SE %.3f), t = %.2f, df = %d, p = %.3f\n",
                eg$bias, eg$se_bias, eg$t, as.integer(eg$df), eg$p_value))
    cat("Interpretation:", direction, "\n")
    if (k < 20) {
      cat("Note: k =", k,
          "< 20; Egger test has limited power, a non-significant p does not rule out publication bias.\n")
    }

  } else {

    msg <- paste("Egger regression could not be fitted:", eg$reason)
    writeLines(msg, file.path(.OUT_DIR, "egger_test.txt"))
    write.csv(
      data.frame(test = "Egger regression", k = k,
                 status = "not estimable", reason = eg$reason,
                 stringsAsFactors = FALSE),
      file.path(.OUT_DIR, "egger_test.csv"), row.names = FALSE
    )
    warning("Egger test not estimable; see egger_test.txt. Funnel symmetry described only.")
  }

} else {

  msg <- sprintf(
    "k = %d < 10; Egger test not performed per SAP. Funnel symmetry described only.",
    k
  )
  writeLines(msg, file.path(.OUT_DIR, "egger_test.txt"))
  write.csv(
    data.frame(test = "Egger regression", k = k,
               status = "not performed", reason = "k < 10 (SAP rule)",
               stringsAsFactors = FALSE),
    file.path(.OUT_DIR, "egger_test.csv"), row.names = FALSE
  )
  warning(msg)
}

# ===========================================================================
# 3. Trim-and-fill (exploratory sensitivity only; never used to correct L1)
# ===========================================================================
tf <- NULL
tf <- tryCatch(metatrim(m1), error = function(e) NULL)
if (is.null(tf)) {
  # Fallback for versions where metatrim is deprecated
  tf <- tryCatch(metafor::trimfill(metafor::rma.uni(
    yi = m1$TE, vi = m1$seTE^2, method = "REML"
  )), error = function(e) NULL)
}

if (!is.null(tf)) {
  capture.output(print(tf), file = file.path(.OUT_DIR, "trim_fill_exploratory.txt"))

  k0 <- tryCatch(unname(tf$k0), error = function(e) NA_integer_)
  if (is.na(k0)) k0 <- tryCatch(unname(tf$n.iter), error = function(e) NA_integer_)

  tf_df <- data.frame(
    test       = "Trim-and-fill (exploratory)",
    k_observed = k,
    k_filled   = k0,
    stringsAsFactors = FALSE
  )
  write.csv(tf_df, file.path(.OUT_DIR, "trim_fill_summary.csv"), row.names = FALSE)

  cat(sprintf("Trim-and-fill (exploratory): %s added studies.\n",
              ifelse(is.na(k0), "unknown", k0)))
  cat("Primary L1 estimate is NOT adjusted by trim-and-fill; use for sensitivity only.\n")
} else {
  warning("Trim-and-fill could not be run; skipped.")
}