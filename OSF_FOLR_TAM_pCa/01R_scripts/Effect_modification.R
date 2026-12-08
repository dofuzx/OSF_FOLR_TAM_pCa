# ============================================================
# Effect modification analysis (meta-regression + subgroup)
#
# Data source:
#   source("00_setup.R") is REQUIRED. All analyses use d_primary,
#   the same study-level de-duplicated dataset used by L1, L2/L3,
#   publication-bias, sensitivity analyses and the three-branch
#   decision. Do NOT reuse a stale d or m1 from the global
#   environment: they may reflect a different dataset or inference
#   settings.
#
# Inference settings:
#   m1 is rebuilt here with fit_l1(d_primary), which sets
#   method.tau = "REML", method.random.ci = "HK",
#   method.predict = "HK", and does NOT enable ad hoc HK correction.
#   Do not pass data= or method.random.ci= to metareg(); these are
#   inherited from m1.
# ============================================================

if (!exists("d_primary")) {
  stop("Run source('00_setup.R') first.")
}

# ---- 0. Prepare analysis dataset ----
d <- d_primary
d$cancer_type     <- factor(d$cancer_type)
d$detection_layer <- factor(d$detection_layer)

m1 <- fit_l1(d)

mods <- c("detection_layer", "cancer_type")
missing_mods <- setdiff(mods, names(d))
if (length(missing_mods) > 0) {
  stop("Missing covariate column(s) in d_primary: ",
       paste(missing_mods, collapse = ", "))
}

cat("Studies with missing covariates:",
    sum(!complete.cases(d[, mods, drop = FALSE])), "\n")
cat("\n=== detection_layer x cancer_type cross-tabulation ===\n")
print(table(d$detection_layer, d$cancer_type, useNA = "ifany"))
cat("\n=== Level counts ===\n")
print(table(d$detection_layer, useNA = "ifany"))
print(table(d$cancer_type,     useNA = "ifany"))

# ---- 1. Guard: feasibility of meta-regression ----
k_total <- m1$k

check_metareg <- function(dat, vars, k_total,
                          min_k = 10, min_per_level = 2) {
  ok <- TRUE
  if (k_total < min_k) {
    warning(sprintf(
      "Total studies k = %d < %d; meta-regression is underpowered. ", k_total, min_k),
      "Results are exploratory only.",
      call. = FALSE)
    ok <- FALSE
  }
  for (v in vars) {
    if (!v %in% names(dat)) next
    x <- dat[[v]]
    if (is.factor(x)) {
      tab <- table(x, useNA = "no")
      if (length(tab) < 2) {
        warning(sprintf(
          "Covariate '%s' has fewer than 2 non-missing levels; ",
          v),
          "cannot be used as a moderator.",
          call. = FALSE)
        ok <- FALSE
        next
      }
      if (any(tab < min_per_level)) {
        warning(sprintf(
          "Covariate '%s' has level(s) with < %d studies [%s]; ",
          v, min_per_level,
          paste(names(tab)[tab < min_per_level], collapse = ", ")),
          "meta-regression may be unstable.",
          call. = FALSE)
        ok <- FALSE
      }
    }
  }
  invisible(ok)
}

guard_ok <- check_metareg(d, mods, k_total)
cat("\nGuard passed:", guard_ok, "\n")

# ---- 2. Univariable meta-regression (inherits m1 HK settings) ----
mr_layer  <- tryCatch(metareg(m1, ~ detection_layer),
                      error = function(e) e)
mr_cancer <- tryCatch(metareg(m1, ~ cancer_type),
                      error = function(e) e)

cat("\n=== Univariable meta-regression: detection_layer ===\n")
if (inherits(mr_layer, "error")) {
  cat("Fit failed:", conditionMessage(mr_layer), "\n")
  mr_layer <- NULL
} else {
  print(mr_layer)
}

cat("\n=== Univariable meta-regression: cancer_type ===\n")
if (inherits(mr_cancer, "error")) {
  cat("Fit failed:", conditionMessage(mr_cancer), "\n")
  mr_cancer <- NULL
} else {
  print(mr_cancer)
}

# ---- 3. Multivariable meta-regression (only if guard passed) ----
mr_multi <- NULL
if (guard_ok) {
  mr_multi <- tryCatch(metareg(m1, ~ detection_layer + cancer_type),
                       error = function(e) e)
  cat("\n=== Multivariable meta-regression ===\n")
  if (inherits(mr_multi, "error")) {
    cat("Fit failed:", conditionMessage(mr_multi), "\n")
    mr_multi <- NULL
  } else {
    print(mr_multi)
  }
} else {
  message("Guard not passed: multivariable meta-regression skipped; ",
          "only univariable exploratory results are reported.")
}

# ---- 4. Formal subgroup analysis (between-subgroup Q test) ----
cat("\n=== Subgroup analysis: cancer_type ===\n")
print(update(m1, subgroup = cancer_type))

cat("\n=== Subgroup analysis: detection_layer ===\n")
print(update(m1, subgroup = detection_layer))

# ---- 5. Within-subgroup pooling (descriptive; uses is_crc) ----
if ("is_crc" %in% names(d)) {
  m_crc <- tryCatch(update(m1, subset = is_crc %in% TRUE),
                    error = function(e) e)
  cat("\n=== Within-subgroup pooling: CRC ===\n")
  if (inherits(m_crc, "error")) {
    cat("Fit failed:", conditionMessage(m_crc), "\n")
  } else {
    print(summary(m_crc))
    write.csv(summarize_fit(m_crc),
              file.path(.OUT_DIR, "effect_modification_CRC_subgroup.csv"),
              row.names = FALSE)
  }
} else {
  warning("Column 'is_crc' not found in d_primary; CRC subset skipped. ",
          "Use source('00_setup.R'), which defines is_crc from cancer_type.",
          call. = FALSE)
}

# ---- 6. Tabulated summary of meta-regression results ----
extract_metareg <- function(mr, label) {
  if (is.null(mr) || inherits(mr, "error")) return(NULL)
  data.frame(
    model       = label,
    QM          = tryCatch(unname(mr$QM),   error = function(e) NA_real_),
    df          = tryCatch(unname(mr$QMdf), error = function(e) NA_real_),
    p_QM        = tryCatch(unname(mr$QMp),  error = function(e) NA_real_),
    R2_percent  = tryCatch(unname(mr$R2),   error = function(e) NA_real_),
    tau2_resid  = tryCatch(unname(mr$tau2), error = function(e) NA_real_),
    stringsAsFactors = FALSE
  )
}

res_tab <- rbind(
  extract_metareg(mr_layer,  "~ detection_layer"),
  extract_metareg(mr_cancer, "~ cancer_type"),
  extract_metareg(mr_multi,  "~ detection_layer + cancer_type")
)

cat("\n=== Meta-regression summary ===\n")
if (is.null(res_tab)) {
  cat("No meta-regression model could be fitted.\n")
} else {
  print(res_tab, row.names = FALSE)
  write.csv(res_tab,
            file.path(.OUT_DIR, "effect_modification_metareg.csv"),
            row.names = FALSE)
  cat("\nStructured output written to:",
      file.path(.OUT_DIR, "effect_modification_metareg.csv"), "\n")
}