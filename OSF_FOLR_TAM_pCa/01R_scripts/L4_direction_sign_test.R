# ---- L4: direction vote counting with exact sign test ----
# Base R only; no external packages required.
#
# Data source:
#   source("00_setup.R") is REQUIRED. All analyses use d_primary, which
#   contains exactly one record per study (the highest-priority record
#   after study-level de-duplication in 00_setup.R).
#
#   Do NOT count directions from the raw record-level data: a study that
#   contributes multiple records would be counted more than once, which
#   inflates n and biases the sign test. d_primary is also the same
#   dataset used by L1, L2/L3, publication-bias, sensitivity analyses,
#   and the three-branch decision, so results remain internally coherent.
#
# Direction column:
#   Preferred: d_primary$direction_code.
#   Fallback : d_primary$direction (auto-mapped in 00_setup.R when needed).

if (!exists("d_primary")) {
  stop("Run source('00_setup.R') first.")
}

# ---- Resolve direction column ----
if ("direction_code" %in% names(d_primary)) {
  direction_raw <- d_primary$direction_code
} else if ("direction" %in% names(d_primary)) {
  direction_raw <- d_primary$direction
} else {
  stop("No direction column found in d_primary. ",
       "Expected 'direction_code' or 'direction'. ",
       "Add it to 00_setup.R's rename_map or the extraction matrix.")
}

# ---- Wilson 95% CI (base R closed-form) ----
wilson_ci <- function(x, n, conf.level = 0.95) {
  if (n == 0) return(c(lower = NA_real_, upper = NA_real_))
  p      <- x / n
  z      <- qnorm(1 - (1 - conf.level) / 2)
  denom  <- 1 + z^2 / n
  center <- (p + z^2 / (2 * n)) / denom
  half   <- z * sqrt(p * (1 - p) / n + z^2 / (4 * n^2)) / denom
  c(lower = max(0, center - half),
    upper = min(1, center + half))
}

# ---- 1. Clean direction values ----
direction <- tolower(trimws(as.character(direction_raw)))
direction[!direction %in% c("pro", "anti", "neutral")] <- NA

# ---- 2. Full distribution (including missing) ----
n_total <- length(direction)
cat(sprintf("Total studies in d_primary: %d\n", n_total))
print(table(direction, useNA = "ifany"))

# ---- 3. Directional studies ----
u <- sum(direction == "pro",  na.rm = TRUE)
v <- sum(direction == "anti", na.rm = TRUE)
n <- u + v

if (n == 0) {
  stop("No directional studies (both 'pro' and 'anti' are empty); ",
       "sign test cannot be computed.")
}

cat(sprintf("Directional studies: %d; pro: %d (%.1f%%); anti: %d (%.1f%%)\n",
            n, u, 100 * u / n, v, 100 * v / n))

# ---- 4. n >= 5 guard: below this threshold the sign test has no power ----
if (n < 5) {
  warning(sprintf(
    "Directional studies n = %d < 5; sign test has very low power. ", n),
    "Results below are descriptive only and should not support ",
    "inferential conclusions.",
    call. = FALSE)
} else if (n < 10) {
  warning(sprintf(
    "Directional studies n = %d is small (< 10); sign test has limited power. ", n),
    "Interpret results as exploratory only.",
    call. = FALSE)
}

# ---- 5. Exact sign test (base R) ----
sign_test <- binom.test(u, n, p = 0.5)
print(sign_test)

# ---- 6. Wilson CI vs Clopper-Pearson exact CI (both base R) ----
wilson <- wilson_ci(u, n)
exact  <- sign_test$conf.int   # exact CI provided by binom.test()
cat(sprintf("Wilson 95%% CI: [%.3f, %.3f]\n", wilson["lower"], wilson["upper"]))
cat(sprintf("Exact  95%% CI: [%.3f, %.3f]\n", exact[1], exact[2]))

# ---- 7. Neutral / missing proportions (reported separately) ----
n_neutral <- sum(direction == "neutral", na.rm = TRUE)
n_na      <- sum(is.na(direction))
cat(sprintf("Neutral studies: %d (%.1f%% of total)\n",
            n_neutral, 100 * n_neutral / n_total))
cat(sprintf("Unclassified/missing studies: %d (%.1f%% of total)\n",
            n_na, 100 * n_na / n_total))

# ---- 8. Cross-check Wilson CI with prop.test (base R) ----
pt <- suppressWarnings(prop.test(u, n, p = 0.5, correct = FALSE))
cat(sprintf("prop.test cross-check 95%% CI: [%.3f, %.3f]\n",
            pt$conf.int[1], pt$conf.int[2]))

# ---- 9. Structured output for report and audit ----
out <- data.frame(
  n_total        = n_total,
  n_pro          = u,
  n_anti         = v,
  n_neutral      = n_neutral,
  n_missing      = n_na,
  n_directional  = n,
  prop_pro       = u / n,
  wilson_low     = unname(wilson["lower"]),
  wilson_high    = unname(wilson["upper"]),
  exact_low      = unname(exact[1]),
  exact_high     = unname(exact[2]),
  p_value        = sign_test$p.value,
  stringsAsFactors = FALSE
)
write.csv(out, file.path(.OUT_DIR, "L4_direction_sign_test.csv"),
          row.names = FALSE)
cat("\nStructured output written to:",
    file.path(.OUT_DIR, "L4_direction_sign_test.csv"), "\n")