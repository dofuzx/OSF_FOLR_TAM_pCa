## 00_setup.R -- shared setup for the analysis scripts
## Run order: source("00_setup.R") first, then any other script.
## Data path priority:
##   1) environment variable FOLR2_DATA_CSV
##   2) ./extraction_matrix.csv (this folder)
##   3) ../extraction_matrix.csv (parent of this folder)
##
## Exported to caller's environment:
##   .SETUP_DIR, .OUT_DIR, B, DATA_CSV
##   d_raw   : raw records (no logHR)
##   d_all   : all records, priority-sorted, with logHR/seHR/hr_valid columns
##   d_primary : one valid record per study (highest priority), with logHR/seHR
##   helpers : is_adjusted, is_derived, add_logHR, fit_l1,
##             summarize_fit, map_grade, get_script_dir

suppressMessages(library(meta))

# ---- Script directory: robust across source() and Rscript ----------------
get_script_dir <- function() {
  args <- commandArgs(trailingOnly = FALSE)
  file_arg <- grep("^--file=", args, value = TRUE)
  if (length(file_arg) == 1L) {
    return(dirname(normalizePath(sub("^--file=", "", file_arg), mustWork = FALSE)))
  }
  for (i in rev(seq_len(sys.nframe()))) {
    ofile <- sys.frame(i)$ofile
    if (!is.null(ofile) && nzchar(ofile)) {
      return(dirname(normalizePath(ofile, mustWork = FALSE)))
    }
  }
  getwd()
}

.SETUP_DIR <- get_script_dir()
.OUT_DIR   <- file.path(.SETUP_DIR, "output")
if (!dir.exists(.OUT_DIR)) {
  dir.create(.OUT_DIR, showWarnings = FALSE, recursive = TRUE)
  if (!dir.exists(.OUT_DIR)) {
    stop("Cannot create output directory: ", .OUT_DIR)
  }
}

set.seed(20261208)
B <- 10000

# ---- Data path resolution (env var > local > parent) ---------------------
DATA_CSV <- NULL
env_path <- Sys.getenv("FOLR2_DATA_CSV", unset = "")
if (nzchar(env_path)) {
  if (file.exists(env_path)) {
    DATA_CSV <- env_path
  } else {
    warning("FOLR2_DATA_CSV is set to '", env_path,
            "' but the file does not exist. Falling back to default lookup.")
  }
}
if (is.null(DATA_CSV)) {
  candidates <- c(
    file.path(.SETUP_DIR, "extraction_matrix.csv"),
    file.path(.SETUP_DIR, "..", "extraction_matrix.csv")
  )
  hit <- candidates[file.exists(candidates)]
  if (length(hit) == 0L) {
    stop("Extraction matrix not found. Set FOLR2_DATA_CSV or place ",
         "extraction_matrix.csv in its parent.")
  }
  DATA_CSV <- hit[1]
}
DATA_CSV <- normalizePath(DATA_CSV)

d_raw <- read.csv(DATA_CSV, stringsAsFactors = FALSE, check.names = FALSE)

# ---- Normalise common column-name variants -------------------------------
rename_map <- c(
  study = "Study",
  lower = "HR_lower",
  upper = "HR_upper",
  ROBINS_I = "robins_i",
  grade = "GRADE"
)
for (from in names(rename_map)) {
  to <- rename_map[[from]]
  if (!to %in% names(d_raw) && from %in% names(d_raw)) {
    names(d_raw)[names(d_raw) == from] <- to
  }
}

need <- c("Study", "HR", "HR_lower", "HR_upper")
missing_cols <- setdiff(need, names(d_raw))
if (length(missing_cols)) {
  stop("Missing required column(s): ", paste(missing_cols, collapse = ", "))
}

# ---- Helpers -------------------------------------------------------------
is_adjusted <- function(x) {
  if (is.logical(x)) return(x)
  tolower(trimws(as.character(x))) %in%
    c("yes", "true", "1", "adjusted", "multivariable", "multivariate")
}
is_derived <- function(x) {
  if (is.logical(x)) return(x)
  tolower(trimws(as.character(x))) %in% c("yes", "true", "1", "digitized", "derived", "approx")
}

add_logHR <- function(dat) {
  hr_ok <- is.finite(dat$HR) & dat$HR > 0 &
    is.finite(dat$HR_lower) & dat$HR_lower > 0 &
    is.finite(dat$HR_upper) & dat$HR_upper > 0 &
    dat$HR_lower < dat$HR_upper   # 保证 seHR > 0
  dat$logHR    <- ifelse(hr_ok, log(dat$HR), NA_real_)
  dat$seHR     <- ifelse(hr_ok,
                         (log(dat$HR_upper) - log(dat$HR_lower)) / (2 * 1.96),
                         NA_real_)
  dat$hr_valid <- hr_ok
  dat
}

fit_l1 <- function(dat,
                   method.tau = "REML",
                   method.random.ci = "HK",
                   method.predict = "HK") {
  metagen(
    TE = logHR, seTE = seHR, data = dat, sm = "HR",
    studlab = Study, common = FALSE, random = TRUE,
    method.tau = method.tau,
    method.random.ci = method.random.ci,
    method.predict = method.predict
  )
}

summarize_fit <- function(m) {
  pi_lo <- tryCatch(m$lower.predict, error = function(e) NA_real_)
  pi_hi <- tryCatch(m$upper.predict, error = function(e) NA_real_)
  if (is.null(pi_lo)) pi_lo <- NA_real_
  if (is.null(pi_hi)) pi_hi <- NA_real_
  data.frame(
    k         = m$k,
    estimate  = m$TE.random,
    lower_est = m$lower.random,
    upper_est = m$upper.random,
    HR        = exp(m$TE.random),
    lower_HR  = exp(m$lower.random),
    upper_HR  = exp(m$upper.random),
    I2        = m$I2,
    tau2      = m$tau2,
    pi_low    = pi_lo,
    pi_high   = pi_hi
  )
}

map_grade <- function(x) {
  x  <- tolower(trimws(as.character(x)))
  x  <- gsub("[_-]+", " ", x)
  x  <- gsub("\\s+", " ", x)
  lv <- c("very low", "low", "moderate", "high")
  idx <- match(x, lv)
  if (all(is.na(idx))) return(NA_character_)
  lv[min(idx, na.rm = TRUE)]
}

# ---- Flags and study-level selection -------------------------------------
if (!"adjusted" %in% names(d_raw)) {
  warning("Column 'adjusted' not found; treating all records as unadjusted. ",
          "If your data contains adjusted HRs, add an 'adjusted' column.")
  d_raw$adjusted <- FALSE
}
if (!"derived"    %in% names(d_raw)) d_raw$derived    <- FALSE
if (!"robins_i"   %in% names(d_raw)) d_raw$robins_i   <- NA_character_
if (!"cancer_type" %in% names(d_raw)) d_raw$cancer_type <- NA_character_
if (!"GRADE"      %in% names(d_raw)) d_raw$GRADE      <- NA_character_

d_raw$adjusted_flag <- is_adjusted(d_raw$adjusted)
d_raw$derived_flag  <- is_derived(d_raw$derived)
d_raw$priority      <- as.integer(d_raw$adjusted_flag)

if ("outcome_priority" %in% names(d_raw)) {
  op <- suppressWarnings(as.numeric(as.character(d_raw$outcome_priority)))
  bad_op <- is.na(op) & !is.na(d_raw$outcome_priority)
  if (any(bad_op)) {
    warning("Non-numeric 'outcome_priority' in ", sum(bad_op),
            " record(s); treated as 0. Values: ",
            paste(unique(d_raw$outcome_priority[bad_op]), collapse = ", "))
  }
  op[is.na(op)] <- 0
  d_raw$priority <- d_raw$priority + op
}
d_raw$priority[is.na(d_raw$priority)] <- 0

# Study labels must be non-empty for de-duplication to work
d_raw$Study <- trimws(as.character(d_raw$Study))
if (any(is.na(d_raw$Study) | !nzchar(d_raw$Study))) {
  stop("Some records have missing/empty Study labels; ",
       "cannot de-duplicate. Please clean the Study column.")
}

# Sort by study, priority (high first), original order as tie-break
ord   <- order(d_raw$Study, -d_raw$priority, seq_len(nrow(d_raw)))
d_all <- add_logHR(d_raw[ord, ])
n_raw <- nrow(d_all)

# First drop invalid HR records, THEN pick one per study
d_valid <- d_all[d_all$hr_valid, ]
n_valid <- nrow(d_valid)
if (n_valid == 0L) {
  stop("No valid HR records (HR > 0, CI bounds > 0 and lower < upper). ",
       "Check extraction matrix.")
}
d_primary <- d_valid[!duplicated(d_valid$Study), ]
n_primary <- nrow(d_primary)

# ---- Derived fields on primary dataset ------------------------------------
d_primary$cancer_type <- tolower(trimws(d_primary$cancer_type))
ct <- d_primary$cancer_type
d_primary$is_crc <- !is.na(ct) &
  grepl("colorect|^crc$", ct, ignore.case = TRUE)

d_primary$grade_level <- map_grade(d_primary$GRADE)

# ---- Session record and summary ------------------------------------------
capture.output(sessionInfo(),
               file = file.path(.OUT_DIR, "session_info.txt"))

cat(sprintf("Setup OK.\n"))
cat(sprintf("  Raw records:              %d\n", n_raw))
cat(sprintf("  Valid HR (hr_valid):      %d\n", n_valid))
cat(sprintf("  Studies in primary (L1):  %d\n", n_primary))
cat(sprintf("  Adjusted records:         %d\n", sum(d_raw$adjusted_flag, na.rm = TRUE)))
cat(sprintf("  CRC studies in primary:   %d\n", sum(d_primary$is_crc, na.rm = TRUE)))
cat("  Data file:", DATA_CSV, "\n")
cat("  Output dir:", normalizePath(.OUT_DIR), "\n")
cat("  meta version:", as.character(packageVersion("meta")), "\n")