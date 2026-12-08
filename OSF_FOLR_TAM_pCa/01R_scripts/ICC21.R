icc21 <- function(x1, x2) {
  ok <- is.finite(x1) & is.finite(x2)
  x1 <- as.numeric(x1[ok]); x2 <- as.numeric(x2[ok])
  n  <- length(x1); n_dropped <- sum(!ok)
  if (n < 3) return(list(icc = NA_real_, n = n, n_dropped = n_dropped,
                         msr = NA, msc = NA, mse = NA, F = NA, p = NA))
  m  <- cbind(x1, x2); k <- ncol(m)
  gm <- mean(m); rm <- rowMeans(m); cm <- colMeans(m)
  ssr <- k * sum((rm - gm)^2)
  ssc <- n * sum((cm - gm)^2)
  sse <- sum((m - outer(rm, cm, "+") + gm)^2)
  msr <- ssr / (n - 1); msc <- ssc / (k - 1)
  mse <- sse / ((n - 1) * (k - 1))
  icc <- (msr - mse) / (msr + (k - 1) * mse + k * (msc - mse) / n)
  Fv  <- msr / mse
  p   <- pf(Fv, n - 1, (n - 1) * (k - 1), lower.tail = FALSE)
  list(icc = icc, n = n, n_dropped = n_dropped,
       msr = msr, msc = msc, mse = mse, F = Fv, p = p)
}

boot_ci <- function(x1, x2, B = 10000) {
  ok <- is.finite(x1) & is.finite(x2)
  x1 <- x1[ok]; x2 <- x2[ok]; n <- length(x1)
  vals <- replicate(B, {
    i <- sample.int(n, n, replace = TRUE)   # 同一索引，配对保持
    icc21(x1[i], x2[i])$icc
  })
  quantile(vals, c(.025, .975), na.rm = TRUE)
}

set.seed(20261208)
fields_cont <- c("logHR", "sample_size")
res_icc <- lapply(fields_cont, function(f) {
  x1 <- ex[[paste0(f, "_r1")]]; x2 <- ex[[paste0(f, "_r2")]]

  # sample_size 非正值检查（仅限该字段，避免误杀 logHR）
  if (f == "sample_size") {
    bad <- which((!is.na(x1) & x1 <= 0) | (!is.na(x2) & x2 <= 0))
    if (length(bad) > 0) {
      stop(sprintf(
        "sample_size 存在非正值，行号: %s。请先核对原始数据。",
        paste(bad, collapse = ", ")
      ))
    }
  }

  r  <- icc21(x1, x2)                     # sample_size 保持原始尺度
  ci <- if (r$n >= 5) boot_ci(x1, x2) else c(NA, NA)
  data.frame(field = f, n = r$n, n_dropped = r$n_dropped,
             icc = r$icc, ci_low = ci[1], ci_high = ci[2],
             F = r$F, p = r$p)
})
do.call(rbind, res_icc)

# ---- sample_size raw 一致性描述（描述性补充，不替代 ICC）----
ss1 <- ex$sample_size_r1; ss2 <- ex$sample_size_r2
ok  <- is.finite(ss1) & is.finite(ss2)
ss1 <- ss1[ok]; ss2 <- ss2[ok]

if (length(ss1) > 0) {
  d_abs <- abs(ss1 - ss2)
  d_rel <- d_abs / ((ss1 + ss2) / 2)      # 对称分母
  exact <- ss1 == ss2

  cat(sprintf("sample_size 原始尺度描述 (n = %d):\n", length(ss1)))
  cat(sprintf("  exact match: %.1f%% (%d/%d)\n",
              100 * mean(exact), sum(exact), length(exact)))
  cat(sprintf("  median absolute difference: %.1f\n", median(d_abs)))
  cat(sprintf("  max absolute difference: %.1f\n", max(d_abs)))
  cat(sprintf("  median absolute relative difference (MARD, 对称分母): %.1f%%\n",
              100 * median(d_rel)))

  if (any(!exact)) {
    cat("\n不一致记录明细:\n")
    print(ex[ok, ][!exact, c("Study", "sample_size_r1", "sample_size_r2")])
  }
}

# 分类字段的百分比一致率（必须 na.rm）
fields_cat <- c("detection_layer", "direction_code", "synthesis_level")
pct_agree <- sapply(fields_cat, function(f) {
  a <- ex[[paste0(f, "_r1")]]; b <- ex[[paste0(f, "_r2")]]
  mean(a == b, na.rm = TRUE)
})