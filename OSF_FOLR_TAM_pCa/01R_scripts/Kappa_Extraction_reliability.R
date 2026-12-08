set.seed(20261208); B <- 10000

kap_field <- function(a, b, LV = NULL) {
  a <- tolower(trimws(as.character(a)))
  b <- tolower(trimws(as.character(b)))
  ok <- !is.na(a) & !is.na(b)
  n_dropped <- sum(!ok)
  a <- a[ok]; b <- b[ok]; n <- length(a)
  if (n == 0) return(list(kappa = NA_real_, po = NA_real_, pe = NA_real_,
                          n = 0, n_dropped = n_dropped, table = NULL))
  if (is.null(LV) && !setequal(unique(a), unique(b))) {
    warning("r1 与 r2 取值集合不一致，可能存在编码方案不一致")
  }
  lv <- if (!is.null(LV)) LV else sort(unique(c(a, b)))
  t  <- table(factor(a, lv), factor(b, lv))
  po <- sum(diag(t)) / n
  pe <- sum(rowSums(t)/n * colSums(t)/n)
  kap <- if (isTRUE(all.equal(pe, 1))) NA_real_ else (po - pe) / (1 - pe)
  list(kappa = kap, po = po, pe = pe, n = n, n_dropped = n_dropped,
       table = t, a = a, b = b, LV = lv)
}

boot_ci <- function(a, b, LV, B = 10000) {
  n <- length(a)
  vals <- replicate(B, {
    i <- sample.int(n, n, replace = TRUE)   # 同一索引，保持配对
    kap_field(a[i], b[i], LV)$kappa
  })
  quantile(vals, c(.025, .975), na.rm = TRUE)
}

fields <- c("detection_layer", "direction_code", "synthesis_level")
res <- lapply(fields, function(f) {
  r  <- kap_field(ex[[paste0(f, "_r1")]], ex[[paste0(f, "_r2")]])
  ci <- if (r$n >= 5) boot_ci(r$a, r$b, r$LV, B) else c(NA, NA)
  data.frame(field = f, n = r$n, n_dropped = r$n_dropped,
             po = r$po, pe = r$pe, kappa = r$kappa,
             ci_low = ci[1], ci_high = ci[2])
})
do.call(rbind, res)