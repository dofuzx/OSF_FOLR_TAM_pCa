# ============================================================
# Inter-rater agreement: Cohen's kappa + bootstrap CI
# - 配对记录级 bootstrap（单一索引，保持 r1/r2 配对）
# - Percentile CI + BCa CI 对比（BCa 带错误保护）
# ============================================================

set.seed(20261208)
B  <- 10000
LV <- c("include", "exclude", "uncertain")

# ---- 1. 配对完整病例过滤 ----
ok <- !is.na(scr$r1) & !is.na(scr$r2) & scr$r1 %in% LV & scr$r2 %in% LV
cat("配对完整记录:", sum(ok), "/", nrow(scr), "\n")
s <- scr[ok, ]
if (nrow(s) == 0) stop("没有配对完整记录可用于 kappa 计算")

# ---- 2. 带保护的 kappa ----
kap <- function(a, b) {
  t  <- table(factor(a, LV), factor(b, LV)); n <- sum(t)
  if (n == 0) return(NA_real_)
  po <- sum(diag(t)) / n
  pe <- sum(rowSums(t)/n * colSums(t)/n)
  if (isTRUE(all.equal(pe, 1))) return(NA_real_)
  (po - pe) / (1 - pe)
}

# ---- 3. 描述性统计（必须报告）----
t0 <- table(factor(s$r1, LV), factor(s$r2, LV))
po <- sum(diag(t0)) / sum(t0)
pe <- sum(rowSums(t0)/sum(t0) * colSums(t0)/sum(t0))
k  <- kap(s$r1, s$r2)
print(t0)
cat(sprintf("po = %.3f, pe = %.3f, kappa = %.3f\n", po, pe, k))

# ---- 4. 配对记录级 bootstrap（replicate，单一索引保持配对）----
vals <- replicate(B, {
  i <- sample.int(nrow(s), nrow(s), replace = TRUE)
  kap(s$r1[i], s$r2[i])
})
n_na_repl <- sum(is.na(vals))
cat(sprintf("无效重抽样 (replicate): %d / %d (%.2f%%)\n",
            n_na_repl, B, 100 * n_na_repl / B))
if (n_na_repl > B * 0.01) warning("超过 1% 重抽样无效，CI 可能不可靠")
ci_perc <- quantile(vals, c(.025, .975), na.rm = TRUE)

# ---- 5. boot 包：独立设定种子，与 replicate 分开可复现 ----
library(boot)
set.seed(20261208)
bo <- boot(s, function(d, idx) kap(d$r1[idx], d$r2[idx]), R = B)

# 检查 boot 输出中的 NA（kap 在 pe = 1 时返回 NA）
n_na_boot <- sum(is.na(bo$t))
cat(sprintf("无效样本 (boot): %d / %d (%.2f%%)\n",
            n_na_boot, B, 100 * n_na_boot / B))
if (n_na_boot > B * 0.01) {
  warning("超过 1% 的 bootstrap 样本无效，BCa 可能失败")
}

# ---- 6. Percentile CI（统一提取为向量）----
perc <- tryCatch({
  ci <- boot.ci(bo, type = "perc")$percent
  c(lo = ci[4], hi = ci[5])
}, error = function(e) {
  warning("boot.ci(type = 'perc') 失败: ", conditionMessage(e))
  c(lo = NA_real_, hi = NA_real_)
})

# ---- 7. BCa CI（带错误保护，失败时返回 NA 并 warning）----
bca <- tryCatch({
  ci <- boot.ci(bo, type = "bca")$bca
  if (is.null(ci)) {
    warning("boot.ci(type = 'bca') 未返回 BCa 结果")
    c(lo = NA_real_, hi = NA_real_)
  } else {
    c(lo = ci[4], hi = ci[5])
  }
}, error = function(e) {
  warning("boot.ci(type = 'bca') 失败（bootstrap 分布可能退化）: ",
          conditionMessage(e))
  c(lo = NA_real_, hi = NA_real_)
})

# ---- 8. 三种 CI 并列报告 ----
cat("\n=== 95% CI 对比 ===\n")
cat(sprintf("Percentile (replicate): [%.3f, %.3f]\n", ci_perc[1], ci_perc[2]))
cat(sprintf("Percentile (boot.ci):   [%.3f, %.3f]\n", perc["lo"], perc["hi"]))
cat(sprintf("BCa (boot.ci):          [%.3f, %.3f]\n", bca["lo"],  bca["hi"]))

# ---- 9. BCa 与 percentile 差异提示 ----
if (!any(is.na(bca)) && !any(is.na(perc))) {
  d_lo <- abs(bca["lo"] - perc["lo"])
  d_hi <- abs(bca["hi"] - perc["hi"])
  if (max(d_lo, d_hi) > 0.05) {
    message("注意：BCa 与 percentile CI 差异 > 0.05，",
            "percentile remains primary; BCa exploratory")
  }
}