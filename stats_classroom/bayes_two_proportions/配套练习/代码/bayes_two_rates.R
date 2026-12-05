# 目标：比较两组独立28天缓解率；输入在数据/，CSV输出在运行结果/R。
# 依赖R自带base/stats；末尾第8节可选调用bayestestR与BayesFactor。
# 1. 读取同一份数据与分析设置 ----
project <- getwd()
args <- commandArgs(FALSE)
file_arg <- args[grepl("^--file=", args)]
if (length(file_arg)) {
  candidate <- dirname(dirname(normalizePath(sub("^--file=", "", file_arg[1]))))
  if (file.exists(file.path(candidate, "数据", "两组教学数据.csv"))) {
    project <- candidate
  }
}
if (!file.exists(file.path(project, "数据", "两组教学数据.csv"))) {
  project <- dirname(project)
}
d <- read.csv(file.path(project, "数据", "两组教学数据.csv"))
s <- read.csv(file.path(project, "数据", "分析设置.csv"))[1, ]
stopifnot(nrow(d) == 2, setequal(d$group, c("A", "B")))
stopifnot(all(is.finite(as.matrix(d[, -1]))))
stopifnot(all(d$n > 0), all(d$n == floor(d$n)), all(d$x == floor(d$x)))
stopifnot(all(d$x >= 0 & d$x <= d$n), all(d$prior_a > 0 & d$prior_b > 0))
S <- s$n_draws
seed <- s$seed
margin <- s$margin
level <- s$credible_level
null_a <- s$null_prior_a
null_b <- s$null_prior_b
prior_prob_H1 <- s$prior_prob_H1
stopifnot(S > 0, S == floor(S), margin > 0, margin < 1, level > 0, level < 1,
          null_a > 0, null_b > 0, prior_prob_H1 > 0, prior_prob_H1 < 1)
stopifnot(ceiling(level * S) < S)
out <- file.path(project, "运行结果", "R")
fig_dir <- file.path(out, "图")
dir.create(fig_dir, recursive = TRUE, showWarnings = FALSE)
print(d)
print(s)

# 2. 共轭更新与各组后验摘要 ----
tails <- c((1 - level) / 2, (1 + level) / 2)
post <- data.frame()
for (i in 1:2) {
  a <- d$prior_a[i] + d$x[i]
  b <- d$prior_b[i] + d$n[i] - d$x[i]
  # qbeta把等尾累计概率转成Beta后验率的上下端点。
  cr <- qbeta(tails, a, b)
  row <- data.frame(
    group = d$group[i], n = d$n[i], x = d$x[i],
    sample_rate = d$x[i] / d$n[i],
    prior_a = d$prior_a[i], prior_b = d$prior_b[i],
    posterior_a = a, posterior_b = b,
    posterior_mean = a / (a + b),
    posterior_sd = sqrt(a * b / ((a + b)^2 * (a + b + 1))),
    credible_lower = cr[1], credible_upper = cr[2]
  )
  post <- rbind(post, row)
}
write.csv(post, file.path(out, "posterior_parameters.csv"), row.names = FALSE)
print(post)

# 3. 独立抽样与两目标概率：每次从两个后验各取一个值 ----
A <- post[post$group == "A", ]
B <- post[post$group == "B", ]
# 方括号按组名筛选；每组只剩一行，后续$字段直接取该行数值。
set.seed(seed)
p_A <- rbeta(S, A$posterior_a, A$posterior_b)
p_B <- rbeta(S, B$posterior_a, B$posterior_b)
delta <- p_B - p_A
# 明确把“超过0”和“超过10个百分点”写成满足条件的后验抽样次数/S。
n_above_0 <- sum(delta > 0)
n_above_10pp <- sum(delta > 0.10)
above_0 <- n_above_0 / length(delta)
above_10pp <- n_above_10pp / length(delta)
probability_counts <- data.frame(
  event = c("above_0", "above_10pp"),
  threshold = c(0, 0.10),
  count = c(n_above_0, n_above_10pp),
  n_draws = length(delta),
  probability = c(above_0, above_10pp)
)
write.csv(probability_counts, file.path(out, "probability_counts.csv"), row.names = FALSE)
cat("后验抽样的条件计数表（满足条件次数 / 总抽样次数）：\n")
print(probability_counts)
q0 <- above_0
qm <- mean(delta > margin)

# 4. 等尾区间与HDI：都基于同一批率差抽样 ----
# quantile把累计概率转换为等尾区间端点；q[1]/q[2]分别为下/上端点。
q <- quantile(delta, tails)
# 排序滑窗：选取相邻k+1个排序值，窗口概率质量约为level。
k_hdi <- ceiling(level * S)
ordered <- sort(delta)
starts <- ordered[seq_len(S - k_hdi)]
ends <- ordered[seq_len(S - k_hdi) + k_hdi]
hdi_index <- which.min(ends - starts)
# starts/ends是排序抽样的滑动窗口；which.min给出最窄窗口的位置。
hdi_lower <- starts[hdi_index]
hdi_upper <- ends[hdi_index]

# 5. 边际似然与BF：先在参数先验下平均数据概率 ----
mean_exact <- B$posterior_mean - A$posterior_mean
# log_comb是两组二项组合数的对数；log_m0共享p，log_m1两率独立。
log_comb <- lchoose(A$n, A$x) + lchoose(B$n, B$x)
log_m0 <- log_comb + lbeta(null_a + A$x + B$x,
                            null_b + A$n + B$n - A$x - B$x) - lbeta(null_a, null_b)
log_m1 <- log_comb + lbeta(A$posterior_a, A$posterior_b) - lbeta(A$prior_a, A$prior_b) +
  lbeta(B$posterior_a, B$posterior_b) - lbeta(B$prior_a, B$prior_b)
log_BF10 <- log_m1 - log_m0
m0 <- exp(log_m0)
m1 <- exp(log_m1)
BF10 <- exp(log_BF10)
posterior_prob_H1 <- plogis(qlogis(prior_prob_H1) + log_BF10)

# 6. 汇总输出：CSV保留原始抽样与可复核摘要 ----
sm <- data.frame(
  metric = c("mean_exact", "mean_mc", "cri_lower", "cri_upper", "hdi_lower", "hdi_upper",
             "P_delta_gt0", "P_delta_gt_margin", "mcse_gt0",
             "mcse_gt_margin", "n_draws", "margin", "credible_level",
             "log_m0", "log_m1", "m0", "m1", "log_BF10", "BF10", "prior_prob_H1", "posterior_prob_H1"),
  value = c(mean_exact, mean(delta), q[1], q[2], hdi_lower, hdi_upper, q0, qm,
            sqrt(q0 * (1 - q0) / S), sqrt(qm * (1 - qm) / S),
            S, margin, level, log_m0, log_m1, m0, m1, log_BF10, BF10, prior_prob_H1, posterior_prob_H1)
)
write.csv(sm, file.path(out, "comparison_summary.csv"), row.names = FALSE)
k <- seq_len(min(10, S))
write.csv(data.frame(p_A = p_A[k], p_B = p_B[k], delta = delta[k]),
          file.path(out, "draws_first10.csv"), row.names = FALSE)
print(sm)
cat("指标含义：mean=率差均值；P_delta=率差超过阈值的概率；m0/m1=H0/H1边际似然；BF10=模型证据比。\n")
cat(sprintf("边际似然 m0=%.15g（H0），m1=%.15g（H1）；BF10=m1/m0=%.12f；H1后验概率=%.12f（不是P(Δ>0)）\n", m0, m1, BF10, posterior_prob_H1))

# 7. 绘图：英文标签便于不同操作系统直接使用 ----
blue <- "#287db6"
orange <- "#e89444"
z <- seq(0, 1, length.out = 600)
png(file.path(fig_dir, "图1_两组后验.png"), width = 1000, height = 800, res = 200)
plot(z, dbeta(z, A$posterior_a, A$posterior_b), type = "l", col = blue,
     ylim = c(0, max(dbeta(z, A$posterior_a, A$posterior_b), dbeta(z, B$posterior_a, B$posterior_b))),
     xlab = "Remission probability p", ylab = "Posterior density", main = "Group posteriors")
lines(z, dbeta(z, B$posterior_a, B$posterior_b), col = orange)
abline(v = c(A$posterior_mean, B$posterior_mean), lty = 2, col = c(blue, orange))
legend("topleft", c("A", "B"), col = c(blue, orange), lty = 1, bty = "n")
dev.off()

ix <- round(seq(1, S, length.out = min(3000, S)))
png(file.path(fig_dir, "图2_配对取差.png"), width = 1000, height = 900, res = 200)
plot(p_A[ix], p_B[ix], pch = 16, cex = 0.3, col = adjustcolor(blue, 0.2),
     xlim = c(0, 1), ylim = c(0, 1), xlab = expression(p[A]), ylab = expression(p[B]),
     main = "Joint posterior draws")
abline(0, 1, lty = 2)
abline(margin, 1, col = orange, lty = 2)
legend_math <- as.expression(list(
  quote(p[B] == p[A]),
  bquote(p[B] == p[A] + .(margin))
))
legend("topleft", legend_math,
       col = c("black", orange), lty = 2, bty = "n")
dev.off()

# 横轴是百分点，密度以该坐标计算；横线是等尾可信区间。
delta_pp <- 100 * delta
breaks <- sort(unique(c(seq(min(delta_pp), max(delta_pp), length.out = 101), 0, 100 * margin)))
h <- hist(delta_pp, breaks = breaks, plot = FALSE)
colors <- ifelse(h$mids <= 0, "#b7bec7", ifelse(h$mids <= 100 * margin, blue, orange))
png(file.path(fig_dir, "图3_率差后验.png"), width = 1000, height = 800, res = 200)
plot(h, freq = FALSE, col = colors, border = NA,
     xlab = expression(p[B] - p[A] ~ "(percentage points)"),
     ylab = "Posterior density", main = "Rate-difference posterior")
abline(v = c(0, 100 * margin), lty = 2, col = c("black", "#a35316"))
y_interval <- max(h$density) * 0.07
segments(100 * q[1], y_interval, 100 * q[2], y_interval, lwd = 3)
y_hdi <- y_interval * 1.8
segments(100 * hdi_lower, y_hdi, 100 * hdi_upper, y_hdi, lwd = 3, lty = 2, col = "#6a3d9a")
legend("topleft", c(paste0(100 * level, "% equal-tail credible interval"), paste0(100 * level, "% HDI")), lwd = 3, lty = c(1, 2), col = c("black", "#6a3d9a"), bty = "n")
dev.off()
cat("区间和概率为Monte Carlo近似；结果保存在运行结果/R。\n")

# 8. 专用函数对照（可选包，不替代核心计算） ----
# 每次仅保留本轮实际生成的包对照结果。
unlink(file.path(out, c("package_hdi.csv", "package_bf.csv")))
if (requireNamespace("bayestestR", quietly = TRUE)) {
  package_hdi <- bayestestR::hdi(delta, ci = level)
  package_hdi_out <- data.frame(lower = package_hdi$CI_low[[1]],
                                upper = package_hdi$CI_high[[1]])
  write.csv(package_hdi_out, file.path(out, "package_hdi.csv"), row.names = FALSE)
  cat("bayestestR::hdi(delta)：\n")
  print(package_hdi_out)
} else {
  cat("未安装可选包 bayestestR；如需第8节对照，可安装：install.packages('bayestestR')\n")
}

prior_is_uniform <- all(c(A$prior_a, A$prior_b, B$prior_a, B$prior_b,
                          null_a, null_b) == 1)
if (requireNamespace("BayesFactor", quietly = TRUE) && prior_is_uniform) {
  tab <- matrix(c(A$x, A$n - A$x, B$x, B$n - B$x), nrow = 2, byrow = TRUE,
                dimnames = list(c("A", "B"), c("success", "failure")))
  package_bf <- BayesFactor::contingencyTableBF(
    tab, sampleType = "indepMulti", fixedMargin = "rows", priorConcentration = 1
  )
  package_bf_value <- as.numeric(BayesFactor::extractBF(package_bf, onlybf = TRUE)[[1]])
  write.csv(data.frame(BF10 = package_bf_value),
            file.path(out, "package_bf.csv"), row.names = FALSE)
  cat(sprintf("BayesFactor contingencyTableBF BF10=%.12f\n", package_bf_value))
} else if (!prior_is_uniform) {
  cat("先验不全为Beta(1,1)，跳过BayesFactor包对照。\n")
} else {
  cat("未安装可选包 BayesFactor；如需第8节对照，可安装：install.packages('BayesFactor')\n")
}
