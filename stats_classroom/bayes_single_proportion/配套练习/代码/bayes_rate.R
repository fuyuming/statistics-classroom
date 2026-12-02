# 单率的贝叶斯分析：先理解Beta，再更新与预测。
# 输入是汇总教学设例，不是真实临床数据。使用随R提供的stats包。

# 1. 读取同一份输入 ----
# RStudio打开项目后工作目录是项目根；Rscript则从脚本路径定位。
all_args <- commandArgs(trailingOnly = FALSE)
file_arg <- all_args[grepl("^--file=", all_args)]
if (length(file_arg) > 0) {
  script_path <- sub("^--file=", "", file_arg[1])
  project <- dirname(dirname(normalizePath(script_path)))
} else {
  project <- getwd()
  if (!file.exists(file.path(project, "数据", "共享教学数据.csv"))) {
    project <- dirname(project)
  }
}
input_path <- file.path(project, "数据", "共享教学数据.csv")
dat <- read.csv(input_path)
print(dat)
n <- dat$n[1]
x <- dat$x[1]
a0 <- dat$prior_a[1]
b0 <- dat$prior_b[1]
target <- dat$target[1]
future_n <- dat$future_n[1]
stopifnot(n > 0, n == floor(n), x >= 0, x <= n, x == floor(x))
stopifnot(a0 > 0, b0 > 0, target >= 0, target <= 1)
stopifnot(future_n >= 0, future_n == floor(future_n))
out <- file.path(project, "运行结果", "R")
dir.create(out, recursive = TRUE, showWarnings = FALSE)

# 2. 先用贝叶斯公式更新两个候选解释 ----
# H1、H2互斥并覆盖当前简化模型，先验概率之和为1。
coin <- read.csv(file.path(project, "数据", "硬币更新.csv"))
stopifnot(abs(sum(coin$prior) - 1) < 1e-10)
# dbinom计算给定每个正面概率时，出现当前投掷结果的概率。
coin$likelihood <- dbinom(coin$heads, size = coin$tosses, prob = coin$p_heads)
coin$weight <- coin$prior * coin$likelihood
# 所有联合权重之和就是当前数据D的边际概率P(D)。
coin_evidence <- sum(coin$weight)
coin$posterior <- coin$weight / coin_evidence
write.csv(coin, file.path(out, "coin_update.csv"), row.names = FALSE)
cat("硬币更新：数据概率P(D)=", coin_evidence, "，后验概率如下。\n")
print(coin)

# 3. 先看Beta分布本身 ----
# dbeta给一个横轴位置的密度；pbeta之差才给区间面积（概率）。
beta22_density_half <- dbeta(0.5, 2, 2)
beta22_middle <- pbeta(0.6, 2, 2) - pbeta(0.4, 2, 2)
beta22_variance <- 2 * 2 / ((2 + 2)^2 * (2 + 2 + 1))
cat("Beta(2,2)：p=.5处密度", beta22_density_half,
    "；p在.4到.6内的概率", beta22_middle,
    "；方差", beta22_variance, "\n")

# Gamma/Beta函数与 d/p/q/r：同一组输入在不同语言中逐项核对 ----
# gamma和beta给函数值；B(2,2)同时用Gamma函数比值核对。
gamma2 <- gamma(2)
gamma4 <- gamma(4)
beta22 <- beta(2, 2)
beta22_gamma_ratio <- gamma(2) * gamma(2) / gamma(4)
gamma_density_x1 <- dgamma(1, shape = 2, rate = 1)
beta_density_half <- dbeta(0.5, 2, 2)
beta_cdf_04 <- pbeta(0.4, 2, 2)
beta_cdf_06 <- pbeta(0.6, 2, 2)
beta_interval_04_06 <- beta_cdf_06 - beta_cdf_04
beta_q975 <- qbeta(0.975, 2, 2)
beta_cdf_q975 <- pbeta(beta_q975, 2, 2)
distribution_functions <- data.frame(
  metric = c("Gamma_2", "Gamma_4", "Beta_2_2", "Beta_2_2_gamma_ratio",
             "Gamma_density_shape2_rate1_x1", "Beta_density_2_2_x0.5",
             "Beta_cdf_2_2_x0.4", "Beta_cdf_2_2_x0.6",
             "Beta_interval_2_2_0.4_0.6", "Beta_q_2_2_0.975",
             "Beta_cdf_at_q_2_2_0.975"),
  value = c(gamma2, gamma4, beta22, beta22_gamma_ratio,
            gamma_density_x1, beta_density_half, beta_cdf_04,
            beta_cdf_06, beta_interval_04_06, beta_q975, beta_cdf_q975)
)
write.csv(distribution_functions, file.path(out, "distribution_functions.csv"), row.names = FALSE)
set.seed(20261201)
beta_random5 <- data.frame(draw = 1:5, value = rbeta(5, 2, 2))
write.csv(beta_random5, file.path(out, "beta_random5.csv"), row.names = FALSE)
cat("Gamma/Beta函数、密度、累计概率与分位点：\n")
print(distribution_functions)
cat("从Beta(2,2)生成的5个值：\n")
print(beta_random5)

# 4. 从先验与计数更新后验 ----
# 该函数把同一套公式用于两个先验；每一个中间量都在这里展开。
posterior_summary <- function(prior_a, prior_b) {
  a <- prior_a + x
  b <- prior_b + n - x
  mean_p <- a / (a + b)
  variance_p <- a * b / ((a + b)^2 * (a + b + 1))
  # 众数公式在a、b均大于1时适用；边界情形另行处理。
  mode_p <- NA_real_
  if (a > 1 && b > 1) mode_p <- (a - 1) / (a + b - 2)
  if (a <= 1 && b > 1) mode_p <- 0
  if (a > 1 && b <= 1) mode_p <- 1
  # .025/.975分别是95%等尾区间两端的左侧累计概率。
  credible <- qbeta(c(0.025, 0.975), a, b)
  # lower.tail=FALSE直接计算右尾，避免用1减极接近1的数。
  above_target <- pbeta(target, a, b, lower.tail = FALSE)
  above_half <- pbeta(0.5, a, b, lower.tail = FALSE)
  label <- paste0("Beta(", prior_a, ",", prior_b, ")")
  data.frame(
    scenario = label,
    metric = c("posterior_a", "posterior_b", "posterior_mean",
               "posterior_mode", "posterior_sd", "credible_025",
               "credible_975", "P_p_gt_target", "P_p_gt_0.5"),
    value = c(a, b, mean_p, mode_p, sqrt(variance_p), credible,
              above_target, above_half)
  )
}
baseline <- posterior_summary(a0, b0)
# 对照先验仅演示敏感性，没有真实历史样本来源。
sensitivity <- posterior_summary(8, 12)
print(baseline)
print(sensitivity)

# 5. 回看Wald区间与似然比 ----
phat <- x / n
estimated_se <- sqrt(phat * (1 - phat) / n)
z <- qnorm(0.975)
wald <- data.frame(
  scenario = "Wald",
  metric = c("estimate", "ci_025", "ci_975"),
  value = c(phat, phat - z * estimated_se, phat + z * estimated_se)
)
# 组合数在比值中约掉；先算对数再指数还原，数值更稳定。
log_likelihood_ratio <- x * log(0.4 / 0.6) + (n - x) * log(0.6 / 0.4)
likelihood <- data.frame(
  scenario = "Likelihood", metric = "L_0.4_over_L_0.6",
  value = exp(log_likelihood_ratio)
)

# 6. 预测未来人数的完整分布 ----
a <- a0 + x
b <- b0 + n - x
k <- 0:future_n
# lchoose是组合数的对数，lbeta是Beta归一化常数的对数。
# 这是对后验中的p积分后的Beta-二项概率，不使用随机模拟。
log_pmf <- lchoose(future_n, k) + lbeta(k + a, future_n - k + b) - lbeta(a, b)
pmf <- exp(log_pmf)
stopifnot(abs(sum(pmf) - 1) < 1e-8)
cdf <- cumsum(pmf)
# 离散分位点是累计概率首次达到所给水平的整数k。
q025 <- k[which(cdf >= 0.025)[1]]
q975 <- k[which(cdf >= 0.975)[1]]
interval_mass <- sum(pmf[k >= q025 & k <= q975])
prediction <- data.frame(
  scenario = baseline$scenario[1],
  metric = c("predictive_mean", "predictive_q025", "predictive_q975",
             "predictive_interval_mass", "P_Y_ge_10", "predictive_sum"),
  value = c(sum(k * pmf), q025, q975, interval_mass, sum(pmf[k >= 10]), sum(pmf))
)
# 插件法固定p为样本率，使用普通二项分布；没有整合参数不确定性。
plugin <- data.frame(
  scenario = "Plugin_Binomial", metric = c("q025", "q975"),
  value = qbinom(c(0.025, 0.975), future_n, phat)
)
illustration <- data.frame(
  scenario = "Beta_illustration",
  metric = c("density_at_half_2_2", "P_0.4_to_0.6_2_2", "variance_2_2"),
  value = c(beta22_density_half, beta22_middle, beta22_variance)
)
summary <- rbind(baseline, sensitivity, wald, likelihood, prediction, plugin, illustration)
predictive <- data.frame(k = k, probability = pmf, scenario = baseline$scenario[1])
write.csv(summary, file.path(out, "summary.csv"), row.names = FALSE)
write.csv(predictive, file.path(out, "predictive.csv"), row.names = FALSE)
print(summary)
cat("预测区间是含端点的整数范围；实际概率为", interval_mass, "。\n")
cat("R版本：", R.version.string, "\n")
