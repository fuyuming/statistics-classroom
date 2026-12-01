# 统计课堂49 · Tukey–Kramer比较不等组量，Tukey HSD与SNK比较整族误报
# 0. 参数与路径 ----
# RStudio可按# ----分节执行；SAVE_RESULTS=TRUE时才写出CSV和PNG。
UNIT_SCALE <- as.numeric(Sys.getenv("UNIT_SCALE", "1"))
SAVE_RESULTS <- identical(Sys.getenv("SAVE_RESULTS"), "TRUE")
args <- commandArgs(trailingOnly = FALSE)
farg <- args[grep("^--file=", args)]
ROOT <- normalizePath(getwd(), mustWork = FALSE)
if (!file.exists(file.path(ROOT, "data", "scaffold.csv")) && length(farg)) {
  ROOT <- normalizePath(file.path(dirname(sub("^--file=", "", farg[1])), ".."), mustWork = FALSE)
}
OUT <- file.path(ROOT, "results", "R")
if (SAVE_RESULTS) dir.create(OUT, recursive = TRUE, showWarnings = FALSE)
write_result <- function(x, name) if (SAVE_RESULTS) write.csv(x, file.path(OUT, name), row.names = FALSE)

# ---- 1. 等n支架汇总：从原始20个观测计算均值、MSE和df ----
raw <- read.csv(file.path(ROOT, "data", "scaffold.csv"))
raw$modulus <- raw$modulus * UNIT_SCALE
group_levels <- unique(raw$group)
means <- tapply(raw$modulus, raw$group, mean)
n_equal <- as.numeric(table(raw$group)[group_levels])
N <- nrow(raw)
k <- length(group_levels)
df <- N - k
grand_mean <- mean(raw$modulus)
SSE <- sum((raw$modulus - ave(raw$modulus, raw$group, FUN = mean))^2)
MSE <- SSE / df
qscale_equal <- sqrt(MSE / n_equal[1])
q13_obs <- abs(means["A1"] - means["A3"]) / qscale_equal
qcrit <- qtukey(.95, k, df)
HSD <- qcrit * qscale_equal
cat("Section 1: means=", paste(round(means, 6), collapse = ", "), " MSE=", MSE, " df=", df, "\n")
write_result(data.frame(group = group_levels, mean = as.numeric(means), n = n_equal), "section1_equal_summary.csv")

# ---- 2. Q2与Q4：同一观测q在两种参照分布下的右尾 ----
t13 <- (means["A1"] - means["A3"]) / sqrt(MSE * (1 / n_equal[1] + 1 / n_equal[3]))
q13_check <- sqrt(2) * abs(t13)
q2_tail <- 2 * pt(-q13_obs / sqrt(2), df)
q4_tail <- ptukey(q13_obs, nmeans = k, df = df, lower.tail = FALSE)
section2 <- data.frame(nmeans = c(2, k), q = c(q13_obs, q13_obs), right_tail = c(q2_tail, q4_tail))
cat("同一观测q：指定一对与全部组对校准的右尾概率不同。\n")
print(section2)
write_result(section2, "section2_q2_q4.csv")

# ---- 3. 全局零假设模拟：固定一对、最大q和单对t规则 ----
B <- 100000
set.seed(20261130)
Z <- matrix(rnorm(B * 4), ncol = 4)
den <- sqrt(rchisq(B, df) / df)
q13_sim <- abs(Z[, 1] - Z[, 3]) / den
qmax_sim <- (apply(Z, 1, max) - apply(Z, 1, min)) / den
single_t_cut <- sqrt(2) * qt(.975, df)
event_matrix <- cbind(q13_sim >= q13_obs, qmax_sim >= q13_obs, qmax_sim > qcrit, qmax_sim >= single_t_cut)
estimate <- colMeans(event_matrix)
theory <- c(q2_tail, q4_tail, 1 - .95, ptukey(single_t_cut, k, df, lower.tail = FALSE))
section3 <- data.frame(event = c("q13>=observed", "maxq>=observed", "maxq>qcrit", "all_single_t"), estimate = estimate, theory = theory, mc_se = sqrt(estimate * (1 - estimate) / B))
print(section3)
write_result(section3, "section3_simulation.csv")

# ---- 4. 正文一、二节：从表1的试件值算Tukey–Kramer的q、区间和调整P（表2） ----
raw_unequal <- read.csv(file.path(ROOT, "data", "scaffold_unequal.csv"))
raw_unequal$modulus <- raw_unequal$modulus * UNIT_SCALE
group_levels_unequal <- unique(raw_unequal$group)
k_unequal <- length(group_levels_unequal)
means_unequal <- tapply(raw_unequal$modulus, raw_unequal$group, mean)[group_levels_unequal]
ns <- as.numeric(table(factor(raw_unequal$group, levels = group_levels_unequal)))
N_unequal <- nrow(raw_unequal)
df_unequal <- N_unequal - k_unequal
sse_by_group <- tapply(raw_unequal$modulus, raw_unequal$group, function(x) sum((x - mean(x))^2))[group_levels_unequal]
SSE_unequal <- sum(sse_by_group)
MSE_unequal <- SSE_unequal / df_unequal
grand_unequal <- mean(raw_unequal$modulus)
ss_between_unequal <- sum(ns * (means_unequal - grand_unequal)^2)
F_unequal <- (ss_between_unequal / (k_unequal - 1)) / MSE_unequal
cat("表1：总均数 =", grand_unequal, " 组间平方和 =", ss_between_unequal, " F =", F_unequal, "\n")
qcrit_unequal <- qtukey(.95, k_unequal, df_unequal)
unequal_summary <- data.frame(group = group_levels_unequal, n = ns, mean = as.numeric(means_unequal), SSE_group = as.numeric(sse_by_group))
cat("不等n原始表汇总：N=", N_unequal, " SSE=", SSE_unequal, " df(MSE)=", df_unequal, " MSE=", MSE_unequal, "\n")
print(unequal_summary)
write_result(unequal_summary, "section4_unequal_summary.csv")
rows <- list()
z <- 1
for (i in 1:(k_unequal - 1)) {
  for (j in (i + 1):k_unequal) {
    diff <- means_unequal[i] - means_unequal[j]
    se <- sqrt(MSE_unequal * (1 / ns[i] + 1 / ns[j]))
    q_scale <- se / sqrt(2)
    q <- abs(diff) / q_scale # Tukey学生化极差统计量（本对差值/本对q分母）
    p <- ptukey(q, k_unequal, df_unequal, lower.tail = FALSE)
    crit_diff <- qcrit_unequal * q_scale
    rows[[z]] <- data.frame(pair = paste0(group_levels_unequal[i], "-", group_levels_unequal[j]), n_i = ns[i], n_j = ns[j], diff = diff, se = se, q_scale = q_scale, q = q, p_tukey = p, q_critical = qcrit_unequal, crit_diff = crit_diff, lower = diff - crit_diff, upper = diff + crit_diff)
    z <- z + 1
  }
}
section4 <- do.call(rbind, rows)
cat("表2：q是本对的Tukey学生化极差统计量。q_scale是本对的分母；q_critical是各对共用的临界值。\n")
print(section4)
write_result(section4, "section4_tukey_kramer.csv")

# 用同一个不等组量模型核对六对结果，并生成作图用的字母。
# 先把原始文件中的组显式因子化，确保模型的组顺序与表1一致；不重新构造均数或MSE。
raw_unequal$group <- factor(raw_unequal$group, levels = group_levels_unequal)
fit_unequal <- aov(modulus ~ group, data = raw_unequal)
tukey_fit <- TukeyHSD(fit_unequal, "group")$group
tukey_check <- data.frame(comparison = rownames(tukey_fit), tukey_fit, row.names = NULL, check.names = FALSE)
cat("stats::TukeyHSD（同一fit）的六对调整P：\n")
print(tukey_check, row.names = FALSE)
write_result(tukey_check, "section4_TukeyHSD_check.csv")

# agricolae不是主脚本的必需依赖；未安装时只跳过该交叉核对，不自动安装。
if (requireNamespace("agricolae", quietly = TRUE)) {
  ag_groups <- agricolae::HSD.test(fit_unequal, "group", group = TRUE, unbalanced = FALSE)
  ag_comparison <- agricolae::HSD.test(fit_unequal, "group", group = FALSE, unbalanced = FALSE)
  ag_groups_table <- data.frame(group = rownames(ag_groups$groups), ag_groups$groups,
                                row.names = NULL, check.names = FALSE)
  ag_comparison_table <- data.frame(comparison = rownames(ag_comparison$comparison),
                                    ag_comparison$comparison, row.names = NULL,
                                    check.names = FALSE)
  cat("agricolae::HSD.test 的字母分组（unbalanced=FALSE）：\n")
  print(ag_groups_table, row.names = FALSE)
  cat("agricolae::HSD.test 的逐对 comparison（group=FALSE）：\n")
  print(ag_comparison_table, row.names = FALSE)
  write_result(ag_groups_table, "section4_agricolae_groups.csv")
  write_result(ag_comparison_table, "section4_agricolae_comparison.csv")
} else {
  cat("未安装 agricolae：跳过HSD.test交叉核对；主脚本仍可运行。\n")
}

# ---- 5. 单位变换：由同一套计算结果生成差值、SE、MSE、HSD与P ----
diff13 <- means["A1"] - means["A3"]
se13 <- sqrt(MSE * (1 / n_equal[1] + 1 / n_equal[3]))
section5 <- data.frame(quantity = c("diff_A1_A3", "SE_A1_A3", "MSE", "HSD", "q13", "p_tukey"), value = c(diff13, se13, MSE, HSD, q13_obs, q4_tail), unit = c(rep(ifelse(UNIT_SCALE == 1000, "kPa", "MPa"), 2), ifelse(UNIT_SCALE == 1000, "kPa²", "MPa²"), ifelse(UNIT_SCALE == 1000, "kPa", "MPa"), "无量纲", "无量纲"))
print(section5)
write_result(section5, "section5_units.csv")

# ---- 图2：默认交互显示；只有SAVE_RESULTS=TRUE时写文件 ----
source(file.path(ROOT, "code", "plot_q2_q4.R"))
if (interactive() || SAVE_RESULTS) plot_q2_q4(q13_obs, qcrit, df, SAVE_RESULTS, file.path(OUT, "图2_Q2与Q4.png"))

# ---- 6. 观察题SNK：按均值排序、逐步门控，不称强FWER调整P ----
ord <- order(means, decreasing = TRUE)
sorted_names <- names(means)[ord]
crit_snk <- c(`2` = qtukey(.95, 2, df), `3` = qtukey(.95, 3, df), `4` = qtukey(.95, 4, df))
snk_rows <- list()
z <- 1
snk_rej <- matrix(FALSE, k, k)
# 从最大跨度开始；直接父区间已递归保留所有更外层限制。
for (r in 4:2) {
  for (i in 1:(k - r + 1)) {
    j <- i + r - 1
    q <- (means[ord[i]] - means[ord[j]]) / qscale_equal
    local_p <- ptukey(q, r, df, lower.tail = FALSE)
    gate <- (i == 1 || snk_rej[i - 1, j]) && (j == k || snk_rej[i, j + 1])
    snk_rows[[z]] <- data.frame(i = i, j = j, pair = paste0(sorted_names[i], "-", sorted_names[j]), r = r, q = q, local_p = local_p, step_p = NA, reject = gate && q > crit_snk[as.character(r)])
    snk_rej[i, j] <- snk_rows[[z]]$reject
    z <- z + 1
  }
}
snk_obs <- do.call(rbind, snk_rows)
# step_p记录所有同时包含当前两端点的连续区间限制。
for (ii in seq_len(nrow(snk_obs))) {
  pvals <- snk_obs$local_p[snk_obs$i <= snk_obs$i[ii] & snk_obs$j >= snk_obs$j[ii]]
  snk_obs$step_p[ii] <- max(pvals)
}
print(snk_obs)
cat("local_p是局部尾概率；step_p保留包含区间限制，不代表强FWER保证。\n")
write_result(snk_obs, "SNK_observed.csv")

# ---- 7. 正文三、四节：Tukey HSD与SNK怎样逐轮计误报（表3） ----
# 模拟设计：四组各5个独立观察，轮数和误差自由度由这一节给出。
B <- 100000L
model_n <- 5L
model_df <- 4L * (model_n - 1L)
model_crit <- qtukey(.95, 2:4, model_df)
names(model_crit) <- 2:4
set.seed(20261130)
Z <- matrix(rnorm(B * 4), ncol = 4)
U <- rchisq(B, model_df)
model_sigma <- 1 * UNIT_SCALE
cluster_gap <- 4 * UNIT_SCALE
scale_q <- model_sigma * sqrt(U / model_df / model_n)
run_snk_case <- function(mu) {
  X <- sweep(Z * model_sigma / sqrt(model_n), 2, mu, "+")
  O <- t(apply(X, 1, order))
  rej <- array(FALSE, c(B, 4, 4))
  snk_false <- tukey_false <- rep(FALSE, B)
  for (r in 4:2) {
    for (i in 1:(5 - r)) {
      j <- i + r - 1
      q <- (X[cbind(seq_len(B), O[, j])] - X[cbind(seq_len(B), O[, i])]) / scale_q
      gate <- rep(TRUE, B)
      if (i > 1) gate <- gate & rej[, i - 1, j]
      if (j < 4) gate <- gate & rej[, i, j + 1]
      rr <- gate & q > model_crit[as.character(r)]
      rej[, i, j] <- rr # 仅真实均数相等的组对被拒绝时才记为误报。
      null <- mu[O[, i]] == mu[O[, j]]
      snk_false <- snk_false | (rr & null)
      tukey_false <- tukey_false | (q > model_crit["4"] & null)
    }
  }
  c(Tukey = sum(tukey_false), SNK = sum(snk_false))
}
scA <- run_snk_case(c(0, 0, 0, 0))
scB <- run_snk_case(c(0, 0, cluster_gap, cluster_gap))
fwer <- data.frame(
  scenario = c("全相等", "两簇分别相等"), rounds = B,
  Tukey_false_rounds = c(scA["Tukey"], scB["Tukey"]),
  SNK_false_rounds = c(scA["SNK"], scB["SNK"])
)
fwer$Tukey <- fwer$Tukey_false_rounds / B
fwer$SNK <- fwer$SNK_false_rounds / B
fwer$Tukey_mc_se <- sqrt(fwer$Tukey * (1 - fwer$Tukey) / B)
fwer$SNK_mc_se <- sqrt(fwer$SNK * (1 - fwer$SNK) / B)
cat("表3：每种方法每轮只记0或1。误报轮数除以总轮数，就是该方法的整族误报率估计。\n")
print(fwer)
write_result(fwer, "FWER_scenarios.csv")
# 完整四组的门槛作用于仅两对真零假设时，每对越线的概率。
null_pair_tail <- ptukey(model_crit["4"], nmeans = 2, df = model_df, lower.tail = FALSE)
partial_bound <- data.frame(single_true_pair = null_pair_tail,
                            two_pair_union_bound = 2 * null_pair_tail)
print(partial_bound)
write_result(partial_bound, "partial_null_bound.csv")
# 与图1相同：交互模式显示，显式保存时才写文件。
source(file.path(ROOT, "code", "plot_fwer.R"))
if (interactive() || SAVE_RESULTS) plot_fwer(fwer, SAVE_RESULTS, file.path(OUT, "图1_误报控制.png"))

# ---- 8. 正文第五节：用三篇论文的源表复算四个比较 ----
study_raw <- read.csv(file.path(ROOT, "data", "study_figures.csv"))
study_comparison <- function(study_name, first, second, method) {
  values <- study_raw[study_raw$study == study_name, ]
  groups <- split(values$value, values$group)
  means <- vapply(groups, mean, numeric(1))
  sizes <- lengths(groups)
  k <- length(groups)
  df <- nrow(values) - k
  sse <- sum(vapply(groups, function(v) sum((v - mean(v))^2), numeric(1)))
  mse <- sse / df
  diff <- unname(means[first] - means[second])
  q_scale <- sqrt(mse * (1 / sizes[[first]] + 1 / sizes[[second]]) / 2)
  q <- abs(diff) / q_scale

  span <- k
  outer_pass <- TRUE
  if (method == "SNK") {
    # 图5J有三个等组量组。相邻两组能否比较，取决于两端先前是否判为不同。
    stopifnot(k == 3, length(unique(sizes)) == 1)
    ordered <- names(sort(means))
    span <- abs(match(first, ordered) - match(second, ordered)) + 1
    outer_q <- (max(means) - min(means)) / q_scale
    outer_pass <- span == k || outer_q > qtukey(.95, k, df)
  }
  q_critical <- qtukey(.95, span, df)
  tail_p <- ptukey(q, span, df, lower.tail = FALSE)
  data.frame(
    study = study_name, method = method, pair = paste(first, second, sep = " - "),
    n_i = sizes[[first]], n_j = sizes[[second]], df = df, mse = mse, diff = diff,
    q_scale = q_scale, q = q, span = span, q_critical = q_critical,
    crit_diff = q_critical * q_scale, reject = outer_pass && q > q_critical,
    p_tukey_report = if (method == "SNK") NA_character_ else if (tail_p < 1e-4) "<0.0001" else as.character(signif(tail_p, 7)),
    p_local_snk = if (method == "SNK" && outer_pass) tail_p else NA_real_
  )
}
study_results <- rbind(
  study_comparison("Zhang", "D1", "Control", "Tukey–Kramer"),
  study_comparison("Mohanty", "HADF EFF + scramble", "HADF", "Tukey HSD"),
  study_comparison("Murao", "IEL-pretreated PMNs", "Sham", "SNK"),
  study_comparison("Murao", "IEL-pretreated PMNs", "IEL-untreated PMNs", "SNK")
)
print(study_results, row.names = FALSE)
write_result(study_results, "section8_study_comparisons.csv")
