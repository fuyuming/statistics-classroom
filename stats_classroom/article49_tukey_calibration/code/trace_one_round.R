# 统计课堂49：两簇模型中一轮 SNK/Tukey 的可复算追踪
#
# 本脚本复用第7节的随机机制：seed=20261130，先生成 B×4 的 Z，
# 再生成 B 个 U~chi-squared(16)。均数是 mu + Z/sqrt(5)，不是模拟出的20条原始观测。
# 在项目根目录运行 Rscript code/trace_one_round.R，或在RStudio项目中Source本文件。

args <- commandArgs(trailingOnly = FALSE)
farg <- args[grep("^--file=", args)]
ROOT <- getwd()
if (!file.exists(file.path(ROOT, "data", "scaffold.csv")) && length(farg)) {
  script_path <- sub("^--file=", "", farg[1])
  ROOT <- normalizePath(file.path(dirname(script_path), ".."))
}
OUT <- file.path(ROOT, "results", "R")
dir.create(OUT, recursive = TRUE, showWarnings = FALSE)

B <- 100000L
seed <- 20261130L
k <- 4L
n <- 5L
df <- 16L
sigma <- 1
mu <- c(A1 = 0, A2 = 0, A3 = 4, A4 = 4)
alpha <- 0.05
crit <- c(`2` = qtukey(1 - alpha, 2, df),
          `3` = qtukey(1 - alpha, 3, df),
          `4` = qtukey(1 - alpha, 4, df))

set.seed(seed)
Z <- matrix(rnorm(B * k), ncol = k)
U <- rchisq(B, df)
colnames(Z) <- names(mu)

# 一个轮次的 SNK：排序后从 r=4 向 r=2 检查；每个区间须通过两个直接父区间。
snk_one <- function(x, u) {
  ord <- order(x, decreasing = FALSE)
  labs <- names(mu)[ord]
  qscale <- sqrt((u / df) / n)
  q <- matrix(NA_real_, k, k)
  local_p <- matrix(NA_real_, k, k)
  parent_gate <- matrix(NA, k, k)
  reject <- matrix(FALSE, k, k)
  for (r in 4:2) {
    for (i in 1:(k - r + 1)) {
      j <- i + r - 1
      qq <- (x[ord[j]] - x[ord[i]]) / qscale
      q[i, j] <- qq
      local_p[i, j] <- ptukey(qq, r, df, lower.tail = FALSE)
      gate <- TRUE
      if (i > 1) gate <- gate && reject[i - 1, j]
      if (j < k) gate <- gate && reject[i, j + 1]
      parent_gate[i, j] <- gate
      reject[i, j] <- gate && qq > crit[as.character(r)]
    }
  }
  # 只在真实相等组对中统计误报；这里仍保留原组标签。
  null_false <- matrix(FALSE, k, k)
  for (i in 1:(k - 1)) for (j in (i + 1):k) {
    null_false[min(ord[i], ord[j]), max(ord[i], ord[j])] <- (mu[ord[i]] == mu[ord[j]]) && reject[i, j]
  }
  false_pairs <- character(0)
  for (ii in 1:(k - 1)) for (jj in (ii + 1):k)
    if (null_false[ii, jj]) false_pairs <- c(false_pairs,
                                              paste(names(mu)[ii], names(mu)[jj], sep = "-"))
  list(ord = ord, labs = labs, q = q, local_p = local_p,
       parent_gate = parent_gate, reject = reject,
       snk_false = any(null_false), snk_false_pairs = paste(false_pairs, collapse = ","))
}

# 正文使用第2轮。先生成与主脚本同序的随机数，再取出这一行计算。
b <- 2L
means <- mu + sigma * Z[b, ] / sqrt(n)
tr <- snk_one(means, U[b])
qmat <- abs(outer(means, means, "-")) / sqrt(U[b] / df / n)
dimnames(qmat) <- list(names(mu), names(mu))
tukey_null_q <- c(A1_A2 = qmat["A1", "A2"], A3_A4 = qmat["A3", "A4"])
tukey_false <- any(tukey_null_q > crit["4"])

# 每一列记录所选轮次的一项数据或判断。
row <- data.frame(
  round = b, seed = seed, B = B, mu_A1 = mu[1], mu_A2 = mu[2],
  mu_A3 = mu[3], mu_A4 = mu[4], n_per_group = n, sigma = sigma, df = df,
  Z_A1 = Z[b, 1], Z_A2 = Z[b, 2], Z_A3 = Z[b, 3], Z_A4 = Z[b, 4],
  U = U[b], MSE = U[b] / df,
  mean_A1 = means[1], mean_A2 = means[2], mean_A3 = means[3], mean_A4 = means[4],
  sorted_labels = paste(tr$labs, collapse = "<"), sorted_indices = paste(tr$ord, collapse = "<"),
  q_A1_A2 = qmat["A1", "A2"], q_A1_A3 = qmat["A1", "A3"],
  q_A1_A4 = qmat["A1", "A4"], q_A2_A3 = qmat["A2", "A3"],
  q_A2_A4 = qmat["A2", "A4"], q_A3_A4 = qmat["A3", "A4"],
  SNK_r4_pair = paste(tr$labs[1], tr$labs[4], sep = "-"),
  SNK_r4_q = tr$q[1, 4], SNK_r4_local_p = tr$local_p[1, 4],
  SNK_r4_parent_gate = tr$parent_gate[1, 4], SNK_r4_reject = tr$reject[1, 4],
  SNK_r3_left_pair = paste(tr$labs[1], tr$labs[3], sep = "-"),
  SNK_r3_left_q = tr$q[1, 3], SNK_r3_left_local_p = tr$local_p[1, 3],
  SNK_r3_left_parent_gate = tr$parent_gate[1, 3], SNK_r3_left_reject = tr$reject[1, 3],
  SNK_r3_right_pair = paste(tr$labs[2], tr$labs[4], sep = "-"),
  SNK_r3_right_q = tr$q[2, 4], SNK_r3_right_local_p = tr$local_p[2, 4],
  SNK_r3_right_parent_gate = tr$parent_gate[2, 4], SNK_r3_right_reject = tr$reject[2, 4],
  SNK_r2_left_pair = paste(tr$labs[1], tr$labs[2], sep = "-"),
  SNK_r2_left_q = tr$q[1, 2], SNK_r2_left_local_p = tr$local_p[1, 2],
  SNK_r2_left_parent_gate = tr$parent_gate[1, 2], SNK_r2_left_reject = tr$reject[1, 2],
  SNK_r2_mid_pair = paste(tr$labs[2], tr$labs[3], sep = "-"),
  SNK_r2_mid_q = tr$q[2, 3], SNK_r2_mid_local_p = tr$local_p[2, 3],
  SNK_r2_mid_parent_gate = tr$parent_gate[2, 3], SNK_r2_mid_reject = tr$reject[2, 3],
  SNK_r2_right_pair = paste(tr$labs[3], tr$labs[4], sep = "-"),
  SNK_r2_right_q = tr$q[3, 4], SNK_r2_right_local_p = tr$local_p[3, 4],
  SNK_r2_right_parent_gate = tr$parent_gate[3, 4], SNK_r2_right_reject = tr$reject[3, 4],
  Tukey_null_q_A1_A2 = tukey_null_q[1], Tukey_null_q_A3_A4 = tukey_null_q[2],
  Tukey_false = tukey_false, SNK_false = tr$snk_false,
  SNK_false_pairs = ifelse(nchar(tr$snk_false_pairs) == 0, NA, tr$snk_false_pairs),
  mean_source = "mu + Z/sqrt(n); no 20 raw observations simulated"
)
row$q_scale <- sqrt(row$MSE / n)
row$q_critical_4 <- unname(crit["4"])
row$q_critical_3 <- unname(crit["3"])
row$q_critical_2 <- unname(crit["2"])
write.csv(row, file.path(OUT, "一轮模拟.csv"), row.names = FALSE, na = "")

cat(sprintf("第%d轮，四个均数从小到大排列为 %s，MSE = %.5f，q的分母 = %.5f。\n",
            b, row$sorted_labels, row$MSE, row$q_scale))
# 六对次序按SNK的跨度由大到小，同一行用同一个观测q比较两种方法。
for (r in 4:2) {
  for (i in seq_len(k - r + 1)) {
    j <- i + r - 1
    pair <- paste(tr$labs[c(i, j)], collapse = "–")
    same_mean <- mu[tr$ord[i]] == mu[tr$ord[j]]
    cat(sprintf("%s：q = %.4f；Tukey HSD与%.4f比较；SNK跨度%d，临界值%.4f，外层通过=%s，SNK判有差异=%s，总体均数相等=%s。\n",
                pair, tr$q[i, j], crit["4"], r, crit[as.character(r)],
                tr$parent_gate[i, j], tr$reject[i, j], same_mean))
  }
}
cat(sprintf("本轮误报标记：Tukey HSD = %d，SNK = %d（1表示至少误报一对）。\n",
            as.integer(tukey_false), as.integer(tr$snk_false)))
