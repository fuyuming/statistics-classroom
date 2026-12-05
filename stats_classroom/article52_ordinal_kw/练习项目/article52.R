# 统计课堂52：从四级疗效频数表到KW整体检验（UTF-8）
# 来源：颜艳、王彤《医学统计学》第5版，例8-7表8-11，p.133。
# 打开本目录Rproj后，从第1节依次运行；后节会使用前节变量。
# 第1—5节核对KW，第6节分析完整四级列联表，第7节改编码。
# 仅打印结果，不写文件；使用基础R函数，无需附加包。

# ---- 1. 读取频数表：每行是某组某等级的人数 ----
d <- read.csv("数据.csv", fileEncoding = "UTF-8", stringsAsFactors = FALSE)
print(d)
cat("level 1/2/3/4依次为无效/好转/显效/痊愈。\n")
if (anyNA(d[c("group", "level", "count")])) stop("组名、等级、频数均不能缺失。")
if (any(!is.finite(d$count)) || any(d$count < 0) || any(d$count != floor(d$count))) {
  stop("频数必须为有限、非负整数。")
}
if (!all(d$level %in% 1:4)) stop("level必须为1至4。")
groups <- unique(d$group)
if (length(groups) != 3 || any(tapply(d$count, d$group, sum) <= 0)) {
  stop("本题需要三个非空方案组。")
}
alpha <- 0.05

# ---- 2. 按频数展开：rep的times为每行人数 ----
x <- rep(d$level, times = d$count)
g <- factor(rep(d$group, times = d$count), levels = groups)
if (length(unique(x)) < 2) stop("全体只有同一个等级，KW校正分母为0。")
N <- length(x)
cat("展开后人数：", N, "；前5行：\n")
print(head(data.frame(group = g, level = x), 5))

# ---- 3. 合并编秩：average对并列取中秩 ----
r <- rank(x, ties.method = "average")
midranks <- tapply(r, x, mean)
cat("各等级的中秩：\n")
print(midranks)

# ---- 4. 各组秩和、未校正H、并列项T及校正因子C ----
# tapply按组把每个人的秩相加，table按组数人数。
rank_sums <- as.numeric(tapply(r, g, sum))
sample_sizes <- as.numeric(table(g))
mean_ranks <- rank_sums / sample_sizes
print(data.frame(group = groups, n = sample_sizes, R = rank_sums, mean_rank = mean_ranks), row.names = FALSE)
rank_center <- (N + 1) / 2
# 对照正文的秩和公式，先逐组计算R²/n，再求和。
rank_terms <- rank_sums^2 / sample_sizes
H <- 12 / (N * (N + 1)) * sum(rank_terms) - 3 * (N + 1)
tie_counts <- as.numeric(table(x))
Ttie <- sum(tie_counts^3 - tie_counts)
# 另一条路径把组间偏离写成B；s0_squared是无并列时的秩方差。
B <- sum(sample_sizes * (mean_ranks - rank_center)^2)
s0_squared <- N * (N + 1) / 12
# var(r)计算样本方差，分母为N-1。
sc_squared <- var(r)
# delta_ss是并列减少的平方离差和；除以N-1才是减少的样本方差。
delta_ss <- Ttie / 12
C <- 1 - Ttie / (N^3 - N)
Hc <- H / C
H_from_B <- B / s0_squared
Hc_from_B <- B / sc_squared
C_from_variance <- sc_squared / s0_squared
# tol仅用于浮点数值核对，不是显著性水平alpha。
tol <- 1e-10
cat(sprintf("实际秩方差/基准方差=%.10f；与C一致：%s\n",
            C_from_variance, abs(C_from_variance-C) < tol))
df <- length(groups) - 1
# lower.tail=FALSE取卡方分布的右尾。
P <- pchisq(Hc, df = df, lower.tail = FALSE)
cat(sprintf("N=%d; 秩中心=%.4f; 总秩和=%.1f\n", N, rank_center, sum(rank_sums)))
cat(sprintf("H=%.8f; T=%.0f; C=%.10f; Hc=%.8f; df=%d; P=%.10g\n", H,Ttie,C,Hc,df,P))
cat(sprintf("B=%.11f; s0_squared=%.11f; sc_squared=%.11f; delta_ss=T/12=%.1f\n", B, s0_squared, sc_squared, delta_ss))
cat(sprintf("B/s0_squared=%.11f; B/sc_squared=%.11f; 方差路径与秩和路径一致：H=%s，Hc=%s\n",
            H_from_B, Hc_from_B, abs(H_from_B-H) < tol, abs(Hc_from_B-Hc) < tol))

# ---- 5. 原生KW函数核对与整体结论 ----
# x为逐人等级，g为对应组别；statistic已校正并列，p.value为卡方近似P。
native <- kruskal.test(x, g)
print(native)
if (P < alpha) {
  cat("按alpha=", alpha, "，拒绝三组总体分布相同的原假设。\n")
} else {
  cat("按alpha=", alpha, "，尚无充分证据拒绝三组总体分布相同。\n")
}
cat("平均秩描述方向；整体P尚未定位具体组对。\n")

# ---- 6. 完整四级构成：Pearson χ²与期望频数 ----
counts34 <- matrix(0, nrow=length(groups), ncol=4, dimnames=list(groups, c("无效","好转","显效","痊愈")))
for (i in seq_len(nrow(d))) {
  # 用组名和等级定位，并累加频数；重复组-等级行也不会覆盖。
  counts34[d$group[i], d$level[i]] <- counts34[d$group[i], d$level[i]] + d$count[i]
}
print(counts34)
# correct=FALSE明确采用未作连续性校正的Pearson检验。
fit_full <- chisq.test(counts34, correct=FALSE)
# expected为各格期望频数；parameter为自由度，statistic为χ²，p.value为P。
expected_full <- fit_full$expected
cat(sprintf("完整构成3x4 X2=%.12f; df=%d; P=%.12g; min_expected=%.12f\n",
    unname(fit_full$statistic), unname(fit_full$parameter),
    fit_full$p.value, min(expected_full)))
# E=(行合计×列合计)/N；Q=(O-E)^2/E是每格对Pearson X²的贡献。
q_full <- (counts34 - expected_full)^2 / expected_full
cat("完整3x4期望频数E（行=方案，列=疗效等级）：\n")
print(round(expected_full, 12))
cat("完整3x4各格贡献Q=(O-E)^2/E：\n")
print(round(q_full, 12))
full_q_ok <- abs(sum(q_full) - unname(fit_full$statistic)) < tol
cat(sprintf("完整3x4 sum(Q)=%.12f；与原生X²差=%.3g；一致：%s\n", sum(q_full), abs(sum(q_full)-unname(fit_full$statistic)), full_q_ok))
west_i <- match("西药组", groups)
cat(sprintf("正文示范格（完整西药组-显效）：O=%g; E=%.12f; Q=%.12f\n", counts34[west_i,3], expected_full[west_i,3], q_full[west_i,3]))
if (fit_full$p.value < alpha) {
  cat(sprintf("按alpha=%.2f，拒绝三组总体的四类疗效构成相同的原假设（Pearson整体P=%.10g）。\n", alpha, fit_full$p.value))
} else {
  cat(sprintf("按alpha=%.2f，尚无充分证据拒绝三组总体的四类疗效构成相同（Pearson整体P=%.10g）。\n", alpha, fit_full$p.value))
}

# ---- 7. 严格单调改编码：改变间隔，保留顺序与频数 ----
# R索引从1开始，原编码可直接作为1,2,5,10向量的下标。
new_codes <- c(1, 2, 5, 10)
x_recoded <- new_codes[x]
recoded <- kruskal.test(x_recoded, g)
print(recoded)
h_diff <- unname(recoded$statistic - native$statistic)
p_diff <- recoded$p.value - native$p.value
cat("改编码与原编码的H差：", h_diff, "；P差：", p_diff,
    "；数值核对一致（tol=", tol, "）：", abs(h_diff) < tol && abs(p_diff) < tol, "\n", sep = "")
cat("严格递增改编码保留所有秩次和并列关系，因此KW统计量与P应保持不变。\n")
