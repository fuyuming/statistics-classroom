# 统计课堂51：数据变换、log ANOVA与秩检验（RStudio按节运行；UTF-8）

# 先双击同目录的“统计课堂51.Rproj”，再打开此文件。
# 从第1节依次运行；后面的节会使用前面创建的变量。
# 第1—5节复现正文，第6节是换单位练习。#开头是注释，不参与计算。

# 1. 读取数据与原值描述 -----------------------------------------------------
# 下面几行自动寻找CSV；RStudio中打开Rproj后，无需手工修改路径。
args <- commandArgs(trailingOnly=FALSE)
file_arg <- grep("^--file=", args, value=TRUE)
project_dir <- if (interactive()) getwd() else if (length(file_arg)) dirname(normalizePath(sub("^--file=", "", file_arg[1]))) else getwd()
csv_path <- file.path(project_dir, "数据.csv")
if (!file.exists(csv_path)) csv_path <- "数据.csv"
d <- read.csv(csv_path, stringsAsFactors=FALSE)
# d是数据表；d$group取组别列，d$value取浓度列。
print(names(d))
print(head(d))
stopifnot(setequal(unique(d$group), c("A", "B", "C")))
stopifnot(all(!is.na(d$value)), all(is.finite(d$value)), all(d$value > 0))
stopifnot(all(table(d$group) >= 3), all(table(d$group) <= 5000))
# tapply(数值, 分组, 函数)：每组分别调用mean或var。
# var是样本方差，分母为n−1；均数和方差仍在原尺度。
raw_means <- tapply(d$value, d$group, mean)
raw_variance <- tapply(d$value, d$group, var)
print(data.frame(group=names(raw_means), n=as.numeric(table(d$group)), mean=as.numeric(raw_means), variance=as.numeric(raw_variance)))
cat(sprintf("原值最大/最小样本方差比=%.6f\n", max(raw_variance)/min(raw_variance)))
raw_diff <- raw_means["A"] - raw_means["B"]
cat(sprintf("原尺度 A-B 均数差=%.6f ng/mL\n", raw_diff))

# 2. 原值/ln值 Shapiro-Wilk 与 log 方差 --------------------------------------
# log()默认取自然对数ln；新列ln_value保留每一个样本的log值。
d$ln_value <- log(d$value)
log_means <- tapply(d$ln_value, d$group, mean)
log_variance <- tapply(d$ln_value, d$group, var)
print(data.frame(group=names(log_means), log_mean=as.numeric(log_means), log_variance=as.numeric(log_variance)))
cat(sprintf("ln值最大/最小样本方差比=%.6f\n", max(log_variance)/min(log_variance)))
# 对照两个方差比，并结合正文Q–Q图判断改善；不能只看Shapiro的P值。
cat("Shapiro-Wilk：P>.05只表示未拒绝正态性零假设；n=5检出力有限，不证明总体正态，也不按P值自动选变换。\n")
raw_sw <- list()
log_sw <- list()
# for让g依次等于A、B、C；[]中的条件筛出当前组，[[g]]保存该组结果。
# shapiro.test返回对象中的statistic是W，p.value是P。
for (g in c("A", "B", "C")) {
  raw_x <- d$value[d$group == g]
  log_x <- d$ln_value[d$group == g]
  raw_sw[[g]] <- shapiro.test(raw_x)
  log_sw[[g]] <- shapiro.test(log_x)
  cat(sprintf("%s 原值: W=%.11f, P=%.11f\n", g, unname(raw_sw[[g]]$statistic), raw_sw[[g]]$p.value))
  cat(sprintf("%s ln值: W=%.11f, P=%.11f\n", g, unname(log_sw[[g]]$statistic), log_sw[[g]]$p.value))
}

# 3. 三组 log ANOVA：手算分解与 aov 原生核对 -------------------------------
# SS是平方和：between为组间，within为组内；df是自由度。
# group_log_means[d$group]把每行对应的组均值放回原顺序，再求组内残差。
grand_log_mean <- mean(d$ln_value)
group_log_means <- tapply(d$ln_value, d$group, mean)
group_counts <- table(d$group)
SS_between <- sum(group_counts * (group_log_means - grand_log_mean)^2)
SS_within <- sum((d$ln_value - group_log_means[d$group])^2)
df_between <- length(group_log_means) - 1
df_within <- nrow(d) - length(group_log_means)
# MS是均方=平方和/自由度；MSE3是三组共同的组内误差均方。
MS_between <- SS_between / df_between
MSE3 <- SS_within / df_within
F_value <- MS_between / MSE3
# lower.tail=FALSE取F分布右尾概率，对应方差分析的P值。
F_p <- pf(F_value, df_between, df_within, lower.tail=FALSE)
cat(sprintf("log总均值=%.12f\nSS_between=%.12f df_between=%d MS_between=%.12f\n", grand_log_mean, SS_between, df_between, MS_between))
cat(sprintf("SS_within=%.12f df_within=%d MSE=%.12f\nF=%.12f 右尾P=%.12f\n", SS_within, df_within, MSE3, F_value, F_p))
# log(value) ~ group表示用组别解释log浓度；summary给出ANOVA表。
anova_fit <- aov(log(value) ~ group, data=d)
print(summary(anova_fit))
anova_table <- summary(anova_fit)[[1]]
# 以下stopifnot只核对两种算法是否一致；无报错即通过，不是显著性判断。
stopifnot(abs(anova_table["group", "F value"] - F_value) < 1e-12, abs(anova_table["group", "Pr(>F)"] - F_p) < 1e-12)

# 4. 反变换几何均数与预先指定A/B的等方差t区间 -------------------------------
# exp是log的反函数：exp(组log均值)为几何均数，仍用ng/mL表示。
geo <- exp(log_means)
print(data.frame(group=names(geo), geometric_mean=as.numeric(geo)))
la <- d$ln_value[d$group == "A"]
lb <- d$ln_value[d$group == "B"]
# paired=FALSE：两独立组；var.equal=TRUE：仅合并A、B的组内方差。
# conf.level=0.95：双侧95%区间；与R默认的Welch方法不同。
ab_t <- t.test(la, lb, paired=FALSE, var.equal=TRUE, conf.level=0.95)
ab_df <- unname(ab_t$parameter)
ab_log_difference <- mean(la) - mean(lb)
# conf.int是A−B的log均值差区间；对两个端点取exp得到A/B比值区间。
# 差值比较0，比值比较1；本例比值区间很宽且包含1。
ab_ci <- ab_t$conf.int
gmr <- exp(ab_log_difference)
gmr_ci <- exp(ab_ci)
cat(sprintf("A/B log差=%.7f, df=%d, t=%.7f, 双侧P=%.7f\n", ab_log_difference, ab_df, unname(ab_t$statistic), ab_t$p.value))
cat(sprintf("log差95%% CI=(%.6f, %.6f)\nA/B 几何均数比=%.6f, 95%% CI=(%.6f, %.6f)\n", ab_ci[1], ab_ci[2], gmr, gmr_ci[1], gmr_ci[2]))

# 5. Kruskal-Wallis：原值与ln值的原生核对 ------------------------------------
# value ~ group按组做整体秩检验；同一数据取ln后排序不变。
raw_kw <- kruskal.test(value ~ group, data=d)
log_kw <- kruskal.test(ln_value ~ group, data=d)
cat(sprintf("原值KW：H=%.10f, 卡方渐近P=%.10f\n", unname(raw_kw$statistic), raw_kw$p.value))
cat(sprintf("ln值KW：H=%.10f, 卡方渐近P=%.10f\n", unname(log_kw$statistic), log_kw$p.value))
cat("Kruskal-Wallis零假设是各组同分布；只有形状与离散程度相同时才解释为位置/中位数差异。\n")

# 6. 单位变式：×1000后重算log ANOVA、GMR、CI和Shapiro ----------------------
# 先复制d，不覆盖原数据。1000 ng/mL与1,000,000 pg/mL代表相同浓度。
# 先猜测：均数差应乘1000；log差、F、几何均数比和区间应怎样变化？
d1000 <- d
d1000$value <- d1000$value * 1000
d1000$ln_value <- log(d1000$value)
scaled_log_means <- tapply(d1000$ln_value, d1000$group, mean)
scaled_group_counts <- table(d1000$group)
scaled_grand_mean <- mean(d1000$ln_value)
scaled_SS_between <- sum(scaled_group_counts * (scaled_log_means-scaled_grand_mean)^2)
scaled_SS_within <- sum((d1000$ln_value-scaled_log_means[d1000$group])^2)
scaled_F <- (scaled_SS_between/df_between)/(scaled_SS_within/df_within)
scaled_F_p <- pf(scaled_F, df_between, df_within, lower.tail=FALSE)
scaled_ab_difference <- scaled_log_means["A"] - scaled_log_means["B"]
scaled_ab_t <- t.test(d1000$ln_value[d1000$group=="A"], d1000$ln_value[d1000$group=="B"], paired=FALSE, var.equal=TRUE)
scaled_ci <- scaled_ab_t$conf.int
scaled_raw_diff <- mean(d1000$value[d1000$group=="A"])-mean(d1000$value[d1000$group=="B"])
cat(sprintf("换单位后A-B均数差=%.6f pg/mL\n", scaled_raw_diff))
scaled_gmr <- exp(scaled_ab_difference)
scaled_gmr_ci <- exp(scaled_ci)
scaled_raw_kw <- kruskal.test(value ~ group, data=d1000)
scaled_log_kw <- kruskal.test(ln_value ~ group, data=d1000)
cat(sprintf("×1000后log ANOVA F=%.12f P=%.12f\n×1000后GMR=%.6f CI=(%.6f, %.6f)\n", scaled_F, scaled_F_p, scaled_gmr, scaled_gmr_ci[1], scaled_gmr_ci[2]))
cat(sprintf("×1000后KW原值H=%.10f P=%.10f；ln值H=%.10f P=%.10f\n", unname(scaled_raw_kw$statistic), scaled_raw_kw$p.value, unname(scaled_log_kw$statistic), scaled_log_kw$p.value))
# 最后用stopifnot自动核对关系；比较中保留微小的浮点计算容差。
for (g in c("A", "B", "C")) {
  scaled_raw_test <- shapiro.test(d1000$value[d1000$group == g])
  scaled_log_test <- shapiro.test(d1000$ln_value[d1000$group == g])
  stopifnot(abs(scaled_raw_test$p.value-raw_sw[[g]]$p.value)<1e-10, abs(scaled_log_test$p.value-log_sw[[g]]$p.value)<1e-10)
  stopifnot(abs(unname(scaled_raw_test$statistic)-unname(raw_sw[[g]]$statistic))<1e-10, abs(unname(scaled_log_test$statistic)-unname(log_sw[[g]]$statistic))<1e-10)
  cat(sprintf("×1000后%s原值SW P=%.11f；ln值SW P=%.11f\n", g, scaled_raw_test$p.value, scaled_log_test$p.value))
}
stopifnot(abs(scaled_raw_diff-1000*raw_diff)<1e-10, abs(scaled_raw_kw$p.value-raw_kw$p.value)<1e-10, abs(scaled_log_kw$p.value-log_kw$p.value)<1e-10)
stopifnot(abs(scaled_F-F_value)<1e-12, abs(scaled_F_p-F_p)<1e-12, max(abs(scaled_ci-ab_ci))<1e-12, abs(scaled_gmr-gmr)<1e-12, max(abs(scaled_gmr_ci-gmr_ci))<1e-12)
cat("单位练习通过：原尺度差换单位；log ANOVA、GMR/CI与SW结论不变。\n")
