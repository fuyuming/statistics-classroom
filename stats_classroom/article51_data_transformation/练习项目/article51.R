# 统计课堂51：数据变换、log ANOVA与秩检验（RStudio按节运行；UTF-8）

# 1. 读取数据与原值描述 -----------------------------------------------------
args <- commandArgs(trailingOnly=FALSE)
file_arg <- grep("^--file=", args, value=TRUE)
project_dir <- if (interactive()) getwd() else if (length(file_arg)) dirname(normalizePath(sub("^--file=", "", file_arg[1]))) else getwd()
csv_path <- file.path(project_dir, "数据.csv")
if (!file.exists(csv_path)) csv_path <- "数据.csv"
d <- read.csv(csv_path, stringsAsFactors=FALSE)
print(names(d)); print(head(d))
stopifnot(setequal(unique(d$group), c("A", "B", "C")))
stopifnot(all(!is.na(d$value)), all(is.finite(d$value)), all(d$value > 0))
stopifnot(all(table(d$group) >= 3), all(table(d$group) <= 5000))
raw_means <- tapply(d$value, d$group, mean)
raw_variance <- tapply(d$value, d$group, var)
print(data.frame(group=names(raw_means), n=as.numeric(table(d$group)), mean=as.numeric(raw_means), variance=as.numeric(raw_variance)))
raw_diff <- raw_means["A"] - raw_means["B"]
cat(sprintf("原尺度 A-B 均数差=%.6f ng/mL\n", raw_diff))

# 2. 原值/ln值 Shapiro-Wilk 与 log 方差 --------------------------------------
d$ln_value <- log(d$value)
log_means <- tapply(d$ln_value, d$group, mean)
log_variance <- tapply(d$ln_value, d$group, var)
print(data.frame(group=names(log_means), log_mean=as.numeric(log_means), log_variance=as.numeric(log_variance)))
cat("Shapiro-Wilk：P>.05只表示未拒绝正态性零假设；n=5检出力有限，不证明总体正态，也不按P值自动选变换。\n")
raw_sw <- list(); log_sw <- list()
for (g in c("A", "B", "C")) {
  raw_x <- d$value[d$group == g]; log_x <- d$ln_value[d$group == g]
  raw_sw[[g]] <- shapiro.test(raw_x); log_sw[[g]] <- shapiro.test(log_x)
  cat(sprintf("%s 原值: W=%.11f, P=%.11f\n", g, unname(raw_sw[[g]]$statistic), raw_sw[[g]]$p.value))
  cat(sprintf("%s ln值: W=%.11f, P=%.11f\n", g, unname(log_sw[[g]]$statistic), log_sw[[g]]$p.value))
}

# 3. 三组 log ANOVA：手算分解与 aov 原生核对 -------------------------------
grand_log_mean <- mean(d$ln_value)
group_log_means <- tapply(d$ln_value, d$group, mean)
group_counts <- table(d$group)
SS_between <- sum(group_counts * (group_log_means - grand_log_mean)^2)
SS_within <- sum((d$ln_value - group_log_means[d$group])^2)
df_between <- length(group_log_means) - 1; df_within <- nrow(d) - length(group_log_means)
MS_between <- SS_between / df_between; MSE3 <- SS_within / df_within
F_value <- MS_between / MSE3; F_p <- pf(F_value, df_between, df_within, lower.tail=FALSE)
cat(sprintf("log总均值=%.12f\nSS_between=%.12f df_between=%d MS_between=%.12f\n", grand_log_mean, SS_between, df_between, MS_between))
cat(sprintf("SS_within=%.12f df_within=%d MSE=%.12f\nF=%.12f 右尾P=%.12f\n", SS_within, df_within, MSE3, F_value, F_p))
anova_fit <- aov(log(value) ~ group, data=d); print(summary(anova_fit))
anova_table <- summary(anova_fit)[[1]]
stopifnot(abs(anova_table["group", "F value"] - F_value) < 1e-12, abs(anova_table["group", "Pr(>F)"] - F_p) < 1e-12)

# 4. 反变换几何均数与预先指定A/B的等方差t区间 -------------------------------
geo <- exp(log_means); print(data.frame(group=names(geo), geometric_mean=as.numeric(geo)))
la <- d$ln_value[d$group == "A"]; lb <- d$ln_value[d$group == "B"]
ab_t <- t.test(la, lb, paired=FALSE, var.equal=TRUE, conf.level=0.95)
ab_df <- unname(ab_t$parameter); ab_log_difference <- mean(la) - mean(lb)
ab_ci <- ab_t$conf.int; gmr <- exp(ab_log_difference); gmr_ci <- exp(ab_ci)
cat(sprintf("A/B log差=%.7f, df=%d, t=%.7f, 双侧P=%.7f\n", ab_log_difference, ab_df, unname(ab_t$statistic), ab_t$p.value))
cat(sprintf("log差95%% CI=(%.6f, %.6f)\nA/B 几何均数比=%.6f, 95%% CI=(%.6f, %.6f)\n", ab_ci[1], ab_ci[2], gmr, gmr_ci[1], gmr_ci[2]))

# 5. Kruskal-Wallis：原值与ln值的原生核对 ------------------------------------
raw_kw <- kruskal.test(value ~ group, data=d); log_kw <- kruskal.test(ln_value ~ group, data=d)
cat(sprintf("原值KW：H=%.10f, 卡方渐近P=%.10f\n", unname(raw_kw$statistic), raw_kw$p.value))
cat(sprintf("ln值KW：H=%.10f, 卡方渐近P=%.10f\n", unname(log_kw$statistic), log_kw$p.value))
cat("Kruskal-Wallis零假设是各组同分布；只有形状与离散程度相同时才解释为位置/中位数差异。\n")

# 6. 单位变式：×1000后重算log ANOVA、GMR、CI和Shapiro ----------------------
d1000 <- d; d1000$value <- d1000$value * 1000; d1000$ln_value <- log(d1000$value)
scaled_log_means <- tapply(d1000$ln_value, d1000$group, mean); scaled_group_counts <- table(d1000$group)
scaled_grand_mean <- mean(d1000$ln_value)
scaled_SS_between <- sum(scaled_group_counts * (scaled_log_means-scaled_grand_mean)^2)
scaled_SS_within <- sum((d1000$ln_value-scaled_log_means[d1000$group])^2)
scaled_F <- (scaled_SS_between/df_between)/(scaled_SS_within/df_within); scaled_F_p <- pf(scaled_F, df_between, df_within, lower.tail=FALSE)
scaled_ab_difference <- scaled_log_means["A"] - scaled_log_means["B"]
scaled_ab_t <- t.test(d1000$ln_value[d1000$group=="A"], d1000$ln_value[d1000$group=="B"], paired=FALSE, var.equal=TRUE)
scaled_ci <- scaled_ab_t$conf.int
scaled_raw_diff <- mean(d1000$value[d1000$group=="A"])-mean(d1000$value[d1000$group=="B"])
cat(sprintf("换单位后A-B均数差=%.6f pg/mL\n", scaled_raw_diff))
scaled_gmr <- exp(scaled_ab_difference); scaled_gmr_ci <- exp(scaled_ci)
scaled_raw_kw <- kruskal.test(value ~ group, data=d1000); scaled_log_kw <- kruskal.test(ln_value ~ group, data=d1000)
cat(sprintf("×1000后log ANOVA F=%.12f P=%.12f\n×1000后GMR=%.6f CI=(%.6f, %.6f)\n", scaled_F, scaled_F_p, scaled_gmr, scaled_gmr_ci[1], scaled_gmr_ci[2]))
cat(sprintf("×1000后KW原值H=%.10f P=%.10f；ln值H=%.10f P=%.10f\n", unname(scaled_raw_kw$statistic), scaled_raw_kw$p.value, unname(scaled_log_kw$statistic), scaled_log_kw$p.value))
for (g in c("A", "B", "C")) {
  scaled_raw_test <- shapiro.test(d1000$value[d1000$group == g]); scaled_log_test <- shapiro.test(d1000$ln_value[d1000$group == g])
  stopifnot(abs(scaled_raw_test$p.value-raw_sw[[g]]$p.value)<1e-10, abs(scaled_log_test$p.value-log_sw[[g]]$p.value)<1e-10)
  stopifnot(abs(unname(scaled_raw_test$statistic)-unname(raw_sw[[g]]$statistic))<1e-10, abs(unname(scaled_log_test$statistic)-unname(log_sw[[g]]$statistic))<1e-10)
  cat(sprintf("×1000后%s原值SW P=%.11f；ln值SW P=%.11f\n", g, scaled_raw_test$p.value, scaled_log_test$p.value))
}
stopifnot(abs(scaled_raw_diff-1000*raw_diff)<1e-10, abs(scaled_raw_kw$p.value-raw_kw$p.value)<1e-10, abs(scaled_log_kw$p.value-log_kw$p.value)<1e-10)
stopifnot(abs(scaled_F-F_value)<1e-12, abs(scaled_F_p-F_p)<1e-12, max(abs(scaled_ci-ab_ci))<1e-12, abs(scaled_gmr-gmr)<1e-12, max(abs(scaled_gmr_ci-gmr_ci))<1e-12)
cat("单位练习通过：原尺度差换单位；log ANOVA、GMR/CI与SW结论不变。\n")
