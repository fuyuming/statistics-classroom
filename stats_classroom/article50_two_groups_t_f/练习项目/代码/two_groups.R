# 统计课堂50：只有两个组，单因素方差分析为什么会得到F＝t²？
# 从本项目data.csv读取教学数据；单位秒，B-A，双侧alpha=.05，95%CI。
# 打开Rproj后按各编号节顺序运行，也可Source全文件；仅使用R自带stats，不写文件。
# #开头是说明文字；print/cat将结果显示在控制台。按0—6节依次运行。
# 前0—4节复现主例，第5节定义辅助函数，第6节再做变式。
# 0. 读取共享数据与组标签
# ------------------------------------------------------------
paths <- c("data.csv", file.path("..", "data.csv"))
data_path <- paths[file.exists(paths)][1]
if (is.na(data_path)) stop("找不到 data.csv")
dat <- read.csv(data_path)
# dat是数据表；$取一列，seconds为稳定时间（秒），group为型号。
stopifnot(all(c("group", "seconds") %in% names(dat)))
stopifnot(setequal(unique(dat$group), c("A", "B")))
stopifnot(all(is.finite(dat$seconds)), all(table(dat$group) >= 2))
dat$group <- factor(dat$group, levels=c("A", "B"))
print(dat)

# 1. 主例描述统计，样本方差使用n-1
# ------------------------------------------------------------
label <- "主例"
# []中的条件筛出本组观测。length算人数，mean算均数，var使用n−1分母。
A <- dat$seconds[dat$group == "A"]
B <- dat$seconds[dat$group == "B"]
nA <- length(A)
nB <- length(B)
meanA <- mean(A)
meanB <- mean(B)
varA <- var(A)
varB <- var(B)  # R的样本方差分母为 n-1
stopifnot(varA > 0, varB > 0)
# delta对应正文的样本均数差d，默认B−A。
delta <- meanB - meanA
direction <- "B-A"
# 2. 共同方差：合并组内波动，再算差值标准误和独立的ANOVA F
# ------------------------------------------------------------
# 本节问题：总变异怎样拆分，F的分子、分母怎样得到？
# 两组各估计一个均数；(n−1)s²换回各组的组内平方和。
df_error <- nA + nB - 2
ss_within <- (nA-1)*varA + (nB-1)*varB
mse <- ss_within / df_error
# 总均数按人数加权；组间平方和比较各组均数与总均数。
grand <- (nA*meanA + nB*meanB)/(nA+nB)
ss_between <- nA*(meanA-grand)^2 + nB*(meanB-grand)^2
ss_total <- sum((dat$seconds-grand)^2)
print(data.frame(source=c("组间", "组内", "总计"), SS=c(ss_between, ss_within, ss_total), df=c(1, df_error, nA+nB-1)))
# 个体方差除以n成为均数方差；独立两组的均数差方差相加。
se_equal <- sqrt(mse*(1/nA+1/nB))
t_equal <- delta/se_equal
F_equal <- ss_between/mse
# pt默认左尾；用−abs(t)得到左侧尾概率，乘2合并对称的两尾。
p_t_equal <- 2*pt(-abs(t_equal), df_error)
p_F_equal <- pf(F_equal, 1, df_error, lower.tail=FALSE)  # lower.tail=FALSE直接求右尾，避免1减小概率的精度损失
# qt(.975)取左侧累计概率0.975的分位点；c(-1,1)同时给下限和上限。
ci_equal <- delta + c(-1,1)*qt(.975, df_error)*se_equal
# 3. Welch：每组均数用自己的方差，倒数作权重
# ------------------------------------------------------------
# 本节问题：每组各用自己的方差，差值的标准误和自由度怎样变化？
# component对应正文的v=s²/n，weight=1/v；sum把两组贡献相加。
component <- c(varA/nA, varB/nB)
weight <- 1/component
weighted_mean <- sum(weight*c(meanA,meanB))/sum(weight)
se_welch <- sqrt(sum(component))
# ^2对向量中每项平方；按各自n−1加权后求和，得到近似自由度。
df_numerator <- sum(component)^2
df_denominator <- sum(component^2/c(nA-1,nB-1))
df_welch <- df_numerator/df_denominator
t_welch <- delta/se_welch
F_welch <- sum(weight*(c(meanA,meanB)-weighted_mean)^2)
p_t_welch <- 2*pt(-abs(t_welch), df_welch)
p_F_welch <- pf(F_welch, 1, df_welch, lower.tail=FALSE)
ci_welch <- delta + c(-1,1)*qt(.975, df_welch)*se_welch
# 4. 查看主例和四份R原生完整输出
# ------------------------------------------------------------
# 读法：SE是均数差标准误；每套方法内F=t²，双侧t P与F右尾P相同。
# 区间及delta保留B−A方向；自由度不用取整。
# sprintf中的%.8f表示显示8位小数；分行写显示语句便于阅读，计算仍用未舍入值。
cat(sprintf("\n=== %s: %s（秒）===\n", label, direction))
cat(sprintf("nA=%d,nB=%d; A均值=%.8f,B均值=%.8f,差=%.8f\n",
            nA, nB, meanA, meanB, delta))
cat(sprintf(paste0("经典: SS组内=%.8f,MSE=%.8f,SS组间=%.8f,",
                   "SE=%.8f,t=%.8f,F=%.8f,df=%d,p_t=%.8f,p_F=%.8f,",
                   "95%%CI=(%.8f,%.8f)\n"),
            ss_within, mse, ss_between, se_equal, t_equal, F_equal,
            df_error, p_t_equal, p_F_equal, ci_equal[1], ci_equal[2]))
cat(sprintf(paste0("Welch: 权重=(%.8f,%.8f),加权均值=%.8f,",
                   "SE=%.8f,t=%.8f,F=%.8f,df=%.8f,p_t=%.8f,p_F=%.8f,",
                   "95%%CI=(%.8f,%.8f)\n"),
            weight[1], weight[2], weighted_mean, se_welch, t_welch,
            F_welch, df_welch, p_t_welch, p_F_welch, ci_welch[1], ci_welch[2]))
cat("\n--- R完整输出：共同方差 t.test ---\n")
native_equal <- t.test(B, A, var.equal=TRUE)
print(native_equal)
cat("\n--- R完整输出：经典 aov ---\n")
native_anova <- summary(aov(seconds ~ group, data=dat))[[1]]
print(native_anova)
cat("\n--- R完整输出：默认 Welch t.test（R默认 var.equal=FALSE）---\n")
native_welch <- t.test(B, A)
print(native_welch)
cat("\n--- R完整输出：Welch oneway.test ---\n")
native_welch_f <- oneway.test(seconds ~ group, data=dat)
print(native_welch_f)
# $statistic/$parameter/$p.value分别是统计量、自由度和P；[[1]]取ANOVA表。
# 以下只核对两种算法及F=t²关系，不与原题固定常数比较，也不是显著性判定。
stopifnot(isTRUE(all.equal(as.numeric(native_equal$statistic), t_equal, tolerance=1e-10)))
stopifnot(isTRUE(all.equal(as.numeric(native_anova["group", "F value"]), F_equal, tolerance=1e-10)))
stopifnot(isTRUE(all.equal(as.numeric(native_welch$statistic), t_welch, tolerance=1e-10)))
stopifnot(isTRUE(all.equal(as.numeric(native_welch$parameter), df_welch, tolerance=1e-10)))
stopifnot(isTRUE(all.equal(as.numeric(native_welch_f$statistic), F_welch, tolerance=1e-10)))
stopifnot(isTRUE(all.equal(c(F_equal,F_welch), c(t_equal^2,t_welch^2), tolerance=1e-10)))
stopifnot(isTRUE(all.equal(c(p_t_equal,p_t_welch), c(p_F_equal,p_F_welch), tolerance=1e-10)))
cat("手算、原生函数及两套F=t²核对一致。\n")

alpha <- 0.05
for (name in c("共同方差法", "Welch法")) {
  value <- if (name == "共同方差法") p_t_equal else p_t_welch
  decision <- if (value < alpha) "拒绝" else "未拒绝"
  cat(name, "P=", value, "；在α=", alpha, "下", decision, "两总体均数相等的原假设。\n")
}

# 5. 仅供变式复用的辅助函数；不覆盖主例中间量
# ------------------------------------------------------------
run_case <- function(dat, label, reverse=FALSE) {
  A <- dat$seconds[dat$group == "A"]
  B <- dat$seconds[dat$group == "B"]
  nA <- length(A)
  nB <- length(B)
  meanA <- mean(A)
  meanB <- mean(B)
  varA <- var(A)
  varB <- var(B)  # R的样本方差分母为 n-1
  first <- if (reverse) B else A
  second <- if (reverse) A else B
  delta <- mean(second) - mean(first)
  direction <- if (reverse) "A-B" else "B-A"
  df_error <- nA + nB - 2
  ss_within <- (nA-1)*varA + (nB-1)*varB
  mse <- ss_within / df_error
  grand <- (nA*meanA + nB*meanB)/(nA+nB)
  ss_between <- nA*(meanA-grand)^2 + nB*(meanB-grand)^2
  se_equal <- sqrt(mse*(1/nA+1/nB))
  t_equal <- delta/se_equal
  F_equal <- ss_between/mse
  p_t_equal <- 2*pt(-abs(t_equal), df_error)
  p_F_equal <- pf(F_equal, 1, df_error, lower.tail=FALSE)  # lower.tail=FALSE直接求右尾，避免1减小概率的精度损失
  ci_equal <- delta + c(-1,1)*qt(.975, df_error)*se_equal
  component <- c(varA/nA, varB/nB)
  weight <- 1/component
  weighted_mean <- sum(weight*c(meanA,meanB))/sum(weight)
  se_welch <- sqrt(sum(component))
  df_welch <- sum(component)^2/sum(component^2/c(nA-1,nB-1))
  t_welch <- delta/se_welch
  F_welch <- sum(weight*(c(meanA,meanB)-weighted_mean)^2)
  p_t_welch <- 2*pt(-abs(t_welch), df_welch)
  p_F_welch <- pf(F_welch, 1, df_welch, lower.tail=FALSE)
  ci_welch <- delta + c(-1,1)*qt(.975, df_welch)*se_welch
  # sprintf中的%.8f表示显示8位小数；分行写显示语句便于阅读，计算仍用未舍入值。
  cat(sprintf("\n=== %s: %s（秒）===\n", label, direction))
  cat(sprintf("nA=%d,nB=%d; A均值=%.8f,B均值=%.8f,差=%.8f\n",
              nA, nB, meanA, meanB, delta))
  cat(sprintf(paste0("经典: SS组内=%.8f,MSE=%.8f,SS组间=%.8f,",
                     "SE=%.8f,t=%.8f,F=%.8f,df=%d,p_t=%.8f,p_F=%.8f,",
                     "95%%CI=(%.8f,%.8f)\n"),
              ss_within, mse, ss_between, se_equal, t_equal, F_equal,
              df_error, p_t_equal, p_F_equal, ci_equal[1], ci_equal[2]))
  cat(sprintf(paste0("Welch: 权重=(%.8f,%.8f),加权均值=%.8f,",
                     "SE=%.8f,t=%.8f,F=%.8f,df=%.8f,p_t=%.8f,p_F=%.8f,",
                     "95%%CI=(%.8f,%.8f)\n"),
              weight[1], weight[2], weighted_mean, se_welch, t_welch,
              F_welch, df_welch, p_t_welch, p_F_welch, ci_welch[1], ci_welch[2]))
  cat("\n--- R完整输出：共同方差 t.test ---\n")
  native_equal <- t.test(second, first, var.equal=TRUE)
  print(native_equal)
  cat("\n--- R完整输出：经典 aov ---\n")
  native_anova <- summary(aov(seconds ~ group, data=dat))[[1]]
  print(native_anova)
  cat("\n--- R完整输出：默认 Welch t.test（R默认 var.equal=FALSE）---\n")
  native_welch <- t.test(second, first)
  print(native_welch)
  cat("\n--- R完整输出：Welch oneway.test ---\n")
  native_welch_f <- oneway.test(seconds ~ group, data=dat)
  print(native_welch_f)
  # $statistic/$parameter/$p.value分别是统计量、自由度和P；[[1]]取ANOVA表。
  # 以下只核对两种算法及F=t²关系，不与原题固定常数比较，也不是显著性判定。
  stopifnot(isTRUE(all.equal(as.numeric(native_equal$statistic), t_equal, tolerance=1e-10)))
  stopifnot(isTRUE(all.equal(as.numeric(native_anova["group", "F value"]), F_equal, tolerance=1e-10)))
  stopifnot(isTRUE(all.equal(as.numeric(native_welch$statistic), t_welch, tolerance=1e-10)))
  stopifnot(isTRUE(all.equal(as.numeric(native_welch$parameter), df_welch, tolerance=1e-10)))
  stopifnot(isTRUE(all.equal(as.numeric(native_welch_f$statistic), F_welch, tolerance=1e-10)))
  stopifnot(isTRUE(all.equal(c(F_equal,F_welch), c(t_equal^2,t_welch^2), tolerance=1e-10)))
  stopifnot(isTRUE(all.equal(c(p_t_equal,p_t_welch), c(p_F_equal,p_F_welch), tolerance=1e-10)))
  cat("手算、原生函数及两套F=t²核对一致。\n")

}

# 6. 变式：数据副本与反向作差
# ------------------------------------------------------------
# 运行前先预测：B均数与组内波动都可能改变，两个模型各自的F=t²仍应成立。
# 数据表赋值保留主例；修改只在variant中进行，不写回CSV。
variant <- dat
b_index <- which(variant$group == "B")
variant$seconds[b_index[length(b_index)]] <- 17
run_case(variant, "B最后一个观测改为17")
# 先预测：差值和t变号，区间端点变号并交换顺序；F、df及双侧P不变。
run_case(dat, "交换方向", reverse=TRUE)
