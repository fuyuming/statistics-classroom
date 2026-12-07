# 统计课堂55：球形性与 Greenhouse–Geisser 校正（UTF-8）
# 来源：颜艳、王彤《医学统计学》第5版例8-9；原题采用Friedman检验。
# 本练习借用同一张8人×4声音条件表，演示重复测量方差分析、球形性与GG。
# 打开统计课堂55.Rproj后，从第1节依次运行；仅打印结果，不写文件。

# ---- 1. 读取原始数据：每行是同一受试者的四个声音条件 ----
data_path <- file.path("数据", "四种声音条件反应率.csv")
dat <- read.csv(data_path, fileEncoding = "UTF-8", stringsAsFactors = FALSE)
conds <- c("A", "B", "C", "D")
print(dat)
if (!identical(names(dat), c("subject", conds))) {
  stop("数据必须包含subject、A、B、C、D")
}
if (anyNA(dat)) {
  stop("数据不能有缺失值")
}
y <- as.matrix(dat[, conds])
n <- nrow(y)
k <- ncol(y)
d <- k - 1
alpha <- 0.05
tol <- 1e-10
cat(sprintf("字段：%s\n", paste(names(dat), collapse = ", ")))
cat(sprintf("n=%d人；k=%d条件；普通效应df=(%d,%d)\n", n, k, d, d * (n - 1)))

# ---- 2. 条件均数、个人均数、平方和与原生aov/rstatix核对 ----
# colMeans按列求四个条件均数；rowMeans按行求每个受试者均数。
condition_mean <- colMeans(y)
subject_mean <- rowMeans(y)
grand_mean <- mean(y)
cat("条件均数：\n")
print(setNames(condition_mean, conds))
cat("前3名个人均数：\n")
print(head(subject_mean, 3))

# 总平方和分解为条件、受试者和误差三部分。
ss_total <- sum((y - grand_mean)^2)
ss_condition <- n * sum((condition_mean - grand_mean)^2)
ss_subject <- k * sum((subject_mean - grand_mean)^2)
ss_error <- ss_total - ss_condition - ss_subject
df_condition <- d
df_error <- d * (n - 1)
F <- (ss_condition / df_condition) / (ss_error / df_error)
# lower.tail=FALSE计算F分布中大于本次F的右尾概率。
P <- pf(F, df_condition, df_error, lower.tail = FALSE)
# 与正文表2对应：每行列出一个来源的SS、df、MS。
ss_table <- data.frame(
  source = c("声音条件", "受试者", "剩余误差"),
  SS = c(ss_condition, ss_subject, ss_error),
  df = c(df_condition, n - 1, df_error),
  MS = c(ss_condition / df_condition, ss_subject / (n - 1), ss_error / df_error)
)
print(ss_table, row.names = FALSE)
cat(sprintf("SS_total=%.10f；SS_condition=%.10f；SS_subject=%.10f；SS_error=%.10f\n", ss_total, ss_condition, ss_subject, ss_error))
cat(sprintf("手算F=%.10f；P=%.10g\n", F, P))

# rep(each=k)让每名受试者连续出现四次；as.vector(t(y))按同样顺序展开响应值。
long <- data.frame(
  subject = factor(rep(dat$subject, each = k)),
  condition = factor(rep(conds, n), levels = conds),
  response = as.vector(t(y))
)
# Error(subject/condition)把condition放在受试者内层，保留同一受试者的配对结构。
fit <- aov(response ~ condition + Error(subject / condition), long)
fit_table <- summary(fit)[["Error: subject:condition"]][[1]]
cat(sprintf("aov F=%.10f；P=%.10g\n", fit_table$`F value`[1], fit_table$`Pr(>F)`[1]))
stopifnot(abs(F - fit_table$`F value`[1]) < tol)
stopifnot(abs(P - fit_table$`Pr(>F)`[1]) < tol)

# rstatix用于核对正文同口径的GG字段；须先按README安装。
if (!requireNamespace("rstatix", quietly = TRUE)) {
  stop("请先运行 install.packages('rstatix')")
}
# get_anova_table返回报表，DFn/DFd是分子/分母自由度，F和p是整体结果。
rf <- rstatix::anova_test(
  data = long,
  dv = response,
  wid = subject,
  within = condition
)
gg_table <- rstatix::get_anova_table(rf, correction = "GG")
cat("rstatix GG核对字段（DFn、DFd、F、p、p<.05）：\n")
print(as.data.frame(gg_table)[, c("DFn", "DFd", "F", "p", "p<.05")])

# ---- 3. 六对同人差值与协方差：球形性比较差值方差 ----
cat("各条件样本方差（var默认分母n-1）：\n")
print(setNames(apply(y, 2, var), conds))
cat("六对同人差值样本方差：\n")
# i<j按A-B、A-C、A-D、B-C、B-D、C-D的列索引顺序逐对比较。
for (i in 1:(k - 1)) {
  for (j in (i + 1):k) {
    difference <- y[, j] - y[, i]
    cat(sprintf("  %s-%s（列%d-列%d）：var=%.10f\n", conds[j], conds[i], j, i, var(difference)))
  }
}
cat(sprintf("cov(A,B)（样本协方差，分母n-1）=%.10f\n", cov(y[, 1], y[, 2])))

# ---- 4. 去个人均值，得到V与GG epsilon ----
# sweep(..., 1, subject_mean, "-")沿第1维逐行减去个人均数。
z <- sweep(y, 1, subject_mean, "-")
# cov使用样本协方差，分母为n-1；行和为0会产生一个接近0的特征值。
V <- cov(z)
trace_V <- sum(diag(V))
sum_V2 <- sum(V^2)
epsilon_GG <- trace_V^2 / (d * sum_V2)
df1_GG <- epsilon_GG * df_condition
df2_GG <- epsilon_GG * df_error
P_GG <- pf(F, df1_GG, df2_GG, lower.tail = FALSE)
cat("z前3行：\n")
print(z[1:min(3, n), , drop = FALSE])
cat("V=cov(z)：\n")
print(round(V, 10))
cat(sprintf("trace(V)=%.12f；sum(V^2)=%.12f\n", trace_V, sum_V2))
cat(sprintf("epsilon_GG=%.10f；GG df=(%.10f,%.10f)；P_GG=%.10g\n", epsilon_GG, df1_GG, df2_GG, P_GG))

# ---- 5. 两个df同乘epsilon；Mauchly一阶/二阶口径 ----
# eigen返回方向方差；排列先后不影响后面的合计。
# 阈值只用于排除理论上的零特征值，不是检验水准alpha。
eigenvalues <- eigen(V, symmetric = TRUE, only.values = TRUE)$values
positive <- eigenvalues[eigenvalues > 1e-10]
W <- prod(positive) / mean(positive)^d
rho <- 1 - (2 * d^2 + d + 2) / (6 * d * (n - 1))
chi <- -(n - 1) * rho * log(W)
df_mauchly <- d * (d + 1) / 2 - 1
P_mauchly_1 <- pchisq(chi, df_mauchly, lower.tail = FALSE)
cat(sprintf("Mauchly W=%.10f；chi²=%.10f；df=%d\n", W, chi, df_mauchly))

# 二阶项是R stats::mauchly.test的近似修正；封装在辅助函数，主流程保留字段。
mauchly_second_order <- function(P_first, chi_value, df_value, d_value, k_value, n_value, rho_value) {
  w2_value <- (d_value + 2) * (d_value - 1) * (d_value - 2) *
    (2 * d_value^3 + 6 * d_value^2 + 3 * k_value + 2) /
    (288 * ((n_value - 1) * d_value * rho_value)^2)
  P_first + w2_value * (pchisq(chi_value, df_value + 4, lower.tail = FALSE) - P_first)
}
P_mauchly_2 <- mauchly_second_order(P_mauchly_1, chi, df_mauchly, d, k, n, rho)
cat(sprintf("一阶近似P（MATLAB口径）=%.10g；二阶近似P（R口径）=%.10g\n", P_mauchly_1, P_mauchly_2))
cat("两种P是同一检验的不同近似，不应强行要求数值相同。\n")
mauchly_native <- rf$`Mauchly's Test for Sphericity`
cat("rstatix Mauchly字段（W与P，供二阶近似核对）：\n")
print(mauchly_native)
cat("rstatix已按同一long表完成GG字段核对；上面的aov F为未校正F。\n")

# ---- 6. 方向方差：特征值与有效自由度nu ----
nu <- sum(positive)^2 / sum(positive^2)
cat("三个正特征值（方向方差；已排除近零特征值）：\n")
print(positive)
cat(sprintf("nu=(sum(lambda))^2/sum(lambda^2)=%.10f；3*epsilon_GG=%.10f；一致=%s\n", nu, d * epsilon_GG, abs(nu - d * epsilon_GG) < tol))

# ---- 7. 只反转D列，均值/方差不变但配对结构改变 ----
reverse <- y
reverse[, 4] <- rev(y[, 4])

# 比较同一条件对在反转前后的样本方差；两次都在受试者内作差。
cat("六对差值方差（原表 -> 反转D）：\n")
for (i in 1:(k - 1)) {
  for (j in (i + 1):k) {
    before_diff <- y[, j] - y[, i]
    after_diff <- reverse[, j] - reverse[, i]
    cat(sprintf("  %s-%s: %.10f -> %.10f\n", conds[j], conds[i], var(before_diff), var(after_diff)))
  }
}

reverse_subject_mean <- rowMeans(reverse)
reverse_condition_mean <- colMeans(reverse)
reverse_grand_mean <- mean(reverse)
reverse_ss_condition <- n * sum((reverse_condition_mean - reverse_grand_mean)^2)
reverse_ss_subject <- k * sum((reverse_subject_mean - reverse_grand_mean)^2)
reverse_ss_error <- sum((reverse - reverse_grand_mean)^2) - reverse_ss_condition - reverse_ss_subject
reverse_F <- (reverse_ss_condition / d) / (reverse_ss_error / df_error)
reverse_z <- sweep(reverse, 1, reverse_subject_mean, "-")
reverse_V <- cov(reverse_z)
reverse_epsilon <- sum(diag(reverse_V))^2 / (d * sum(reverse_V^2))
reverse_P_GG <- pf(reverse_F, reverse_epsilon * d, reverse_epsilon * df_error, lower.tail = FALSE)
same_margins <- isTRUE(all.equal(condition_mean, reverse_condition_mean)) &&
  isTRUE(all.equal(apply(y, 2, var), apply(reverse, 2, var)))
cat(sprintf("原表与反转D列的均数/样本方差一致：%s\n", same_margins))
cat(sprintf("reverse_D：F=%.10f；epsilon_GG=%.10f；GG df=(%.10f,%.10f)；P_GG=%.10g\n", reverse_F, reverse_epsilon, reverse_epsilon * d, reverse_epsilon * df_error, reverse_P_GG))
cat(sprintf("alpha=%.2f时原表拒绝均值相等=%s；reverse_D拒绝均值相等=%s\n", alpha, P_GG < alpha, reverse_P_GG < alpha))

if (P_GG < alpha) {
  cat("原表GG整体检验：在指定alpha下拒绝四个总体均数相等的原假设。\n")
} else {
  cat("原表GG整体检验：在指定alpha下尚无充分证据拒绝四个总体均数相等。\n")
}
cat("整体检验考察四个均数是否全相同；具体条件对需要另作配对比较。\n")
