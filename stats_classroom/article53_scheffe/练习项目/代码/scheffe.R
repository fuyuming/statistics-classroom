# 统计课堂53：Scheffé两两比较（UTF-8）。
# 目标：从原始读数得到B-A、C-A、B-C的普通t与Scheffé区间。
# 第6节对照Tukey–Kramer；第7节计算B、C均数平均相对A的Scheffé线性对比。
# 数据是本篇假设教学数据（单位N）；依赖R基础stats；结果只打印控制台。
# RStudio按##小节Ctrl/Cmd+Enter，或Source全文；可从项目根目录或代码目录运行。

## 1. 读取数据与组均数
# 相对路径先试项目根目录，再试代码目录的上一级；file.exists返回每个路径是否存在。
csv_candidates <- c("data.csv", file.path("..", "data.csv"))
existing <- file.exists(csv_candidates)
# [existing]保留存在的文件，[1]取其中第一个。
csv_path <- csv_candidates[existing][1]
if (length(csv_path) == 0 || is.na(csv_path)) {
  stop("找不到data.csv，请从项目根目录或代码目录运行。")
}
# read.csv返回数据框，stringsAsFactors=FALSE先把组名保留为文字。
dat <- read.csv(csv_path, stringsAsFactors = FALSE)
required <- c("id", "group", "force_N")
has_required <- all(required %in% names(dat))
if (!has_required) stop("缺少id、group或force_N字段。")
if (anyNA(dat)) stop("数据含缺失值。")
# factor把组别设为分类变量，并固定A、B、C的排列。
dat$group <- factor(dat$group, levels = c("A", "B", "C"))
if (anyNA(dat$group)) stop("group必须只包含A、B、C。")
print(head(dat))
# tapply按group分组，对force_N调用mean，返回按组命名的均数向量。
means <- tapply(dat$force_N, dat$group, mean)
# table统计每组的试件数；三组必须都有读数。
ns <- table(dat$group)
if (any(ns == 0)) stop("A、B、C三组都必须有数据。")
summary <- data.frame(group = names(means), mean_N = as.numeric(means),
                      n = as.numeric(ns))
print(summary)

## 2. 用aov和残差得到共同误差MSE
# SSE是误差平方和（组内平方和），MSE是均方误差（误差均方）；MSE=SSE/nu。
# aov按工艺拟合组均数；force_N是响应，group是分组变量。
fit <- aov(force_N ~ group, data = dat)
resid_values <- residuals(fit) # residuals返回每行读数减所属组均数
k <- nlevels(dat$group)
N <- nrow(dat)
nu <- N - k # 每组估计一个均数，留下N-k个误差自由度
# ^2逐个平方，sum相加；SSE单位N²，MSE仍为N²。
SSE <- sum(resid_values^2)
MSE <- SSE / nu
cat("SSE=", SSE, " nu=", nu, " MSE=", MSE, "\n", sep = "")

## 3. 三个两两比较：直接相减并计算普通t
alpha <- 0.05 # 练习可改为0.01；它改变阈值和区间，不改变调整P的数值
if (alpha <= 0 || alpha >= 1) stop("alpha必须在0和1之间。")
# 每行列出一对待比较组，first减second；contrast是这行的显示名称。
comparisons <- data.frame(first = c("B", "C", "B"),
                          second = c("A", "A", "C"),
                          contrast = c("B-A", "C-A", "B-C"),
                          stringsAsFactors = FALSE)
t_crit <- qt(1 - alpha / 2, df = nu) # qt输入左侧概率和df；.975对应双侧5%
# list预留三份结果；seq_len生成行下标，rows[[i]]存第i份结果。
rows <- vector("list", nrow(comparisons))
for (i in seq_len(nrow(comparisons))) {
  first <- comparisons$first[i] # [i]取第i行的组名
  second <- comparisons$second[i]
  estimate <- unname(means[first] - means[second]) # 按组名取均数后直接相减
  se <- unname(sqrt(MSE * (1 / ns[first] + 1 / ns[second])))
  # unname去掉取值时携带的组名；后面为结果列统一命名。
  t_value <- estimate / se
  # pt返回左尾累计概率；对称t分布取较小一侧，再乘2得到双侧P。
  p_t <- 2 * pt(-abs(t_value), df = nu)
  t_low <- estimate - t_crit * se
  t_high <- estimate + t_crit * se
  rows[[i]] <- c(estimate_N = estimate, SE_N = se, t = t_value,
                 p_t = p_t, t_low = t_low, t_high = t_high)
}

# rbind把每一份结果排成一行；do.call把list逐项交给rbind，最后转成数据框。
result <- as.data.frame(do.call(rbind, rows), check.names = FALSE)
rownames(result) <- comparisons$contrast

## 4. Scheffé：k是模型组数，F右尾给整族调整P
# qf返回F分位点；df1是组间自由度k-1，df2是误差自由度nu。
# 第一个参数是左侧累计概率；alpha=.05时为.95，右尾留.05。
f_crit <- qf(1 - alpha, df1 = k - 1, df2 = nu)
S <- sqrt((k - 1) * f_crit)
result$F_scheffe <- (result$t^2) / (k - 1)
result$p_scheffe <- pf(result$F_scheffe, df1 = k - 1, df2 = nu,
                       lower.tail = FALSE) # lower.tail=FALSE取右尾
result$scheffe_low <- result$estimate_N - S * result$SE_N
result$scheffe_high <- result$estimate_N + S * result$SE_N
# ifelse对每一行的P与alpha比较，依次返回“拒绝”或“不拒绝”。
result$ordinary_decision <- ifelse(result$p_t < alpha, "拒绝", "不拒绝")
result$scheffe_decision <- ifelse(result$p_scheffe < alpha, "拒绝", "不拒绝")
result$decision <- paste0("普通t:", result$ordinary_decision,
                          "; Scheffé:", result$scheffe_decision)
output_columns <- c("estimate_N", "SE_N", "t", "F_scheffe", "p_t", "t_low",
                    "t_high", "p_scheffe", "scheffe_low", "scheffe_high",
                    "ordinary_decision", "scheffe_decision", "decision")
# [, output_columns]保留所有行，并按给定顺序排列结果列。
result <- result[, output_columns]
confidence <- 100 * (1 - alpha)
cat("alpha=", alpha, " S=", S, "（Scheffé置信水平=", confidence, "%）\n",
    sep = "")
print(result)

## 5. 动态结论：H0是该两组总体均数相等
for (i in seq_len(nrow(result))) {
  contrast_name <- rownames(result)[i]
  cat(contrast_name, "：H0为两组总体均数相等；", result$decision[i],
      "。\n", sep = "")
}
cat("在模型前提且对应两组总体均数相等的H0下，单项t^2精确对应F(1,nu)。\n")
cat("F_scheffe=t^2/(k-1)用于调整P，不把它声称为F(k-1,nu)。\n")

## 6. Tukey–Kramer：将同一对均数差换到q尺度
# p_scheffe与p_tukey已各自包含多重比较调整，直接与alpha比较，无需再次调整。
# q的分母为SE/sqrt(2)，所以q=sqrt(2)*abs(t)。这里保留整组k和nu。
q_value <- sqrt(2) * abs(result$t)
qden <- result$SE_N / sqrt(2)
# qtukey输入左侧累计概率、组数nmeans和误差自由度df，返回共同q临界值。
qcrit <- qtukey(1 - alpha, nmeans = k, df = nu)
# ptukey的lower.tail=FALSE返回q参考分布右尾，用来校准整族调整P。
p_tukey <- ptukey(q_value, nmeans = k, df = nu, lower.tail = FALSE)
tukey_low <- result$estimate_N - qcrit * qden
tukey_high <- result$estimate_N + qcrit * qden
qcrit_scheffe <- sqrt(2) * S
result$q <- q_value
result$qcrit <- qcrit
result$p_tukey <- p_tukey
result$tukey_low <- tukey_low
result$tukey_high <- tukey_high
result$qcrit_scheffe <- qcrit_scheffe
result$tukey_decision <- ifelse(result$p_tukey < alpha, "拒绝", "不拒绝")
# 同一个q分别与两套门槛比较；Scheffé的判断应与前面F校准的判断相同。
result$scheffe_q_decision <- ifelse(result$q > result$qcrit_scheffe,
                                    "拒绝", "不拒绝")
cat("qcrit=", qcrit, " qcrit_scheffe=", qcrit_scheffe, "\n", sep = "")
cat("同一q对应的两套门槛和判断（每行H0仍为对应两组总体均数相等）：\n")
print(result[, c("q", "qcrit", "qcrit_scheffe", "tukey_decision",
                 "scheffe_q_decision")])
cat("两种方法各自的调整P和同时区间：\n")
print(result[, c("p_tukey", "tukey_low", "tukey_high", "p_scheffe",
                 "scheffe_low", "scheffe_high")])
cat("Tukey–Kramer按q参考分布校准P；Scheffé改写到q尺度后仍按F界限校准P。\n")

## 7. 多组线性对比：B、C两个均数的平均减A
# 仍用同一模型的MSE、k、nu和S；各组均数按问题给出的权重相加。
# 先对两个工艺均数各取一半；n不同不会改变这两个均数的目标权重。
avg_estimate <- unname((means["B"] + means["C"]) / 2 - means["A"])
# 三组独立：均数方差MSE/n乘权重平方后相加；A的(-1)^2=1。
avg_variance <- MSE * (1 / ns["A"] + 0.5^2 / ns["B"] + 0.5^2 / ns["C"])
avg_se <- unname(sqrt(avg_variance))
avg_t <- avg_estimate / avg_se
avg_F <- avg_t^2 / (k - 1)
avg_p <- pf(avg_F, df1 = k - 1, df2 = nu, lower.tail = FALSE)
# 用独立的avg_result保留结果；前面三对比较的result不改变。
avg_result <- data.frame(estimate_N = avg_estimate, SE_N = avg_se,
                         t = avg_t, F_scheffe = avg_F, p_scheffe = avg_p,
                         scheffe_low = avg_estimate - S * avg_se,
                         scheffe_high = avg_estimate + S * avg_se)
cat("B、C均数平均-A：H0为这个加权总体均数差等于0。\n")
print(avg_result)
avg_decision <- ifelse(avg_p < alpha, "拒绝", "不拒绝")
cat("按当前alpha的Scheffé判断：", avg_decision, "。\n", sep = "")
