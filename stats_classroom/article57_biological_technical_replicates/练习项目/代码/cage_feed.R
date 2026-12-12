# 统计课堂57｜第14课实验设计 · 生物学重复与技术重复
# 问题：按笼随机分配两种饲料，各4笼，每笼6只。能否把每组24只都当作独立重复？
# 教学数据：逐只记录7天体重增量（g）。假设各笼独立，两组笼均值近似正态、等方差。
# 比较方向：添加剂组减普通组。双侧检验，α=0.05。第6节另设新实验的规划参数。
# 先打开cage_feed.Rproj，按节顺序运行。仅需基础R。
# UTF-8。结果显示在控制台，默认不保存文件。

# 1. 准备｜读入小鼠增重数据，确认实验单位（表1） ----
# CSV一行是一只小鼠，表1一行是一笼。按笼随机分配饲料。
data_dir <- if (dir.exists("数据")) "数据" else "../数据"
csv_path <- file.path(data_dir, "cage_feed.csv")
if (!file.exists(csv_path)) {
  # 从项目外用Rscript运行时，改从脚本所在路径查找数据。
  script_arg <- grep("^--file=", commandArgs(), value = TRUE)
  if (length(script_arg)) {
    script_file <- sub("^--file=", "", script_arg[1])
    csv_path <- file.path(dirname(script_file), "..", "数据", "cage_feed.csv")
  }
}
if (!file.exists(csv_path)) stop("请完整解压，打开练习项目中的cage_feed.Rproj再运行。")
data <- read.csv(csv_path, fileEncoding = "UTF-8", stringsAsFactors = FALSE)
if (anyNA(data)) stop("请核对CSV中的缺失值。本练习不自动删行或填补。")
print(head(data))
# 按饲料和笼号分组，每笼保留一个均值，对应表1最后一列。
cage_means <- aggregate(weight_gain_g ~ treatment + cage, data, mean)
print(cage_means)
control <- "普通饲料"
treated <- "添加剂饲料"
alpha <- 0.05

# 2. 手动计算｜按笼求均数差、标准误和置信区间（式1） ----
# a、b各含4个独立笼均值。式（1）用这两个向量的长度作分母。
a <- cage_means$weight_gain_g[cage_means$treatment == control]
b <- cage_means$weight_gain_g[cage_means$treatment == treated]
na <- length(a)
nb <- length(b)
difference <- mean(b) - mean(a)
# var使用n−1分母；两组样本方差用自由度加权合并。
var_a <- var(a)
var_b <- var(b)
df <- na + nb - 2
pooled_variance <- ((na - 1) * var_a + (nb - 1) * var_b) / df
se <- sqrt(pooled_variance * (1 / na + 1 / nb))
t_value <- difference / se
# pt给t分布左尾；对称性使负绝对值处的左尾乘2等于双侧P。
p_value <- 2 * pt(-abs(t_value), df)
# qt返回分位点；双侧alpha=.05对应累计概率.975。
critical <- qt(1 - alpha / 2, df)
ci <- difference + c(-1, 1) * critical * se
# 保留结果表，便于与第4节的错误算法逐列对照。
cage_result <- data.frame(unit = "按笼", n_A = na, n_B = nb, diff = difference,
                          SE = se, t = t_value, df = df, P = p_value,
                          low = ci[1], high = ci[2])
print(c(A = mean(a), B = mean(b), pooled_variance = pooled_variance))
print(cage_result, digits = 7)

# 3. 调用函数｜核对两独立样本t检验 ----
# t.test用第一个样本减第二个样本。var.equal=TRUE使用合并方差，默认的Welch检验另计自由度。
native <- t.test(b, a, var.equal = TRUE,
                 alternative = "two.sided", conf.level = 1 - alpha)
print(native)
# 依次核对statistic、parameter、p.value和conf.int，即t值、自由度、双侧P值和置信区间。

# 4. 错误对照｜把同笼小鼠当作独立重复（表2） ----
# 以下直接取每只小鼠的记录，分母改成每组的小鼠数，同笼观察的相关性被忽略。
mouse_a <- data$weight_gain_g[data$treatment == control]
mouse_b <- data$weight_gain_g[data$treatment == treated]
mouse_native <- t.test(mouse_b, mouse_a, var.equal = TRUE, conf.level = 1 - alpha)
# stderr为均数差的标准误，conf.int的第1、2项是区间下限和上限。
mouse_se <- mouse_native$stderr
mouse_result <- data.frame(unit = "按鼠误算", n_A = length(mouse_a), n_B = length(mouse_b),
                           diff = mean(mouse_b) - mean(mouse_a), SE = mouse_se,
                           t = unname(mouse_native$statistic), df = unname(mouse_native$parameter),
                           P = mouse_native$p.value, low = mouse_native$conf.int[1],
                           high = mouse_native$conf.int[2])
comparison <- rbind(cage_result, mouse_result)
print(comparison, digits = 7)
cat(sprintf("误算的SE为按笼分析的%.1f%%。饲料按笼分配，推断用第一行。\n", 100 * mouse_se / se))

# 5. 改动练习｜改变1号笼的增重记录 ----
# 只改副本。把0.5改成0后重跑本节，与第2节核对。
variant_shift_g <- 0.5
variant <- data
in_c1 <- variant$cage == "C1"
variant$weight_gain_g[in_c1] <- variant$weight_gain_g[in_c1] + variant_shift_g
variant_means <- aggregate(weight_gain_g ~ treatment + cage, variant, mean)
variant_a <- variant_means$weight_gain_g[variant_means$treatment == control]
# 添加剂组b仍用原来的4个笼均值。普通组均数只改变 variant_shift_g / na。
variant_difference <- mean(b) - mean(variant_a)
variant_test <- t.test(b, variant_a, var.equal = TRUE, conf.level = 1 - alpha)
variant_se <- variant_test$stderr
variant_result <- data.frame(change_A = mean(variant_a) - mean(a), diff = variant_difference,
                             SE = variant_se, t = unname(variant_test$statistic),
                             df = unname(variant_test$parameter), P = variant_test$p.value)
print(variant_result, digits = 7)

# 6. 样本量规划｜每组至少需要几笼（图2） ----
# 两组等大，每笼6只。以下参数是新实验的假设，单位g。
delta <- 0.30  # 改成0.20重跑本节，观察最小笼数怎样变化。
sd_cage_mean <- 0.25
planning_alpha <- 0.05
target_power <- 0.80
# 第一步，重现正文的3笼例子。n是每组的独立笼数。
n <- 3
# power.t.test 是R自带的功效函数。sd 填每组内各笼均值的标准差。
# two.sample 指两独立组，two.sided 指双侧，strict = TRUE 把两端的拒绝概率相加。
plan <- power.t.test(n = n, delta = delta, sd = sd_cage_mean,
                     sig.level = planning_alpha, type = "two.sample",
                     alternative = "two.sided", strict = TRUE)
# $power 取出检出差异的概率。乘100后显示为百分数。
power_at_3 <- plan$power
cat(sprintf("希望识别的差异=%.2f g，笼均值标准差=%.2f g。\n", delta, sd_cage_mean))
cat(sprintf("每组%d笼，功效=%.7f（%.1f%%）。\n", n, power_at_3, 100 * power_at_3))

# 第二步，从每组2笼起逐个试算。用另一个变量保存结果，保留上面的plan。
candidate_n <- 2:100
candidate_power <- numeric(length(candidate_n))
# i是位置序号。第1个位置存2笼的结果，第2个位置存3笼的结果。
for (i in seq_along(candidate_n)) {
  trial_n <- candidate_n[i]
  trial_plan <- power.t.test(n = trial_n, delta = delta, sd = sd_cage_mean,
                             sig.level = planning_alpha, type = "two.sample",
                             alternative = "two.sided", strict = TRUE)
  candidate_power[i] <- trial_plan$power
}
# which 给出所有达标位置。[1] 取第一次达标的位置，再查对应的笼数。
passed <- which(candidate_power >= target_power)
first_pass <- NA_integer_  # 每次重新查找。若没有达标的笼数，就留作缺失。
if (length(passed) == 0) {
  cat(sprintf("每组试到%d笼，仍未达到%.0f%%的目标功效。\n", max(candidate_n), 100 * target_power))
} else {
  first <- passed[1]
  first_pass <- candidate_n[first]
  # 先看少一笼时的功效，才能说明为什么这是最小笼数。
  if (first > 1) {
    cat(sprintf("少一笼 | 每组%d笼，功效=%.7f。\n", candidate_n[first - 1], candidate_power[first - 1]))
  }
  cat(sprintf("达到%.0f%%目标，每组最少%d笼，功效=%.7f。\n",
              100 * target_power, first_pass, candidate_power[first]))
  cat("两组合计", 2 * first_pass, "笼，每笼6只，共", 2 * first_pass * 6, "只。\n")
}
