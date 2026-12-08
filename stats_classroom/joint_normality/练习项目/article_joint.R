# 联合正态分布练习（UTF-8）
# 在本项目的 RStudio 项目中打开本脚本，依次运行各节。
# 模拟数据来自固定随机种子。课堂数据来自第13课教材例题。
# 第2节在 RStudio 显示图，第3节的联合检验需要 rstatix。

# 1. 读共享的2,000行模拟输入 ----
model <- read.csv(file.path("数据", "model.csv"))
print(head(model, 3))
# x、z来自相互独立的标准正态，sign是独立硬币给出的±1。
x <- model$x
z <- model$z
sign <- model$sign

# 2. 比较配对、线性组合与两数之和 ----
rho <- 0.8
stopifnot(abs(rho) < 1)
# 0.8² + 0.6² = 1。改rho时，Z的权重自动调整，V的总体方差仍是1。
v <- rho * x + sqrt(1 - rho^2) * z
y <- sign * x
ordinates <- list("独立 X、Z" = z, "相关 X、V" = v, "翻号 X、Y" = y)
theory_r <- c(0, rho, 0)
theory_zero <- c(0, 0, 0.5)

cat(sprintf("\n表1：n=%d，rho=%.2f。\n", length(x), rho))
for (i in seq_along(ordinates)) {
  ordinate <- ordinates[[i]]
  # cor 默认求 Pearson r。逐行相加后，TRUE表示这一行的和恰等于0。
  sample_r <- cor(x, ordinate)
  is_zero <- x + ordinate == 0
  cat(sprintf("%s | 理论r=%.4f | 样本r=%.12f | 和为0：%d行，占%.3f | 理论概率=%.1f\n",
              names(ordinates)[i], theory_r[i], sample_r, sum(is_zero),
              mean(is_zero), theory_zero[i]))
}

cat("r 描述线性关系。和为0的行数可与翻号模型的理论概率0.5比较。\n")

# 图2：每组固定权重将同一行的两个数合成一个数。
weight_choices <- rbind(c(1, 0), c(0, 1), c(1, 1))
combination_names <- c("X", "Z", "X+Z")
combinations <- setNames(vector("list", length(combination_names)), combination_names)
theory_variances <- numeric(length(combination_names))
for (i in seq_along(combinations)) {
  weight_a <- weight_choices[i, 1]
  weight_b <- weight_choices[i, 2]
  values <- weight_a * x + weight_b * z
  combinations[[i]] <- values
  # 独立标准正态的方差各为1，因此理论方差是权重平方和。
  theory_variances[i] <- weight_a^2 + weight_b^2
  # var() 计算模拟样本的方差，分母为 n-1。
  cat(sprintf("图2 | %s | a=%d b=%d | 样本均值=%.6f | 样本方差=%.6f | 理论方差=%.1f\n",
              names(combinations)[i], weight_a, weight_b, mean(values),
              var(values), theory_variances[i]))
}

# 图3：公平硬币的一支把和变成0；另一支是2X，标准差为2。
zero_probability <- theory_zero[3]
simulated_zeros <- sum(x + y == 0)
sum_edges <- seq(-8, 8, by = 1)
# pnorm 给出每个边界左侧的累计概率，diff 相邻相减得到区间概率。
sum_probabilities <- (1 - zero_probability) * diff(pnorm(sum_edges, sd = 2))
visible_continuous <- sum(sum_probabilities)
tail_continuous <- 1 - zero_probability - visible_continuous
cat(sprintf("图3 | 理论零点概率=%.3f | 模拟零点=%d/%d=%.3f | [-8,8]内连续概率=%.8f | 区间外连续概率=%.8f\n",
            zero_probability, simulated_zeros, length(x), simulated_zeros / length(x),
            visible_continuous, tail_continuous))
# X、V 的协方差为 rho，式（4）的和方差包含两倍协方差。
cat(sprintf("式（4） | 理论 Var(X+Z)=%.3f | 理论 Var(X+V)=%.3f\n",
            theory_variances[3], 2 + 2 * rho))

# RStudio直接显示三个散点图。统一坐标尺度，便于比较点云。
draw_scatter <- interactive()
if (draw_scatter) {
  old_layout <- par(mfrow = c(1, 3))
  # 基础图形设备使用变量名和英文标题，方便跨系统显示。
  plot_titles <- c("Independent", "Correlated", "Random sign")
  axis_labels <- c("Z", "V", "Y")
  for (i in seq_along(ordinates)) {
    plot(x, ordinates[[i]], xlim = c(-4, 4), ylim = c(-4, 4),
         asp = 1, pch = 16, cex = 0.45, col = "#2778A780",
         xlab = "X", ylab = axis_labels[i], main = plot_titles[i])
  }
  par(old_layout)
  # 同目录绘图文件接收刚才的逐行组合和理论概率，画正文图2、图3的内容。
  source("plot_distributions.R")
  plot_distributions(combinations, theory_variances, sum_edges,
                     sum_probabilities, zero_probability)
}

# 3. 每人形成三个差值，再读逐列和联合正态诊断 ----
# 同目录的脚本保留课件的诊断接口。source() 加载其中两个函数。
source("classroom_diagnostics.R")
for (file_name in c("hba1c.csv", "sound.csv")) {
  readings <- read.csv(file.path("数据", file_name))
  cat(sprintf("\n课堂数据：%s，字段及前三行原始读数。\n", file_name))
  print(head(readings, 3))
  # classroom_contrasts 返回三列逐人差值：后三次各减同一人的第一次。
  differences <- classroom_contrasts(readings)
  print(round(differences, 2))
  # var 的分母为 n-1。第一和第二个差值仍按同一人配对计算r。
  cat("前三种配对差的样本方差（百分点²）：\n")
  print(apply(differences, 2, var))
  cat(sprintf("前两列差值的样本相关 r=%.8f\n", cor(differences[, 1], differences[, 2])))

  show_classroom_diagnostics(differences)
}
