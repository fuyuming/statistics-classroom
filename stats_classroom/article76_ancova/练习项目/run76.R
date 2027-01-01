# 统计课堂76　用协方差分析比较相同体重下的平均收缩压（UTF-8）
# Rosner 第8版表11.8，例11.43说明测压时称重。16名婴儿各一行。
# 打开同目录统计课堂76.Rproj，按问题1至5运行。只用R自带的包。
# 查看命名对象、控制台和 Plots。用 Rscript 整份执行会生成 Rplots.pdf。

# 问题1　表1里两个人的差，和表2里两组的差一样吗？ ----
d <- read.csv("infant_bp.csv")
d
# age 是测压日龄，weight 为测压时体重（oz），sbp 是收缩压（mmHg）。
# 把日龄分成四组。用体重减120，w 等于0就代表要比较的120 oz。
d$g <- factor(d$age)
d$w <- d$weight - 120
# 先用编号找人。两人都重120 oz，方向固定为4日龄减2日龄。
bp2 <- d$sbp[d$id == 2]
bp11 <- d$sbp[d$id == 11]
individual_difference <- bp2 - bp11
individual_difference
# levels 按2、3、4、5给出组名。每轮选一组，保留该组的记录计算均数。
groups <- levels(d$g)
group_summary <- data.frame(day = groups, n = 0, low = 0, high = 0,
                            mean_x = 0, mean_y = 0)
for (i in seq_along(groups)) {
  part <- d[d$g == groups[i], ]
  group_summary$n[i] <- nrow(part)
  group_summary$low[i] <- min(part$weight)
  group_summary$high[i] <- max(part$weight)
  group_summary$mean_x[i] <- mean(part$weight)
  group_summary$mean_y[i] <- mean(part$sbp)
}
group_summary
# 第3行是4日龄，第1行是2日龄。先看体重均数差，再看收缩压均数差。
weight_gap <- group_summary$mean_x[3] - group_summary$mean_x[1]
raw_difference <- group_summary$mean_y[3] - group_summary$mean_y[1]
weight_gap
raw_difference

# 问题2　怎样利用四组资料估计共同斜率？ ----
# ave 给每名婴儿配上本组均值。每个人只和自己组的均值比。
mean_x <- ave(d$weight, d$g, FUN = mean)
mean_y <- ave(d$sbp, d$g, FUN = mean)
u <- d$weight - mean_x
v <- d$sbp - mean_y
uv <- u * v
uu <- u^2
within_table <- data.frame(id = d$id, g = d$g, u, v, uv, uu)
# 看2号一行，uv 是8.75，uu 是6.25。再逐组求和，对照表3。
within_table
within_terms <- data.frame(uv, uu)
by_list <- list(g = d$g)
by_group <- aggregate(within_terms, by = by_list, FUN = sum)
by_group
numerator <- sum(uv)
denominator <- sum(uu)
common_slope <- numerator / denominator
numerator
denominator
common_slope
# 从每组均数点沿直线走到120 oz。move 的单位是 oz，change 是 mmHg。
move <- 120 - group_summary$mean_x
change <- common_slope * move
adjusted <- group_summary$mean_y + change
adjustment <- data.frame(day = groups, move, change, adjusted)
adjustment
adjusted_difference <- adjusted[3] - adjusted[1]
adjusted_difference

# 问题3　回归方程中的哪个系数就是调整后的组间差？ ----
# g 的第一组2日龄作参照。截距对应2日龄、120 oz。w 是四组共同斜率。
# 看图2中 g4 的估计值和 confint 给出的95%区间。这是一项预定比较。
fit <- lm(sbp ~ g + w, data = d)
fit
ci <- confint(fit)
ci
g4_ci <- ci["g4", ]
g4_ci
# 给每组传入 w=0，检查模型预测是否与问题2手算的四个 adjusted 对应。
new_groups <- factor(groups, levels = groups)
at120 <- data.frame(g = new_groups, w = 0)
model_means <- predict(fit, newdata = at120)
model_means
# 图1只画两组。这里用四种颜色画全部组，线段两端取本组最小与最大体重。
colors <- c("#007774", "#4169a6", "#b04a17", "#7f4891")
color_id <- as.integer(d$g)
point_colors <- colors[color_id]
y_limits <- c(74, 101)
plot(d$weight, d$sbp, col = point_colors, pch = 16, ylim = y_limits,
     xlab = "Weight at measurement (oz)", ylab = "SBP (mmHg)")
for (i in seq_along(groups)) {
  endpoints <- c(group_summary$low[i], group_summary$high[i])
  line_y <- model_means[i] + common_slope * (endpoints - 120)
  lines(endpoints, line_y, col = colors[i], lwd = 2)
}
abline(v = 120, lty = 2, col = "gray50")
legend("bottomright", legend = groups, title = "Day", col = colors,
       pch = 16, lty = 1, ncol = 2, bty = "n", cex = 0.8)

# 问题4　图3和图4为什么给出不同的P值？ ----
# g * w 含组别、体重及交互项。与 fit 相比增加三个斜率差。
# 两张表都看第2行 F 与 Pr(>F)。图3问四个斜率是否相同。
separate <- lm(sbp ~ g * w, data = d)
separate
interaction_test <- anova(fit, separate)
interaction_test
# 图3的P约0.188，5日龄只有两人。证据不足不能当作斜率相同的证明。
# 图4以共用一条直线为起点，问加上三列组别指标后是否有改善。
size <- lm(sbp ~ w, data = d)
overall_test <- anova(size, fit)
overall_test
# 这次检验四组在共同斜率下的总体差异。具体4减2仍读问题3的 g4。

# 问题5　把比较体重移到125 oz，哪些差值会变？ ----
# 先按原样运行，再只将下一行中的125改成122，重跑本节。
reference_points <- c(120, 125)
pair_days <- c(2, 4)
pair_group <- factor(pair_days, levels = groups)
n_points <- length(reference_points)
parallel_gap <- numeric(n_points)
separate_gap <- numeric(n_points)
for (i in seq_along(reference_points)) {
  # 模型仍以120为原点。预测时两行传入同一体重，第一行2日龄，第二行4日龄。
  new_w <- reference_points[i] - 120
  pair <- data.frame(g = pair_group, w = new_w)
  parallel_y <- predict(fit, newdata = pair)
  separate_y <- predict(separate, newdata = pair)
  parallel_gap[i] <- parallel_y[2] - parallel_y[1]
  separate_gap[i] <- separate_y[2] - separate_y[1]
}
comparison <- data.frame(reference_points, parallel_gap, separate_gap)
# 同一列上下比较。哪一列的差值与体重有关？单位都是 mmHg。
comparison
