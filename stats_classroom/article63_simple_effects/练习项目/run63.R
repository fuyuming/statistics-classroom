# 统计课堂 63 · 交互作用显著以后，怎样做简单效应分析？（UTF-8）
# 用分娩镇痛试验看清两件事：固定 B 后比较哪几组，哪些人参与估计误差。
# 数据出自颜艳、王彤主编《医学统计学》第5版例11-2、表11-7。
# 打开同目录的“统计课堂63.Rproj”，从问题1依次运行。结果留在控制台和环境窗格。
# 前三个问题用 R 自带函数。问题4、5用扩展包 emmeans 核对手算结果。
# 首次使用时在控制台执行 install.packages("emmeans")。脚本不会改写 CSV。
# 在本目录也可执行 Rscript --vanilla run63.R。整份 Source 后可在控制台输入对象名。

# 问题1　固定 B＝30 μg 后，参加比较的是哪9个人？ ----
# read.csv 用第一行作列名。head 默认给前6人，每人一行。
# A 是 A 药剂量（mg），B 是 B 药剂量（μg），duration 是镇痛时间（分钟）。
d <- read.csv("analgesic.csv")
preview <- head(d)
preview

# 第一次保留0。练习时只把0改成30，再从问题1开始，不会在上一次的结果上累加。
# $ 取出一列，== 判断相等，& 要求两个条件同时满足。
middle_add <- 0
# 以0.05为检验水准，区间的置信水平为95%。
alpha <- 0.05
middle <- d$A == 2.5 & d$B == 30
# 方括号只选中这一格的3人，给每人的时间加上同样的分钟数。
d$duration[middle] <- d$duration[middle] + middle_add

# factor 把三个剂量当作三组。levels 从小到大排列，后面按这个顺序取均数。
dose_a <- c(1, 2.5, 5)
dose_b <- c(5, 15, 30)
d$A <- factor(d$A, levels = dose_a)
d$B <- factor(d$B, levels = dose_b)
# table 按 A 行、B 列计数。后面的公式利用了9格各3人这个条件。
counts <- table(d$A, d$B)
counts
# 有缺失值或每格人数不对时先检查原表。anyNA 查缺失，all 要求每一格都符合。
has_missing <- anyNA(d)
balanced <- all(counts == 3)
stopifnot(!has_missing, balanced)

# tapply 先按两个分组变量分格，再对每格的 duration 求 mean。
groups <- list(d$A, d$B)
cell_mean <- tapply(d$duration, groups, mean)
cell_mean
# 最右列是 B＝30 μg。原表三组均数依次为85、135、176.67分钟。
# subset 保留 B 的标签等于 "30" 的行，核对每种 A 剂量都有3人。
one <- subset(d, B == "30")
one

# 问题2　只用这9人，A 药三组的平均镇痛时间有差异吗？ ----
# 2.1 固定 B 后，只剩 A 是分组因素。~ 左边是时间，右边是组别。
# aov 拟合单因素模型，anova 列出方差分析表。
fit9 <- aov(duration ~ A, data = one)
tab9 <- anova(fit9)
tab9
# 看 A 行的 F value 和 Pr(>F)。Residuals 行的 Mean Sq 是组内误差均方。

# 2.2 复算正文式（1）和（2）。先取 B＝30 这一列的3个均数。
# 逗号前留空表示所有行，"30" 是列名。9格人数都相同，取第1行的人数即可。
means30 <- cell_mean[, "30"]
n_cell <- counts[1, "30"]
# 三组等大，三个均数的平均值就是这9人的总均数，原表约132.22分钟。
mean30 <- mean(means30)
between_diff <- means30 - mean30
# ^2 对每个离差分别平方。每组有3人，所以离差平方之和要乘以3。
between_sq <- between_diff^2
ss_between <- n_cell * sum(between_sq)

# ave 把每组均数填回该组的每一行。第一组的3人都对应同一个均数85。
own_mean <- ave(one$duration, one$A, FUN = mean)
within_diff <- one$duration - own_mean
within_sq <- within_diff^2
ss_within <- sum(within_sq)
# 每行保留一个人的三个中间量。先核对前3人的离差是−10、10、0，平方和为200。
steps9 <- data.frame(A = one$A, time = one$duration, group_mean = own_mean,
                     residual = within_diff, squared = within_sq)
steps9
# 组间自由度为组数减1，组内自由度为人数减组数。
n_groups <- length(means30)
df_a <- n_groups - 1
df9 <- nrow(one) - n_groups
ms_a <- ss_between / df_a
mse9 <- ss_within / df9
f9 <- ms_a / mse9
# pf 的两个自由度按分子、分母排列。lower.tail = FALSE 取观测 F 右边的面积。
p9 <- pf(f9, df_a, df9, lower.tail = FALSE)
one_result <- data.frame(ss_between, ss_within, df_a, df9, ms_a, mse9, f9, p9)
one_result
# 原表两项平方和约12638.89和1116.67。F(2,6) 约33.955，P 约0.000535。
# 在 B＝30 μg 时，A 的简单效应有统计学意义。下面专门比较其中两组。

# 2.3 若事先只比较这一层的5 mg组和1 mg组，两组均数相差多少分钟？
# 用剂量标签选均数。unname 去掉行名，保留数值，差值方向为高减低。
high9 <- means30["5"]
low9 <- means30["1"]
delta9 <- unname(high9 - low9)
# 两个独立组的均数各有方差估计 mse9 / 3，差值的方差为这两项之和。
var_mean9 <- mse9 / n_cell
se9 <- sqrt(var_mean9 + var_mean9)
t9 <- delta9 / se9
# pt 取 t 分布的概率。以 |t| 查右尾，再乘2得到双侧 P。
abs_t9 <- abs(t9)
right9 <- pt(abs_t9, df9, lower.tail = FALSE)
p_one <- 2 * right9
# qt 按左侧累计概率找临界值。双侧95%区间两端各留0.025，故用0.975。
critical9 <- qt(1 - alpha / 2, df9)
half9 <- critical9 * se9
lower9 <- delta9 - half9
upper9 <- delta9 + half9
one_contrast <- data.frame(estimate = delta9, SE = se9, df = df9, t = t9,
                           p = p_one, lower = lower9, upper = upper9)
one_contrast
# estimate 是均数差，SE 是标准误。原表差91.67分钟，普通95%区间为64.41至118.92分钟。

# 问题3　另外18人怎样改变误差均方和 F 值？ ----
# 3.1 星号展开为 A、B 和 A:B。完整模型为每种剂量组合拟合一个均数。
fit <- aov(duration ~ A * B, data = d)
full_table <- anova(fit)
full_table
# A:B 检验 A 的作用是否随 B 改变。原表 F(4,18) 约5.073，P 约0.00647。
# 假定9组方差相同，用全部格子的组内变异估计共同方差。误差自由度为27−9。
mse <- full_table["Residuals", "Mean Sq"]
df_error <- full_table["Residuals", "Df"]

# 3.2 residuals 取每个人的时间与所在格均数之差。分格累加离差平方得到表2。
errors <- residuals(fit)
squared_errors <- errors^2
cell_ss <- tapply(squared_errors, groups, sum)
cell_ss
# colSums 逐列相加。最右列约1116.67，与问题2的 ss_within 相同。
ss_by_b <- colSums(cell_ss)
ss_by_b

# 3.3 仍比较 B＝30 时的三组。第二行只把分母及其自由度改为完整模型的值。
# c 将两次计算排成两行。两行分子均方相同，用各自的分母和自由度求 F 和原始 P。
n9 <- nrow(one)
n27 <- nrow(d)
n_error <- c(n9, n27)
ms_error <- c(mse9, mse)
df2 <- c(df9, df_error)
f_compare <- ms_a / ms_error
p_compare <- pf(f_compare, df_a, df2, lower.tail = FALSE)
two_denominators <- data.frame(n = n_error, MS_A = ms_a, MS_E = ms_error,
                               df1 = df_a, df2 = df2, F = f_compare, p_raw = p_compare)
two_denominators
# n 指参与估计误差的人数。原表 MS_A 都是6319.44，MS_E 为186.11和387.96。
# F 从33.955变为16.289。读 p_raw 时同时看 df2，两个分母自由度分别是6和18。

# 问题4　在三个 B 剂量下分别比较 A 的三组均数，结果怎样？ ----
# columns 是表1的列数。先为每一列准备一行结果，numeric 生成待填入的数值列。
columns <- ncol(cell_mean)
b_levels <- colnames(cell_mean)
f_by_b <- numeric(columns)
# seq_len 在本例产生1、2、3。j 是列号，依次对应 B 为5、15、30 μg。
column_numbers <- seq_len(columns)
for (j in column_numbers) {
  # 取第 j 列的三个均数。先在这一列算分子，再用共同的误差均方作分母。
  means <- cell_mean[, j]
  column_mean <- mean(means)
  distances <- means - column_mean
  squares <- distances^2
  ss <- n_cell * sum(squares)
  ms <- ss / df_a
  # 第 j 次检验的 F 放回第 j 个位置。
  f_by_b[j] <- ms / mse
}
p_by_b <- pf(f_by_b, df_a, df_error, lower.tail = FALSE)
# p.adjust 的 bonferroni 方法把三次整体检验的 P 各乘3，上限为1。
adjusted_by_b <- p.adjust(p_by_b, method = "bonferroni")
simple_results <- data.frame(B = b_levels, F = f_by_b, p_raw = p_by_b, p_adj = adjusted_by_b)
simple_results
# 原表最后一行的 F 约16.289，原始 P 约0.0000916，调整后 P 约0.000275。

# 用 emmeans 包中的 joint_tests 核对。:: 指定函数来自哪个包，by 指定固定的因素。
jt <- emmeans::joint_tests(fit, by = "B")
jt
# 按 B 对照上表。F.ratio 显示到小数点后3位，p.value 对应原始的 p_raw。

# 问题5　每个 B 剂量下只比较 A 的5 mg组和1 mg组，怎样得到表3？ ----
# 逗号后留空表示取三列。按行名取高、低两个剂量，逐列相减，得到三个差值。
high <- cell_mean["5", ]
low <- cell_mean["1", ]
difference <- high - low
# 两组各3人，按式（4）第二行使用全模型的误差均方，三个差值共用同一个标准误。
var_mean <- mse / n_cell
se <- sqrt(var_mean + var_mean)
t_value <- difference / se
abs_t <- abs(t_value)
right_tail <- pt(abs_t, df_error, lower.tail = FALSE)
p_raw <- 2 * right_tail
# 此处一起调整的是三个高减低对比。问题4一起调整的是三个整体 F 检验。
p_adj <- p.adjust(p_raw, method = "bonferroni")
# 三个双侧区间均分0.05，每端留0.05/(2×3)。临界值约2.639。
number <- length(difference)
tail_area <- alpha / (2 * number)
critical_t <- qt(1 - tail_area, df = df_error)
half_width <- critical_t * se
lower <- difference - half_width
upper <- difference + half_width
# 每一行对应一个 B 剂量。先看 estimate 和 SE，再看原始及调整后的 P。
contrasts <- data.frame(B = b_levels, estimate = difference, SE = se, df = df_error,
                        t = t_value, p_raw, p_adj, lower, upper, row.names = NULL)
contrasts
# 保留表3需要的列。用列名选择，行号与正文表3一致。
columns3 <- c("B", "estimate", "lower", "upper", "p_adj")
table3 <- contrasts[, columns3]
# reject 为 TRUE 表示调整后的 P 小于0.05。原表只有 B＝30 μg 时两组差异有统计学意义。
table3$reject <- table3$p_adj < alpha
table3
# 原表 B＝30 μg 时，差为91.67分钟，同时区间为49.22至134.11分钟，调整后 P 约0.0000629。

# 用包函数核对。~ A | B 在每个 B 下列出 A 的三个均数。
em <- emmeans::emmeans(fit, ~ A | B)
# 从小到大给 A 分配权重 −1、0、1，即第3组减第1组。列表名给这项对比命名。
weights <- c(-1, 0, 1)
plan <- list("5-1" = weights)
cmp <- emmeans::contrast(em, plan)
# by = NULL 将三个差放在一起调整，infer 的两个 TRUE 依次要求区间和检验。
show_both <- c(TRUE, TRUE)
check_contrasts <- summary(cmp, by = NULL, adjust = "bonferroni", infer = show_both)
check_contrasts
# 看 lower.CL、upper.CL 和 p.value，分别与 table3 的 lower、upper 和 p_adj 核对。
# 练习时改动中间组，重看 two_denominators 的 F 和 table3 的三个均数差。
