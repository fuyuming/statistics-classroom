# 统计课堂 60　二因素方差分析，考虑和不考虑交互作用有什么不同？
# 用 RStudio 打开“统计课堂60.Rproj”。各节共用对象，第一次按顺序运行。
# 只在缺包时运行下一行，安装一次即可。
# install.packages(c("agricolae", "emmeans"))

# 1. 两道工序都做时断裂力最大，能否说明存在交互作用？ ----
# A 表示打磨，B 表示涂层。先把表1中的数当作总体均数，单位为 N。
# 练习时只改这一行，把第二种情形的 90 改成 80，再运行第1节。
joint_N <- 90
demo <- data.frame(
  neither = c(50, 50), only_A = c(60, 60),
  only_B = c(60, 60), both = c(70, joint_N)
)
demo
# 同一行做两次减法。先固定是否涂层，再比较打磨与不打磨。
no_coat <- demo$only_A - demo$neither
coat <- demo$both - demo$only_B
# 两种涂层条件各占一半。主效应取平均，交互作用看两个效应相差多少。
effect_table <- data.frame(
  no_coat, coat, main_A = (no_coat + coat) / 2,
  interaction = coat - no_coat
)
effect_table

# 2. 例11-2中，27名产妇如何随机分组？ ----
library(agricolae)
# c(3, 3) 是两个因素的水平数。r 是每格独立重复数。
# crd 指完全随机设计。固定种子是为了能与文中的分配表核对。
plan <- design.ab(c(3, 3), r = 3,
  design = "crd", seed = 1401)
book <- plan$book
head(book, 6)
# 读出标签再转换为下标。101号的 A=2 表示第2个水平，对应2.5 mg。
a_id <- as.integer(as.character(book$A))
b_id <- as.integer(as.character(book$B))
book$A_mg <- c(1, 2.5, 5)[a_id]
book$B_ug <- c(5, 15, 30)[b_id]
head(book, 6)
with(book, table(A_mg, B_ug))
# 九格都应为3。数据/plan.csv 保存了这次抽签，供另两种语言对照。
# 这张演示表与教材数据没有逐行对应关系，切勿按行拼接。

# 3. 固定B怎样看A？对B取平均又怎样看？ ----
# 当前工作目录是含有“数据”文件夹的练习项目根目录。一行记录一名产妇分娩时的镇痛时间。
pain <- read.csv("数据/analgesic.csv")
head(pain)
# 变式。默认加0，保留教材原值。把0改成10后，从第3节开头重跑到第6节。
# 只改正中间一格的三个读数。每次先读入原文件，不会累加，也不写回 CSV。
middle_add <- 0
middle <- pain$A == 2.5 & pain$B == 15
pain$duration[middle] <- pain$duration[middle] + middle_add
# CSV 的 A、B 为实际剂量。factor 让每个剂量有自己的均数，不强加直线关系。
pain$A <- factor(pain$A)
pain$B <- factor(pain$B)
counts <- with(pain, table(A, B))
counts
# tapply 让同一格的三个 duration 先聚到一起，再由 mean 取平均，单位为分钟。
cell_mean <- with(pain,
  tapply(duration, list(A, B), mean))
round(cell_mean, 2)
# 行均数给三个B剂量相同权重。计算始终使用未四舍五入的格均数。
A_mean <- rowMeans(cell_mean)
B_mean <- colMeans(cell_mean)
grand_mean <- mean(pain$duration)
A_mean
B_mean
# 用引号按剂量标签选行。每一列都按 A=5 mg 减 A=1 mg 来算。
doses_diff <- cell_mean["5", ] - cell_mean["1", ]
doses_diff
average_diff <- mean(doses_diff)
average_diff

# 4. 加不加交互项，拟合均数和F值怎样变？ ----
# 只含主效应时，每个B剂量下A的高低剂量差都相同。
fit_add <- aov(duration ~ A + B, data = pain)
anova(fit_add)
# A * B 展开为 A + B + A:B。加入交互项后，每个组合有自己的拟合均数。
fit <- aov(duration ~ A * B, data = pain)
anova(fit)
# 两个模型使用同一批观测。残差平方和减少的部分就是本例的交互作用平方和。
anova(fit_add, fit)
anova_table <- anova(fit)
# 含交互模型中，三个均方都除以组内误差均方，得到三个不同的F值。
mse <- anova_table["Residuals", "Mean Sq"]
df_error <- df.residual(fit)
n_per_cell <- counts[1, 1]
F_A <- anova_table["A", "Mean Sq"] / mse
F_B <- anova_table["B", "Mean Sq"] / mse
F_AB <- anova_table["A:B", "Mean Sq"] / mse
F_values <- c(A = F_A, B = F_B, AB = F_AB)
F_values
# 本例各组人数相等，两个主效应的均方不变。比较两个模型的残差均方。
mse_add <- anova(fit_add)["Residuals", "Mean Sq"]
error_means <- c(additive = mse_add, interaction = mse)
error_means
# 加性拟合值 = 行均数 + 列均数 - 总均数；含交互模型的拟合值就是格均数。
additive_fitted <- outer(A_mean, B_mean, "+") - grand_mean
additive_A_range <- additive_fitted[3, ] - additive_fitted[1, ]
interaction_A_range <- cell_mean[3, ] - cell_mean[1, ]
model_comparison <- data.frame(B = colnames(cell_mean),
                               additive = additive_A_range,
                               interaction = interaction_A_range)
model_comparison

# 用原始读数、含交互项的四项分解和加性模型的三项分解，分别计算同一个总平方和。
# 本例中，加性模型的残差平方和包含交互作用平方和。这里用读数与加性预测值之差独立核对。
ss_raw <- sum((pain$duration - grand_mean)^2)
# Sum Sq 列包含 A、B、A:B 和 Residuals 四行。
ss_full <- sum(anova_table[["Sum Sq"]])
# 加性模型中，residuals() 给出每个读数减去该模型预测值后的差。
ss_add_error <- sum(residuals(fit_add)^2)
ss_add <- anova_table["A", "Sum Sq"] + anova_table["B", "Sum Sq"] + ss_add_error
ss_check <- data.frame(
  algorithm = c("原始值相对总均数", "含交互模型四项", "加性模型三项"),
  SS = c(ss_raw, ss_full, ss_add))
ss_check

# 5. 每个B剂量下，比较A的三个剂量与只比较高低剂量有何区别？ ----
library(emmeans)
# 选读。固定B，检验该列三个总体均数是否相等。每一列的分子自由度都是2。
# 把三列的整体检验单独作为一组，比较原始P与调整后的P。
jt <- as.data.frame(joint_tests(fit, by = "B"))
simple_effect_F <- data.frame(B = jt$B, F = jt$F.ratio, P_raw = jt$p.value,
                             P_bonferroni = p.adjust(jt$p.value, "bonferroni"))
simple_effect_F

# 回到正文的问题。只取每列的高低剂量差，三个差值作为另一组比较。
# 按 B 分列，先看 A 的顺序。-1、0、1 表示减第一行、跳过中间行、加第三行。
em <- emmeans(fit, ~ A | B)
em
D <- contrast(em, list("5-1" = c(-1, 0, 1)))
# by = NULL 将三列放在同一组中校正。infer = TRUE 同时要区间和检验。
three <- summary(D, by = NULL,
  infer = TRUE, adjust = "bonferroni")
tab <- as.data.frame(three)
est <- tab[, c("B", "estimate", "p.value")]
ci <- tab[, c("B", "lower.CL", "upper.CL")]
est
ci
# 用共同的误差均方复核。每个差有两个不同的格均数，所以方差估计是 2 × MSE / 3。
SE_doses_diff <- sqrt(2 * mse / n_per_cell)
# 三个双侧区间各分到 0.05 / 3，两端再平分。任一次计算都不先给均数取整。
critical_three <- qt(1 - 0.05 / (2 * 3), df_error)
half_width <- critical_three * SE_doses_diff
manual_ci <- cbind(lower = doses_diff - half_width, upper = doses_diff + half_width)
manual_ci

# 6. 两个B水平的高低差之差是多少？ ----
# 现在的三个权重按B的5、15、30 μg排列，作用在上一步的差值上。
# 用第三个差减第一个差。假设研究者事先只指定这一项交互对比。
ends <- contrast(D, by = NULL,
  method = list("30-5" = c(-1, 0, 1)))
one <- summary(ends, infer = TRUE)
as.data.frame(one)
# 四个格均数来自不同的产妇。每格均数的方差估计都是 MSE / 3。
SE_endpoint <- sqrt(4 * mse / n_per_cell)
t_endpoint <- unname((doses_diff["30"] - doses_diff["5"]) / SE_endpoint)
SE_endpoint
t_endpoint
