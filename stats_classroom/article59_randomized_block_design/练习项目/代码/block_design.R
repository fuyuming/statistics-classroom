# 统计课堂59｜实验要分五天做，怎样安排才合理？
# 在 RStudio 打开“统计课堂59.Rproj”，再从第一节依次运行。UTF-8。
# R 4.x。第一次使用 agricolae 时，在控制台运行一次下一行，去掉开头的 #。
# install.packages("agricolae")
# 如果用 Source 运行整个文件，可在 Console 输入对象名查看结果，例如 force_compare。
# 数据含20个假设的试件断裂力及第14课的30个出生体重。程序默认不写文件。

# 1. 怎样用R生成图1中的两种实验方案？ ----
# 每个试件只接受一种处理。先固定每天的四个测试位置，再随机分配A、B、C、D。
library(agricolae)
trt <- c("A", "B", "C", "D")

# 完全随机设计。r = 5 指每种处理在20个试件中共出现5次。一起抽签，分配时不按日期分组。
# 指定 seed 和 kinds，便于在同一个R会话中复现图1的左表。
crd <- design.crd(trt, r = 5, seed = 12,
                  kinds = "Mersenne-Twister")
# $book 每行对应一个试件。r 列表示该处理第几次出现，不能用它当日期。
# matrix 按行填入签号。每4个位置排成一天，得到图1左边的5行随机分配表。
left <- matrix(crd$book$trt, ncol = 4,
               byrow = TRUE)
left

# 完整随机区组设计。手里的签换成A、B、C、D各一张，抽完一天重新抽。
# 这里 r = 5 指5个区组。$sketch 每行是一天，每列是当天的测试顺序。
rcbd <- design.rcbd(trt, r = 5, seed = 1402)
right <- rcbd$sketch
right
# $book 是逐件记录表。101代表第1天的第1个位置，201代表第2天的第1个位置。
# 在表中增加一列 force_N。NA_real_ 表示还没测量，不能把它当成0。
book <- rcbd$book
book$force_N <- NA_real_
head(book, 4)
# 练习项目已附按此次分配生成的“数据/空白记录表.csv”。若要另存新方案，按需运行下一行。
# write.csv(book, "新实验记录表.csv", row.names = FALSE, na = "")

# 假设第一天所有读数都增加10 N。以后把这里改成15，再运行第1至3节。
shift_N <- 10
# left[1, ] 取首日。sum 统计条件为真的位置数，分子只数首日，分母数全部五天。
# 左表中首日两个A各增加10 N，分到5个试件上，A组均数增加4 N。
a_left <- shift_N * sum(left[1, ] == "A") / sum(left == "A")
b_left <- shift_N * sum(left[1, ] == "B") / sum(left == "B")
a_right <- shift_N * sum(right[1, ] == "A") / sum(right == "A")
b_right <- shift_N * sum(right[1, ] == "B") / sum(right == "B")
day_change <- data.frame(
  设计 = c("完全随机", "随机区组"),
  A均数增加量 = c(a_left, a_right),
  B均数增加量 = c(b_left, b_right),
  B减A变化量 = c(b_left - a_left, b_right - a_right)
)
day_change
# 读最后一列。只知道怎么抽的签，就能算出均数差改变了多少，单位为N。

# 2. 测完20件后，方差分析表的三行怎样读？（表1、表2） ----
# force.csv 按图1右侧分配填入了20个假设读数。分析时保留原记录中的日期和处理。
# 即使试着换了随机种子，也不能把这次已经记录的读数套给新的分配表。
data_dir <- if (dir.exists("数据")) "数据" else "../数据"
csv_path <- file.path(data_dir, "force.csv")
# 用命令行从其他文件夹运行时，按脚本所在位置寻找同一份数据。
if (!file.exists(csv_path)) {
  arg <- grep("^--file=", commandArgs(), value = TRUE)
  if (length(arg) > 0) {
    script <- sub("^--file=", "", arg[1])
    data_dir <- file.path(dirname(script), "..", "数据")
  }
}
pieces <- read.csv(file.path(data_dir, "force.csv"))
head(pieces, 4)
# 每行一个试件。block 是日期编号。按类别处理后，每一天都能有自己的平均水平。
pieces$block <- factor(pieces$block)
pieces$trt <- factor(pieces$trt)
day_counts <- table(pieces$block, pieces$trt)
day_counts
# 每个日期和处理的组合恰好有一个试件，下面每格的均数就是该试件的读数。
# 表1按处理排成四列，图1按测试次序排成四列。看第一行，两者顺序有什么差别？
force_table <- with(pieces, tapply(force_N, list(block, trt), mean))
force_table
force_means <- colMeans(force_table)
force_means

# 用日期和处理的加性模型。假定各处理间的平均差在每天相同。
# 每格只有一件，不能将日期与处理的交互从随机误差中单独估出。
# 经典F检验还假定误差独立、近似正态、方差相等。
fit_day <- aov(force_N ~ block + trt,
               data = pieces)
day_original <- anova(fit_day)
day_original
# trt 行回答四种处理的总体均数是否相等。用处理均方除以误差均方，得到处理F。
# 表中显示的数有舍入，按行名和列名提取原值复算。
ms_trt <- day_original["trt", "Mean Sq"]
ms_error <- day_original["Residuals", "Mean Sq"]
f_trt <- ms_trt / ms_error
f_trt

# 3. 第一天的共同偏移去了哪里？（表3） ----
# 复制后再改动，保留原始记录。day1 选出第一天的4行，其余16行不变。
changed <- pieces
day1 <- changed$block == "1"
changed$force_N[day1] <-
  changed$force_N[day1] + shift_N
fit_changed <- aov(force_N ~ block + trt,
                   data = changed)
day_shifted <- anova(fit_changed)
day_shifted
# 对照两张表的 Sum Sq 列。原例中日期平方和从245.3变为473.3，处理和误差平方和不变。

# 只取103号这一件。fitted 给出模型拟合的读数，residuals 给出实测值与拟合值之差。
is103 <- pieces$plots == 103
case103 <- data.frame(
  读数 = c("原始", "改后"),
  实测_N = c(pieces$force_N[is103], changed$force_N[is103]),
  拟合_N = c(fitted(fit_day)[is103], fitted(fit_changed)[is103]),
  残差_N = c(residuals(fit_day)[is103], residuals(fit_changed)[is103])
)
case103
# 比较两行。实测值和拟合值都增加了10 N，所以原来剩下的0.35 N仍然留在残差里。

# tapply 按处理求均数，按名称取出B和A。先看每个处理的均数增加多少，再看差值。
before <- force_means
after <- with(changed, tapply(force_N, trt, mean))
mean_change <- data.frame(处理 = names(before), 原均数_N = before,
                          新均数_N = after, 增量_N = after - before,
                          row.names = NULL)
mean_change
difference_N <- c(原差值 = before[["B"]] - before[["A"]],
                  新差值 = after[["B"]] - after[["A"]])
difference_N

# 仍用同一批按天分区组的试件，暂时遮住日期。第一天共同的变化会被分到哪一项？
ignore_before <- aov(force_N ~ trt, data = pieces)
ignore_after <- aov(force_N ~ trt, data = changed)
ignore_original <- anova(ignore_before)
ignore_shifted <- anova(ignore_after)
# 每行一个模型，分别比较读数改动前后的误差均方和处理F。
mse_before <- c(ignore_original["Residuals", "Mean Sq"], day_original["Residuals", "Mean Sq"])
mse_after <- c(ignore_shifted["Residuals", "Mean Sq"], day_shifted["Residuals", "Mean Sq"])
f_before <- c(ignore_original["trt", "F value"], day_original["trt", "F value"])
f_after <- c(ignore_shifted["trt", "F value"], day_shifted["trt", "F value"])
force_compare <- data.frame(模型 = c("忽略日期", "保留日期"),
                         原误差均方 = mse_before, 改后误差均方 = mse_after,
                         原处理F = f_before, 改后处理F = f_after)
force_compare
# 加10 N时，忽略日期的误差均方从16.70变为30.95。保留日期时两次均为1.825 N²。
# 本实验设计时按天分了区组，正式分析保留日期。不要按哪个P值更小来选模型。

# 4. 教材原例里怎样认出区组和实验单位？（表4） ----
# 颜艳、王彤主编《医学统计学》第5版，例4-3、例4-4。三种补充剂在每个三联体内各分给一人。
# 每行一名孕妇，weight 是她所生新生儿的出生体重（g）。用原始分配，不必重新抽签。
birth <- read.csv(file.path(data_dir, "birth_weight.csv"))
head(birth)
# 区组编号只表示类别。把它设为因子，让各个三联体有各自的平均水平。
# levels 指定补充剂的顺序，按默认编码把A作为参照组。
birth$block <- factor(birth$block, levels = 1:10)
birth$supplement <- factor(birth$supplement, levels = c("A", "B", "C"))
counts <- table(birth$block, birth$supplement)
counts
# 每行一个三联体，每列一种补充剂。原例中每格均为1，才能按下面的方式逐行作差。

# 5. 先在每个区组内做差，再求平均，结果是多少？（表4、图2） ----
# tapply 按区组和补充剂把出生体重排成10行3列。每格只有一人，取均数仍为原读数。
wide <- with(birth, tapply(weight, list(block, supplement), mean))
# 逗号前留空表示取全部行。两列按相同的区组编号相减。
diff_BA <- wide[, "B"] - wide[, "A"]
table4 <- cbind(wide, B_minus_A = diff_BA)
table4
# 第1行是3500减3300，等于200 g。再看看第2行，哪一名新生儿更重？

block_means <- rowMeans(wide)
block_means
# 比较第9和第10行的均数，能看出为什么有必要保留三联体编号。
treat_means <- colMeans(wide)
treat_means
# 十个区组内A、B各一人，各个区组在两个处理均数中所占的权重一样。
two_differences <- c(先相减再平均 = mean(diff_BA),
                     先平均再相减 = treat_means[["B"]] - treat_means[["A"]])
two_differences
# 两种算法都得到−392 g。既然点估计相同，区组编号还有什么用？

# 6. 均数差没变，标准误为什么变了？（表5、式1） ----
# lm 的公式左边是出生体重，右边写入影响平均水平的因素。
# m0 暂时遮住区组编号作对照。m1 保留原设计，假定补充剂间的平均差在各区组相同。
m0 <- lm(weight ~ supplement, data = birth)
m1 <- lm(weight ~ block + supplement, data = birth)

# 两个条件用 & 连接，只选中第9区组的A。fitted 取拟合值，residuals 取实测值减拟合值。
is_9A <- birth$block == "9" & birth$supplement == "A"
case_9A <- data.frame(
  模型 = c("忽略区组", "保留区组"),
  实测值_g = birth$weight[is_9A],
  拟合值_g = c(fitted(m0)[is_9A], fitted(m1)[is_9A]),
  残差_g = c(residuals(m0)[is_9A], residuals(m1)[is_9A])
)
case_9A
# 同一个3700 g，忽略区组时残差是212 g。考虑第9区组整体偏高后，残差约为−95.67 g。

# 每个模型都用30个读数。将残差各自平方再相加，得到误差平方和SSE。
SSE <- c(sum(residuals(m0)^2), sum(residuals(m1)^2))
# df.residual 返回误差自由度。保留10个区组的相对偏移要多用9个自由度。
df <- c(df.residual(m0), df.residual(m1))
MSE <- SSE / df
# A、B各有10人。两个均数各贡献一份 MSE/10，开平方后标准误的单位是克。
n_block <- nrow(wide)
SE <- sqrt(2 * MSE / n_block)
comparison <- data.frame(模型 = c("忽略区组", "保留区组"), SSE, df, MSE, SE)
comparison

# 对照表5。按行名选B相对于A的系数，再按列名取估计值及其标准误。
cols <- c("Estimate", "Std. Error")
coef(summary(m0))["supplementB", cols]
coef(summary(m1))["supplementB", cols]
# Estimate 都是−392 g。Std. Error 从136.30 g降到104.21 g，差别来自误差均方。

# 7. 整体F、事先指定的一对、全部三对各回答什么？ ----
# 在区组加性模型下，经典F检验还假定误差独立、近似正态、方差相等。
# anova 返回方差分析表。读 supplement 行，检验三种补充剂对应的总体均数是否相等。
fit <- aov(weight ~ block + supplement,
           data = birth)
tab <- anova(fit)
tab
# 读补充剂行，F(2,18)约为9.506，P约为0.00152。整体检验不能告诉我们哪一对有差异。
# 下面提取未舍入的数值，用于和后面三对比较的误差来源核对。
mse <- tab["Residuals", "Mean Sq"]
df_error <- tab["Residuals", "Df"]
f_value <- tab["supplement", "Mean Sq"] / mse
p_value <- tab["supplement", "Pr(>F)"]
overall <- data.frame(误差均方 = mse, 误差自由度 = df_error, F = f_value, P = p_value)
overall

# 如果只预先指定B减A，confint 给出这一对的单个95%置信区间。
single_ci <- confint(m1, "supplementB", level = 0.95)
single_ci

# 本题还要求同时比较三对。用同一模型的误差均方和18个误差自由度。
# group = FALSE 逐对列出差值、调整后的P值和同时置信区间。第二个参数指定要比较的因素。
pairs <- HSD.test(fit, "supplement", group = FALSE)
pairs$comparison
# 先看行名。A - B 的 difference 是392 g，pvalue约为0.0039。与表4的B减A方向相反。

# group = TRUE 用字母概括三对比较。共享字母表明本次比较未检出差异，不能据此断定等效。
letters_out <- HSD.test(fit, "supplement", group = TRUE)
letters_out$groups
# 把 groups 列与前面的 pvalue 列对照。A标a，B和C都标b，哪两组共享字母？

# 同第14课的 TukeyHSD 对照。B-A 与 A-B 相反，差值变号，区间两端也要交换并变号。
pairs_all <- TukeyHSD(fit, "supplement", conf.level = 0.95)
pairs_all$supplement
# 看 B-A 的 lwr 和 upr。三对同时区间与 single_ci 相比，哪一个更宽？
