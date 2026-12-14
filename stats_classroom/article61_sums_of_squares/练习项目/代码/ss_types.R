# 统计课堂61 | 改变A和B的顺序，平方和与F值怎样变化？（UTF-8）
# 颜艳、王彤《医学统计学》第5版，例11-2、表11-7，第178—179页。
# 用 RStudio 打开“统计课堂61.Rproj”。首次使用时在控制台运行 install.packages("car")。
# 按1至4节运行。点选单独一行的对象名查看结果。整份 Source 后在 Environment 中找对象。
# 只读取 数据/analgesic.csv，不写文件。原题结果见 运行结果/R.txt。

# 1. 两种剂量怎样组成9组？每组有几名产妇？ ----
pain <- read.csv("数据/analgesic.csv")
# names 查看字段，head 只取开头几行。每行是一名产妇，前3行属于同一组合。
names(pain)
head(pain, 6)
# A 的单位是 mg，B 的单位是 μg，duration 是镇痛时间（分钟）。
# 只比较剂量水平，不假定每增加1个单位剂量，时间都改变相同的分钟数。
pain$A <- factor(pain$A)
pain$B <- factor(pain$B)
# 各水平按行编码为 (1,0)、(0,1)、(-1,-1)。每列相加为0。
# 这样在含交互项的模型中，A 的Ⅲ型检验比较三个B剂量等权平均后的行均数。
contrasts(pain$A) <- contr.sum(3)
contrasts(pain$B) <- contr.sum(3)
contrasts(pain$B)
# table 按A分行、B分列数人数。with 让我们能直接用表里的列名。
n27 <- with(pain, table(A, B))
n27
# tapply 在同一剂量组合内求平均。第一行第一格是 (105+80+65)/3。
cell27 <- with(pain, tapply(duration, list(A, B), mean))
round(cell27, 2)
# 同一列内用5 mg组减去1 mg组，三列结果分别为26.67、−5.00、91.67分钟。
# [3, ] 取第3行的全部列。round 只控制本次显示，后续用原精度。
a_difference <- cell27[3, ] - cell27[1, ]
round(a_difference, 2)
# 试一试：把第3行换为第2行。现在比较的是A药的哪两个剂量？

# 2. 每格3人，有交互作用时三类平方和会不同吗？ ----
# A * B 展开为 A + B + A:B，星号在公式中包括两个主效应及交互项。
ab27 <- aov(duration ~ A * B, data = pain)
ba27 <- aov(duration ~ B * A, data = pain)
# summary 的第1个元素是方差分析表，Sum Sq 这一列给出Ⅰ型平方和。
tab_ab27 <- summary(ab27)[[1]]
tab_ba27 <- summary(ba27)[[1]]
# car::Anova 中的 type 选检验方式。两次使用同一个含交互项的模型。
ii27 <- car::Anova(ab27, type = 2)
iii27 <- car::Anova(ab27, type = 3)
term <- c("A", "B", "A:B")
# B先放时，A在第2行、B在第1行。先按2、1、3取行，再并排比较同一个效应。
order_ba <- c(2, 1, 3)
ss27 <- cbind(
  A_first = tab_ab27[1:3, "Sum Sq"],
  B_first = tab_ba27[order_ba, "Sum Sq"],
  II = ii27[term, "Sum Sq"],
  III = iii27[term, "Sum Sq"])
rownames(ss27) <- term
round(ss27, 2)
# 核对A行。每个A剂量有9人，行均数与总均数之差的平方要乘这9人。
row27 <- rowMeans(cell27)
grand27 <- mean(pain$duration)
people_per_row <- rowSums(n27)
ss_A27 <- sum(people_per_row * (row27 - grand27)^2)
round(ss_A27, 2)

# A的自由度为3−1。27人减去9个格均数，误差自由度为18。
df_A <- nlevels(pain$A) - 1
df_E27 <- df.residual(ab27)
mse27 <- sum(residuals(ab27)^2) / df_E27
# A行的四个平方和依次除以2得到均方，再除以同一个误差均方。
ms_A27 <- ss27["A", ] / df_A
f_A27 <- ms_A27 / mse27
round(f_A27, 4)
# 原题中四列都是8.4702。设计均衡，交互项最后加入，Ⅲ型采用和为零编码。

# 交互项的自由度是 (3−1)×(3−1)。pf 的 lower.tail = FALSE 取F分布右尾概率。
df_AB <- df_A * (nlevels(pain$B) - 1)
ms_AB <- ss27["A:B", "II"] / df_AB
f_ab <- ms_AB / mse27
p_ab <- pf(f_ab, df_AB, df_E27, lower.tail = FALSE)
interaction_test <- c(F = f_ab, P = p_ab)
interaction_test
# 交互作用F约5.073，P约0.00647。回到第1节看A的剂量差随B怎样变化。
# 试一试：把 ss27["A", ] 换成 ss27["B", ]。B的自由度也为2，四个F还相同吗？

# 3. 只让左上格的105分钟缺失，在同样的26人中交换顺序 ----
# 原始记录中有两个105。用两个剂量和时间一起定位，只排除左上格的那个人。
omit <- pain$A == "1" & pain$B == "5" &
        pain$duration == 105
# 方括号内逗号前面选行，后面留空表示保留全部列。!omit 选出其余人。
pain[omit, ]
p26 <- pain[!omit, ]
n26 <- with(p26, table(A, B))
n26
ab <- aov(duration ~ A * B, data = p26)
ba <- aov(duration ~ B * A, data = p26)
# summary 默认给顺序平方和。[[1]] 取方差分析表，[, 1:2] 保留自由度与平方和。
# 两张表都按行名找A。A先放为6818.48，A后放为7634.75，最后的残差平方和相同。
old_digits <- getOption("digits")
options(digits = 8)
summary(ab)[[1]][, 1:2]
summary(ba)[[1]][, 1:2]

# 1 表示只用26人的总均数估计镇痛时间
m0 <- aov(duration ~ 1, data = p26) # 空模型
ma <- aov(duration ~ A, data = p26) # 只看A
mb <- aov(duration ~ B, data = p26) # 只看B

# 加性模型包含A和B，不含交互项
add <- aov(duration ~ A + B, data = p26)

# ab 是上面拟合的完整模型，含A、B和A×B
# 每个模型都取出残差，逐个平方后求和
rss <- c(
  mean_only = sum(residuals(m0)^2),
  A_only = sum(residuals(ma)^2),
  B_only = sum(residuals(mb)^2),
  A_plus_B = sum(residuals(add)^2),
  full = sum(residuals(ab)^2))

# 把五个残差平方和排成一列，保留两位小数
round(as.matrix(rss), 2)
# [[ ]] 按名称取出一个数。A先放，从只用总均数开始。A后放，从只含B开始。
# 交互项在两种顺序下都最后加入，两次都从同一个加性模型开始。
ss_first <- rss[["mean_only"]] - rss[["A_only"]]
ss_after_B <- rss[["B_only"]] - rss[["A_plus_B"]]
ss_interaction <- rss[["A_plus_B"]] - rss[["full"]]
extra <- c(A_first = ss_first, A_after_B = ss_after_B, interaction = ss_interaction)
round(extra, 2)
# 两个完整模型都包含A、B和交互项。交换A与B的先后，每个人的估计值都不变。
# fitted 取每个人的估计值。all.equal 允许浮点舍入误差。
same_fit <- isTRUE(all.equal(fitted(ab), fitted(ba)))
same_fit
# 在同一份含交互项的模型上调用 car::Anova。只取A、B、A:B三行的Sum Sq。
# 计算A的Ⅱ型平方和，只调整B。从mb到add，残差平方和的减少量就是这一项。
# 计算A的Ⅲ型平方和，同时调整B和A×B。本例采用contr.sum，比较三个等权行平均。
ii <- car::Anova(ab, type = 2)
iii <- car::Anova(ab, type = 3)
term <- c("A", "B", "A:B")
ss <- data.frame(
  II = ii[term, "Sum Sq"],
  III = iii[term, "Sum Sq"],
  row.names = term)
round(ss, 2)
# 依次放入两种顺序的Ⅰ型，以及Ⅱ型和Ⅲ型。ss 的两列就是上面的R结果。
tab_ab <- summary(ab)[[1]]
tab_ba <- summary(ba)[[1]]
ss26 <- cbind(A_first = tab_ab[1:3, "Sum Sq"],
              B_first = tab_ba[order_ba, "Sum Sq"], ss)
rownames(ss26) <- term
round(ss26, 2)
# 表3最后一行。总人数改为26，完整模型仍要估计9个格均数，剩17个误差自由度。
df_E26 <- df.residual(ab)
mse26 <- rss[["full"]] / df_E26
# unlist 把A这一行的四列变成带列名的数值向量。
ms_A26 <- unlist(ss26["A", ]) / df_A
f_A <- ms_A26 / mse26
round(f_A, 2)
# 26人时依次约9.23、10.34、10.34、9.85。B先进入时，A的Ⅰ型和Ⅱ型都已调整B。
# 试一试：读B这一行，B的Ⅱ型平方和与哪一个顺序相同？把A行换为B行验证。

# 4. 同一行，按人数平均与按三个剂量等权平均差多少？ ----
cell26 <- with(p26, tapply(duration, list(A, B), mean))
round(cell26, 2)
first_by_person <- mean(p26$duration[p26$A == "1"])
# rowMeans 横向平均三个格均数，给三个B剂量相同权重。
row26 <- rowMeans(cell26)
first_by_person
round(row26, 4)
# 三个格均数相互独立，各占1/3。方差系数等于三个1/n相加后除以9。
# 行内按剂量等权，合并行均数时按精度加权。不要把两步混为一谈。
variance_factor <- rowSums(1 / n26) / 9
precision <- 1 / variance_factor
# weighted.mean 的第二个参数是行权重。人数少的那一行估计精度较低。
center <- weighted.mean(row26, precision)
ss_A_III <- sum(precision * (row26 - center)^2)
precision
center
ss_A_III
# 让三个行平均相同后，RSS增加的就是A的Ⅲ型平方和。对照手算和软件给出的7274.72。
rss_equal <- as.numeric(rss["full"]) + ss_A_III
check_III <- c(by_hand = ss_A_III, by_car = ss26["A", "III"])
round(check_III, 4)
# 试一试：把 first_by_person 筛选的剂量换为 "2.5"，再与 row26[2] 比较。
# 这一行三格人数相等，按人平均与按格平均相同。
# 还原练习前控制台显示的有效数字位数。
options(digits = old_digits)
