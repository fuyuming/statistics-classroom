# 统计课堂61　同一批记录，交换因素的顺序，为什么平方和变了？
# 用 RStudio 打开“统计课堂61.Rproj”，从第1节起运行。单独运行对象名就能看结果。
# 第1节就用 car，若尚未安装，在控制台运行一次 install.packages("car")。
# 下面显式保留分类变量，所有比较使用相同的行。原始 CSV 始终保留完整数据。

# 1. 30名孕妇，先放区组还是先放补充剂？ ----
# 让控制台显示足够多的有效数字，以免较大的平方和只显示整数。
options(digits = 10)
birth <- read.csv("数据/birth_weight.csv")
# 1到10是匹配区组的编号。设成因子，才会给各区组单独估计均数偏移。
birth$block <- factor(birth$block)
birth$supplement <- factor(birth$supplement)
# 先用 table 确认每个区组内 A、B、C 各1人。这样 xtabs 的每格合计就是那名新生儿的体重。
with(birth, table(block, supplement))
# rowMeans 横着算区组均数。colMeans 竖着算各列均数。
# 每行人数相等，所以10个区组均数的平均正好等于30名新生儿的总均数。
cell1 <- with(birth, xtabs(weight ~ block + supplement))
table1 <- cbind(cell1, Mean = rowMeans(cell1))
table1 <- rbind(table1, Mean = colMeans(table1))
round(table1, 2)
# S 表示补充剂，B 表示区组。核对三组均数和总均数，平方和从未舍入值计算。
group_mean <- with(birth, tapply(weight, supplement, mean))
grand_mean <- mean(birth$weight)
group_mean
grand_mean
ss_full_by_hand <- 10 * sum((group_mean - grand_mean)^2)
round(ss_full_by_hand, 2)
# 每行都有3人。每列减同一个10行的均数向量，每个人都减去了本行的均数。
block_mean <- rowMeans(cell1)
# 区组间平方和衡量行均数的差异。区组内30个差值的平方和是只考虑区组时的误差平方和。
ss_block <- 3 * sum((block_mean - grand_mean)^2)
rss_block <- sum((cell1 - block_mean)^2)
round(c(block = ss_block, within_block = rss_block), 2)
s30 <- aov(weight ~ supplement + block, data = birth)
b30 <- aov(weight ~ block + supplement, data = birth)
# summary() 给出方差分析表，[[1]] 取出这张表。补充剂先放时看第1行，后放时看第2行。
full_ss <- c(S_first = summary(s30)[[1]][1, "Sum Sq"],
             S_last = summary(b30)[[1]][2, "Sum Sq"],
             II = car::Anova(s30, type = 2)["supplement", "Sum Sq"],
             III = car::Anova(s30, type = 3)["supplement", "Sum Sq"])
round(full_ss, 2)
# 同时考虑区组和补充剂后，误差平方和为977340。
sum(residuals(b30)^2)

# 2. 只让第1区组A的出生体重缺失，为什么这一行的平方和变了？ ----
# 3300 g 在表中出现了不止一次。用区组和补充剂定位，再核对体重，不能按体重整列删除。
one <- birth$block == 1 &
       birth$supplement == "A"
birth[one, ]
# !one 表示保留其余记录。仅作假设缺失演示，原对象 birth 仍有30行。
d <- birth[!one, ]
with(d, table(block, supplement))
# 第1区组只剩B、C，用两条记录的均数说明缺失后的区组信息。
block1_BC_mean <- mean(d$weight[d$block == 1])
block1_BC_mean
s <- aov(weight ~ supplement + block,
         data = d)
b <- aov(weight ~ block + supplement,
         data = d)
# 只看前两列，即自由度 Df 和平方和 Sum Sq。再按相同来源对齐。
summary(s)[[1]][, 1:2]
summary(b)[[1]][, 1:2]
# 左边补充剂在第1行，右边在第2行。第三行 Residuals 是误差。
terms_b <- c("supplement", "block", "Residuals")
order_ss <- cbind(S_first = summary(s)[[1]][1:3, "Sum Sq"],
                  S_last = summary(b)[[1]][c(2, 1, 3), "Sum Sq"])
rownames(order_ss) <- terms_b
round(order_ss, 2)
# 因素都放入后，两种顺序给每个人的残差相同，允许有计算机舍入误差。
same_residuals <- all.equal(residuals(s), residuals(b))
same_residuals

# 3. 两个顺序平方和分别是哪两个残差平方和之差？ ----
# 右侧的1表示只用总均数。residuals() 取出残差，逐个平方后用 sum() 相加。
m0 <- aov(weight ~ 1, data = d)
ms <- aov(weight ~ supplement, data = d)
mb <- aov(weight ~ block, data = d)
rss <- c(
  mean_only = sum(residuals(m0)^2),
  S_only = sum(residuals(ms)^2),
  B_only = sum(residuals(mb)^2),
  both = sum(residuals(b)^2))
round(as.matrix(rss), 2)
# 用29条记录的区组均数手算。ave() 将每个区组的均数填回该区组内的每一行。
means29 <- with(d, ave(weight, block, FUN = mean))
means29[1:5]
sum((d$weight - means29)^2)
# 首先加入补充剂，从总平方和开始扣。最后加入补充剂，从只含区组的RSS开始扣。
extra_ss <- c(S_first = sum(residuals(m0)^2) - sum(residuals(ms)^2),
              S_last = sum(residuals(mb)^2) - sum(residuals(b)^2))
round(extra_ss, 2)
# 此例是可估计的加性模型。Ⅱ、Ⅲ型的补充剂行都与 S_last 对应。
adjusted <- c(II = car::Anova(s, type = 2)["supplement", "Sum Sq"],
              III = car::Anova(s, type = 3)["supplement", "Sum Sq"])
round(adjusted, 2)
# 顺序平方和逐项累加可回到总平方和。分别调整后，这种等式通常不成立。
sum_check <- c(total = sum(residuals(m0)^2), sequential = sum(summary(s)[[1]][["Sum Sq"]]),
               adjusted = sum(car::Anova(s, type = 2)[["Sum Sq"]]))
round(sum_check, 2)

# 4. 27名产妇，交互作用显著就意味着顺序重要吗？ ----
pain <- read.csv("数据/analgesic.csv")
# 剂量看作类别，不预设镇痛时间随剂量呈直线变化。A用mg，B用微克。
pain$A <- factor(pain$A)
pain$B <- factor(pain$B)
# 对三个水平，前两个水平各用一列，第三个水平在两列都是-1。每列编码和为0。
# 在含交互项的模型里，Ⅲ型主效应便比较另一因素各水平等权平均后的均数。
contrasts(pain$A) <- contr.sum(3)
contrasts(pain$B) <- contr.sum(3)
contrasts(pain$A)
with(pain, table(A, B))
mean27 <- with(pain, tapply(duration, list(A, B), mean))
round(mean27, 2)
# 第3行减第1行，分别在三列看A药5 mg与1 mg的差。
round(mean27[3, ] - mean27[1, ], 2)
# 星号展开为 A + B + A:B。冒号表示交互项，两种顺序都把它放在最后。
ab27 <- aov(duration ~ A * B, data = pain)
ba27 <- aov(duration ~ B * A, data = pain)
terms_a <- c("A", "B", "A:B")
ss27 <- cbind(A_first = summary(ab27)[[1]][1:3, "Sum Sq"],
              B_first = summary(ba27)[[1]][c(2, 1, 3), "Sum Sq"],
              II = car::Anova(ab27, type = 2)[terms_a, "Sum Sq"],
              III = car::Anova(ab27, type = 3)[terms_a, "Sum Sq"])
rownames(ss27) <- terms_a
round(ss27, 2)
summary(ab27)[[1]][3, ]
# 用两个均方之比复算交互检验。分子4个自由度，分母来自9格各3人。
f_ab <- (ss27["A:B", "II"] / 4) / (sum(residuals(ab27)^2) / 18)
p_ab <- pf(f_ab, 4, 18, lower.tail = FALSE)
c(F = f_ab, P = p_ab)

# 5. 只让左上格的105分钟缺失，哪些检验开始分开？ ----
# 另一个剂量组合也有105分钟，务必同时限定A和B。原始对象 pain 不变。
omit <- pain$A == "1" & pain$B == "5" &
        pain$duration == 105
pain[omit, ]
p26 <- pain[!omit, ]
n26 <- with(p26, table(A, B))
n26
ab <- aov(duration ~ A * B, data = p26)
ba <- aov(duration ~ B * A, data = p26)
# 下标按行名取值，Ⅲ型表中的截距不参与比较。反向拟合的交互项叫 B:A。
ii <- car::Anova(ab, type = 2)
iii <- car::Anova(ab, type = 3)
ss26 <- cbind(A_first = summary(ab)[[1]][1:3, "Sum Sq"],
              B_first = summary(ba)[[1]][c(2, 1, 3), "Sum Sq"],
              II = ii[terms_a, "Sum Sq"], III = iii[terms_a, "Sum Sq"])
rownames(ss26) <- terms_a
round(ss26, 2)
# 正文只截取Ⅱ型和Ⅲ型两列，按名称核对交互项。
term <- c("A", "B", "A:B")
ss <- data.frame(II = ii[term, "Sum Sq"], III = iii[term, "Sum Sq"], row.names = term)
round(ss, 2)
# A先入，比较总均数与只用A。A后入，比较只用B与A+B，不用交互项调整A。
base26 <- aov(duration ~ 1, data = p26)
a26 <- aov(duration ~ A, data = p26)
b26 <- aov(duration ~ B, data = p26)
add26 <- aov(duration ~ A + B, data = p26)
rss26 <- c(mean_only = sum(residuals(base26)^2), A = sum(residuals(a26)^2), B = sum(residuals(b26)^2),
           additive = sum(residuals(add26)^2), interaction = sum(residuals(ab)^2))
round(rss26, 4)
c(A_first = sum(residuals(base26)^2) - sum(residuals(a26)^2),
  A_after_B = sum(residuals(b26)^2) - sum(residuals(add26)^2),
  AB = sum(residuals(add26)^2) - sum(residuals(ab)^2))
# Ⅲ型的等权指每行三个剂量均数各占1/3。先算行平均，再检验三个行平均是否相同。
cell26 <- with(p26, tapply(duration, list(A, B), mean))
row26 <- rowMeans(cell26)
round(cell26, 2)
round(row26, 4)
# 对照第一行的两种平均。前者按8名产妇逐人平均，后者给三个B剂量相同权重。
mean(p26$duration[p26$A == "1"])
row26[1]
# 进阶核对。每格均数的方差是共同误差方差的1/n。三个独立均数各乘1/3，
# 因此行平均的方差系数是三个1/n之和除以9。系数越小，该行平均估计得越精确。
variance_factor <- rowSums(1 / n26) / 9
precision <- 1 / variance_factor
center <- weighted.mean(row26, precision)
ss_A_III <- sum(precision * (row26 - center)^2)
precision
center
ss_A_III
# 已由行平均算出限制三行相等时增加的误差平方和。再和软件输出的Ⅲ型A行核对。
rss_equal <- sum(residuals(ab)^2) + ss_A_III
c(equal_rows = rss_equal, free_rows = sum(residuals(ab)^2),
  by_hand = ss_A_III, by_car = ss26["A", "III"])

# 6. 同一份 aov 结果，summary 和 car::Anova 默认检验什么？ ----
# 沿用第2节的 s 和 b。两者只交换了区组和补充剂的顺序。
# summary 按公式顺序。car::Anova 默认Ⅱ型，按行名找到补充剂。
base_defaults <- rbind(
  summary = c(summary(s)[[1]][1, "Sum Sq"], summary(b)[[1]][2, "Sum Sq"]),
  car = c(car::Anova(s)["supplement", "Sum Sq"], car::Anova(b)["supplement", "Sum Sq"]))
colnames(base_defaults) <- c("S_first", "S_last")
round(base_defaults, 2)
# 先核对目标。这里要比较控制区组后的三种补充剂，故明写Ⅱ型。
adj <- car::Anova(s, type = 2)
result <- t(adj["supplement", ])
round(result, 6)
# 组间2个自由度。29人扣除总均数1、区组9、补充剂2，余17个误差自由度。
F_s <- (adj["supplement", "Sum Sq"] / 2) / (sum(residuals(s)^2) / 17)
P_s <- pf(F_s, 2, 17, lower.tail = FALSE)
c(F = F_s, P = P_s)
# 练习：把第2节条件中的区组1改成4（也为3300 g），再依次运行第2、3、6节。
# 先预测：三个补充剂组各自的人数不变，只有缺记录的区组变了，哪些结果会变？
