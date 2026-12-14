# 1. 看懂数据中的一行和九种剂量组合 ----
# 用 RStudio 打开“统计课堂61.Rproj”。第一次使用先在控制台运行 install.packages("car")。
# 在脚本里按节运行。对象名独占一行，运行该行即可查看结果。
pain <- read.csv("数据/analgesic.csv")
# A 的单位是 mg，B 的单位是 μg，duration 是镇痛时间（分钟）。
# 只比较剂量水平，不假定每增加1个单位剂量，时间都改变相同的分钟数。
pain$A <- factor(pain$A)
pain$B <- factor(pain$B)
# 各水平按行编码为 (1,0)、(0,1)、(-1,-1)。每列相加为0。
# 这样在含交互项的模型中，A 的Ⅲ型检验比较三个B剂量等权平均后的行均数。
contrasts(pain$A) <- contr.sum(3)
contrasts(pain$B) <- contr.sum(3)
contrasts(pain$B)
n27 <- with(pain, table(A, B))
n27
# tapply 在同一剂量组合内求平均。第一行第一格是 (105+80+65)/3。
cell27 <- with(pain, tapply(duration, list(A, B), mean))
round(cell27, 2)
# 同一列内用5 mg组减去1 mg组，三列结果分别为26.67、−5.00、91.67分钟。
round(cell27[3, ] - cell27[1, ], 2)

# 2. 每格3人，有交互作用时三类平方和会不同吗？ ----
# A * B 展开为 A + B + A:B，星号在公式中包括两个主效应及交互项。
ab27 <- aov(duration ~ A * B, data = pain)
ba27 <- aov(duration ~ B * A, data = pain)
term <- c("A", "B", "A:B")
# 交换顺序后第二张表先列B，再列A。按2、1、3取行，对齐A、B、交互项。
ss27 <- cbind(
  A_first = summary(ab27)[[1]][1:3, "Sum Sq"],
  B_first = summary(ba27)[[1]][c(2, 1, 3), "Sum Sq"],
  II = car::Anova(ab27, type = 2)[term, "Sum Sq"],
  III = car::Anova(ab27, type = 3)[term, "Sum Sq"])
rownames(ss27) <- term
round(ss27, 2)
# 比较A药三行，每行9人。三个行均数分别减去总均数，平方后乘9再相加。
row27 <- rowMeans(cell27)
grand27 <- mean(pain$duration)
ss_A27 <- 9 * sum((row27 - grand27)^2)
round(ss_A27, 2)
# 交互作用的自由度是 (3−1)×(3−1)，误差自由度是9×(3−1)。
# F为两个均方之比，pf 的 lower.tail = FALSE 取右尾概率。
f_ab <- (ss27["A:B", "II"] / 4) / (sum(residuals(ab27)^2) / 18)
p_ab <- pf(f_ab, 4, 18, lower.tail = FALSE)
c(F = f_ab, P = p_ab)

# 3. 只让左上格的105分钟缺失，在同样的26人中交换顺序 ----
# 原始记录中有两个105。用两个剂量和时间一起定位，只排除左上格的那个人。
omit <- pain$A == "1" & pain$B == "5" &
        pain$duration == 105
pain[omit, ]
p26 <- pain[!omit, ]
n26 <- with(p26, table(A, B))
n26
ab <- aov(duration ~ A * B, data = p26)
ba <- aov(duration ~ B * A, data = p26)
# summary 默认给顺序平方和。[[1]] 取方差分析表，[, 1:2] 保留自由度与平方和。
# 两张表都按行名找A。A先放为6818.48，A后放为7634.75，最后的残差平方和相同。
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
# A先放，拿只用总均数的RSS减去只考虑A的RSS。A后放，先有B，再加入A。
# 交互项在两种顺序下都最后加入，两次都从同一个加性模型开始。
extra <- c(A_first = rss[[1]] - rss[[2]], A_after_B = rss[[3]] - rss[[4]],
           interaction = rss[[4]] - rss[[5]])
round(extra, 2)
# 完整模型的三项相同。交换A与B的先后，最后每个人的估计值都不变。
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
ss26 <- cbind(A_first = summary(ab)[[1]][1:3, "Sum Sq"],
              B_first = summary(ba)[[1]][c(2, 1, 3), "Sum Sq"], ss)
rownames(ss26) <- term
round(ss26, 2)
# 两次计算的分母都是含交互项的误差均方。26人减9个格均数，留下17个误差自由度。
mse26 <- rss["full"] / 17
f_A <- unlist(ss26["A", ]) / 2 / as.numeric(mse26)
round(f_A, 4)

# 4. 同一行，按人数平均与按三个剂量等权平均差多少？ ----
cell26 <- with(p26, tapply(duration, list(A, B), mean))
round(cell26, 2)
first_by_person <- mean(p26$duration[p26$A == "1"])
row26 <- rowMeans(cell26)
first_by_person
round(row26, 4)
# 三个格均数相互独立，各占1/3。方差系数等于三个1/n相加后除以9。
# 行内按剂量等权，合并行均数时按精度加权。不要把两步混为一谈。
variance_factor <- rowSums(1 / n26) / 9
precision <- 1 / variance_factor
center <- weighted.mean(row26, precision)
ss_A_III <- sum(precision * (row26 - center)^2)
precision
center
ss_A_III
# 让三个行平均相同后，RSS增加的就是A的Ⅲ型平方和。对照手算和软件给出的7274.72。
rss_equal <- as.numeric(rss["full"]) + ss_A_III
c(equal_rows = rss_equal, free_rows = as.numeric(rss["full"]),
  by_hand = ss_A_III, by_car = ss26["A", "III"])
