# 统计课堂 64　交叉设计中，为什么一半先用A，另一半先用B？（UTF-8）
# 颜艳、王彤《医学统计学》第5版，例4-6，表4-14。原表未标读数单位。
# 双击同目录的 Rproj，打开本文件，先做分配演示，再按问题1至6分析原表。
# 先用每份的A−B作检验，再用20个读数拟合模型，核对两种方法的F和P。
# 也可在本目录运行 Rscript --vanilla run64.R。结果出现在控制台，不改CSV。

# 设计演示　测定前，怎样随机决定哪5份先用A？ ----
# 这一节单独运行。首次使用请在控制台运行 install.packages("agricolae")。
# 先给10份新样本编号，每份只抽一次，抽中的是两期完整顺序。
library(agricolae)
orders <- c("AB", "BA")
# r=5保证每种顺序各5份。seed固定抽签结果，便于复算。
# 改成65，看看哪些样本换了顺序，AB与BA的份数有没有变。
plan <- design.crd(orders, r = 5,
                   seed = 64)
# book按抽签次序列出结果。orders列与事先确定的编号逐行对应。
book <- plan$book
allocation <- data.frame(
  id = 1:10, order = book$orders
)
allocation
# order第一位是第1期，第二位是第2期。table数出两种顺序各有多少份。
counts <- table(allocation$order)
counts
# 本节只示范如何安排新试验。教材2号实际先用B，下面始终读原始CSV。
# 已完成的试验直接从问题1开始，用基础R即可，不依赖本节任何对象。

# 问题1　2号的A读数究竟在哪一列？ ----
x <- read.csv("crossover.csv")
preview <- head(x, 2)
preview
# sequence 是每份样本的测定顺序。原表第一行是AB，第二行是BA。
# 这份表没有缺失值。每个编号应有两期读数，顺序只能是AB或BA。
# 先取“第1期减第2期”，再把BA各行的符号反过来，保证都是A减B。
ab <- x$sequence == "AB"
d <- x$period1 - x$period2
# !ab 选中顺序为BA的行，只把这些行的差值反号。
d[!ab] <- -d[!ab]
diff_table <- data.frame(x, d)
diff_table
# 原表核对1号为−10、2号为−5。tapply 对d按顺序分组，分别求均数。
by_seq <- tapply(d, x$sequence, mean)
by_seq

# 问题2　怎样把两种效应分开？ ----
# 共同的阶段差在AB中带负号，在BA中带正号。两个均数相加可抵消阶段差。
# 按顺序名称取数。用双方括号拿到单个数值，不带原标签。
m_ab <- by_seq[["AB"]]
m_ba <- by_seq[["BA"]]
liquid_diff <- (m_ab + m_ba) / 2
period_diff <- (m_ba - m_ab) / 2
estimate <- c(A_B = liquid_diff, P2_P1 = period_diff)
estimate
# 还可以直接按测定期核对第二个数。这一步利用了两种顺序人数相同。
change <- x$period2 - x$period1
mean_change <- mean(change)
mean_change
# 对照 estimate 的 P2_P1。原表中两种算法均得到9.9。

# 问题3　误差有多大？十个差值应减去哪个均数？ ----
# ave 把各组均数填回该组的每一行。原表1号与−16.2比，2号与3.6比。
center <- ave(d, x$sequence, FUN = mean)
deviation <- d - center
sq <- deviation^2
ss <- tapply(sq, x$sequence, sum)
ss
# 10个差值拟合两个均数。每个顺序组各剩4个自由度。
N <- nrow(x)
df_error <- N - 2
within_ss <- sum(ss)
s2 <- within_ss / df_error
# 两组独立，两个均数的方差相加。和或差再除以2，方差都要除以4。
# 求和时TRUE算1、FALSE算0，因此可数出AB组人数。
n_ab <- sum(ab)
n_ba <- N - n_ab
var_est <- s2 * (1 / n_ab + 1 / n_ba) / 4
se <- sqrt(var_est)
se

# 另看分配比例。仍有10份，假定差值方差相同，用上面估计的s2比较精度。
# 这是事先比较两种方案，原来的读数和AB、BA标签都不动。
var82 <- s2 * (1 / 8 + 1 / 2) / 4
se82 <- sqrt(var82)
allocation_se <- c(equal = se, eight_two = se82)
allocation_se
# equal是原表的5与5，eight_two是8与2。标准误越小，估计越精确。

# 问题4　两个差各自的95%置信区间与双侧P值是多少？ ----
# 分别检验液体差和阶段差为0。假定各人的差值独立，组内正态、两组方差相同。
# pt 默认给左尾概率。取负的绝对值找到左端，再乘2合并两个尾部。
t_value <- estimate / se
distance <- abs(t_value)
one_tail <- pt(-distance, df = df_error)
p <- 2 * one_tail
# 两项分别按0.05检验。置信水平为1减去检验水准。
alpha <- 0.05
confidence <- 1 - alpha
# 双侧区间把0.05平分到两端。qt 按左侧累计概率0.975找正临界值。
left_prob <- 1 - alpha / 2
critical <- qt(left_prob, df = df_error)
lower <- estimate - critical * se
upper <- estimate + critical * se
# 这里每项检验只比较一个差是否为0，分子自由度为1，所以F等于t的平方。
F_value <- t_value^2
tests <- data.frame(estimate, lower, upper, t_value, F_value, p)
tests
# A_B是A减B，P2_P1是第2期减第1期。lower和upper是两项区间的下限与上限。
# 以下判定用未舍入数值。positive为 TRUE 表示估计值大于0。
# reject为 TRUE 表示按当前水准拒绝差为0的原假设。FALSE不能证明等效。
positive <- estimate > 0
reject <- p < alpha
covers_zero <- lower <= 0 & upper >= 0
decision <- data.frame(estimate, positive, confidence, covers_zero, p, reject)
decision
# 原表A_B区间含0，P2_P1区间不含0。改变输入后重看decision，别沿用原表结论。

# 问题5　怎样让20个读数各占一行，仍能看出每一对是谁？ ----
# rep 的 each=2 使每个编号连写两次。用factor告诉R编号只是分类标签。
ids <- rep(x$id, each = 2)
id <- factor(ids)
stages <- rep(1:2, N)
period <- factor(stages)
# ifelse 对原表逐行判断。rbind把两期上下叠放，每列是一人。
# 按列读出就依次是1号的两次、2号的两次……液体与读数按同一顺序排。
first <- ifelse(ab, "A", "B")
second <- ifelse(ab, "B", "A")
pair <- rbind(first, second)
liquid <- factor(pair)
obs <- rbind(x$period1, x$period2)
value <- as.vector(obs)
long <- data.frame(id, period, liquid, value)
long_preview <- head(long, 4)
long_preview
# 核对2号两行，第1期用B，第2期用A。

# 问题6　原始读数的方差分析与差值法是否吻合？ ----
# id 留住配对，period 表示测定阶段，liquid 表示闪烁液。
# AB和BA各5人，控制id后阶段与液体的比较相互平衡。
# lm按受试者、阶段、液体拟合加性模型。anova按公式顺序计算各项平方和。
fit <- lm(value ~ id + period + liquid, data = long)
tab <- anova(fit)
tab
# 原表转为数据框后，只显示两项检验和误差，保留自由度、均方、F与右尾P。
full <- as.data.frame(tab)
rows <- c("period", "liquid", "Residuals")
cols <- c(1, 3:5)
part <- full[rows, cols]
anova_view <- round(part, 4)
anova_view
# 对照正文图6。每一项的均方除以Residuals行的均方，就得到该项的F。
# 原表的Residuals行有8个自由度，均方49.375，是差值合并方差的一半。
# 用行名匹配tests，别把两张表的第一行直接对齐。两种方法的F和P各应相同。
order_in_tab <- c("liquid", "period")
from_table <- full[order_in_tab, "F value"]
p_from_table <- full[order_in_tab, "Pr(>F)"]
comparison <- data.frame(F_value, from_table, p, p_from_table)
comparison
# 横着读每行。前两列比较F，后两列比较P，分别应当相等（容许浮点舍入误差）。
