# 统计课堂 65　拉丁方设计，为什么每头牛都吃遍5种饲料还不够？（UTF-8）
# 李春喜等《生物统计学》第6版例10-5，表10-12。每行是一头牛一个月的产奶量（kg）。
# 目标是先检查安排，再比较控制牛号、月份后5种饲料的平均月产奶量。
# 打开同目录的统计课堂65.Rproj，在RStudio从问题0按节运行，或运行 Rscript --vanilla run65.R。
# 结果在控制台和工作区。先看两个方向的安排，再核对图4的F和图5的两对区间。脚本不改文件。

# 问题0　试验前怎样给5头牛排出5个月的饲料表？ ----
# 先按问题顺序运行。问题5.1核对教材模型，5.2在同一批记录上比较两个模型。
# 首次在控制台执行 install.packages("agricolae")。只有本节需要这个包。
library(agricolae)
# LETTERS的前5个字母是饲料标签。固定随机种子便于复现图2。
feeds <- LETTERS[1:5]
plan <- design.lsd(feeds, seed = 1405)
# sketch按行显示奶牛、按列显示月份。第2行第4列为A。
plan$sketch
# 这是新试验的安排。已有产奶量的教材数据必须按原来的饲料记录来分析。

# 问题1　怎样核对表2的数据和实际饲喂安排？ ----
# preview显示前5行。第一行是1号牛第1个月吃E，milk_kg是当月产奶量。
x <- read.csv("latin_milk.csv")
preview <- head(x, 5)
preview
# cow与month虽然用数字编码，却分别代表5头牛、5个月份。按分类变量拟合。
x$cow <- factor(x$cow)
x$month <- factor(x$month)
x$feed <- factor(x$feed)
# 先核对每个牛号和月份的组合恰有一条记录，再看两张平衡计数表。
cell_check <- table(x$cow, x$month)
cell_check
row_check <- table(cow = x$cow, feed = x$feed)
column_check <- table(month = x$month, feed = x$feed)
row_check
column_check
# 表2中的牛号和月份分别从1到5。三张表应当都是5行5列，且每格都是1。
# 防止漏记、重复或空产奶量破坏平衡。改数练习只改milk_kg，保留25行。
complete <- complete.cases(x)
n <- nrow(x)
rows_ok <- all(complete)
cells_ok <- all(cell_check == 1)
cows_ok <- all(row_check == 1)
months_ok <- all(column_check == 1)
if (n != 25 || !rows_ok || !cells_ok || !cows_ok || !months_ok) {
  stop("请按表2核对25条记录、缺失值和三个计数表。")
}

# 问题2　如果只是第1月多出50 kg，两种安排各分到多少？ ----
# bonus只表示假设的额外产量，不改动原表。按牛号和月份从题目给定安排取标签。
labels <- LETTERS[1:5]
month_id <- as.integer(x$month)
# 图1左边只按牛分区组。先逐行写出字母，再按行排成矩阵。
block_entries <- c("A", "B", "D", "C", "E",
                       "A", "C", "B", "E", "D",
                       "C", "B", "A", "D", "E",
                       "B", "A", "E", "C", "D",
                       "A", "C", "E", "D", "B")
block_plan <- matrix(block_entries, nrow = 5, byrow = TRUE)
block_plan
# cbind把行号和列号并排放在一起，一行是一条记录的位置。
cow_id <- as.integer(x$cow)
cell_indices <- cbind(cow_id, month_id)
block_order <- block_plan[cell_indices]
bonus <- 50 * (month_id == 1)
# tapply按饲料分组，mean求各饲料分到的平均增量。左边方案为30、10、10、0、0。
block_factor <- factor(block_order, levels = labels)
block_gain <- tapply(bonus, block_factor, mean)
latin_gain <- tapply(bonus, x$feed, mean)
# 两行分别是题目给定的区组安排和教材原表的拉丁方安排。
gain <- rbind(block_gain, latin_gain)
gain
# 两行中各用A列减D列。按牛分区组时，A多赶上了3次高产月份。
gain_gap <- gain[, "A"] - gain[, "D"]
gain_gap

# 问题3　五种饲料的均数各是多少？ ----
y <- x$milk_kg
grand <- mean(y)
cow_means <- tapply(y, x$cow, mean)
month_means <- tapply(y, x$month, mean)
means <- tapply(y, x$feed, mean)
grand
cow_means
month_means
means
# 按标签取一个数，两个方向都让D在前。图3的均数单位为kg。
da <- means[["D"]] - means[["A"]]
dc <- means[["D"]] - means[["C"]]
gaps <- c("D-A" = da, "D-C" = dc)
gaps

# 问题4　怎样由均数算出饲料平方和与F？ ----
# k是完整拉丁方的阶数。每个均数代表k条记录，所以每个因素的离差平方和都要乘k。
k <- nlevels(x$feed)
ss_cow <- k * sum((cow_means - grand)^2)
ss_month <- k * sum((month_means - grand)^2)
ss_feed <- k * sum((means - grand)^2)
ss_total <- sum((y - grand)^2)
# 完整拉丁方中三项正交。剩下的是加性模型的误差平方和。
ss_error <- ss_total - ss_cow - ss_month - ss_feed
df_each <- k - 1
df_total <- n - 1
df_error <- df_total - 3 * df_each
# 每格一条记录，n等于k²。总自由度扣掉三项，各扣k−1。
# 将 k²−1−3(k−1) 因式分解，用第八节给出的公式再算一次。
df_formula <- (k - 1) * (k - 2)
df_check <- c(by_subtraction = df_error, by_formula = df_formula)
df_check
source_names <- c("cow", "month", "feed", "error")
ss <- c(ss_cow, ss_month, ss_feed, ss_error)
df <- c(df_each, df_each, df_each, df_error)
ms <- ss / df
manual <- data.frame(ss, df, ms, row.names = source_names)
manual
# 若五个总体均数相同，饲料均方和误差均方都估计误差方差。
mse <- ss_error / df_error
feed_ms <- ss_feed / df_each
f_hand <- feed_ms / mse
# 取F分布的右尾，依次给分子与分母自由度。这里分别为4和12。
p_hand <- pf(f_hand, df_each, df_error, lower.tail = FALSE)
hand <- c(F = f_hand, P = p_hand)
hand

# 问题5.1　用25条原始记录拟合模型，图4的feed行和手算一致吗？ ----
# 每头牛、每个月各有自己的基础水平。假定交互和上期残留可忽略，
# 误差独立、正态且等方差。前两项是按设计控制的，保留在模型中。
fit <- aov(milk_kg ~ cow + month + feed, data = x)
tab <- anova(fit)
full <- as.data.frame(tab)
# 先看包括均方的全部列，再按正文保留自由度、平方和、F、P。
full
# 方括号内，逗号前留空表示取所有行，后面列出要看的4列。
view <- full[, c(1, 2, 4, 5)]
round(view, 7)
# 不用舍入后的数字做决定。两行分别是手算和模型给出的F及其右尾概率。
from_model <- c(F = full["feed", "F value"], P = full["feed", "Pr(>F)"])
comparison <- rbind(hand, from_model)
comparison
alpha <- 0.05
# alpha是事先选定的检验水准。TRUE只说明有差异，不能指出具体哪一对不同。
reject_equal <- from_model[["P"]] < alpha
reject_equal

# 问题5.2　加入月份后，误差均方一定会减小吗？ ----
# 保持读数、牛号和饲料不变，另拟合一个省略月份的模型，仅用于对照。
# fit和full仍是图4的完整模型及方差分析表，问题6继续用fit。
fit_no_month <- aov(milk_kg ~ cow + feed, data = x)
tab_no_month <- anova(fit_no_month)
no_month <- as.data.frame(tab_no_month)

# 从两张表的Residuals行取平方和与自由度，第一行不含月份，第二行含月份。
model <- c("不含月份", "含月份")
SSE <- c(no_month["Residuals", "Sum Sq"], full["Residuals", "Sum Sq"])
error_df <- c(no_month["Residuals", "Df"], full["Residuals", "Df"])
MSE <- SSE / error_df
# 两个模型都从feed行取饲料均方，看看正交设计中这一项变不变。
MS_feed <- c(no_month["feed", "Mean Sq"], full["feed", "Mean Sq"])
month_compare <- data.frame(model, SSE, error_df, MSE, MS_feed)
month_compare

# drop_pct表示两项各自减少的百分比。以不含月份的模型为基准。原表中平方和约少22.6%，自由度少25%。
# 误差均方的分母降得更多，所以它从593.50升到约612.67 kg²。
ss_drop <- 100 * (SSE[1] - SSE[2]) / SSE[1]
df_drop <- 100 * (error_df[1] - error_df[2]) / error_df[1]
drop_pct <- c(SSE = ss_drop, error_df = df_drop)
drop_pct
mse_decreased <- MSE[2] < MSE[1]
mse_decreased
# mse_decreased为TRUE表示误差均方下降，FALSE表示未下降。
# 分析按原设计保留牛号和月份。不能凭哪个模型的误差均方小来筛选区组。

# 问题6　D与A、C分别相差多少？同时看10对时区间有多宽？（图5） ----
# qtukey按5个均数、12个误差自由度取学生化极差的95%分位数。
confidence <- 1 - alpha
q_critical <- qtukey(confidence, k, df_error)
scale_mean <- sqrt(mse / k)
half_width <- q_critical * scale_mean
half_width
# 沿用上节的模型误差，指定feed只做饲料间比较。默认同时置信水平为95%。
pairs <- TukeyHSD(fit, "feed", conf.level = confidence)
all10 <- pairs$feed
all10
# 先算全部10对，再取图5的两行。diff为前者减后者，lwr、upr为区间两端。
sel <- c("D-A", "D-C")
# 用sel中的行名选两对，逗号后面留空表示保留全部列。
shown <- all10[sel, ]
round(shown, 5)
# p adj是调整后的P。检查区间是否覆盖0，再与校正后P值的判断对照。
covers_zero <- shown[, "lwr"] <= 0 & shown[, "upr"] >= 0
reject_pair <- shown[, "p adj"] < alpha
decision <- data.frame(covers_zero, reject_pair)
decision
# covers_zero为TRUE，表示该区间含0，差异证据不足。reject_pair为TRUE才拒绝该对均数相等。
# 两次练习从各自的文件夹副本读入。分别只改2号牛、只改D的5条记录，
# 重新运行问题1至6，比较gaps、manual、comparison、shown和decision。
