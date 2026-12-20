# 统计课堂66　每个瘤系只有3只裸鼠，怎样比较4种药物组分？（UTF-8）
# 《试验设计与数据分析——基于R语言应用》例9-1，表9-1。每行一只裸鼠。
# 剂量为0、5、50 μg/g，按类别处理。0照录，不推断给药方式。移植瘤增殖读数未注明单位。
# 目标是认出尧敦方，再用两次残差平方和的减少量区分组分先入和调整后比较。
# 用RStudio打开统计课堂66.Rproj，从问题0逐节运行。整文件可用 Rscript --vanilla run66.R。
# 首次分别执行 install.packages("agricolae") 和 install.packages("car")。
# 结果保留在工作区，脚本不写文件。

# 问题0　怎样给新试验排一张4行3列的尧敦方？ ----
# agricolae包的design.youden负责生成安排。r是每个组分重复的次数，seed固定随机种子。
components <- c("A", "B", "C", "D")
new_plan <- agricolae::design.youden(components, r = 3, seed = 1406)
# $取出返回对象中的一项。sketch是排列表，book逐格列出行、列和组分。
plan <- new_plan$sketch
plan
# 横看每行3个字母互不重复，竖看每列A至D各一次。不要用新表替换已观察的组分。

# 问题1　教材里每个组分出现几次？A和B在哪些瘤系同现？ ----
# read.csv按首行的列名读入。先看12行，首行是Ⅰ号瘤系、剂量0、组分A、读数80。
yd <- read.csv("youden.csv")
yd
# 0、5、50沿用教材标签，不推断给药含义。factor让每个水平有自己的效应。
# 限定合法水平后，其他编码会成为缺失值。读数须为有限数，缺失时先回原表核对。
dose_labels <- c(0, 5, 50)
yd$line <- factor(yd$line, levels = 1:4)
yd$dose <- factor(yd$dose, levels = dose_labels)
yd$component <- factor(yd$component, levels = components)
n <- nrow(yd)
has_missing <- anyNA(yd)
numeric_y <- is.numeric(yd$response)
if (n != 12 || has_missing || !numeric_y) {
  stop("请核对表9-1的12条记录、三个分类编码和响应读数。")
}
finite_y <- is.finite(yd$response)
valid_y <- all(finite_y)
if (!valid_y) {
  stop("请核对表9-1，响应读数须为有限数。")
}

# table数每种行、列组合有几条记录。先确认每个瘤系的三个剂量位置各有一只。
cell_check <- table(line = yd$line, dose = yd$dose)
incidence <- table(line = yd$line, component = yd$component)
dose_check <- table(dose = yd$dose, component = yd$component)
cell_check
incidence
dose_check
# 出现表incidence中，1表示用过该组分，0表示未安排。不是把响应记为0。
# A、B两列逐行相乘，两者都出现才得1。which给出这些行的位置，原表为第3、4行。
ab <- incidence[, "A"] * incidence[, "B"]
ab_lines <- which(ab == 1)
ab_lines
# crossprod一次完成所有列两两相乘再相加。对角线读出现次数，其余格读同现次数。
cooccur <- crossprod(incidence)
cooccur
# 每个剂量应含四种组分各一次，瘤系内不能重复。diag取对角线，upper.tri挑出上三角的6对。
cells_ok <- all(cell_check == 1)
doses_ok <- all(dose_check == 1)
lines_ok <- all(incidence <= 1)
counts <- diag(cooccur)
pairs <- upper.tri(cooccur)
counts_ok <- all(counts == 3)
pairs_ok <- all(cooccur[pairs] == 2)
if (!cells_ok || !doses_ok || !lines_ok || !counts_ok || !pairs_ok) {
  stop("请核对表9-1的瘤系、剂量和组分，检查重复、漏记及同现次数。")
}

# 问题2　直接比较四个组分的均数，哪些瘤系的读数算进去了？ ----
# tapply把第一项的读数按第二项分组，交给第三项mean求均数。
y <- yd$response
grand <- mean(y)
line_means <- tapply(y, yd$line, mean)
dose_means <- tapply(y, yd$dose, mean)
means <- tapply(y, yd$component, mean)
grand
line_means
dose_means
means
# A用Ⅰ、Ⅲ、Ⅳ的80、8、38，均数42。B缺Ⅰ，A缺Ⅱ。B减A还带着瘤系构成差异。
gap_ba <- means[["B"]] - means[["A"]]
gap_ba

# 问题3　加上组分，哪一个模型的残差平方和减少了多少？ ----
# lm按最小二乘拟合。~左边是读数，右边的1表示仅拟合总均数，+放入各主效应。
# 四个模型都用同一批12条记录。假定交互作用可忽略，误差独立、正态且方差相同。
fit_mean <- lm(response ~ 1, data = yd)
fit_component <- lm(response ~ component, data = yd)
fit_blocks <- lm(response ~ line + dose, data = yd)
fit_full <- lm(response ~ line + dose + component, data = yd)
# 残差是读数减拟合值。对这些线性模型，deviance给出残差平方和RSS，df.residual给误差自由度。
rss_mean <- deviance(fit_mean)
rss_component <- deviance(fit_component)
rss_blocks <- deviance(fit_blocks)
rss_full <- deviance(fit_full)
df_mean <- df.residual(fit_mean)
df_component <- df.residual(fit_component)
df_blocks <- df.residual(fit_blocks)
df_error <- df.residual(fit_full)
model <- c("仅均数", "仅组分", "瘤系和剂量", "三项齐全")
rss <- c(rss_mean, rss_component, rss_blocks, rss_full)
error_df <- c(df_mean, df_component, df_blocks, df_error)
models <- data.frame(model, rss, error_df)
models
# 怎样从原读数算出第3行的RSS？fitted取出模型给每只裸鼠的拟合值，顺序与原表相同。
# 只放瘤系和剂量时，第一只是行均数56加列均数75再减总均数，约74.0833。
block_fit <- fitted(fit_blocks)
block_error <- y - block_fit
block_square <- block_error^2
# full_fit是再放入组分后的拟合值。第一只变为68.75。
full_fit <- fitted(fit_full)
block_cells <- data.frame(line = yd$line, dose = yd$dose, y, block_fit,
                          block_error, block_square, full_fit)
block_cells
# 将每只的残差平方按瘤系分组求和。再加四个小计，核对models里的第3行。
line_rss <- tapply(block_square, yd$line, sum)
line_labels <- levels(yd$line)
block_by_line <- data.frame(line = line_labels, line_rss)
block_total <- sum(line_rss)
block_by_line
block_total
# 前两行相减，组分先进入。后两行相减，先放瘤系和剂量，再看组分能额外解释多少。
ss_first <- rss_mean - rss_component
ss_adjusted <- rss_blocks - rss_full
# 各组分都恰有3只，可直接用组分均数复核第一种算法。^2逐个平方，sum再相加。
departures <- means - grand
squared <- departures^2
weighted <- counts * squared
ss_by_means <- sum(weighted)
reductions <- c(first = ss_first, by_means = ss_by_means, adjusted = ss_adjusted)
reductions
# 原表前两个数都约2284.92。约1799.42才是控制两个区组后组分带来的减少量。

# 两组嵌套模型各自显示12行原始残差。
mean_error <- residuals(fit_mean)
component_error <- residuals(fit_component)
blocks_error <- residuals(fit_blocks)
full_error <- residuals(fit_full)
residuals_3 <- cbind(y, mean_error, component_error)
colnames(residuals_3) <- c("y", "before", "after")
residuals_4 <- cbind(y, blocks_error, full_error)
colnames(residuals_4) <- c("y", "before", "after")
residuals_3
residuals_4
rss_3 <- data.frame(before = rss_mean,
                    after = rss_component,
                    drop = rss_mean - rss_component)
rss_4 <- data.frame(before = rss_blocks,
                    after = rss_full,
                    drop = rss_blocks - rss_full)
rss_3
rss_4

# 问题4　控制瘤系和剂量后怎样检验组分？ ----
x <- yd
fit <- lm(response ~ line + dose + component, data = x)
# 先看控制另外两项后的Ⅱ型检验。
type2 <- car::Anova(fit, type = 2)
type2
# I型表只用于核对进入顺序。
fit_first <- lm(response ~ component + line + dose, data = yd)
first <- anova(fit_first)
last <- anova(fit_full)
first
last
# 比较component行与Residuals行。再把每只的拟合值和残差一一相减。
fit_a <- fitted(fit_first)
fit_b <- fitted(fit_full)
err_a <- residuals(fit_first)
err_b <- residuals(fit_full)
fit_gap <- abs(fit_a - fit_b)
err_gap <- abs(err_a - err_b)
max_fit_gap <- max(fit_gap)
max_err_gap <- max(err_gap)
# 取绝对值再取最大值，避免正负抵消。约10的负14次方量级可视为数值舍入。
order_check <- c(max_fit_gap = max_fit_gap, max_err_gap = max_err_gap)
order_check

# 问题5　控制瘤系和剂量后，怎样手算并核对组分的F检验？ ----
# 组分增加的自由度是两个模型误差自由度之差。完整模型的11个总自由度扣去3、2、3，剩3。
df_added <- df_blocks - df_error
df_line <- nlevels(yd$line) - 1
df_dose <- nlevels(yd$dose) - 1
df_group <- nlevels(yd$component) - 1
df_check <- n - 1 - df_line - df_dose - df_group
df_check
# 两种顺序共用完整模型的误差均方。这里只用调整后组分均方作分子。
mse <- rss_full / df_error
mse
ms_adjusted <- ss_adjusted / df_added
f_hand <- ms_adjusted / mse
# pf的两个自由度按分子、分母排列。lower.tail=FALSE求F分布右尾概率。
p_hand <- pf(f_hand, df_added, df_error, lower.tail = FALSE)
# 方括号中逗号前选行，后选列。按同一顺序列出手算与软件结果，便于逐列核对。
from_rss <- c(ss_adjusted, df_added, ms_adjusted, f_hand, p_hand)
from_model <- c(type2["component", "Sum Sq"], type2["component", "Df"],
                type2["component", "Sum Sq"] / type2["component", "Df"],
                type2["component", "F value"], type2["component", "Pr(>F)"])
comparison <- rbind(from_rss, from_model)
fields <- c("SS", "df", "MS", "F", "P")
colnames(comparison) <- fields
comparison
# 偏η²只对控制后组分计算，分母是调整后组分平方和加完整模型误差平方和。
partial_eta2 <- ss_adjusted / (ss_adjusted + rss_full)
partial_eta2
# 事先定α为0.05。用未舍入的P判断。FALSE表示证据不足，不能推断四个组分等效。
alpha <- 0.05
reject_equal <- p_hand < alpha
reject_equal

# 问题6　只把Ⅰ号瘤系的三个读数各加30，哪一种组分平方和会变？ ----
# 逻辑条件选中Ⅰ的三行。在副本上改读数，教材原表yd保留。练习时可把30改成-30。
shift <- 30
selected <- yd$line == "1"
bonus <- shift * selected
changed <- yd
changed$response <- y + bonus
changed_rows <- changed[selected, ]
changed_rows
# 减去原均数，看看谁分到了额外的30。Ⅰ缺B，另外三种组分各有一条读数来自Ⅰ。
new_means <- tapply(changed$response, changed$component, mean)
gain <- new_means - means
mean_change <- rbind(means, new_means, gain)
mean_change
# 重拟合两种顺序，并保留只含区组的模型。用完整模型中的组分行读取SS、F和P。
new_fit_first <- lm(response ~ component + line + dose, data = changed)
new_fit_full <- lm(response ~ line + dose + component, data = changed)
new_fit_blocks <- lm(response ~ line + dose, data = changed)
new_first <- anova(new_fit_first)
new_last <- anova(new_fit_full)
new_ss_first <- new_first["component", "Sum Sq"]
new_ss_adjusted <- new_last["component", "Sum Sq"]
new_sse <- deviance(new_fit_full)
new_rss_blocks <- deviance(new_fit_blocks)
new_reduction <- new_rss_blocks - new_sse
new_reduction
# 变式也按正文图4、图5的两行算。
new_fit_mean <- lm(response ~ 1, data = changed)
new_fit_component <- lm(response ~ component, data = changed)
new_rss_mean <- deviance(new_fit_mean)
new_rss_component <- deviance(new_fit_component)
# 第一行只用总均数和组分均数比较。第二行在瘤系和剂量基础上加入组分。
new_before <- c(new_rss_mean, new_rss_blocks)
new_after <- c(new_rss_component, new_sse)
new_drop <- new_before - new_after
# 只改读数，自由度不变。两行各自的组分均方都要除以变式完整模型的误差均方。
new_mse <- new_sse / df_error
new_group_ms <- new_drop / df_added
new_f_hand <- new_group_ms / new_mse
new_f_model <- c(new_first["component", "F value"], new_last["component", "F value"])
entry <- c("first", "last")
new_rss_check <- data.frame(entry, before = new_before, after = new_after,
                            drop = new_drop, F_hand = new_f_hand, F_model = new_f_model)
new_rss_check
# Ⅰ整行加30时，第一行约为8290.92减6786，F约1.6895。回答调整后的问题仍看第二行。
# 比较两行。每行的F和P都取组分最后进入时的结果，SSE指完整模型误差平方和。
scenario <- c("原表", "变式")
first_SS <- c(ss_first, new_ss_first)
adjusted_SS <- c(ss_adjusted, new_ss_adjusted)
SSE <- c(rss_full, new_sse)
F_adjusted <- c(f_hand, new_last["component", "F value"])
P_adjusted <- c(p_hand, new_last["component", "Pr(>F)"])
reject <- P_adjusted < alpha
variant <- data.frame(scenario, first_SS, adjusted_SS, SSE, F_adjusted, P_adjusted, reject)
variant

# 问题7　数据已经变了，为什么完整模型的误差平方和还能相同？ ----
# 与问题4区别开。这里固定模型，比较改数前后每只的拟合值和残差。
new_fitted <- fitted(new_fit_full)
new_residuals <- residuals(new_fit_full)
fit_change <- new_fitted - fit_b
err_change <- new_residuals - err_b
# 第1条原拟合值68.75，原残差11.25。读数和拟合值各加30，残差怎样变？
trace <- data.frame(line = yd$line, y, fit_b, err_b, bonus, fit_change, err_change)
trace
# 预期fit_change逐行跟随bonus。容许1e-8以内的浮点舍入，再检查残差是否保持不变。
tol <- 1e-8
fit_diff <- abs(fit_change - bonus)
err_diff <- abs(err_change)
tracks_shift <- all(fit_diff < tol)
same_residuals <- all(err_diff < tol)
shift_check <- c(tracks_shift = tracks_shift, same_residuals = same_residuals)
shift_check
# 再试一次。只在副本里将selected改为只选Ⅰ的A，重跑问题6和7，原来两项判断还成立吗？
