# 统计课堂67：希腊—拉丁方设计（UTF-8）
# 目标：用教材原表练习希腊—拉丁方的均衡检查、Ⅱ型方差分析、F检验和误差自由度。
# 数据来源：杜荣骞《生物统计学》第4版（2014）例13.2、例13.3，表13-19；本目录的 graeco_latin.csv。
# 依赖：agricolae（问题0生成设计）、car（问题4、6、7的Ⅱ型方差分析）。
# 运行：RStudio打开“统计课堂67.Rproj”后，从问题0按顺序逐节运行；也可在本目录运行 Rscript --vanilla run67.R。
# 输出：对象直接显示在Console；完整的原生Ⅱ型方差分析对象是 anova_type2、changed_anova、changed2_anova。
# 文件按UTF-8保存；若中文注释显示异常，请把RStudio文件编码设为UTF-8。

# 问题0：怎样生成一张新的希腊—拉丁方？ ----
# design.graeco同时安排两套符号；seed固定随机置换，便于重跑，且不改教材原始观测表。
trt1 <- LETTERS[1:5]
trt2 <- letters[1:5]
design_seed <- 1407
new_design <- agricolae::design.graeco(trt1, trt2, seed = design_seed)
new_design$sketch
new_design$book
# 第4、5列分别是两套处理符号；先拆出列再制交叉表，检查每种搭配是否恰好一次。
design_variety <- new_design$book[, 4]
design_management <- new_design$book[, 5]
design_pairs <- table(design_variety, design_management)
design_pairs
design_rows <- new_design$book$row
design_cols <- new_design$book$col
design_row_check <- table(design_rows, design_variety)
design_col_check <- table(design_cols, design_variety)
# 同样检查管理人员在行、列中的分布；每格为1才表示均衡。
row_by_management <- table(design_rows, design_management)
col_by_management <- table(design_cols, design_management)
design_row_check
design_col_check
row_by_management
col_by_management

# 问题1：先看完整原表，正确叠法是否每个因素都均衡？ ----
# 先独立查看25条原始记录，再按行号、列号排序；排序后第一条应是1行1列的A、a（教材的A、α）。
dat <- read.csv("graeco_latin.csv", stringsAsFactors = FALSE, fileEncoding = "UTF-8")
dat
row_order <- order(dat$row_id, dat$col_id)
dat <- dat[row_order, ]
first_cell <- dat[1, ]
first_cell
# 行、列编号只表示位置。设为分类变量后，5行和5列都可以各有自己的平均水平。
dat$row_id <- factor(dat$row_id, levels = 1:5)
dat$col_id <- factor(dat$col_id, levels = 1:5)
dat$variety <- factor(dat$variety, levels = LETTERS[1:5])
dat$management <- factor(dat$management, levels = letters[1:5])
n <- nrow(dat)
complete_rows <- complete.cases(dat)
finite_response <- is.finite(dat$response)
has_no_missing <- all(complete_rows)
has_finite_response <- all(finite_response)
valid <- n == 25 && has_no_missing && has_finite_response
if (!valid) stop("请核对25条完整记录、response数值和每个行×列格子。")
# 四个因素两两配对，共有六张表。先查行×列，确认每个位置恰有一个观测。
row_col_counts <- table(dat$row_id, dat$col_id)
row_col_counts
# 每个格子都应为1；缺失、重复或不均衡时，先修正原表再拟合模型。
row_variety <- table(dat$row_id, dat$variety)
col_variety <- table(dat$col_id, dat$variety)
row_management <- table(dat$row_id, dat$management)
col_management <- table(dat$col_id, dat$management)
variety_management <- table(dat$variety, dat$management)
row_variety
col_variety
row_management
col_management
variety_management
# 六张表中的每个数都应为1。缺格或配对不均衡时，不能直接用均数计算调整后的平方和。
pair_counts <- c(row_col_counts, row_variety, col_variety,
                 row_management, col_management, variety_management)
balanced <- all(pair_counts == 1)
if (!balanced) stop("请对照表1核对各小区的位置、品种和管理人员。")

# 问题2：错误叠法为什么会混杂？ ----
# 直接沿用原表的25个位置和品种，只把管理人员强行固定配给品种，模拟两张方错误叠成同一套配对。
overlay_columns <- c("row_id", "col_id", "variety")
wrong_overlay <- dat[, overlay_columns]
wrong_management_by_variety <- c(A = "a", B = "b", C = "c", D = "d", E = "e")
wrong_variety_labels <- as.character(wrong_overlay$variety)
wrong_overlay$management <- wrong_management_by_variety[wrong_variety_labels]
wrong_pair_table <- table(wrong_overlay$variety, wrong_overlay$management)
# 每行只有一个5，表示A总和a、B总和b……；品种效应与管理人员效应不能分开。
wrong_pair_table

# 问题3：怎样计算五个品种的均数和总均数？ ----
grand_mean <- mean(dat$response)
variety_values <- dat$response
variety_groups <- dat$variety
# tapply按品种分组，每组交给mean；结果的名字就是品种水平。
variety_means <- tapply(variety_values, variety_groups, mean)
management_values <- dat$response
management_groups <- dat$management
management_means <- tapply(management_values, management_groups, mean)
grand_mean
variety_means
management_means
# 教材原表的总均数为47.08。A和B两组的均数为54.2和46.4，相差7.8。

# 问题4：四项加性模型的拟合值、残差和完整原生Ⅱ型方差分析 ----
# 每个品种与每名管理人员只搭配一次。假定交互可忽略，模型中只放四个主效应。
model_formula <- response ~ row_id + col_id + variety + management
fit <- lm(model_formula, data = dat)
fit
fitted_values <- fitted(fit)
residual_values <- residuals(fit)
first_row <- dat[1, ]
first_fitted <- fitted_values[1]
first_residual <- residual_values[1]
cell_check <- data.frame(first_row, fitted = first_fitted, residual = first_residual)
# 对照表1左上角。原例拟合值是52.96，实际产量53减去拟合值，残差为0.04。
cell_check
# type = 2 在检验品种时调整行、列和管理人员。
# 在variety行读平方和、F值和P值，在Residuals行读误差平方和与自由度。
anova_type2 <- car::Anova(fit, type = 2)
anova_type2

# 问题5：手算品种平方和、误差均方和F检验，并核对软件 ----
# 每个品种有5个观测，所以品种平方和是5乘“品种均数−总均数”的平方再求和。
row_means <- tapply(dat$response, dat$row_id, mean)
col_means <- tapply(dat$response, dat$col_id, mean)
# 每个均数都包含总均数，相加四项后要减去重复的三份。
first_sum <- row_means[1] + col_means[1] + variety_means[1] + management_means[1]
first_fitted_by_means <- first_sum - 3 * grand_mean
first_residual_by_means <- dat$response[1] - first_fitted_by_means
first_fitted_by_means
first_residual_by_means
variety_deviations <- variety_means - grand_mean
variety_squares <- variety_deviations^2
variety_weighted_squares <- 5 * variety_squares
# 五项按A至E排列，合计是调整后的品种平方和；可与anova_type2的variety行核对。
variety_weighted_squares
ss_variety <- sum(variety_weighted_squares)
ss_variety
# 误差平方和按定义逐格平方后相加，不直接读取模型对象中的SSE。
residual_squares <- residual_values^2
sse <- sum(residual_squares)
# nlevels数有几个水平。5个水平的均数与总均数的差相加为0，故占4个自由度。
df_variety <- nlevels(dat$variety) - 1
df_row <- nlevels(dat$row_id) - 1
df_col <- nlevels(dat$col_id) - 1
df_management <- nlevels(dat$management) - 1
df_error <- n - 1 - df_row - df_col - df_variety - df_management
ms_variety <- ss_variety / df_variety
mse <- sse / df_error
f_variety <- ms_variety / mse
# pf给累计概率；F检验取右尾面积，因此lower.tail=FALSE。
p_variety <- pf(f_variety, df_variety, df_error, lower.tail = FALSE)
alpha <- 0.05
reject <- p_variety < alpha
# hand_check同时给出误差均方MSE和当前P值是否拒绝，所有判定都随输入计算。
hand_check <- data.frame(SS = ss_variety, df = df_variety, MS = ms_variety,
                         F = f_variety, P = p_variety, SSE = sse,
                         error_df = df_error, MSE = mse, alpha = alpha,
                         reject = reject)
hand_check
# 原表中MSE为7.76，F约为11.0387，P约为0.002428。
# reject为TRUE时，按所选水准拒绝五个品种总体平均产量相同的原假设。

# 问题6：变式——把管理人员a负责的五个小区的产量各加10，品种的F值会变吗？ ----
changed <- dat
# 方括号内用逻辑向量选中管理人员a负责的5个小区。
selected <- changed$management == "a"
changed$response[selected] <- changed$response[selected] + 10
changed_fit <- lm(response ~ row_id + col_id + variety + management, data = changed)
# 在线性模型中，deviance给出残差平方和。用行名和列名取出品种的检验结果。
changed_anova <- car::Anova(changed_fit, type = 2)
changed_anova
changed_sse <- deviance(changed_fit)
changed_variety_ss <- changed_anova["variety", "Sum Sq"]
changed_variety_f <- changed_anova["variety", "F value"]
changed_variety_p <- changed_anova["variety", "Pr(>F)"]
changed_alpha <- alpha
changed_reject <- changed_variety_p < changed_alpha
changed_summary <- data.frame(variety_SS = changed_variety_ss, SSE = changed_sse,
                              F = changed_variety_f, P = changed_variety_p,
                              alpha = changed_alpha, reject = changed_reject)
# a负责的五个小区各加10，每个品种均数都增加2；比较原表与本表的F和P。
changed_summary

# 问题7：把品种A的五个原始读数各加5，结果怎样变化？ ----
changed2 <- dat
selected2 <- changed2$variety == "A"
changed2$response[selected2] <- changed2$response[selected2] + 5
changed2_fit <- lm(response ~ row_id + col_id + variety + management, data = changed2)
changed2_anova <- car::Anova(changed2_fit, type = 2)
changed2_anova
changed2_sse <- deviance(changed2_fit)
changed2_variety_ss <- changed2_anova["variety", "Sum Sq"]
changed2_variety_f <- changed2_anova["variety", "F value"]
changed2_variety_p <- changed2_anova["variety", "Pr(>F)"]
changed2_alpha <- alpha
changed2_reject <- changed2_variety_p < changed2_alpha
changed2_summary <- data.frame(variety_SS = changed2_variety_ss,
                               SSE = changed2_sse,
                               F = changed2_variety_f,
                               P = changed2_variety_p,
                               alpha = changed2_alpha,
                               reject = changed2_reject)
# A的五个读数各加5只改变A的均数；对照原始结果，看品种平方和、SSE和F怎样变。
changed2_summary

# 问题8：重复整个3阶希腊—拉丁方后，误差自由度从哪儿来？ ----
# 复算正文表2。只需知道试验安排，无须假设具体心率。
# squares的第一个数代表1个方，第二个数代表合并2个方。每个方有3×3格，每格一个读数。
order_k <- 3
squares <- c(1, 2)
square_N <- squares * order_k^2
square_total <- square_N - 1
square_between <- squares - 1
# 每个方换一组马。马匹、时期的效应在各方内分别估计，所以各乘方数。
square_horse <- squares * (order_k - 1)
square_period <- squares * (order_k - 1)
# 音乐和马厩的效应由所有方共同估计，各占2个自由度。
square_music <- order_k - 1
square_stall <- order_k - 1
square_error <- square_total - square_between - square_horse - square_period - square_music - square_stall
square_df <- data.frame(squares = squares, N = square_N, total = square_total,
                        between = square_between, horse = square_horse,
                        period = square_period, music = square_music,
                        stall = square_stall, error = square_error)
# 一方时误差自由度为0，0/0没有定义，不能由9个数算MSE；两方时误差自由度为4。
# 若改为3个独立的3阶方，误差自由度应为8；不能把原论文的3轮当成3个独立方。
square_df
