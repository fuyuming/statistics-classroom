# 统计课堂68　正交试验设计（UTF-8）
# 目标是用9种方案比较开始时间、时长和速度的主效应，再判断哪些效应不能区分。
# 数据取自颜艳、王彤主编《医学统计学》第5版第529—530页，表31-5、表31-6。
# R，需安装 DoE.base。
# 在 RStudio 打开本目录的 Rproj，依次选中各节运行。整稿也可用 Source 或 Rscript --vanilla run68.R。
# 逐行运行时看 Console。用 Source 跑完整稿后，在 Console 单独输入下方的对象名查看结果。
# 先看 plan 中的9种方案，再读 anova_fit 完整表，最后用 hand_start 核对开始时间的检验。
# 第7节查看 comparison_with_new 的最后两列。所有结果留在当前会话，不另存文件。

# 问题1：L9表怎样安排3个三水平因素？ ----
start_levels <- c(10, 20, 30)
duration_levels <- c(20, 30, 40)
# 所选第4列的编码1、2、3依次对应速度4、8、6 km/h；分析时另按4、6、8排序。
speed_levels_plan <- c(4, 8, 6)
speed_factor_levels <- c(4, 6, 8)
factor_levels <- list(start_min = start_levels, duration_min = duration_levels,
                      speed_kmh = speed_levels_plan)
# 取L9.3.4的第1、2、4列，按给出的顺序映射到实际值。FALSE让行序与教材一致。
selected_columns <- c(1, 2, 4)
plan <- DoE.base::oa.design(ID = DoE.base::L9.3.4, nfactors = 3,
                            columns = selected_columns, factor.names = factor_levels,
                            randomize = FALSE)
plan

# 问题2：怎样核对两两搭配，再随机安排执行次序？ ----
# 以水平为行列计数。每个3×3表的9格都为1，就配齐了这一对因素的所有搭配。
start_duration_count <- table(plan$start_min, plan$duration_min)
start_speed_count <- table(plan$start_min, plan$speed_kmh)
duration_speed_count <- table(plan$duration_min, plan$speed_kmh)
start_duration_count
start_speed_count
duration_speed_count
# 这里只打乱方案实施先后，不能把原始读数和方案的对应关系打乱。
set.seed(6801)
n_plan <- nrow(plan)
plan_run_ids <- seq_len(n_plan)
random_order <- sample(plan_run_ids)
randomized_plan <- plan[random_order, ]
random_order
randomized_plan

# 问题3：同一方案的3个AUC怎样合成一个方案均数？ ----
# 先看完整输入；exercise_l9.csv的每行是一个方案，auc1--auc3是三个AUC值。
dat <- read.csv("exercise_l9.csv", stringsAsFactors = FALSE)
dat
# 先把三列取成对象，再按行求均数；缺失不会被悄悄当成0。
response_columns <- c("auc1", "auc2", "auc3")
three_readings <- dat[, response_columns]
dat$auc <- rowMeans(three_readings)
# auc是该方案三个读数的平均，不是另造一个观测。
mean_columns <- c("run", "start_min", "duration_min", "speed_kmh", "auc")
dat[, mean_columns]

# 问题4：各水平的平均响应怎样比较？ ----
# factor把数值水平固定为分类变量；speed按题目要求显示4、6、8，而非数据出现顺序。
start_factor <- factor(dat$start_min, levels = start_levels)
duration_factor <- factor(dat$duration_min, levels = duration_levels)
speed_factor <- factor(dat$speed_kmh, levels = speed_factor_levels)
# tapply先按一个因素分组，再对该组的方案均数求mean；每个水平有3个方案。
start_means <- tapply(dat$auc, start_factor, mean)
duration_means <- tapply(dat$auc, duration_factor, mean)
speed_means <- tapply(dat$auc, speed_factor, mean)
start_means
duration_means
speed_means

# 问题5：完整加性方差分析怎样判断主效应？ ----
# 只放三个主效应；因本例把交互作用视为可以忽略，另假定方案均数的误差相互独立、方差相等且近似正态。
fit <- aov(auc ~ start_factor + duration_factor + speed_factor, data = dat)
# 先显示原生ANOVA表：Df、Sum Sq、Mean Sq、F value和Pr(>F)都直接来自模型。
anova_fit <- anova(fit)
anova_fit
# 逐项取P值并与alpha比较；三个逻辑值分别回答该主效应是否达到5%显著性。
alpha <- 0.05
terms_used <- c("start_factor", "duration_factor", "speed_factor")
anova_p <- anova_fit[terms_used, "Pr(>F)"]
anova_significant <- anova_p < alpha
anova_significant

# 问题6：用A（开始时间）手算平方和和F，怎样核对软件？ ----
# 总均数是全部9个方案均数的中心；它不是某一个开始时间水平的均数。
grand_mean <- mean(dat$auc)
# 每个开始时间均数减总均数，得到A水平偏离中心的方向和大小。
start_deviation <- start_means - grand_mean
# 平方后消除正负方向；每个水平有3个方案，所以平方和前乘3。
start_squared_deviation <- start_deviation^2
start_ss <- 3 * sum(start_squared_deviation)
# A有3个水平，3个水平均数与总均数的差相加为0，故分子自由度为3-1=2。
start_df <- length(start_means) - 1
# 均方是平方和除以自由度；F用A的均方除以模型残差均方。
start_ms <- start_ss / start_df
# 模型的残差平方和衡量未解释的波动。9个均数扣除截距和三个各占2项的主效应，只余2个自由度。
error_ss <- deviance(fit)
error_df <- df.residual(fit)
error_ms <- error_ss / error_df
# 两个均方相除得到F。对照第5节的开始时间一行，分母取完整模型的残差均方。
start_f <- start_ms / error_ms
# pf的lower.tail=FALSE取右尾；F越大，右尾P越小，检验A水平差异是否超过随机误差。
start_p <- pf(start_f, start_df, error_df, lower.tail = FALSE)
hand_start <- data.frame(SS = start_ss, df = start_df, MS = start_ms,
                         SSE = error_ss, error_df = error_df,
                         MSE = error_ms, F = start_f, P = start_p)
hand_start

# 问题7：新增第10种方案后，怎样逐行对照设计编码？ ----
# (10,20,6)只先记录设计因素；没有测量就不填AUC，避免把假数据带入ANOVA。
# 改动练习：把新方案的速度从6改为4，只重跑本节。观察最后一行两项判断是否仍不同。
new_plan <- data.frame(run = 10, start_min = 10, duration_min = 20,
                       speed_kmh = 6, auc = NA_real_)
new_plan$A_code <- match(new_plan$start_min, start_levels)
new_plan$B_code <- match(new_plan$duration_min, duration_levels)
new_plan$AB_same <- new_plan$A_code == new_plan$B_code
new_plan$speed_is_4 <- new_plan$speed_kmh == 4
new_plan
# 原9行不删，新增行接在末尾；A/B编码从实际数值查表，两个布尔列逐行显示判断。
id_columns <- c("run", "start_min", "duration_min", "speed_kmh")
original_design <- dat[, id_columns]
extra_design <- new_plan[, id_columns]
comparison_with_new <- rbind(original_design, extra_design)
# match查找每个开始时间、时长各自排在第几档。10分钟开始与20分钟时长都是第一档。
comparison_with_new$A_code <- match(comparison_with_new$start_min, start_levels)
comparison_with_new$B_code <- match(comparison_with_new$duration_min, duration_levels)
comparison_with_new$AB_same <- comparison_with_new$A_code == comparison_with_new$B_code
comparison_with_new$speed_is_4 <- comparison_with_new$speed_kmh == 4
comparison_with_new
# 前9行的两列判断完全相同。最后一行若不同，就给了区分两种解释的新条件。
