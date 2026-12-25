# 统计课堂71 Spearman与Kendall秩相关（UTF-8）
# 从三张散点图开始，接着由两张原表计算秩相关。先打开同目录的“统计课堂71.Rproj”，或把工作目录设为“练习项目”。
# 需要 R、stats 与 rstatix。尚未安装时，在控制台运行一次 install.packages("rstatix")。按“问题1”至“问题8”顺序运行，直接查看命名对象。
# 从数值到秩，再从单个人到不同人的配对，复算正文图1、表1至表3与式（1）至（4）。
# age.csv 来自颜艳等《医学统计学》第5版表9-1，apgar.csv 来自 Rosner 第8版表11.15。
# 三幅散点图在绘图窗口中查看。表格和系数保留在当前会话，直接输入相应对象名即可查看。

# 问题1　每一步翻倍，原值、对数与秩各给出什么结果？ ----
# 与图1对照。X 从0到15，growth_base 是相邻两行 Y 的倍数。第二遍可将2改为3，只重跑问题1。
curve_x <- 0:15
growth_base <- 2
curve_y <- growth_base^curve_x
curve_raw <- data.frame(x = curve_x, y = curve_y)
curve_raw
# cor 的 method 指定相关系数。人工构造的16个点用来比较形状，这里只计算系数。
curve_r <- cor(curve_x, curve_y, method = "pearson")
curve_rs <- cor(curve_x, curve_y, method = "spearman")
curve_tau <- cor(curve_x, curve_y, method = "kendall")
curve_log2_y <- log2(curve_y)
log_r <- cor(curve_x, curve_log2_y, method = "pearson")
# 查看 curve_coefficients。原值的 Pearson 约0.6774，另外三项都为1。取对数改变距离，保留次序。
curve_coefficients <- c(curve_r = curve_r, curve_rs = curve_rs,
                        curve_tau = curve_tau, log_r = log_r)
curve_coefficients
# Pearson 会受指数弯曲影响，秩相关只看顺序。log2(y) 恢复直线后 Pearson 为1。
# RStudio 从 Plots 翻看三幅图。用 Rscript 运行会把三页存入同一份 PDF。
in_console <- interactive()
if (!in_console) grDevices::pdf("run71-plots.pdf", width = 6, height = 4.5)
plot(curve_x, curve_y, pch = 19, xlab = "x", ylab = "y",
     main = "Exponential curve: raw values")
plot(curve_x, curve_log2_y, pch = 19, xlab = "x", ylab = "log2(y)",
     main = "Log2-transformed curve")
# 图1下图以7.5为对称轴。fold_coefficients 的三项均为0或接近机器舍入误差，散点仍有明确规律。
fold_y <- (curve_x - 7.5)^2
fold_raw <- data.frame(x = curve_x, y = fold_y)
fold_raw
fold_r <- cor(curve_x, fold_y, method = "pearson")
fold_rs <- cor(curve_x, fold_y, method = "spearman")
fold_tau <- cor(curve_x, fold_y, method = "kendall")
fold_coefficients <- c(fold_r = fold_r, fold_rs = fold_rs, fold_tau = fold_tau)
fold_coefficients
plot(curve_x, fold_y, pch = 19, xlab = "x", ylab = "(x - 7.5)^2",
     main = "Fold-back curve")
if (!in_console) grDevices::dev.off()

# 问题2　表1中哪两个人的名次换了？ ----
# age.csv 每行1人。P03 是表1的3号。原始两列是年龄（岁）和血清总胆固醇（mmol/L）。
# 检查 age_ranks 的两列秩。P03 的 x_rank、y_rank 分别是5、6，P08 分别是6、5。
age_data <- read.csv("age.csv")
age_raw <- age_data
age_raw
age_n <- nrow(age_data)
age_x <- age_data$x_age_years
age_y <- age_data$y_cholesterol_mmol_L
# average 让同分者平分所占名次。本例无同分，两个秩列各是1到9的一种排列。
age_x_rank <- rank(age_x, ties.method = "average")
age_y_rank <- rank(age_y, ties.method = "average")
# x_rank 和 y_rank 对应表1的年龄秩 X 和胆固醇秩 Y。保留每个人的两列秩配对。
age_ranks <- data.frame(id = age_data$id, x_age_years = age_x,
                        x_rank = age_x_rank,
                        y_cholesterol_mmol_L = age_y, y_rank = age_y_rank)
age_order <- order(age_x)
age_ranks <- age_ranks[age_order, ]
age_ranks
# rank() 给每列单独平均秩。按年龄排序只改变展示顺序，id 仍保证同一人的两列配对。
age_sorted_x <- age_x[age_order]
age_sorted_y <- age_y[age_order]
age_sorted_id <- age_data$id[age_order]

# 问题3　对两列秩算 Pearson，和对原值算 Spearman 一样吗？ ----
# 式（1）要用两列秩的离差。先各减均秩5，再逐人求平方与乘积。
age_rank_x_mean <- mean(age_x_rank)
age_rank_y_mean <- mean(age_y_rank)
age_rank_x_deviation <- age_x_rank - age_rank_x_mean
age_rank_y_deviation <- age_y_rank - age_rank_y_mean
age_rank_x_square <- age_rank_x_deviation^2
age_rank_y_square <- age_rank_y_deviation^2
age_rank_product <- age_rank_x_deviation * age_rank_y_deviation
# age_Sxx 和 age_Syy 是两列秩的离差平方和，都为60。age_Sxy 是两列秩的离差乘积和，为59。
age_Sxx <- sum(age_rank_x_square)
age_Syy <- sum(age_rank_y_square)
age_Sxy <- sum(age_rank_product)
age_square_product <- age_Sxx * age_Syy
age_denominator <- sqrt(age_square_product)
age_rs <- age_Sxy / age_denominator
age_rank_pearson <- cor(age_x_rank, age_y_rank, method = "pearson")
age_rs_software <- cor(age_x, age_y, method = "spearman")
# 比较下面三项。按式（1）手算、对两列秩算 Pearson、对原值算 Spearman，均约为0.9833。
age_spearman_check <- c(manual = age_rs, rank_pearson = age_rank_pearson,
                        software = age_rs_software)
age_spearman_check

# 图3上表　把9个人的年龄和总胆固醇一起交给多元 Shapiro–Wilk 检验。
# 问题2读入的 age_data 每行1人。逗号前留空，保留全部行。选第2、3列，排除第1列编号。
age_pair <- age_data[, 2:3]

# 两列一起做多元正态性检验
normal9 <- rstatix::mshapiro_test(
  age_pair
)
normal9

# normal9 的 statistic 是 W，约0.974。p.value 约0.925，本例未检出对二元正态假设的明显偏离。
# 只有9人，P 值大也不能证实联合正态。看散点图时还要留意个别观测的影响。

# 图3下表　仍用问题2的原表。cor_test 的第一个参数是数据表，随后给出两个列名。
# 两次检验分别考察联合分布和线性相关。这里采用双侧检验。
# 检验总体 Pearson 相关系数是否为0
pearson9 <- rstatix::cor_test(
  age_data, x_age_years,
  y_cholesterol_mmol_L,
  method = "pearson"
)
pearson9
# cor 约0.95，statistic 是 t 值7.69，df 为7，双侧 p 约0.000117。
# 这里假定9对观测独立抽自二元正态总体。conf.low 和 conf.high 给出近似95%置信区间的两端。
age_pearson_raw <- cor(age_x, age_y, method = "pearson")
age_pearson_raw
# 原值的 Pearson 约0.9456。它和用两列秩算出的0.9833回答不同的问题。

# 问题4　图2中一处交叉代表几对逆向？ ----
age_concordant <- 0
age_discordant <- 0
# 下标 i、j 只取 i 小于 j，每对只比较一次。两差同号记同向 C，异号记逆向 D。
age_inverse_i <- integer(0)
age_inverse_j <- integer(0)
# 这里按年龄升序后的 age_sorted_x、age_sorted_y 比较36对。编号来自同一排序后的 id。
for (i in 1:(age_n - 1)) {
  for (j in (i + 1):age_n) {
    age_pair_product <- (age_sorted_x[i] - age_sorted_x[j]) *
      (age_sorted_y[i] - age_sorted_y[j])
    if (age_pair_product > 0) age_concordant <- age_concordant + 1
    if (age_pair_product < 0) {
      age_discordant <- age_discordant + 1
      age_inverse_i <- c(age_inverse_i, i)
      age_inverse_j <- c(age_inverse_j, j)
    }
  }
}
left_ids <- age_sorted_id[age_inverse_i]
right_ids <- age_sorted_id[age_inverse_j]
age_inverse_pair <- data.frame(id_1 = left_ids, id_2 = right_ids)
age_C <- age_concordant
age_D <- age_discordant
# 图2中 P03 和 P08 的线交叉。查看 age_inverse_pair，再看 age_kendall_check 的35对同向、1对逆向，τ 为34/36。
age_tau <- (age_C - age_D) / (age_C + age_D)
age_tau_software <- cor(age_x, age_y, method = "kendall")
age_kendall_check <- c(C = age_C, D = age_D, manual = age_tau,
                       software = age_tau_software)
age_inverse_pair
age_kendall_check

# 问题5　9人的两种精确检验为什么得到相同的 P 值？ ----
# 表1只有9人且两列无并列，cor.test 在这里能计算两种精确 P。
# method 选系数，two.sided 同时计入正负两端，exact=TRUE 在这个例子中使用精确分布。
age_spearman_test_exact <- cor.test(age_x, age_y, method = "spearman",
                                    alternative = "two.sided", exact = TRUE)
age_kendall_test_exact <- cor.test(age_x, age_y, method = "kendall",
                                   alternative = "two.sided", exact = TRUE)
age_spearman_test_exact
age_kendall_test_exact

# p.value 是双侧精确概率。乘以全部排列数 9!，可得到两端合计的排列数。
age_permutation_count <- factorial(age_n)
age_p_exact <- age_spearman_test_exact$p.value
age_kendall_p <- age_kendall_test_exact$p.value
rs_hits <- age_p_exact * age_permutation_count
kendall_hits <- age_kendall_p * age_permutation_count
# 计数一定是整数，round 去掉概率换算时的浮点舍入误差。
age_count_rs <- round(rs_hits)
age_count_tau <- round(kendall_hits)
test_names <- c("Spearman", "Kendall")
extreme <- c(age_count_rs, age_count_tau)
p_two_sided <- c(age_p_exact, age_kendall_p)
age_exact_check <- data.frame(method = test_names, extreme, p_two_sided)
# 两行都是18/362880，双侧 P 约0.0000496。换一组名次未必相同。
age_exact_check

# 图4直接把原始两列交给 cor_test。method 选择两种秩相关，样本配对不变。
# 同一批人，按两列秩计算相关
spearman9 <- rstatix::cor_test(
  age_data, x_age_years,
  y_cholesterol_mmol_L,
  method = "spearman"
)
spearman9

# 同向对、逆向对决定 Kendall 系数
kendall9 <- rstatix::cor_test(
  age_data, x_age_years,
  y_cholesterol_mmol_L,
  method = "kendall"
)
kendall9
# rstatix 1.1.0 的 cor 保留两位有效数字。0.98和0.94对应问题3和4手算的两个系数。
# 对照 p 列，都是约0.0000496。两个 statistic 用的分别是 S 和 T，不能直接比较大小。

# 问题6　表2中同分者的平均秩怎样配回每个孩子？ ----
# apgar.csv 每行1名新生儿。原始两列为1分钟、5分钟的 Apgar 评分（分）。
apgar_data <- read.csv("apgar.csv")
apgar_raw <- apgar_data
apgar_raw
apgar_n <- nrow(apgar_data)
apgar_x <- apgar_data$apgar_1min
apgar_y <- apgar_data$apgar_5min
# table 先按行放1分钟评分、按列放5分钟评分，addmargins 再补上行列合计。
apgar_joint <- table(apgar_x, apgar_y)
apgar_frequency_table <- addmargins(apgar_joint)
apgar_frequency_table
apgar_x_frequency <- table(apgar_x)
apgar_y_frequency <- table(apgar_y)
# 对照表2的 apgar_frequency_table，1分钟8分、5分钟9分这组有7人。两列都在24人中排秩，同分取所占位置的平均数。
apgar_x_rank <- rank(apgar_x, ties.method = "average")
apgar_y_rank <- rank(apgar_y, ties.method = "average")
# 核对 apgar_ranks 的 N03。8分占第6至14位，平均秩10。9分占第3至14位，平均秩8.5。
apgar_ranks <- data.frame(id = apgar_data$id, apgar_1min = apgar_x,
                          x_rank = apgar_x_rank,
                          apgar_5min = apgar_y, y_rank = apgar_y_rank)
apgar_ranks
# rank() 的 ties.method="average" 把同分者放在所占秩区间的平均位置，再按 id 配回原表。

# 问题7　由两列秩计算 Spearman 系数，核对 F＝t² 并求近似 P 值 ----
# 7.1　两列均秩都是12.5。问题6已给同分者取平均秩，按式（3a）计算系数。
apgar_x_rank_mean <- mean(apgar_x_rank)
apgar_y_rank_mean <- mean(apgar_y_rank)
apgar_x_rank_deviation <- apgar_x_rank - apgar_x_rank_mean
apgar_y_rank_deviation <- apgar_y_rank - apgar_y_rank_mean
apgar_x_rank_square <- apgar_x_rank_deviation^2
apgar_y_rank_square <- apgar_y_rank_deviation^2
apgar_rank_product <- apgar_x_rank_deviation * apgar_y_rank_deviation
# 在 apgar_rank_deviation_table 中看 N03 那一行。dx 为−2.5，dy 为−4，乘积为10。有7人相同，合计70。
apgar_rank_deviation_table <- data.frame(id = apgar_data$id,
                                          dx = apgar_x_rank_deviation,
                                          dy = apgar_y_rank_deviation,
                                          dx2 = apgar_x_rank_square,
                                          dy2 = apgar_y_rank_square,
                                          dxdy = apgar_rank_product)
apgar_rank_deviation_table
apgar_Sxx <- sum(apgar_x_rank_square)
apgar_Syy <- sum(apgar_y_rank_square)
apgar_Sxy <- sum(apgar_rank_product)
apgar_deviation_sums <- c(Sxx = apgar_Sxx, Syy = apgar_Syy, Sxy = apgar_Sxy)
# 式（3a）的分子为583，分母是1046.5和924.5乘积的平方根。使用完整精度计算后续的 t。
apgar_square_product <- apgar_Sxx * apgar_Syy
apgar_denominator <- sqrt(apgar_square_product)
apgar_rs <- apgar_Sxy / apgar_denominator
apgar_rs

# 7.2　用回归核对式（3b）的 t 值。先用1分钟的秩 X 拟合5分钟的秩 Y。
# 斜率等于离差乘积和除以 X 的离差平方和。拟合值的离差等于 X 的离差乘以斜率。
apgar_slope <- apgar_Sxy / apgar_Sxx
apgar_slope_sq <- apgar_slope ^ 2
apgar_ss_reg <- apgar_slope_sq * apgar_Sxx
apgar_ss_error <- apgar_Syy - apgar_ss_reg
# 7.3　为什么要减去两个自由度？用问题7.1的两列秩离差检查残差的两个约束。
# 直线经过均数点。拟合值的离差为斜率乘以 X 离差，残差为 Y 离差减去拟合值的离差。
apgar_fitted_deviation <- apgar_slope * apgar_x_rank_deviation
apgar_residual <- apgar_y_rank_deviation - apgar_fitted_deviation
# 第一项是残差的和。第二项先把同一人的 X 离差和残差相乘，再将24个乘积相加。
apgar_residual_sum <- sum(apgar_residual)
apgar_dx_residual <- apgar_x_rank_deviation * apgar_residual
apgar_dx_residual_sum <- sum(apgar_dx_residual)
# 第二个和等于 Sxy − b × Sxx。由于 b = Sxy / Sxx，两个和都应为0。极小的非零值来自舍入。
apgar_residual_sum
apgar_dx_residual_sum
# 只用截距时，每人的预测秩都是12.5。加入 X 后只多估计一个斜率，回归自由度为1。
# 拟合直线共估计截距和斜率两个参数，残差自由度为24−2＝22。
apgar_df_reg <- 1
apgar_df <- apgar_n - 2
apgar_ms_reg <- apgar_ss_reg / apgar_df_reg
apgar_ms_error <- apgar_ss_error / apgar_df
apgar_F <- apgar_ms_reg / apgar_ms_error
# 回归平方和约324.79，残差平方和约599.71。两者相加应等于式（3a）中 Y 的离差平方和924.5。
apgar_ss_reg
apgar_ss_error
apgar_F

# 7.4　双侧检验的原假设是两次评分的总体 Spearman 秩相关系数为0。
# 式（3b）用保留正负号的 r_s 求 t。比较 t 的平方和上面的均方比 F。
apgar_rs_sq <- apgar_rs ^ 2
apgar_unexplained <- 1 - apgar_rs_sq
apgar_scale_sq <- apgar_df / apgar_unexplained
apgar_scale <- sqrt(apgar_scale_sq)
apgar_t <- apgar_rs * apgar_scale
apgar_t_sq <- apgar_t ^ 2
# Rosner 第8版式11.38的 n≥10 针对用 t 分布近似求 P 值这一步。本例有24人。
# pt 的 lower.tail=FALSE 取 |t| 右侧的概率。t 分布对称，乘2得到双侧 P。
apgar_abs_t <- abs(apgar_t)
apgar_right_tail <- pt(apgar_abs_t, df = apgar_df, lower.tail = FALSE)
apgar_p <- 2 * apgar_right_tail
apgar_deviation_sums
apgar_rs
apgar_t
apgar_p
# 用 exact=FALSE 复核 t 近似。输出中的 rho 是样本秩相关，p-value 是双侧近似概率。
apgar_spearman_test <- cor.test(apgar_x, apgar_y, method = "spearman",
                                alternative = "two.sided", exact = FALSE)
apgar_spearman_test
apgar_rs_software <- unname(apgar_spearman_test$estimate)
# 在 apgar_test_check 中，F 和 t_squared 都约为11.91。r_s 约为0.5927，t 约为3.452。
# 本例双侧 p 约为0.0023，小于0.05。结合正号，1分钟评分较高的孩子，5分钟评分也倾向于较高。
apgar_test_check <- c(r_s = apgar_rs, df = apgar_df, F = apgar_F,
                      t_squared = apgar_t_sq, t = apgar_t, p = apgar_p)
apgar_test_check

# 问题8　复算表3的同向对、逆向对，再校正并列计算 Kendall τ-b ----
# 逐对比较两次评分。一列同分就在该列计为并列。只要有一列并列，这对就不进 C 或 D。
apgar_C <- 0
apgar_D <- 0
apgar_x_tie_total <- 0
apgar_y_tie_total <- 0
apgar_both_tie_total <- 0
# 表3按两人中较低的1分钟评分归行。10分没有更高的对手，去掉最后一档。
levels_x <- unique(apgar_x)
scores <- sort(levels_x)
eligible <- scores < max(scores)
lower_score <- scores[eligible]
n_rows <- length(lower_score)
row_C <- numeric(n_rows)
row_D <- numeric(n_rows)
# 这里按 apgar.csv 原行号逐对比较。id 保持原表顺序，秩并列由数值相等判断。
for (i in 1:(apgar_n - 1)) {
  for (j in (i + 1):apgar_n) {
    dx_pair <- apgar_x[i] - apgar_x[j]
    dy_pair <- apgar_y[i] - apgar_y[j]
    if (dx_pair == 0 && dy_pair == 0) apgar_both_tie_total <- apgar_both_tie_total + 1
    if (dx_pair == 0) apgar_x_tie_total <- apgar_x_tie_total + 1
    if (dy_pair == 0) apgar_y_tie_total <- apgar_y_tie_total + 1
    low <- min(apgar_x[i], apgar_x[j])
    slot <- lower_score == low
    if (dx_pair * dy_pair > 0) {
      apgar_C <- apgar_C + 1
      row_C[slot] <- row_C[slot] + 1
    }
    if (dx_pair * dy_pair < 0) {
      apgar_D <- apgar_D + 1
      row_D[slot] <- row_D[slot] + 1
    }
  }
}
# 找到 apgar_pair_rows 中较低分为8的一行，49对同向，6对逆向。
apgar_pair_rows <- data.frame(lower_score, C = row_C, D = row_D)
apgar_pair_rows
# 同向118对、逆向16对。67和111各自都包含36对双重并列。只在一列并列的对数用于核账。
apgar_x_tie_only <- apgar_x_tie_total - apgar_both_tie_total
apgar_y_tie_only <- apgar_y_tie_total - apgar_both_tie_total
apgar_total_pairs <- apgar_n * (apgar_n - 1) / 2
apgar_x_ordered_pairs <- apgar_total_pairs - apgar_x_tie_total
apgar_y_ordered_pairs <- apgar_total_pairs - apgar_y_tie_total
# 式（4）的两列各用276减去本列并列数，得到209和165。取几何平均，不再重复扣除36对。
apgar_ordered_product <- apgar_x_ordered_pairs * apgar_y_ordered_pairs
apgar_tau_denominator <- sqrt(apgar_ordered_product)
apgar_tau <- (apgar_C - apgar_D) / apgar_tau_denominator
apgar_tau_software <- cor(apgar_x, apgar_y, method = "kendall")
apgar_kendall_counts <- c(C = apgar_C, D = apgar_D,
                          x_tie_total = apgar_x_tie_total,
                          y_tie_total = apgar_y_tie_total,
                          both_tie = apgar_both_tie_total,
                          x_tie_only = apgar_x_tie_only,
                          y_tie_only = apgar_y_tie_only)
apgar_kendall_check <- c(manual = apgar_tau, software = apgar_tau_software,
                         x_ordered_pairs = apgar_x_ordered_pairs,
                         y_ordered_pairs = apgar_y_ordered_pairs)
apgar_kendall_counts
apgar_kendall_check
# 核对 apgar_kendall_check 中的手算和软件结果，均约0.5493。两次评分的相对次序倾向于一致。

# 图5的输入是问题6读入的24人评分。两种检验都有并列，下面读到的是近似 P 值。
# 同分取平均秩
spearman24 <- rstatix::cor_test(
  apgar_data, apgar_1min, apgar_5min,
  method = "spearman"
)
spearman24

# 分别校正两列的并列对
kendall24 <- rstatix::cor_test(
  apgar_data, apgar_1min, apgar_5min,
  method = "kendall"
)
kendall24
# cor 列的0.59和0.55分别对应式（3a）和式（4），p 列约为0.00227和0.00286。
# 前一个 statistic 是 Spearman 的 S，问题7手算的检验量是 t。后一个 statistic 是标准化的 z。
# 查更完整的 Kendall 检验结果。exact=FALSE 使用带并列校正的近似检验。
apgar_tau_test <- cor.test(apgar_x, apgar_y, method = "kendall", exact = FALSE)
apgar_tau_test
apgar_tau_p <- apgar_tau_test$p.value
apgar_tau_p

# 跨软件核对。MATLAB R2025a 的 corr 在本例中还作连续性校正。
# 仍用同一个并列校正系数，给正态近似检验加上 continuity=TRUE，双侧 P 约0.00315。
apgar_tau_corrected <- cor.test(apgar_x, apgar_y, method = "kendall",
                               exact = FALSE, continuity = TRUE)
apgar_tau_corrected
