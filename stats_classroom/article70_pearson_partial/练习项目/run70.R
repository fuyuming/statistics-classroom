# 统计课堂70　Pearson 相关与偏相关（UTF-8）
# 同一批婴儿，控制测压日龄后，出生体重与收缩压的相关系数为什么从0.44升到了0.71？
# 原始资料见 Rosner 第8版表11.8。把工作目录设为解压后的“练习项目”，确认其中有 infant_bp.csv。
# 用 RStudio 打开，基础 R 和 stats 即可。按问题1至8顺序运行，控制台看结果，Plots 看图。
# 用 Rscript 整份运行时，图1和图3写入当前目录的 run70-plots.pdf。

# 问题1：读表1，核对16名婴儿的记录 ----
# 每行代表一名婴儿。用 id 核对1号，age 是测压日龄3天，weight 是出生体重135 oz，sbp 是收缩压89 mmHg。
# 下文的 x、y、z 分别取 weight、sbp、age 三列。id 只用于找人。
interactive_session <- interactive()
if (!interactive_session) grDevices::cairo_pdf("run70-plots.pdf", width = 7, height = 5)
d <- read.csv("infant_bp.csv")
raw_table <- d
raw_table
n <- nrow(d)
column_names <- names(d)
n
column_names
# 用 $ 按列名取数据。nrow 给出行数，原表应有16行。
x <- d$weight
y <- d$sbp
z <- d$age

# 问题2：在体重与收缩压散点图上找1号和10号 ----
# 图1的每个点代表一人。竖线是体重均数，横线是收缩压均数。红点只作标记，仍用16人计算。
plot(x, y, pch = 19, xlab = "出生体重（oz）", ylab = "收缩压（mmHg）",
     main = "出生体重与收缩压")
# 用编号找到对应行，调整表格顺序后仍能标对人。
marker_ids <- c(1, 10)
chosen <- d$id %in% marker_ids
mx <- mean(x)
my <- mean(y)
# v 和 h 分别指定竖线和横线，lty = 2 画虚线。chosen 为 TRUE 的两行用红色标出。
abline(v = mx, h = my, col = "grey60", lty = 2)
points(x[chosen], y[chosen], pch = 19, col = "firebrick", cex = 1.3)
text(x[chosen], y[chosen], labels = d$id[chosen], pos = 3, col = "firebrick")

# 1号在右上方，体重和收缩压都高于均数。10号在左上方，两项离差的符号相反。

# 问题3：从协方差算 Pearson r，检验总体相关系数是否为0 ----
# 3.1　表2先算每个人的离差。用实测值减去16人的均数，再把同一个人的两个离差相乘。
x_mean <- mean(x)
y_mean <- mean(y)
x_deviation <- x - x_mean
y_deviation <- y - y_mean
x_deviation_square <- x_deviation^2
y_deviation_square <- y_deviation^2
deviation_product <- x_deviation * y_deviation
xy_deviation_table <- data.frame(id = d$id, dx = x_deviation, dy = y_deviation,
                                 dx_squared = x_deviation_square,
                                 dy_squared = y_deviation_square,
                                 dx_dy = deviation_product)
x_total <- sum(x)
y_total <- sum(y)
dx_total <- sum(x_deviation)
dy_total <- sum(y_deviation)
xy_totals <- c(x_total = x_total, y_total = y_total, x_mean = x_mean, y_mean = y_mean,
               dx_total = dx_total, dy_total = dy_total)
xy_deviation_table
xy_totals
# 在 xy_deviation_table 中看 dx_dy 列。1号约为13.77，10号约为−210.29。
# 将 dx_squared、dy_squared、dx_dy 三列各自相加，依次得到 Sxx、Syy、Sxy。
Sxx <- sum(x_deviation_square)
Syy <- sum(y_deviation_square)
Sxy <- sum(deviation_product)
Sxx
Syy
Sxy

# 3.2　式（1b）先用样本协方差除以两个样本标准差的乘积。
# 每列离差的和都为0。算样本方差和样本协方差，用 n−1 作分母，本例是15。
sample_df <- n - 1
sample_cov_xy <- Sxy / sample_df
sample_var_x <- Sxx / sample_df
sample_var_y <- Syy / sample_df
sample_sd_x <- sqrt(sample_var_x)
sample_sd_y <- sqrt(sample_var_y)
sd_product <- sample_sd_x * sample_sd_y
r_from_cov <- sample_cov_xy / sd_product
sample_cov_xy
sample_sd_x
sample_sd_y
r_from_cov
# 原表得到样本协方差55.3125 oz·mmHg。两个标准差约为18.75 oz、6.688 mmHg，单位在相除时抵消。
# 分母中两个根号各带一个 1/√(n−1)，相乘后与分子的 1/(n−1) 约去。用式（1c）再算一次。
raw_square_product <- Sxx * Syy
raw_denominator <- sqrt(raw_square_product)
pearson_r_manual <- Sxy / raw_denominator
pearson_r_manual
# 对照 r_from_cov。两种算法都得到约0.4411。这16人中，出生体重较大的婴儿，收缩压也倾向于较高。
pearson_r <- pearson_r_manual

# 3.3　检验总体相关系数是否为0。相应的一元回归估计截距和体重系数，检验自由度为 n−2＝14。
pearson_df <- n - 2
pearson_t_manual <- pearson_r * sqrt(pearson_df / (1 - pearson_r^2))
pearson_t_abs <- abs(pearson_t_manual)
# lower.tail = FALSE 取右尾。双侧检验把两个对称尾部相加。
pearson_right_tail <- pt(pearson_t_abs, df = pearson_df, lower.tail = FALSE)
pearson_p_manual <- 2 * pearson_right_tail
pearson_manual <- c(r = pearson_r, t = pearson_t_manual, df = pearson_df, p = pearson_p_manual)
pearson_manual
# cor.test 选择 pearson，two.sided 同时考虑正相关和负相关。先看完整输出，再对照 pearson_manual。
# cor 是样本相关系数，p-value 是在零相关假设下的双侧 P 值。
pearson_test <- cor.test(x, y, method = "pearson", alternative = "two.sided")
pearson_test
# 原表双侧 P 约为0.0872。在0.05水平上，证据不足以认定总体存在线性相关。

# 3.4　用 Fisher 变换估计总体相关系数的区间。atanh 把 r 变到 z 尺度，tanh 再变回去。
# 这里的 1/√(n−3) 是 z 的近似标准误。上面检验 r 用的自由度仍是14。
pearson_fisher_z <- atanh(pearson_r)
pearson_fisher_se <- 1 / sqrt(n - 3)
# 95% 双侧区间每尾留 2.5%。在 Fisher z 尺度上计算上下限，最后变回 r。
pearson_fisher_critical <- qnorm(0.975)
directions <- c(-1, 1)
z_limits <- pearson_fisher_z + directions * pearson_fisher_critical * pearson_fisher_se
pearson_fisher_interval <- tanh(z_limits)
pearson_fisher_interval
# pearson_fisher_interval 依次给下限、上限。近似95%置信区间为 −0.070 至 0.769，包含0。

# 问题4：分别用日龄拟合体重和收缩压，查看残差 ----
# 4.1　本例各测压日龄组的平均出生体重也有差异。用日龄分别拟合两列，扣去各自与日龄有关的直线趋势。
# lm 中 ~ 左边是要拟合的变量，右边的 z 是日龄。默认保留截距。coef 给出截距和日龄斜率。
weight_age_fit <- lm(x ~ z)
sbp_age_fit <- lm(y ~ z)
weight_age_fit
sbp_age_fit
weight_age_coefficients <- coef(weight_age_fit)
sbp_age_coefficients <- coef(sbp_age_fit)

# 4.2　从表4复算式（2）。日龄的离差平方和 Szz 是13.4375，分别用 Szx、Szy 作分子。
z_mean <- mean(z)
z_deviation <- z - z_mean
z_deviation_square <- z_deviation^2
z_dx_product <- z_deviation * x_deviation
z_dy_product <- z_deviation * y_deviation
z_deviation_table <- data.frame(id = d$id, dz = z_deviation,
                                dz_squared = z_deviation_square,
                                dz_dx = z_dx_product, dz_dy = z_dy_product)
z_total <- sum(z)
dz_total <- sum(z_deviation)
Szz <- sum(z_deviation_square)
Szx <- sum(z_dx_product)
Szy <- sum(z_dy_product)
z_totals <- c(z_total = z_total, z_mean = z_mean, dz_total = dz_total,
              Szz = Szz, Szx = Szx, Szy = Szy)
# 两条直线的横轴都是日龄，分母共用 Szz。
weight_age_slope_manual <- Szx / Szz
weight_age_intercept_manual <- x_mean - weight_age_slope_manual * z_mean
sbp_age_slope_manual <- Szy / Szz
sbp_age_intercept_manual <- y_mean - sbp_age_slope_manual * z_mean
# coef 的第1项是截距，第2项是日龄斜率。每列先放体重，再放收缩压。
responses <- c("weight", "sbp")
manual_intercepts <- c(weight_age_intercept_manual, sbp_age_intercept_manual)
manual_slopes <- c(weight_age_slope_manual, sbp_age_slope_manual)
fit_intercepts <- c(weight_age_coefficients[1], sbp_age_coefficients[1])
fit_slopes <- c(weight_age_coefficients[2], sbp_age_coefficients[2])
age_line_manual <- data.frame(response = responses, intercept_manual = manual_intercepts,
                              slope_manual = manual_slopes, intercept_fit = fit_intercepts,
                              slope_fit = fit_slopes)
z_deviation_table
z_totals
age_line_manual
weight_age_coefficients
sbp_age_coefficients
# 在 age_line_manual 里逐行比较 manual 和 fit 的两组系数。日龄斜率分别约为2.1163 oz/天和6.1535 mmHg/天。

# 4.3　对照图2。每一列的残差都是实测值减去此人测压日龄对应的拟合值。
weight_fitted <- fitted(weight_age_fit)
sbp_fitted <- fitted(sbp_age_fit)
weight_residual <- residuals(weight_age_fit)
sbp_residual <- residuals(sbp_age_fit)
residual_table <- data.frame(id = d$id, age = z, weight = x, sbp = y,
                             weight_fitted = weight_fitted, sbp_fitted = sbp_fitted,
                             weight_residual = weight_residual,
                             sbp_residual = sbp_residual)
residual_table
residual_check_ids <- c(1, 10)
# 逗号前选出1号和10号，后面留空以保留所有列。
check_rows <- residual_table$id %in% residual_check_ids
residual_check <- residual_table[check_rows, ]
residual_check
# 看 residual_check 中1号的 weight_fitted 和 sbp_fitted。135−119.6512＝15.3488 oz，89−86.1395＝2.8605 mmHg。
# 表3中1号的体重离差是135−120.3125＝14.6875 oz。两次相减用的基准不同。

# 4.4　比较3天组7人的均数和16人拟合的直线在第3天的值。age3_rows 只选测压日龄为3天的记录。
age3_rows <- d$age == 3
age3_weight <- x[age3_rows]
age3_sbp <- y[age3_rows]
age3_weight_mean <- mean(age3_weight)
age3_sbp_mean <- mean(age3_sbp)
age3_raw_means <- c(weight_mean = age3_weight_mean, sbp_mean = age3_sbp_mean)
person1 <- d$id == 1
age3_person1_fitted <- c(weight_fitted = weight_fitted[person1], sbp_fitted = sbp_fitted[person1])
age3_raw_means
age3_person1_fitted

# age3_raw_means 为120 oz、86 mmHg。算残差时用 age3_person1_fitted 中的两个拟合值。

# 问题5：残差散点图 ----
# 图3每个点仍是同一名婴儿。横轴是体重残差，纵轴是收缩压残差。虚线交点是两个零。
# 看问题4的 residual_check。1号的两个残差都为正，在右上方。10号的体重残差为负、收缩压残差为正，在左上方。
plot(weight_residual, sbp_residual, pch = 19,
     xlab = "控制日龄后的体重残差（oz）",
     ylab = "控制日龄后的收缩压残差（mmHg）",
     main = "控制日龄后的残差散点")
abline(h = 0, v = 0, col = "grey60", lty = 2)
points(weight_residual[chosen], sbp_residual[chosen], pch = 19, col = "firebrick")
text(weight_residual[chosen], sbp_residual[chosen], labels = d$id[chosen], pos = 3, col = "firebrick")

# 问题6：用两列残差求偏相关，解释为什么从0.44升到0.71 ----
# 6.1　两次回归都含截距，每列残差的均数都为0。计算残差之间的相关时，式（1b）中的离差就等于残差本身。
# 表5每一行对应同一名婴儿。两列残差各自平方，再把同一人的两项残差相乘。
ex <- weight_residual
ey <- sbp_residual
ex2 <- ex^2
ey2 <- ey^2
ex_ey <- ex * ey
ex_total <- sum(ex)
ey_total <- sum(ey)
residual_cross_product <- sum(ex_ey)
weight_residual_square_sum <- sum(ex2)
sbp_residual_square_sum <- sum(ey2)
residual_square_product <- weight_residual_square_sum * sbp_residual_square_sum
residual_product_table <- data.frame(id = d$id, ex = ex, ey = ey,
                                     ex2 = ex2, ey2 = ey2, ex_ey = ex_ey)
residual_product_totals <- c(ex_total = ex_total, ey_total = ey_total,
                             ex2_total = weight_residual_square_sum,
                             ey2_total = sbp_residual_square_sum,
                             ex_ey_total = residual_cross_product)
residual_product_table
residual_product_totals
# 在 residual_product_totals 中核对表5合计行。ex2_total 和 ey2_total 约为5213.2558和162.1209。
# 将两者相乘再开平方，得分母约919.3356。分子用 ex_ey_total，约654.6977。
residual_denominator <- sqrt(residual_square_product)
partial_r_manual <- residual_cross_product / residual_denominator
partial_r <- partial_r_manual
partial_r

# 6.2　对照问题3。分子用两次的乘积和相除，分母用两次的平方和乘积开方后相除。
numerator_kept <- residual_cross_product / Sxy
denominator_kept <- residual_denominator / raw_denominator
numerator_kept
denominator_kept
# 本例分子保留约79%，分母只保留约49%，所以比值升到约0.7121。


# 对照正文中体重同为120 oz的4人。先从16人中选出这4行，再分别求实测值和残差的极差。
# 这里沿用16人拟合的直线。计算全样本的偏相关时仍用全部16人。
same_weight <- x == 120
raw_at_120 <- y[same_weight]
raw_max <- max(raw_at_120)
raw_min <- min(raw_at_120)
raw_range_120 <- raw_max - raw_min
resid_at_120 <- ey[same_weight]
resid_max <- max(resid_at_120)
resid_min <- min(resid_at_120)
resid_range_120 <- resid_max - resid_min
raw_range_120
resid_range_120
# 原表四人的收缩压极差为16 mmHg，扣除日龄趋势后，残差极差约为2.46 mmHg。

# 6.3　检验总体偏相关系数是否为0。截距、日龄和体重各占一个自由度，故用 n−3＝13。
# 直接对残差调用普通相关检验会按 n−2 计算 P 值。这里用式（4c）和13个自由度计算双侧 P 值。
partial_df <- n - 3
partial_t_manual <- partial_r * sqrt(partial_df / (1 - partial_r^2))
partial_t_abs <- abs(partial_t_manual)
partial_right_tail <- pt(partial_t_abs, df = partial_df, lower.tail = FALSE)
partial_p_manual <- 2 * partial_right_tail
partial_manual <- c(r = partial_r, t = partial_t_manual, df = partial_df, p = partial_p_manual)
partial_manual

# 看 partial_manual 的 r、df 和 p。原表双侧 P 约为0.0029，支持控制测压日龄后出生体重与收缩压呈正相关。

# 问题7：用回归核对偏相关检验，读懂表6的两个 F 值 ----
# 7.1　先用三个普通相关系数复算偏相关。下标 xy、xz、yz 分别表示体重与收缩压、体重与日龄、收缩压与日龄。
# cor 默认计算 Pearson 相关系数。这里取的是系数本身。
r_xy <- cor(x, y)
r_xz <- cor(x, z)
r_yz <- cor(y, z)
partial_numerator <- r_xy - r_xz * r_yz
partial_denominator <- sqrt((1 - r_xz^2) * (1 - r_yz^2))
partial_formula_check <- partial_numerator / partial_denominator
partial_formula_check
# partial_formula_check 应与问题6的 partial_r 相同，本例约为0.7121。

# 7.2　保留日龄，单独检验体重系数。读体重这一行，模型整体的 F 同时检验体重和日龄两项。

# 在 lm(y ~ x + z) 中同时纳入体重和日龄。看 summary 的 Coefficients 表，x 行代表体重。
# 方括号内先写行名，再写列名。t value 是 t 值，Pr(>|t|) 是双侧 P 值。
partial_test <- lm(y ~ x + z)
partial_summary <- summary(partial_test)
partial_summary
partial_coefficient_table <- partial_summary$coefficients
partial_coefficient_table
partial_t_from_lm <- partial_coefficient_table["x", "t value"]
partial_p_from_lm <- partial_coefficient_table["x", "Pr(>|t|)"]
partial_lm_check <- c(t_difference = partial_t_manual - partial_t_from_lm,
                      p_difference = partial_p_manual - partial_p_from_lm)
partial_lm_check

# 原表体重的 t 约为3.6575，双侧 P 约为0.0029。partial_lm_check 给出与问题6手算结果的差，应接近0。

# 7.3　表6的普通相关列。比较只含截距的模型和加入体重的模型。
ordinary_test <- lm(y ~ x)
ordinary_residual <- residuals(ordinary_test)
# 普通相关以全体收缩压均数为基准，加入体重后估计截距和体重系数。
ordinary_q_before <- Syy
ordinary_residual_sq <- ordinary_residual^2
ordinary_q_after <- sum(ordinary_residual_sq)
ordinary_ss_gain <- ordinary_q_before - ordinary_q_after
ordinary_df <- n - 2
ordinary_mse <- ordinary_q_after / ordinary_df
# 表6普通相关。用表2的离差计算体重斜率和估计标准误。
ordinary_slope <- Sxy / Sxx
ordinary_slope_variance <- ordinary_mse / Sxx
ordinary_se <- sqrt(ordinary_slope_variance)
# 只加一个体重系数，分子自由度为1。F 用减少的平方和除以误差均方，t 用体重系数除以标准误。
ordinary_t <- ordinary_slope / ordinary_se
ordinary_F <- ordinary_ss_gain / ordinary_mse
ordinary_t_abs <- abs(ordinary_t)
ordinary_tail <- pt(ordinary_t_abs, df = ordinary_df, lower.tail = FALSE)
ordinary_p <- 2 * ordinary_tail

# 7.4　表6的偏相关列。先保留日龄，再加入体重。起点是表5中收缩压残差的平方和约162.1209。
partial_q_before <- sbp_residual_square_sum
partial_fitted <- fitted(partial_test)
partial_residual <- y - partial_fitted
partial_residual_sq <- partial_residual^2
partial_q_after <- sum(partial_residual_sq)
partial_ss_gain <- partial_q_before - partial_q_after
partial_mse <- partial_q_after / partial_df
# 表6偏相关。保留日龄后，用表5两列残差的乘积和与体重残差平方和。
partial_slope <- residual_cross_product / weight_residual_square_sum
partial_slope_variance <- partial_mse / weight_residual_square_sum
partial_se <- sqrt(partial_slope_variance)
# 这里检验在已知日龄后，体重能否进一步解释收缩压的变异。分母用含日龄和体重的模型误差均方。
partial_t <- partial_slope / partial_se
partial_F <- partial_ss_gain / partial_mse
partial_t_abs <- abs(partial_t)
partial_tail <- pt(partial_t_abs, df = partial_df, lower.tail = FALSE)
partial_p <- 2 * partial_tail

# 7.5　把表6的两列排成两行。先看 q_before 和 q_after，再看减少的平方和 ss_gain。
# 普通相关行用 130.5375 ÷ 38.6000 得 F≈3.3818。偏相关行用 82.2191 ÷ 6.1463 得体重的部分 F≈13.3770。
test_name <- c("普通", "偏相关")
q_before <- c(ordinary_q_before, partial_q_before)
q_after <- c(ordinary_q_after, partial_q_after)
ss_gain <- c(ordinary_ss_gain, partial_ss_gain)
error_df <- c(ordinary_df, partial_df)
mse_values <- c(ordinary_mse, partial_mse)
slopes <- c(ordinary_slope, partial_slope)
slope_se <- c(ordinary_se, partial_se)
f_values <- c(ordinary_F, partial_F)
t_values <- c(ordinary_t, partial_t)
p_values <- c(ordinary_p, partial_p)
test_decomposition <- data.frame(test = test_name, q_before = q_before, q_after = q_after,
                                 ss_gain = ss_gain, df = error_df,
                                 mse = mse_values, slope = slopes, se = slope_se, F = f_values,
                                 t = t_values, p = p_values)
test_decomposition
# 每行只添加体重一个系数，所以同一行 F 应等于 t 的平方。下面各项差值应接近0，微小非零值可来自舍入。
test_decomposition_check <- c(ordinary_F_difference = ordinary_F - ordinary_t^2,
  partial_F_difference = partial_F - partial_t^2,
  ordinary_t_difference = ordinary_t - pearson_t_manual,
  ordinary_p_difference = ordinary_p - pearson_test$p.value,
  partial_t_difference = partial_t - partial_t_from_lm,
  partial_p_difference = partial_p - partial_p_from_lm)
test_decomposition_check

# 问题8：把出生体重由盎司换成克，比较斜率、相关系数和拟合值 ----
# 沿用问题7含日龄的模型。1 oz 约为28.3495 g。看 weight_g_coefficients 的体重项，与 partial_slope 比较。
weight_g <- x * 28.3495
weight_g_fit <- lm(y ~ weight_g + z)
# 取出全部系数。weight_g 这一项的单位是 mmHg/g，原来的 x 项用 mmHg/oz。
weight_g_coefficients <- coef(weight_g_fit)
weight_g_coefficients
# 换算后体重系数约为原来的 1/28.3495。再比较两种单位下的普通相关及每个人的拟合值。
original_r_for_unit <- cor(x, y)
grams_r_for_unit <- cor(weight_g, y)
partial_fitted <- fitted(partial_test)
weight_g_fitted <- fitted(weight_g_fit)
fitted_difference <- partial_fitted - weight_g_fitted
fitted_difference_abs <- abs(fitted_difference)
fitted_difference_max <- max(fitted_difference_abs)
unit_check <- c(r_original = original_r_for_unit, r_grams = grams_r_for_unit,
                fitted_difference = fitted_difference_max)
unit_check
# 看 unit_check。r_original 与 r_grams 应相同，fitted_difference 是16人拟合值之差的最大绝对值，应接近0。
# 练习　把本节的换算系数改为0.0283495，再运行问题8。此时体重单位为 kg，每千克对应的斜率是每克的多少倍？

if (!interactive_session) dev.off()
