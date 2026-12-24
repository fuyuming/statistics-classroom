# 统计课堂70：Pearson相关与偏相关（UTF-8）
# 数据来自 Rosner 第8版表11.8。先把工作目录设到“练习项目”，软件依赖见 README.md。
# 16名婴儿；weight为出生体重oz，sbp为收缩压mmHg，age为测压日龄天。
# 从问题1开始逐节运行；整份Source后可查看已命名的中间结果。脚本不改写原始CSV。

# 问题1：先看完整原表 ----
# 按表1顺序读取全部16行。x、y、z依次是出生体重、收缩压、测压日龄。编号只用于找人。
interactive_session <- interactive()
if (!interactive_session) grDevices::cairo_pdf("run70-plots.pdf", width = 7, height = 5)
d <- read.csv("infant_bp.csv")
raw_table <- d
raw_table
n <- nrow(d)
column_names <- names(d)
n
column_names
x <- d$weight
y <- d$sbp
z <- d$age

# 问题2：原始体重—收缩压散点，标出1号和10号 ----
# 对应图1。红色标记为1号和10号。虚线表示两列均数，先观察两人分别在哪个象限。
plot(x, y, pch = 19, xlab = "出生体重（oz）", ylab = "收缩压（mmHg）",
     main = "出生体重与收缩压")
# 用编号找到对应行，调整表格顺序后仍能标对人。
chosen <- d$id %in% c(1, 10)
mx <- mean(x)
my <- mean(y)
abline(v = mx, h = my, col = "grey60", lty = 2)
points(x[chosen], y[chosen], pch = 19, col = "firebrick", cex = 1.3)
text(x[chosen], y[chosen], labels = d$id[chosen], pos = 3, col = "firebrick")


# 问题3：用离差手算 Pearson r，并用原生函数检验零相关 ----
# 对应表2及式（1b）、（1c）。每个人的离差相乘后求和得到 Sxy。Sxx、Syy 则分别将一列离差平方后求和。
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
Sxx <- sum(x_deviation_square)
Syy <- sum(y_deviation_square)
Sxy <- sum(deviation_product)
Sxx
Syy
Sxy
pearson_r_manual <- Sxy / sqrt(Sxx * Syy)
pearson_r <- pearson_r_manual
pearson_df <- n - 2
pearson_t_manual <- pearson_r * sqrt(pearson_df / (1 - pearson_r^2))
pearson_t_abs <- abs(pearson_t_manual)
# lower.tail = FALSE 取右尾。双侧检验把两个对称尾部相加。
pearson_right_tail <- pt(pearson_t_abs, df = pearson_df, lower.tail = FALSE)
pearson_p_manual <- 2 * pearson_right_tail
pearson_manual <- c(r = pearson_r, t = pearson_t_manual, df = pearson_df, p = pearson_p_manual)
pearson_manual
pearson_test <- cor.test(x, y, method = "pearson", alternative = "two.sided")
pearson_test
pearson_fisher_z <- atanh(pearson_r)
pearson_fisher_se <- 1 / sqrt(n - 3)
# 95% 双侧区间每尾留 2.5%。在 Fisher z 尺度上计算上下限，最后变回 r。
pearson_fisher_critical <- qnorm(0.975)
directions <- c(-1, 1)
z_limits <- pearson_fisher_z + directions * pearson_fisher_critical * pearson_fisher_se
pearson_fisher_interval <- tanh(z_limits)
pearson_fisher_interval

# 问题4：分别用日龄拟合体重和收缩压，查看残差 ----
# 对应式（2）、图2和表4。两条直线都含截距。系数第一个是截距，第二个是日龄斜率。原始值减拟合值得到残差。
weight_age_fit <- lm(x ~ z)
sbp_age_fit <- lm(y ~ z)
weight_age_coefficients <- coef(weight_age_fit)
sbp_age_coefficients <- coef(sbp_age_fit)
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
age_line_manual <- data.frame(response = c("weight", "sbp"),
  intercept_manual = c(weight_age_intercept_manual, sbp_age_intercept_manual),
  slope_manual = c(weight_age_slope_manual, sbp_age_slope_manual),
  intercept_fit = c(weight_age_coefficients[1], sbp_age_coefficients[1]),
  slope_fit = c(weight_age_coefficients[2], sbp_age_coefficients[2]))
z_deviation_table
z_totals
age_line_manual
weight_age_coefficients
sbp_age_coefficients
weight_fitted <- fitted(weight_age_fit)
sbp_fitted <- fitted(sbp_age_fit)
weight_residual <- residuals(weight_age_fit)
sbp_residual <- residuals(sbp_age_fit)
residual_table <- data.frame(id = d$id, age = z, weight = x, sbp = y,
                             weight_residual = weight_residual,
                             sbp_residual = sbp_residual)
residual_table
residual_check_ids <- c(1, 10)
residual_check <- residual_table[residual_table$id %in% residual_check_ids, ]
residual_check
# 表3中的3天拟合值来自全部16人的回归直线。另算日龄为3天的7人均数，比较两种估计。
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

# 问题5：残差散点图 ----
# 对应图3。虚线交点为两个零。1号在右上，10号在左上。所有16人都参与计算。
plot(weight_residual, sbp_residual, pch = 19,
     xlab = "控制日龄后的体重残差（oz）",
     ylab = "控制日龄后的收缩压残差（mmHg）",
     main = "控制日龄后的残差散点")
abline(h = 0, v = 0, col = "grey60", lty = 2)
points(weight_residual[chosen], sbp_residual[chosen], pch = 19, col = "firebrick")
text(weight_residual[chosen], sbp_residual[chosen], labels = d$id[chosen], pos = 3, col = "firebrick")

# 问题6：用两列残差计算偏相关，不直接把普通相关的P当作偏相关P ----
# 对应式（3）和式（4c）。把同一个人的两个残差相乘，再对16人求和。控制一个变量，自由度为 n−3。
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
residual_product_table <- data.frame(id = d$id, ex = ex, ey = ey,
                                     ex2 = ex2, ey2 = ey2, ex_ey = ex_ey)
residual_product_totals <- c(ex_total = ex_total, ey_total = ey_total,
                             ex2_total = weight_residual_square_sum,
                             ey2_total = sbp_residual_square_sum,
                             ex_ey_total = residual_cross_product)
residual_product_table
residual_product_totals
partial_r_manual <- residual_cross_product /
  sqrt(weight_residual_square_sum * sbp_residual_square_sum)
partial_r <- partial_r_manual
residual_cross_product
weight_residual_square_sum
sbp_residual_square_sum
partial_df <- n - 3
partial_t_manual <- partial_r * sqrt(partial_df / (1 - partial_r^2))
partial_t_abs <- abs(partial_t_manual)
partial_right_tail <- pt(partial_t_abs, df = partial_df, lower.tail = FALSE)
partial_p_manual <- 2 * partial_right_tail
partial_manual <- c(r = partial_r, t = partial_t_manual, df = partial_df, p = partial_p_manual)
partial_manual

# 问题7：从回归结果核对相关检验，比较加入体重前后的残差平方和 ----
# 另一种核对方法。用体重与血压、体重与日龄、血压与日龄这三个相关系数也能算出相同的偏相关。
r_xy <- cor(x, y)
r_xz <- cor(x, z)
r_yz <- cor(y, z)
partial_numerator <- r_xy - r_xz * r_yz
partial_denominator <- sqrt((1 - r_xz^2) * (1 - r_yz^2))
partial_formula_check <- partial_numerator / partial_denominator
partial_formula_check

# 模型中同时纳入体重和日龄。查看 x 行的 t 值和双侧 P，与问题6比较。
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

# 表6与式（4c）。先看加入体重前的平方和，再减去加入体重后的平方和。
ordinary_test <- lm(y ~ x)
ordinary_residual <- residuals(ordinary_test)
# 普通相关以全体收缩压均数为基准，加入体重后估计截距和体重系数。
ordinary_q_before <- Syy
ordinary_q_after <- sum(ordinary_residual^2)
ordinary_ss_gain <- ordinary_q_before - ordinary_q_after
ordinary_df <- n - 2
ordinary_mse <- ordinary_q_after / ordinary_df
# 表6普通相关。用表2的离差计算体重斜率和估计标准误。
ordinary_slope <- Sxy / Sxx
ordinary_slope_variance <- ordinary_mse / Sxx
ordinary_se <- sqrt(ordinary_slope_variance)
# t 用体重系数除以标准误，F 从加入体重后减少的平方和另算。新增一项，自由度为 1。
ordinary_t <- ordinary_slope / ordinary_se
ordinary_F <- ordinary_ss_gain / ordinary_mse
ordinary_t_abs <- abs(ordinary_t)
ordinary_tail <- pt(ordinary_t_abs, df = ordinary_df, lower.tail = FALSE)
ordinary_p <- 2 * ordinary_tail
# 偏相关先用日龄解释收缩压。保留日龄，再加入体重，新增一个系数。
partial_q_before <- sbp_residual_square_sum
partial_fitted <- fitted(partial_test)
partial_residual <- y - partial_fitted
partial_q_after <- sum(partial_residual^2)
partial_ss_gain <- partial_q_before - partial_q_after
partial_mse <- partial_q_after / partial_df
# 表6偏相关。保留日龄后，用表5两列残差的乘积和与体重残差平方和。
partial_slope <- residual_cross_product / weight_residual_square_sum
partial_slope_variance <- partial_mse / weight_residual_square_sum
partial_se <- sqrt(partial_slope_variance)
# t 用体重系数除以标准误，F 从加入体重后减少的平方和另算。新增一项，自由度为 1。
partial_t <- partial_slope / partial_se
partial_F <- partial_ss_gain / partial_mse
partial_t_abs <- abs(partial_t)
partial_tail <- pt(partial_t_abs, df = partial_df, lower.tail = FALSE)
partial_p <- 2 * partial_tail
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
test_decomposition_check <- c(ordinary_F_difference = ordinary_F - ordinary_t^2,
  partial_F_difference = partial_F - partial_t^2,
  ordinary_t_difference = ordinary_t - pearson_t_manual,
  ordinary_p_difference = ordinary_p - pearson_test$p.value,
  partial_t_difference = partial_t - partial_t_from_lm,
  partial_p_difference = partial_p - partial_p_from_lm)
test_decomposition_check

# 问题8：把oz换成g，检查相关系数和拟合值是否保持 ----
# 比较同一人的拟合值和不同单位下的体重斜率。拟合值的最大绝对差通常接近0。
weight_g <- x * 28.3495
weight_g_fit <- lm(y ~ weight_g + z)
weight_g_coefficients <- coef(weight_g_fit)
weight_g_coefficients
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

if (!interactive_session) dev.off()
