# 统计课堂75　从线性回归到非线性回归：拟合出来是曲线，就一定是非线性回归吗？（UTF-8）
# 先打开同目录的统计课堂75.Rproj。只用 R 自带的函数，按问题1至6依次运行。
# 原始数据为 datasets::Puromycin 中 treated 的12条初速。浓度单位 ppm，初速为 counts/min/min。
# 数值留在工作空间，图在 Plots。用 Rscript 跑完整脚本时，图默认写入当前目录的 Rplots.pdf。

# 问题1　表1的两个读数怎样存放？ ----
# 增加显示位数，让后面的输出与正文一致；估计时一直使用完整精度。
old_options <- options(digits = 9)
d <- read.csv("treated.csv")
d
# 同一档的两条记录上下相邻。先查看原表，再取出浓度与反应初速。
x <- d$conc
y <- d$rate
# aggregate 按浓度求平均，用来读趋势。拟合仍用12条记录，每条权重相同。
means <- aggregate(rate ~ conc, data = d, FUN = mean)
means

# 问题2　从直线到抛物线，哪一列可以预先算好？ ----
# lm 默认带截距。rate ~ conc 用浓度解释初速，coef 取系数，fitted 按原行序取拟合值。
# 从低浓度到高浓度读 linear_residual。正值表示实测值在直线上方。
line_fit <- lm(rate ~ conc, data = d)
line_fit
linear_coefficients <- coef(line_fit)
linear_fitted_rate <- fitted(line_fit)
linear_residual <- y - linear_fitted_rate
linear_residual
# 双中括号按名字取出浓度的斜率。试着让两个起点的浓度各增加0.01 ppm。
linear_change <- linear_coefficients[["conc"]] * 0.01
linear_change
step_from <- c(0.10, 1.00)
step_to <- step_from + 0.01
square_change <- step_to^2 - step_from^2
square_change
# 每行自己平方；lm 默认有截距，波浪线右边是已知的两列数。
d$x2 <- d$conc^2
quad <- lm(rate ~ conc + x2, data = d)
quad
# 图2底部的残差平方和，单位为初速单位的平方。
rss_q <- deviance(quad)
rss_q
# 先看截距和两项系数，再用双中括号按名字取出单个数值。x 和 x2 随同一个浓度一起变。
b <- coef(quad)
b
x0 <- 0.11
x0_squared <- x0^2
quad_at_011 <- b[["(Intercept)"]] + b[["conc"]] * x0 + b[["x2"]] * x0_squared
quad_at_011
# 同一个二次方程，0.80 ppm和1.10 ppm处谁更高？两者之间有没有测量？
quadratic_reference_concentrations <- c(0.80, 1.10)
quadratic_reference_table <- data.frame(conc = quadratic_reference_concentrations)
quadratic_reference_table$x2 <- quadratic_reference_concentrations^2
# predict 把 newdata 中每一行的 conc 和 x2 代回同一条抛物线，估计该浓度的平均初速。
quadratic_reference_rates <- predict(quad, newdata = quadratic_reference_table)
quadratic_reference_table$quadratic_rate <- quadratic_reference_rates
quadratic_reference_table
# 在实测浓度范围内均匀取点连线，对照图1。竖虚线落在两档之间。
xmin <- min(x)
xmax <- max(x)
grid_x <- seq(xmin, xmax, length.out = 300)
grid_d <- data.frame(conc = grid_x)
grid_d$x2 <- grid_x^2
curve_q <- predict(quad, newdata = grid_d)
curve_line <- predict(line_fit, newdata = grid_d)

transition_rates <- c(y, curve_q, curve_line)
transition_range <- range(transition_rates)
plot(x, y, ylim = transition_range, pch = 16, xlab = "Concentration (ppm)",
     ylab = "Initial rate (counts/min/min)")
lines(grid_x, curve_line, col = "#596875", lwd = 2)
lines(grid_x, curve_q, col = "#b74921", lty = 2, lwd = 2)
abline(v = 0.80, lty = 3, col = "#7096ae")
first_names <- c("Linear", "Quadratic")
first_types <- c(1, 2)
first_colors <- c("#596875", "#b74921")
legend("bottomright", legend = first_names, lty = first_types,
       col = first_colors, lwd = 2, bty = "n")

# 只测了一个变量。把这列数和它的平方放进方程，两列的相关系数有多大？
# 对照练习图A。含截距，另有浓度和浓度平方两列。用 r 算 VIF，观察换原点前后的变化。
r_raw <- cor(x, d$x2)
vif_raw <- 1 / (1 - r_raw^2)
raw_pair <- c(r = r_raw, VIF = vif_raw)
raw_pair
# 用12行浓度的均值作为新原点。先减均值，再平方。
x_mean <- mean(x)
xc <- x - x_mean
xc2 <- xc^2
d$xc <- xc
d$xc2 <- xc2
r_center <- cor(d$xc, d$xc2)
vif_center <- 1 / (1 - r_center^2)
x_mean
new_pair <- c(r = r_center, VIF = vif_center)
new_pair
# 保留截距、一次项和平方项。逐行比较两次拟合值，再看最大绝对差。
quad_center <- lm(rate ~ xc + xc2, data = d)
quad_center
quad_center_coefficients <- coef(quad_center)
quad_center_coefficients
quad_center_fitted <- fitted(quad_center)
quad_raw_fitted <- fitted(quad)
quad_fitted_difference <- quad_raw_fitted - quad_center_fitted
quad_fitted_absolute_difference <- abs(quad_fitted_difference)
max_abs_fit_difference <- max(quad_fitted_absolute_difference)
quad_center_residual <- y - quad_center_fitted
quad_center_rss <- sum(quad_center_residual^2)
max_abs_fit_difference
quad_center_rss
# 对照练习图B。先画原模型的橙色实线，再在原浓度轴上叠加中心化后的蓝色虚线。
grid_centered <- grid_x - x_mean
grid_centered_squared <- grid_centered^2
grid_centered_data <- data.frame(xc = grid_centered, xc2 = grid_centered_squared)
curve_q_center <- predict(quad_center, newdata = grid_centered_data)
overlay_rates <- c(y, curve_q, curve_q_center)
overlay_range <- range(overlay_rates)
plot(x, y, ylim = overlay_range, pch = 16, xlab = "Concentration (ppm)",
     ylab = "Initial rate (counts/min/min)")
lines(grid_x, curve_q, col = "#b74921", lwd = 3)
lines(grid_x, curve_q_center, col = "#1769aa", lty = 2, lwd = 1)
overlay_labels <- c("Raw", "Centered")
overlay_types <- c(1, 2)
overlay_colors <- c("#b74921", "#1769aa")
overlay_widths <- c(3, 1)
legend("bottomright", legend = overlay_labels, lty = overlay_types,
       col = overlay_colors, lwd = overlay_widths, bty = "n")

# 问题3　K 已知和 K 要估计，差别在哪里？ ----
# 表2。按原表顺序取六档浓度。分别假定 K 是0.06、0.11，比较最后两列。
levels_x <- unique(x)
levels_x_squared <- levels_x^2
fixed_k_006 <- 0.06
fixed_k_011 <- 0.11
fraction_k_006 <- levels_x / (fixed_k_006 + levels_x)
fraction_k_011 <- levels_x / (fixed_k_011 + levels_x)
fixed_k_table <- data.frame(x = levels_x, x_squared = levels_x_squared,
                            x_over_006_plus_x = fraction_k_006,
                            x_over_011_plus_x = fraction_k_011)
fixed_k_table
# 第一种情形。假定 K 已知且固定在0.06，给全部12行配上各自的比例 z。
z <- x / (fixed_k_006 + x)
fixed_data <- data.frame(rate = y, z = z)
# 公式中写 0 + z 就不估计截距，唯一的斜率就是 V。
fixed_fit <- lm(rate ~ 0 + z, data = fixed_data)
fixed_fit
fixed_coefficients <- coef(fixed_fit)
fixed_V <- fixed_coefficients[["z"]]
fixed_V

# 第二种情形。K 也要估计，0.06只用来起步。读数最高约200，0.06 ppm处约100。
start1 <- list(V = 200, K = 0.06)
# 初始的比例与 z 相同。拟合时 K 可以改变。
initial_fraction <- x / (start1$K + x)
initial_fraction
# 看第3、4条对起始残差平方和的贡献。
initial_fitted <- start1$V * initial_fraction
initial_residual <- y - initial_fitted
initial_square <- initial_residual^2
initial_table <- data.frame(x, y, initial_fitted, initial_residual, initial_square)
initial_table
initial_pair <- initial_square[3] + initial_square[4]
initial_pair
initial_rss <- sum(initial_square)
initial_rss
# nls 按非线性最小二乘法一起调整 V、K。先看图4的R原生完整输出和末尾收敛信息。
# trace=TRUE 会从 start1 起点显示迭代；新手可先观察前5轮RSS怎样下降，再看最终sat。
sat <- nls(rate ~ V * conc/(K + conc),
           data = d, start = start1,
           trace = TRUE)
sat
# isConv 标出是否达到停止标准。coef 取得参数估计，保留未舍入值。
converged_1 <- sat$convInfo$isConv
converged_1
par_1 <- coef(sat)
par_1
V_1 <- par_1[["V"]]
K_1 <- par_1[["K"]]
half_V_1 <- V_1 / 2
half_V_1
# 把0.11 ppm代入米氏方程，对应式（5）。结果的单位是 counts/min/min。
sat_at_011 <- V_1 * x0 / (K_1 + x0)
sat_at_011

# 对照图3，单独复算高斯－牛顿法的第一步。三种软件原本的迭代过程可以不同。
# 每次固定另一个参数。scale_V 和 scale_K 是初速分别对 V、K 的变化率（偏导数）。
# 两个公式的来历和0.06 ppm这一行的数字见 README。
scale_V <- initial_fraction
scale_K <- -start1$V * x / (start1$K + x)^2
# 用这两列拟合当前残差，不加截距。两个系数是 V、K 各自的调整量。
gn_data <- data.frame(initial_residual, scale_V, scale_K)
gn_fit <- lm(initial_residual ~ 0 + scale_V + scale_K, data = gn_data)
gn_fit
gn_coefficients <- coef(gn_fit)
gn_coefficients
# 分别加回起点，再用原来的米氏方程算这一整步走完后的残差平方和。
step1_V <- start1$V + gn_coefficients[["scale_V"]]
step1_K <- start1$K + gn_coefficients[["scale_K"]]
step1_parameters <- c(V = step1_V, K = step1_K)
step1_fitted <- step1_parameters[["V"]] * x / (step1_parameters[["K"]] + x)
step1_residual <- y - step1_fitted
step1_square <- step1_residual^2
step1_rss <- sum(step1_square)
# 对照图4第二组。这里用公式算变化率，nls 用数值近似。K 核对到小数点后六位。
# 比较 step1_rss 与 initial_rss，判断这一步有没有使12个残差的平方和下降。
step1_V
step1_K
step1_rss

# 问题4　换起点，两个参数和残差平方和会改变多少？ ----
# 仍使用同一个方程、同12个读数和相同权重。只把两个起点改到300、0.15。
start2 <- list(V = 300, K = 0.15)
sat2 <- nls(rate ~ V * conc/(K + conc),
            data = d, start = start2)
sat2
par_2 <- coef(sat2)
par_2
converged_2 <- sat2$convInfo$isConv
rss_1 <- deviance(sat)
rss_2 <- deviance(sat2)
# 每一行是一种起点。比较两行的 estimated_V、estimated_K 和 RSS，留意末位数。
start_V <- c(start1$V, start2$V)
start_K <- c(start1$K, start2$K)
estimated_V <- c(V_1, par_2[["V"]])
estimated_K <- c(K_1, par_2[["K"]])
RSS <- c(rss_1, rss_2)
converged <- c(converged_1, converged_2)
start_comparison <- data.frame(start_V, start_K, estimated_V, estimated_K,
                               RSS, converged, row.names = NULL)
start_comparison

# 问题5　总和小的模型会在每一条记录上都更接近实测值吗？ ----
# fitted 沿用原始行序。每行的残差都用实测值减去对应的拟合值。
fit_q <- fitted(quad)
fit_s <- fitted(sat)
res_q <- y - fit_q
res_s <- y - fit_s
residual_table <- data.frame(x, y, fit_q, res_q, fit_s, res_s)
residual_table
# 逗号前写行号，逗号后留空表示保留所有列。第5、6条都来自0.11 ppm。
row_5 <- residual_table[5, ]
row_6 <- residual_table[6, ]
row_5
row_6
# 对全体记录先逐个平方再求和，对照图2与图4。第5条和第6条各自又怎样变化？
squares_q <- res_q^2
squares_s <- res_s^2
quadratic_rss <- sum(squares_q)
saturation_rss <- sum(squares_s)
quadratic_rss
saturation_rss
# 与图5一样按浓度从低到高等距放置。同档两次读数共用一个横坐标。
level_id <- match(x, levels_x)
ticks_x <- seq_along(levels_x)
limits_y <- c(-42, 32)
panels <- c(2, 1)
margins <- c(3.7, 4.5, 2, 1)
label_margins <- c(2.25, 0.7, 0)
old_plot <- par(mfrow = panels, mar = margins, mgp = label_margins)
plot(level_id, res_q, xaxt = "n", ylim = limits_y, pch = 16, col = "#b74921",
     main = "Quadratic", ylab = "Residual (counts/min/min)", xlab = "Concentration (ppm)")
axis(1, at = ticks_x, labels = levels_x)
abline(h = 0, lty = 2)
plot(level_id, res_s, xaxt = "n", ylim = limits_y, pch = 16, col = "#017470",
     main = "Michaelis-Menten", ylab = "Residual (counts/min/min)", xlab = "Concentration (ppm)")
axis(1, at = ticks_x, labels = levels_x)
abline(h = 0, lty = 2)
par(old_plot)

# 问题6　两条曲线在0.80、1.10、1.50 ppm处各给出怎样的估计？ ----
# 沿用问题2的浓度网格，叠加米氏曲线，对照正文图6。
curve_s <- predict(sat, newdata = grid_d)
all_rates <- c(y, curve_q, curve_s)
limits_rate <- range(all_rates)
plot(x, y, ylim = limits_rate, pch = 16, xlab = "Concentration (ppm)",
     ylab = "Initial rate (counts/min/min)")
lines(grid_x, curve_q, col = "#b74921", lty = 2, lwd = 2)
lines(grid_x, curve_s, col = "#017470", lwd = 2)
legend_names <- c("Quadratic", "Michaelis-Menten")
legend_types <- c(2, 1)
legend_colors <- c("#b74921", "#017470")
legend("bottomright", legend = legend_names, lty = legend_types,
       col = legend_colors, lwd = 2, bty = "n")
# 对照图7。第二次只把下一行第一个目标从0.80改成0.22，再运行本节。
target <- c(0.80, 1.10, 1.50)
new_d <- data.frame(conc = target)
new_d$x2 <- target^2
pred_q <- predict(quad, newdata = new_d)
pred_q
pred_s <- predict(sat, newdata = new_d)
pred_s
# TRUE 表示目标落在原始范围内，包含端点。范围内也可能没有原始测量。
inside_data_range <- target >= xmin & target <= xmax
prediction_table <- data.frame(target, pred_q, pred_s, inside_data_range)
prediction_table
options(old_options)
