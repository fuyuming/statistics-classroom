# 统计课堂70：一元线性回归（UTF-8）
# 目标：用9名成年人的年龄和血清总胆固醇，逐步理解散点图、离差乘积、斜率、截距、预测和残差。
# 数据为颜艳、王彤《医学统计学》第5版例9-1表9-1。每行一人，年龄为岁，胆固醇为 mmol/L。
# 在RStudio中打开本目录，从“问题1”开始逐节运行；整份Source后可在环境窗格查看对象。
# 本脚本只读取age.csv，不改写原始数据；绘图默认显示在RStudio的Plots窗格。

# 问题1：先看完整原表，9个人是否都进入计算？ ----
# 用Rscript整份运行时，让两幅图写入同一个支持中文的PDF。RStudio中直接查看绘图区。
interactive_session <- interactive()
if (!interactive_session) {
  grDevices::cairo_pdf("age-plots.pdf", width = 7, height = 5, onefile = TRUE)
}
d <- read.csv("age.csv")
raw_table <- d
# 直接查看对象，先确认每行是一人、三列依次为编号、年龄和血清总胆固醇。
raw_table
# id 是编号。先看第一行，P01 对应正文第1人，年龄56岁，实测5.32 mmol/L。
n_rows <- nrow(d)
column_names <- names(d)
n_rows
column_names

# 问题2：先画9个人的年龄—胆固醇散点图 ----
x <- d$x_age_years
y <- d$y_cholesterol_mmol_L
# 横轴是年龄，纵轴是胆固醇；每个点代表一名成年人。从左往右看，9个点大体向右上方分布。
plot(x, y, pch = 19, xlab = "年龄（岁）", ylab = "血清总胆固醇（mmol/L）",
     main = "9名成年人：年龄与血清总胆固醇")

# 问题3：逐人计算离差和离差乘积，哪些人的离差乘积为正？ ----
x_mean <- mean(x)
y_mean <- mean(y)
# 离差是“个人值−全体均数”。同一人的两个离差同号时，乘积为正，给离差乘积和增加一项正数。
x_deviation <- x - x_mean
y_deviation <- y - y_mean
deviation_product <- x_deviation * y_deviation
step_table <- data.frame(id = d$id, age = x, cholesterol = y,
                         age_deviation = x_deviation,
                         cholesterol_deviation = y_deviation,
                         product = deviation_product)
step_table
# P01的两个离差都为正，乘积约17.44。P08的年龄高于均数，胆固醇低于均数，乘积为负。

# 问题4：用 Sxy/Sxx 手算斜率，再由均数点求截距 ----
x_deviation_square <- x_deviation^2
y_deviation_square <- y_deviation^2
# Sxx、Syy分别是横纵离差平方和，Sxy是配对离差乘积和。
Sxx <- sum(x_deviation_square)
Sxy <- sum(deviation_product)
Syy <- sum(y_deviation_square)
# 比较正文式（6）。自变量是年龄，所以分母用年龄离差平方和 Sxx。
slope_manual <- Sxy / Sxx
intercept_manual <- y_mean - slope_manual * x_mean
manual_coefficients <- data.frame(intercept = intercept_manual, slope = slope_manual,
                                  x_mean = x_mean, y_mean = y_mean,
                                  Sxx = Sxx, Sxy = Sxy, Syy = Syy)
manual_coefficients
mean_point_check <- c(predicted_at_x_mean = intercept_manual + slope_manual * x_mean,
                      observed_y_mean = y_mean)
mean_point_check
# 把平均年龄代入回归线，应得到平均胆固醇4.148889。这个结果检验直线是否通过均数点。

# 问题5：用R的线性回归函数核验手算系数 ----
fit <- lm(y ~ x)
# lm按带截距的一元线性模型拟合；coef(fit)的第一项是截距，第二项是年龄斜率。
coef(fit)
terms_fit <- coef(fit)
# R从1开始编号，按图2中的顺序提取。
lm_intercept <- terms_fit[1]
lm_slope <- terms_fit[2]
coefficient_check <- data.frame(manual_intercept = intercept_manual,
                                lm_intercept = lm_intercept,
                                manual_slope = slope_manual,
                                lm_slope = lm_slope)
coefficient_check
# 对照两种算法，截距约1.29098，斜率约0.06952 mmol/L 每岁。

# 问题6：估计40、41、50岁人群的平均胆固醇，并看41岁这人的纵向残差 ----
ages <- c(40, 41, 50)
# people把待估年龄放入与模型自变量同名的x列，predict返回条件均数估计。
people <- data.frame(x = ages)
est <- predict(fit, newdata = people)
est
age_estimates <- data.frame(age = ages,
                            estimated_mean_cholesterol = est)
age_estimates
# 第一行是40岁人群均数的估计。用第三行减第一行，得到50岁和40岁两组的估计均数差。

difference_10 <- est[3] - est[1]
difference_10

# fitted 给出原来9人的拟合值，residuals 给出相应残差。
fitted_value <- fitted(fit)
residual <- residuals(fit)
# residual=观测值−拟合值；这里的41岁残差是图中红色竖线的长度和方向。
residual_table <- data.frame(id = d$id, age = x, observed = y,
                             fitted = fitted_value, residual = residual)
residual_table
# 逗号前选中41岁所在的行，逗号后留空，保留这一行的全部列。
is_41 <- residual_table$age == 41
person_41 <- residual_table[is_41, ]
person_41
# 看 residual 列。4.67 减去约4.1412，得到正残差约0.529 mmol/L。

# 问题7：在散点图上加最优直线，并标出41岁人的纵向残差 ----
plot(x, y, pch = 19, xlab = "年龄（岁）", ylab = "血清总胆固醇（mmol/L）",
     main = "回归线与41岁个体的纵向残差")
abline(fit, col = "steelblue", lwd = 2)
points(person_41$age, person_41$observed, pch = 19, col = "firebrick", cex = 1.3)
segments(person_41$age, person_41$fitted, person_41$age,
         person_41$observed, col = "firebrick", lwd = 2)
text(person_41$age, person_41$observed, labels = "41", pos = 3, col = "firebrick")

# 问题8：练习两条候选斜率，比较它们和最优线的RSS ----
# 各条线都经过均数点，每换一次斜率，截距也要跟着重算。
candidate_slopes <- c(0.05, 0.09, slope_manual)

indices <- seq_along(candidate_slopes)
number_of_candidates <- length(candidate_slopes)
candidate_rss <- numeric(number_of_candidates)
# j 从1到3，每次用一个斜率，结果放在第 j 个位置。
for (j in indices) {
  # 每条候选线都通过均数点，因此截距由 y_mean - slope*x_mean 给出。
  candidate_intercept <- y_mean - candidate_slopes[j] * x_mean
  candidate_fitted <- candidate_intercept + candidate_slopes[j] * x
  candidate_residual <- y - candidate_fitted
  # RSS把9个纵向残差平方后相加，越小表示这条候选线离数据整体越近。
  candidate_rss[j] <- sum(candidate_residual^2)
}
rss_comparison <- data.frame(slope = candidate_slopes,
                             RSS = candidate_rss)
rss_comparison
# 看RSS列，哪一行的残差平方和最小？再把第一条线的斜率改成手算斜率，比较并列的两行。

if (!interactive_session) {
  dev.off()
}
