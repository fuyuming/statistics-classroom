# 统计课堂73　回归模型诊断（UTF-8）
# 数据来自颜艳、王彤《医学统计学》第5版第142页表9-1。每行一名健康成人。
# 在 RStudio 打开同目录的 Rproj，问题1～8用自带包，问题9～13按 README 先安装 car、performance 和 see。
# 依次运行13节。查看对象可选中单独一行的对象名运行。图见 Plots，数值留在环境中。
# Rscript 运行整份脚本时，默认图形设备在当前目录生成 Rplots.pdf。

# 问题1　原表中一行代表谁？ ----
d <- read.csv("age.csv")
d
# id 中的 P03 是表1第3人。x 为年龄（岁），y 为血清总胆固醇（mmol/L）。
x <- d$x_age_years
y <- d$y_cholesterol_mmol_L
n <- nrow(d)
n

# 问题2　怎样手算斜率和截距？年龄相差10岁，平均读数相差多少？ ----
# 先在《斜率与截距手算练习.pdf》上算好，再逐行核对。
# 每列减去本列的均数，逐行算两离差的乘积和年龄离差的平方。
x_bar <- mean(x)
y_bar <- mean(y)
x_bar
y_bar
centered_age <- x - x_bar
centered_y <- y - y_bar
deviation_product <- centered_age * centered_y
squared_age <- centered_age^2
manual_table <- data.frame(id = d$id, centered_age, centered_y,
                           deviation_product, squared_age)
manual_table
sxy <- sum(deviation_product)
sxx <- sum(squared_age)
slope_manual <- sxy / sxx
intercept_manual <- y_bar - slope_manual * x_bar
sxy
sxx
slope_manual
intercept_manual
# lm 默认包含截距。先看完整回归摘要，再看图1对应的两个系数。
# 模拟分位数图时要重新拟合，先为 x 和 y 准备同一份模型数据。
model_data <- data.frame(x, y)
fit <- lm(y ~ x, data = model_data)
fit_result <- summary(fit)
fit_result
cf <- coef(fit)
cf
# x 行的 t 和 P 检验总体斜率为零。不能由 P 值判断直线是否合适。
b0 <- cf["(Intercept)"]
b1 <- cf["x"]
# confint 的两列为95%置信区间的两端。用 x 行求年龄相差10岁时的平均差。
coefficient_intervals <- confint(fit, level = 0.95)
coefficient_intervals
slope_ci <- coefficient_intervals["x", ]
ten_year_difference <- 10 * b1
ten_year_difference_ci <- 10 * slope_ci
ten_year_difference
ten_year_difference_ci
# 单位为 mmol/L。这里比较年龄不同的人群，并未追踪同一个人10年。

# 问题3　从图2的原始记录到图3的残差，8号的点怎样移动？ ----
fitted_values <- fitted(fit)
residuals_fit <- residuals(fit)
# 同一行实测减拟合。R 从第1行开始编号，逗号后留空表示保留全部列。
residual_table <- data.frame(id = d$id, x, y, fitted_values, residuals_fit)
residual_table
residual_3 <- residual_table[3, ]
residual_8 <- residual_table[8, ]
residual_3
residual_8
# 第一图的竖线从拟合值连到实测值。第二图中，负残差落在零线下。
# 英文坐标避免无中文字体时缺字。用同一组编号跟踪各点。
ids <- seq_len(n)
limits_y <- extendrange(y, f = 0.12)
plot(x, y, xlab = "Age (years)", ylab = "Cholesterol (mmol/L)",
     pch = 16, ylim = limits_y)
abline(fit, col = "steelblue")
focus <- c(3, 8)
segments(x[focus], fitted_values[focus], x[focus], y[focus], col = "tomato")
text(x, y, labels = ids, pos = 3, cex = 0.8)
plot(fitted_values, residuals_fit, xlab = "Fitted value (mmol/L)",
     ylab = "Residual (mmol/L)", pch = 16)
abline(h = 0, lty = 2)
text(fitted_values, residuals_fit, labels = ids, pos = 2, cex = 0.8)
# 从左向右检查零线两侧有无弯曲或漏斗形。独立性还须回查抽样方式。

# 问题4　为什么要把残差标准化？图4两端是哪两人？ ----
# 对照式（4）和式（5b）。用全部9人的原始残差，两个合计应为0或极接近0。
age_times_residual <- x * residuals_fit
sum_e <- sum(residuals_fit)
sum_xe <- sum(age_times_residual)
sum_e
sum_xe
# 遮住最后两人的残差。取前7行求和，仍用9人拟合的直线。
first7_e <- residuals_fit[1:7]
first7_xe <- age_times_residual[1:7]
sum_e7 <- sum(first7_e)
sum_xe7 <- sum(first7_xe)
sum_e7
sum_xe7
# 式（6）两行的右边分别是这两个合计的相反数。先消去8号，再求8号。
age8 <- x[8]
age9 <- x[9]
age_gap <- age9 - age8
remaining_product <- -sum_xe7 + age8 * sum_e7
recovered_e9 <- remaining_product / age_gap
recovered_e8 <- -sum_e7 - recovered_e9
recovered_e9
recovered_e8
# 对照问题3的 residual_table，核对第9行与第8行。
residual_table

# 截距和斜率用去两个自由度。逐个平方后求和，除以自由度再开方。
squared_residuals <- residuals_fit^2
sse <- sum(squared_residuals)
df_residual <- n - 2
mse <- sse / df_residual
s <- sqrt(mse)
sse
df_residual
s
# 杠杆值只和年龄位置有关。这里沿用问题2已经算好的中心化量。
leverage <- hatvalues(fit)
leverage
h_manual <- 1 / n + squared_age / sxx
h_manual
# 各人的残差标准差不同。标准化以后没有单位，8号的结果约为 -1.88。
remaining <- 1 - leverage
residual_scale <- s * sqrt(remaining)
z_manual <- residuals_fit / residual_scale
z_manual
rstandard_values <- rstandard(fit)
rstandard_values
# qqnorm 按残差的次序匹配理论分位数。qqline 连接两组四分位数对应的点。
qq_points <- qqnorm(rstandard_values, main = "Standardized residual Q-Q",
                    ylab = "Standardized residual", pch = 16)
qqline(rstandard_values, lty = 2)
text(qq_points$x, qq_points$y, labels = ids, pos = 2, cex = 0.8)
# 左下方8号离参考线较远。小样本中单凭尾部一两个点不能判定误差分布。

# 问题5　谁的杠杆值最大？谁对斜率的影响最大？ ----
# 图5的两条参考线各是多少？9号越过下方那条了吗？
# 沿用图1的模型，按原表编号画点
h <- hatvalues(fit)
ids <- seq_along(h)
n <- length(h)
p <- fit$rank
average_h <- p / n
multiples <- c(2, 3)
guides <- multiples * average_h
yrange <- c(0, 0.72)
plot(ids, h, ylim = yrange,
     xlab = "ID", ylab = "Hat value",
     pch = 19, xaxt = "n", las = 1,
     col = "#006D76")
axis(1, at = ids)
# 两条线分别是平均杠杆值的2倍和3倍
abline(h = guides, lty = 2,
       col = "#AF492A")
guides
h
# 先用前8人拟合，再在62岁处比较两条直线。9号的原始读数仍为5.62。
first_eight <- model_data[-9, ]
fit_first <- lm(y ~ x, data = first_eight)
first_pred <- predict(fit_first, newdata = model_data)
first_at_62 <- first_pred[9]
first_at_62
fit_all <- fitted(fit)
added_change <- fit_all[9] - first_at_62
added_change

# 只作假设演示。复制读数，每次只动一人的总胆固醇，不改原来的 y。
change <- 0.10
y9 <- y
y9[9] <- y9[9] + change
fit9 <- lm(y9 ~ x)
pred9 <- fitted(fit9)
move9 <- pred9[9] - fit_all[9]
move9
y8 <- y
y8[8] <- y8[8] + change
fit8 <- lm(y8 ~ x)
pred8 <- fitted(fit8)
move8 <- pred8[8] - fit_all[8]
move8
# 用杠杆值乘以实测值的改变量，对照上面重新拟合的结果。
which_id <- c(9, 8)
expected <- h[which_id] * change
expected


# 图6回到9人的原始资料，逐一暂不纳入，每次只少一个人。
# 只改变数值显示方式。dfbeta 的 x 列为全样本斜率减去暂不纳入该人后的斜率。
options(scipen = 9)
delta <- dfbeta(fit)
delta
# 再用原始数据逐一重拟合。第 i 次只去掉第 i 行，下一次仍从完整的 d 开始。
slopes_without <- numeric(n)
for (i in ids) {
  others <- d[-i, ]
  reduced <- lm(y_cholesterol_mmol_L ~ x_age_years, data = others)
  reduced_cf <- coef(reduced)
  slopes_without[i] <- reduced_cf["x_age_years"]
}
slope_change <- b1 - slopes_without
change_size <- abs(slope_change)
comparison <- data.frame(id = d$id, slopes_without, slope_change, change_size)
comparison
# 哪一行的绝对差最大？用表1的编号查人。最大只说明对该斜率的影响。
most_index <- which.max(change_size)
most_id <- d$id[most_index]
most_id
# 检查后仍保留全部9人。后面的 fit 是问题2的模型。

# 问题6　40岁人群均值和新个体读数应看哪个区间？ ----
# 新资料列名与模型一致。两个返回表中的 fit 是中心，lwr、upr 是上下限。
new40 <- data.frame(x = 40)
# confidence 估计均值，prediction 预测一个新人的读数，水平都设为95%。
mean40 <- predict(fit, newdata = new40,
  interval = "confidence", level = 0.95)
mean40
one40 <- predict(fit, newdata = new40,
  interval = "prediction", level = 0.95)
one40

# 问题7　按拓展练习复算40岁处两个区间的端点 ----
age40 <- new40$x
fitted40 <- b0 + b1 * age40
distance40 <- age40 - x_bar
h40 <- 1 / n + distance40^2 / sxx
h40
# 一个独立新人的误差多贡献一份方差，故第二个根号里多1。
mean_se40 <- s * sqrt(h40)
prediction_se40 <- s * sqrt(1 + h40)
# 95%双侧区间在每端留2.5%。qt 按左侧累计概率求自由度为7的 t 界值。
t_critical <- qt(0.975, df = df_residual)
half_mean <- t_critical * mean_se40
half_one <- t_critical * prediction_se40
mean_low <- fitted40 - half_mean
mean_high <- fitted40 + half_mean
prediction_low <- fitted40 - half_one
prediction_high <- fitted40 + half_one
interval_check <- data.frame(fitted40, s, df_residual, h40, mean_se40,
                             prediction_se40, t_critical, mean_low,
                             mean_high, prediction_low, prediction_high)
interval_check
# 对照问题6的两表，核对各自端点。所有读数与半宽的单位均为 mmol/L。

# 问题8　只改预测年龄，均值区间会变宽吗？ ----
# 第二遍将下一行的60改为50，再单独运行本节。比较与平均年龄的距离。
target_age <- 60
new_target <- data.frame(x = target_age)
target_mean <- predict(fit, newdata = new_target,
                       interval = "confidence", level = 0.95)
target_mean
target_one <- predict(fit, newdata = new_target,
                      interval = "prediction", level = 0.95)
target_one
# 用上限减下限，比较的是整个宽度。只取各表第1行，因为每次只给一个年龄。
width40_mean <- mean40[1, "upr"] - mean40[1, "lwr"]
width_target_mean <- target_mean[1, "upr"] - target_mean[1, "lwr"]
width_comparison <- data.frame(target_age, width40_mean, width_target_mean)
width_comparison

# 问题9　用 car 检查影响、线性、方差和离群点 ----
# 图7横坐标为杠杆值，纵坐标为外部学生化残差，面积与库克距离成正比。
# 核对下方表格的全部4行。9号最靠右，8号的圆最大，和图6的排序一样吗？
# 扩展坐标范围，让参考线和圆都可见
xrange <- c(0.04, 0.70)
yrange <- c(-3.15, 2.55)
# 保留默认选点规则，把标号移到圆外
label_style <- list(col = "transparent")
marked <- car::influencePlot(
  fit, xlim = xrange, ylim = yrange,
  id = label_style, fill = FALSE,
  scale = 4.2, las = 1, col = "#006D76"
)
mark_ids <- rownames(marked)
side <- ifelse(mark_ids == "9", 1, 4)
text(marked$Hat, marked$StudRes,
     labels = mark_ids, pos = side,
     offset = 1.1, col = "#89391B")
# 查看软件标出的全部记录
marked
# 查看全部9行，按原表序号对照软件选出的4人。
studentized <- rstudent(fit)
cook_all <- cooks.distance(fit)
influence_table <- data.frame(d$id, h, studentized, cook_all)
influence_table

# 图8看直线与局部平滑线在哪些年龄分开。本例纵坐标等于实测值减去均数。
# 这里的模型只有年龄一个自变量
cr <- car::crPlots(
  fit, main = "", pch = 19
)
component_plus_residual <- cr$x$y
component_plus_residual
centered_y

# 图9的检验究竟检查哪一种方差变化？
# 包名和函数名之间用两个冒号。先查看整个原生结果，第二行说明用了拟合值。
variance_test <- car::ncvTest(fit)
variance_test
# 默认考察残差平方随拟合值的线性趋势。一个解释量，所以检验自由度为1。
# ChiSquare 与 p 是对象里的字段名。小样本用卡方近似，P 值大不能证明同方差。
score_chisq <- variance_test$ChiSquare
score_p <- variance_test$p
score_chisq
score_p

# 图10两轴取对数刻度，纵坐标用外部学生化残差的绝对值。
# 纵轴只看外部学生化残差的大小
spread <- car::spreadLevelPlot(
  fit, pch = 19, main = "",
  xlab = "Fitted values",
  ylab = "Absolute studentized residuals"
)
abs_studentized <- abs(studentized)
spread_table <- data.frame(d$id, fitted_values, abs_studentized)
spread_table
# 回到3、8号，比较图7中一上一下的两个点在这里的位置。

# 图11横轴是自由度为6的 t 分位数。最小和最大的两个点是谁？
# 保留9人的年龄，模拟2000组读数
set.seed(73)
qq_id <- car::qqPlot(
  fit, distribution = "t",
  line = "quartiles", reps = 2000,
  simulate = TRUE, pch = 19, las = 1,
  xlab = "t quantiles (df = 6)",
  ylab = "Studentized residuals"
)
qq_id
# 图12把看过9人后才挑出的最大绝对偏离与事先只查一人区别开来。
# 检查9人中偏离最突出的一条记录
outlier <- car::outlierTest(fit)
outlier
# 计算8号单项的双侧 P 值，再与校正后的值比较。
df_external <- df_residual - 1
abs_8 <- abs_studentized[8]
one_tail <- pt(abs_8, df = df_external, lower.tail = FALSE)
external_8_p <- 2 * one_tail
nine_p <- n * external_8_p
external_8_p_bonferroni <- min(1, nine_p)
external_8_p
external_8_p_bonferroni

# 问题10　图13的50条模拟曲线来自哪里？ ----
# 固定随机种子，便于在同一版本中重复。每组固定9个年龄并模拟9个新读数。
set.seed(73)
# panel 设为 FALSE 以便逐张看。保留 Q-Q 斜线，隐藏平滑线的置信带。
checks <- performance::check_model(
  fit, panel = FALSE,
  detrend = FALSE, show_ci = FALSE,
  iterations = 50
)
# see 提供这个对象的绘图方法。按名称查看，各版本可能增加别的图。
plots <- plot(checks)
plots$PP_CHECK
# 绿线来自实测，蓝线来自模拟。位置、宽窄相似仍不能判断逐人的配对。

# 问题11　图14的两个点怎样移到图15？ ----
# NCV 横轴是拟合值，纵轴是有正负的原始残差。绿线概括附近的中心。
plots$NCV
# 用问题4的内部标准化残差去掉正负，再开方。比较3、8号两个位置。
abs_standard <- abs(rstandard_values)
scale_location <- sqrt(abs_standard)
scale_location
# 纵轴看偏离大小。3号和8号都高。关注绿线是否水平，不要求靠近零。
plots$HOMOGENEITY

# 问题12　图16的绿色虚线和点旁的编号有什么不同？ ----
# 横轴是杠杆值，纵轴是标准化残差。标号方便回查原记录，不能照着删人。
plots$OUTLIERS
# 先取9个人各自的库克距离，回到问题5比较“影响全部拟合值”和“影响斜率”。
cook_values <- cooks.distance(fit)
cook_values
cook_order <- order(cook_values, decreasing = TRUE)
cook_ids <- d$id[cook_order]
cook_ids
# 本版软件用 F 分布中位数作为参考。两个系数，另有7个残差自由度。
parameter_count <- length(cf)
cook_reference <- qf(0.5, parameter_count, df_residual)
cook_reference
# 参考值按一位小数标在绿虚线旁。不要和文中排球研究使用的4/人数混用。

# 问题13　图17的8号为什么比图4更靠下？ ----
# QQ 的纵轴用外部学生化残差，按大小与理论分位数配对。
plots$QQ
external_values <- rstudent(fit)
external_values
# 8号的原始残差与杠杆值不动，只用其余8人重新估计误差标准差。
others_8 <- d[-8, ]
fit_without_8 <- lm(y_cholesterol_mmol_L ~ x_age_years, data = others_8)
s_without_8 <- sigma(fit_without_8)
s_without_8
root_8 <- sqrt(remaining[8])
scale_8 <- s_without_8 * root_8
external_8 <- residuals_fit[8] / scale_8
external_8
# 对照图4、图17。小样本的外部学生化残差即使在正态误差下也有较重的尾部。
