# 统计课堂73　体重的 VIF 最高，为什么最后留下了它？——共线性与解释变量的选择
# 数据来自 NHANES 2017—2018 成人教学子样本（adult_bp.csv，UTF-8）。age 岁、weight kg、bmi kg/m²、height cm、sbp mmHg。
# 使用 R 4.x。问题2、4、5需 car，问题2的诊断图需 performance 和 see。
# 在练习项目目录按问题1至7逐节运行。结果在控制台由命名对象直接查看，图在 RStudio 的 Plots 窗格中。
# 问题1　这几次比较用的是同一批人吗？ ----
# 先看原始前6行及字段名。原表保留在 adult_raw 中。
adult_raw <- read.csv("adult_bp.csv")
adult_head <- head(adult_raw)
adult_head
# complete.cases 每行返回一个 TRUE/FALSE。只保留五列都不是缺失的行。
keep <- complete.cases(adult_raw)
adult <- adult_raw[keep, ]

# adult_raw 中只有本题要用的五列。记录缺失时，先一次性排除。
n_raw <- nrow(adult_raw)
n_adult <- nrow(adult)
n_raw
n_adult

# 问题2　图1的数怎样在图2中找到？ ----
# 因变量为收缩压。先核对系数表，再看不含截距的四项 VIF。
# 控制台每行显示40个字符，便于对照图1、图5和图6
options(width = 40)
# 用四个解释变量拟合收缩压
full <- lm(
  sbp ~ age + weight + bmi + height,
  data = adult
)
full_cf <- coef(full)
full_vif <- car::vif(full)
full_cf
full_vif
# 练习时还可核对完整方程中每个系数的区间
full_ci <- confint(full)
full_ci

# 在多元回归诊断中单独取出共线性图
checks <- performance::check_model(
  full, check = "vif", panel = FALSE,
  show_ci = FALSE
)
plots <- plot(checks)
plots$VIF

# 问题3　用辅助回归算出体重的 VIF ----
# 暂时把体重放在等号左边
aux <- lm(
  weight ~ age + bmi + height,
  data = adult
)
# 先以平均体重为参照，再以每个人的拟合体重为参照
weight_mean <- mean(adult$weight)
weight_dev <- adult$weight - weight_mean
weight_tss <- sum(weight_dev^2)
weight_resid <- residuals(aux)
weight_rss <- sum(weight_resid^2)
weight_tss
weight_rss

# 用决定系数求剩余比例、方差倍数和标准误倍数
aux_summary <- summary(aux)
weight_r2 <- aux_summary$r.squared
tolerance <- 1 - weight_r2
weight_vif <- 1 / tolerance
se_factor <- sqrt(weight_vif)
weight_r2
tolerance
weight_vif
se_factor
# 用前两个平方和相除，核对上面的容许度
remaining_share <- weight_rss / weight_tss
remaining_share

# 问题4　从图1出发，只去掉身高或只去掉 BMI，哪一个能回答甲的问题？ ----
# 这是一个新的比较条件，年龄、体重和 BMI 都保留，只去掉身高。
# 它不能回答“同身高时体重相差10 kg”的问题。这里只看 VIF 如何变化。
fit_no_height <- lm(
  sbp ~ age + weight + bmi,
  data = adult
)
vif_no_height <- car::vif(fit_no_height)
vif_no_height
# 图4中体重、BMI 的 VIF 都约为4.79。此时解释体重斜率要固定年龄和 BMI，身高可不同。

# 图5回到原来的四项方程，只去掉 BMI。按变量名读出体重的斜率、区间和 VIF。
fit_weight <- lm(
  sbp ~ age + height + weight,
  data = adult
)
cf_weight <- coef(fit_weight)
limits_w <- confint(fit_weight)
vif_weight <- car::vif(fit_weight)
cf_weight
limits_w
vif_weight
# 同一系数的估计与区间端点一起乘10，单位为 mmHg。
diff10 <- 10 * cf_weight["weight"]
ci10 <- 10 * limits_w["weight", ]
diff10
ci10

# 问题5　BMI 相差1 kg/m²，平均收缩压相差多少？ ----
# 乙问 BMI。仍固定年龄和身高
fit_bmi <- lm(
  sbp ~ age + height + bmi,
  data = adult
)
cf_bmi <- coef(fit_bmi)
limits_b <- confint(fit_bmi)
vif_bmi <- car::vif(fit_bmi)
cf_bmi
limits_b
vif_bmi
# 根据名称取 BMI 的斜率和区间，先看上面的完整原表。
diff_bmi <- cf_bmi["bmi"]
ci_bmi <- limits_b["bmi", ]
diff_bmi
ci_bmi

# 问题6　同一组比较，三个方程各估计多少？ ----
# 75公斤组减65公斤组。把1.70改为1.60，只重跑这一节。
height_m <- 1.70
delta_bmi <- 10 / height_m^2
delta_bmi

# 图1的两个系数来自同一个方程。体重变了，BMI 也跟着变。
full_weight <- full_cf[["weight"]]
full_bmi <- full_cf[["bmi"]]
weight_part <- 10 * full_weight
bmi_part <- delta_bmi * full_bmi
via_full <- weight_part + bmi_part
weight_part
bmi_part

# 图5和图6分别估计同一对条件下的均值差，单位为 mmHg。
via_weight <- diff10[["weight"]]
via_bmi <- delta_bmi * diff_bmi[["bmi"]]
via_full
via_weight
via_bmi

# 问题7　前向、后向、双向，各走了哪一步？ ----
# 每轮把各行与 <none> 比较。只有 AIC 下降才改变模型。
# 固定年龄、身高，体重和 BMI 可选
base_fit <- lm(
  sbp ~ age + height, data = adult
)
# lower 是不能再删的起点，upper 给出最多可用的项。scope 把两条公式放在同一份列表中。
lower <- formula(base_fit)
upper <- formula(full)
scope <- list(
  lower = lower, upper = upper
)
# 先看图7的第一张表。维持原式、加体重、加 BMI 三选一，比较最右边的 AIC。
# 先认 <none> 这一行。走完一步后，下一张表的 <none> 就换成了新方程。
# 从较小的模型开始，每次只加一项
forward <- step(
  base_fit, scope = scope,
  direction = "forward"
)

# 从四个解释变量都在的模型开始
backward <- step(
  full, scope = scope,
  direction = "backward"
)

# 从同一个小模型开始，允许加也允许减
both <- step(
  base_fit, scope = scope,
  direction = "both"
)

# 下面按 step 的口径核对四个值。对 lm 对象，deviance 返回残差平方和 RSS。
rss_base <- deviance(base_fit)
rss_weight <- deviance(fit_weight)
rss_bmi <- deviance(fit_bmi)
rss_full <- deviance(full)
rss <- c(base = rss_base, weight = rss_weight, bmi = rss_bmi, full = rss_full)
# 每个模型含一个截距。两个候选变量分别算一个系数。
p <- c(3, 4, 4, 5)
log_mse <- log(rss / n_adult)
aic_values <- n_adult * log_mse + 2 * p
aic_values
