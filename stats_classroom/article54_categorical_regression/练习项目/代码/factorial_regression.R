# 统计课堂54：分类变量进入线性回归（UTF-8）
# 四种孔结构设计、20个独立试件；来源为课堂改编的支架CSV，单位是MPa。
# 依赖基础R；按节运行或从任意目录Rscript整文件运行；只打印结果、不保存文件。
script_files <- vapply(sys.frames(), function(x) if (!is.null(x$ofile)) x$ofile else NA_character_, character(1))
script_files <- script_files[!is.na(script_files)]
file_arg <- grep("^--file=", commandArgs(FALSE), value = TRUE)
script_path <- if (length(file_arg)) sub("^--file=", "", file_arg[1]) else if (length(script_files)) tail(script_files, 1) else NA_character_
project_dir <- if (!is.na(script_path)) dirname(dirname(normalizePath(script_path))) else getwd()

# ---- 1. 读取共享CSV：字段、组均数与样本量 ----
d <- read.csv(file.path(project_dir, "data.csv"), stringsAsFactors = FALSE) # 读取共享CSV。
# nrow取总行数，seq_len生成1至20的行号，便于逐件对照。
d$id <- seq_len(nrow(d))
print(d)
cat("字段：group=孔结构设计；modulus=有效压缩模量（MPa）；id=CSV行号。\n")
if (anyNA(d[c("group", "modulus")])) stop("group、modulus不能缺失。")
group_order <- c("A1", "A2", "A3", "A4")
if (!all(group_order %in% d$group)) stop("需要A1、A2、A3、A4四组。")
# table按类别计数；tapply把各组modulus分别交给mean求均数。
group_sizes <- table(factor(d$group, levels = group_order))
group_means <- tapply(d$modulus, d$group, mean)[group_order]
print(data.frame(group = group_order, n = as.integer(group_sizes), mean_modulus = as.numeric(group_means)))

# ---- 2. 显式建立三列0/1指示变量（A1为参照） ----
# 比较运算先得到TRUE/FALSE，as.integer把它们转为1/0。
d$I_A2 <- as.integer(d$group == "A2")
d$I_A3 <- as.integer(d$group == "A3")
d$I_A4 <- as.integer(d$group == "A4")
cat("A1为参照：I_A2、I_A3、I_A4分别表示是否属于对应设计；每行只有一个1或全为0。\n")
print(d[c("id", "group", "I_A2", "I_A3", "I_A4")])

# ---- 3. A1为参照：lm系数、逐件拟合值/残差与OLS小演示 ----
# ~左边是模量，右边三列共同表示设计类别；lm默认包含截距。
fit_A1 <- lm(modulus ~ I_A2 + I_A3 + I_A4, data = d) # lm拟合普通最小二乘模型。
cat("lm返回模型对象；coef取系数，fitted取拟合值，residuals取残差，三者单位均为MPa。\n")
print(coef(fit_A1))
print(data.frame(id = d$id, observed = d$modulus, fitted = fitted(fit_A1), residual = residuals(fit_A1)))
# OLS让每个观测等权；取A1组后，平方残差并求和比较两个共同拟合值。
# 方括号按逻辑条件保留A1行；^2逐个平方，sum把平方残差相加。
a1_values <- d$modulus[d$group == "A1"]
a1_mean <- mean(a1_values)
a1_fit_mean <- a1_mean
a1_fit_plus1 <- a1_mean + 1
sse_at_mean <- sum((a1_values - a1_fit_mean)^2)
sse_at_plus1 <- sum((a1_values - a1_fit_plus1)^2)
print(data.frame(common_fitted = c(a1_fit_mean, a1_fit_plus1), residual_sse = c(sse_at_mean, sse_at_plus1)))
cat(sprintf("A1均数处SSE最小；上移1 MPa时SSE增加A1人数×1²=%.10f。\n", sse_at_plus1 - sse_at_mean))

# ---- 4. 改A2及A4参照：三组差值与预测/残差核对 ----
d$I_A1 <- as.integer(d$group == "A1")
fit_A2 <- lm(modulus ~ I_A1 + I_A3 + I_A4, data = d)
fit_A4 <- lm(modulus ~ I_A1 + I_A2 + I_A3, data = d)
cat("A2参照（截距、A1−A2、A3−A2、A4−A2）：\n")
print(coef(fit_A2))
cat("A4参照（截距、A1−A4、A2−A4、A3−A4）：\n")
print(coef(fit_A4))
cat(sprintf("A1/A2参照拟合值最大差：%.12g；残差最大差：%.12g\n", max(abs(fitted(fit_A1)-fitted(fit_A2))), max(abs(residuals(fit_A1)-residuals(fit_A2)))))
cat(sprintf("A1/A4参照拟合值最大差：%.12g；残差最大差：%.12g\n", max(abs(fitted(fit_A1)-fitted(fit_A4))), max(abs(residuals(fit_A1)-residuals(fit_A4)))))

# ---- 5. 只含截距与四组模型：SSE、SSB、F与P ----
fit_null <- lm(modulus ~ 1, data = d)
fit_group <- lm(modulus ~ factor(group), data = d)
sse_null <- deviance(fit_null) # deviance(lm)返回残差平方和SSE。
sse_group <- deviance(fit_group)
df_model <- df.residual(fit_null) - df.residual(fit_group) # 模型新增的自由度。
df_error <- df.residual(fit_group) # 完整模型的误差自由度。
ssb <- sse_null - sse_group
mse <- sse_group / df_error # 误差均方，单位MPa²。
F_value <- (ssb / df_model) / mse
P_value <- pf(F_value, df_model, df_error, lower.tail = FALSE) # lower.tail=FALSE取F右尾。
native_f <- summary(fit_group)$fstatistic # 返回value、numdf、dendf三个字段。
native_F <- unname(native_f["value"])
native_P <- pf(native_F, native_f["numdf"], native_f["dendf"], lower.tail = FALSE)
cat(sprintf("SST（共同均数模型SSE）=%.10f；四组模型SSE=%.10f；SSB=%.10f（单位均为MPa²）\n", sse_null, sse_group, ssb))
cat(sprintf("df=(%d,%d)；MSE=%.10f；F=%.10f；P=%.12g\n", df_model, df_error, mse, F_value, P_value))
cat(sprintf("原生summary交叉核对：F=%.10f；P=%.12g\n", native_F, native_P))
cat(if (P_value < 0.05) "整体F按alpha=0.05拒绝四组均数全相等。\n" else "整体F按alpha=0.05尚不足以拒绝四组均数全相等。\n")

# ---- 6. 指定A3−A2：SE、t、P与未调整95%CI ----
diff_32 <- unname(group_means["A3"] - group_means["A2"])
n_A2 <- unname(group_sizes["A2"])
n_A3 <- unname(group_sizes["A3"])
se_32 <- sqrt(mse * (1 / n_A2 + 1 / n_A3))
t_32 <- diff_32 / se_32
p_32 <- 2 * pt(-abs(t_32), df_error) # pt取负绝对t左侧的尾概率；对称分布乘2得到双侧P。
# 双侧alpha=0.05，两尾各0.025，因此正侧界值取累计概率0.975。
t_cut <- qt(0.975, df_error) # 双侧0.05区间的正侧分位点。
ci_32 <- diff_32 + c(-1, 1) * t_cut * se_32
cat(sprintf("A3−A2=%.10f MPa；SE=%.10f MPa；t(%d)=%.10f；双侧P=%.12g\n", diff_32, se_32, df_error, t_32, p_32))
cat(sprintf("未调整95%% CI=(%.10f, %.10f) MPa\n", ci_32[1], ci_32[2]))
cat(if (p_32 < 0.05) "A3−A2按alpha=0.05有统计学证据不为0。\n" else "A3−A2按alpha=0.05尚无充分证据不为0。\n")
