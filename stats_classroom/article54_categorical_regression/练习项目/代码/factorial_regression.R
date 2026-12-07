# 统计课堂54：分类变量进入线性回归（UTF-8）
# 学习目标：0/1编码、截距/均数差、拟合值/残差、换参照及整体F与单项t。
# 数据：项目根目录data.csv，三组12人的装配用时（秒），为本篇讲解构造。
# 依赖：基础R；无需额外R包，文件编码UTF-8。
# 运行：打开统计课堂54.Rproj，再从第1节按顺序运行或Source；详见README。
# 输出：只在控制台显示原表、计算步骤与解释，不自动保存文件或作图。
# 按节运行或从任意目录用Rscript运行全文件；只打印结果，不保存文件、不作图。

# ---- 1. 读取数据：字段、组均数与样本量 ----
# 按节运行时先把项目根目录设为工作目录；整文件运行时从脚本位置定位CSV。
# 下面几行只负责定位文件，按README打开项目后无需修改。
script_files <- vapply(sys.frames(), function(x) if (!is.null(x$ofile)) x$ofile else NA_character_, character(1))
script_files <- script_files[!is.na(script_files)]
file_arg <- grep("^--file=", commandArgs(trailingOnly = FALSE), value = TRUE)
script_path <- if (length(file_arg)) sub("^--file=", "", file_arg[1]) else if (length(script_files)) tail(script_files, 1) else NA_character_
project_dir <- if (!is.na(script_path)) dirname(dirname(normalizePath(script_path))) else getwd()
d <- read.csv(file.path(project_dir, "data.csv"), stringsAsFactors = FALSE)
print(d)
cat("字段：id=受试者编号；group=手柄型号；seconds=用时（秒）。\n")
if (anyNA(d[c("id", "group", "seconds")])) stop("id、group、seconds不能缺失。")
if (!all(c("A", "B", "C") %in% unique(d$group))) stop("需要A、B、C三组。")
# table按组计数；tapply把seconds按group分组后交给mean计算均数。
group_sizes <- table(factor(d$group, levels = c("A", "B", "C")))
group_means <- tapply(d$seconds, d$group, mean)
# names给出A/B/C；用这些名字取group_sizes，保证人数与均数逐组对应。
print(data.frame(group = names(group_means), n = as.integer(group_sizes[names(group_means)]), mean_seconds = as.numeric(group_means)))

# ---- 2. 把三组写成两列0/1指示变量 ----
# 比较结果TRUE/FALSE转成1/0，逐行展示编码如何对应三组。
d$I_B <- as.integer(d$group == "B")
d$I_C <- as.integer(d$group == "C")
cat("A为参照：I_B=是否B，I_C=是否C；A=(0,0)、B=(1,0)、C=(0,1)。\n")
# 方括号中列出要查看的列名，不删除其他列。
print(d[c("id", "group", "I_B", "I_C")])

# ---- 3. A为参照：lm的截距和两个系数，以及逐人拟合值 ----
# lm用普通最小二乘；截距是A组均数，I_B/I_C系数是相对A的差。
fit_A <- lm(seconds ~ I_B + I_C, data = d)
print(coef(fit_A))
print(data.frame(id = d$id, observed = d$seconds, fitted = fitted(fit_A), residual = residuals(fit_A)))
cat("这些系数的单位均为秒；拟合值是所属组的平均预测。\n")
# 取出A组观测；每个观测等权，平方残差再求和就是该共同拟合值的SSE。
a_seconds <- d$seconds[d$group == "A"]
a_mean <- mean(a_seconds)
a_fit_mean <- a_mean
a_fit_plus1 <- a_mean + 1
sse_at_mean <- sum((a_seconds - a_fit_mean)^2)
sse_at_plus1 <- sum((a_seconds - a_fit_plus1)^2)
print(data.frame(common_fitted = c(a_fit_mean, a_fit_plus1),
                 residual_sse = c(sse_at_mean, sse_at_plus1)))
cat(sprintf("A组均数处SSE最小；拟合值偏离均数1秒时，SSE增加A组人数×1²=%.10f。\n",
            sse_at_plus1 - sse_at_mean))

# ---- 4. 换参照组：B及C为参照，核对预测和残差 ----
# C参照的系数由当前数据计算，不写死答案。
d$I_A <- as.integer(d$group == "A")
fit_B <- lm(seconds ~ I_A + I_C, data = d)
fit_C <- lm(seconds ~ I_A + I_B, data = d)
cat("B参照系数（截距、A−B、C−B）：\n")
print(coef(fit_B))
cat("C参照系数（截距、A−C、B−C）：\n")
print(coef(fit_C))
cat(sprintf("A/B参照拟合值最大差：%.12g；残差最大差：%.12g\n", max(abs(fitted(fit_A) - fitted(fit_B))), max(abs(residuals(fit_A) - residuals(fit_B)))))
cat("换参照只改变系数的比较对象，不改变每个人的预测和残差。\n")

# C参照也逐人核对；浮点运算可能留下约1e-14的计算舍入误差。
cat(sprintf("A/C参照拟合值最大差：%.12g；残差最大差：%.12g\n", max(abs(fitted(fit_A) - fitted(fit_C))), max(abs(residuals(fit_A) - residuals(fit_C)))))

# ---- 5. 只含截距与三组模型：SSE、SSB、F与P ----
# null模型给所有人一个共同均数；group模型给每组一个均数。
fit_null <- lm(seconds ~ 1, data = d)
fit_group <- lm(seconds ~ factor(group), data = d)
sse_null <- deviance(fit_null) # deviance(lm)是残差平方和SSE。
sse_group <- deviance(fit_group)
df_model <- df.residual(fit_null) - df.residual(fit_group) # 新增的组别参数数。
df_error <- df.residual(fit_group) # 完整模型的误差自由度。
ssb <- sse_null - sse_group
mse <- sse_group / df_error
F_value <- (ssb / df_model) / mse
P_value <- pf(F_value, df_model, df_error, lower.tail = FALSE) # F右尾P。
native_f <- summary(fit_group)$fstatistic
cat(sprintf("共同均数模型SSE=%.10f；三组模型SSE=%.10f；SSB=%.10f\n", sse_null, sse_group, ssb))
cat(sprintf("df=(%d,%d)；MSE=%.10f；F=%.10f；P=%.10g\n", df_model, df_error, mse, F_value, P_value))
native_F <- unname(native_f["value"]) # fstatistic按value、numdf、dendf命名。
native_P <- pf(native_F, unname(native_f["numdf"]), unname(native_f["dendf"]), lower.tail = FALSE)
cat(sprintf("原生summary交叉核对：F=%.10f；P=%.10g\n", native_F, native_P))
cat(if (P_value < 0.05) "整体F按alpha=0.05拒绝三组均数全相等。\n" else "整体F按alpha=0.05尚不足以拒绝三组均数全相等。\n")

# ---- 6. 指定C−B：均数差、SE、t、P与未调整95%CI ----
# SE使用当前三组MSE和当前B、C样本量；0.975是双侧0.05区间的正侧分位点。
diff_CB <- unname(group_means["C"] - group_means["B"])
n_B <- unname(group_sizes["B"])
n_C <- unname(group_sizes["C"])
se_CB <- sqrt(mse * (1 / n_B + 1 / n_C))
t_CB <- diff_CB / se_CB
p_CB <- 2 * pt(-abs(t_CB), df_error) # t分布对称，乘2得到双侧P。
t_cut <- qt(0.975, df_error)
ci_CB <- diff_CB + c(-1, 1) * t_cut * se_CB
cat(sprintf("C−B=%.10f；SE=%.10f；t(%d)=%.10f；双侧P=%.10g\n", diff_CB, se_CB, df_error, t_CB, p_CB))
cat(sprintf("未调整95%% CI=(%.10f, %.10f)\n", ci_CB[1], ci_CB[2]))
cat(if (p_CB < 0.05) "C−B按alpha=0.05有统计学证据不为0。\n" else "C−B按alpha=0.05尚无充分证据不为0。\n")
