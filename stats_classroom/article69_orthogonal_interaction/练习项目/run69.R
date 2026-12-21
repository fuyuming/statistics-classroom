# 统计课堂69：正交试验设计与交互作用（UTF-8）
# 数据来源：颜艳、王彤《医学统计学》第5版，例11-4，表11-13、11-14、11-16。
# 同目录 snail_l8.csv 是教材8种条件及产卵数的逐行抄录。本脚本不改动原始CSV。
# 首次使用先在控制台运行 install.packages("FrF2")，它会同时安装依赖包 DoE.base。
# 前两个问题无需读取数据。设计确定以后，问题3才打开教材的观察记录。
# 建议在RStudio打开本目录的Rproj，从问题1到问题7依次运行；也可用
# Rscript --vanilla run69.R 运行整稿。每节末尾的对象可在Environment中查看。
# 读表时先认清：第3列是AB，第5列是AC，第6列是BC；它们是设计列，不是新增观测。

# 问题1：用FrF2从零生成分辨度Ⅳ的L8设计 ----
# 先写每个因素的低、高两个水平。各条件能否按盒独立设置，需要在试验前确认。
temp_levels <- c(5, 25)
oxygen_levels <- c(0.5, 5.0)
water_levels <- c(10, 30)
ph_levels <- c(6, 8)
factor_levels <- list(temp = temp_levels, oxygen = oxygen_levels,
                      water = water_levels, ph = ph_levels)
# nfactors 是因素数。分辨度Ⅳ能使主效应与两因素交互分开。
# 不指定nruns，让软件找满足要求的最小设计。FALSE先保留标准行序。
p <- FrF2::FrF2(nfactors = 4, resolution = 4,
                factor.names = factor_levels, randomize = FALSE)
p

# 图2给出原始方案。看看包提供的混杂关系，fi2中AB=CD表示这两项无法分开。
design_info <- DoE.base::design.info(p)
alias_groups <- design_info$aliased
alias_groups

# 把方案按温度、含氧量、含水量从低到高排序，顺序才与教材一致。
generated <- as.data.frame(p)
n <- nrow(generated)
design_order <- order(generated$temp, generated$oxygen, generated$water)
design <- generated[design_order, ]
rownames(design) <- NULL
design$run <- seq_len(n)
design

# match把每个实际水平换成档号。图1的第3、5、6列由两档的对应关系产生。
# 例如5 ℃和0.5%分别是温度和含氧量的第1档，两者同档。
A_code <- match(design$temp, temp_levels)
B_code <- match(design$oxygen, oxygen_levels)
C_code <- match(design$water, water_levels)
D_code <- match(design$ph, ph_levels)
AB_code <- ifelse(A_code == B_code, 1, 2)
AC_code <- ifelse(A_code == C_code, 1, 2)
BC_code <- ifelse(B_code == C_code, 1, 2)
l8_code <- data.frame(run = design$run, A = A_code, B = B_code,
                      AB = AB_code, C = C_code, AC = AC_code,
                      BC = BC_code, D = D_code)
l8_code

# 问题2：把8种方案随机分给8个泥盒，怎样查看每盒的条件？ ----
# 盒号按1至8排列，方案号随机抽取，每个只出现一次。固定种子以复现图3。
# 换一个种子再运行本节，就能重新分配方案。
set.seed(69)
# sample.int(n) 把1到n随机排列。第一个数就是1号盒抽到的方案号。
assignment_order <- sample.int(n)
box_no <- seq_len(n)
assigned_design <- design[assignment_order, ]
sheet <- data.frame(box = box_no, run = assigned_design$run,
                    temp = assigned_design$temp, oxygen = assigned_design$oxygen,
                    water = assigned_design$water, ph = assigned_design$ph,
                    eggs = NA_integer_)
rownames(sheet) <- NULL
sheet
# box是泥盒编号，run是方案编号。eggs待观察结束后填写，每盒一个总数。
# 如需保存新分配表，可取消下一行的注释。另存新文件，保留教材原始数据。
# write.csv(sheet, "my_plan.csv", row.names = FALSE, na = "")

# 问题3：CSV中的实际条件是否逐列符合设计？ ----
# 先完整读入原始表，再用一个单独的排序索引按run重排；排序索引不会改变原始对象。
# 接着分别比较温度、含氧量、含水量和pH四列，TRUE表示8行逐项相同。
d <- read.csv("snail_l8.csv", stringsAsFactors = FALSE)
d
design_order <- order(design$run)
data_order <- order(d$run)
design_by_run <- design[design_order, ]
data_by_run <- d[data_order, ]
run_match <- design_by_run$run == data_by_run$run
temp_match <- design_by_run$temp == data_by_run$temp
oxygen_match <- design_by_run$oxygen == data_by_run$oxygen
water_match <- design_by_run$water == data_by_run$water
ph_match <- design_by_run$ph == data_by_run$ph
factor_match <- data.frame(run = data_by_run$run, id_ok = run_match,
                           temp = temp_match,
                           oxygen = oxygen_match,
                           water = water_match,
                           ph = ph_match)
factor_match
# all检查所有方案号和四列条件，全部一致才返回TRUE。
all_factor_match <- all(run_match, temp_match, oxygen_match, water_match, ph_match)
all_factor_match
# 若有 FALSE，按编号找到不一致的格子。先核对 CSV 和方案，再往下算。

# 问题4：四个条件均数、两组温度效应和差中差怎样计算？ ----
# 先把实际因素设为分类变量；再按含氧量作行、温度作列求四个条件均数。
d <- data_by_run
d$A <- factor(d$temp, levels = temp_levels)
d$B <- factor(d$oxygen, levels = oxygen_levels)
d$C <- factor(d$water, levels = water_levels)
d$D <- factor(d$ph, levels = ph_levels)
# list 中的顺序决定均数表的行和列。B 作行、A 作列，和图4一致。
by_ba <- list(B = d$B, A = d$A)
condition_means <- tapply(d$eggs, by_ba, mean)
condition_means

# 每行用第2列减第1列。diff 将第二行的差再减去第一行的差。
delta <- condition_means[, 2] - condition_means[, 1]
delta
interaction_difference <- diff(delta)
interaction_difference
# 图4中低氧和高氧两行的均数差分别为+3、−7枚，差中差为−10枚。

# 问题5：第3、5、6列怎样得到平方和，并组成误差？ ----
# 每个交互列两档各有4行。先分别求两档总数，再由总数/4得到两档均数。
# SS使用4*(档1均数-总均数)^2 + 4*(档2均数-总均数)^2；不把三列混成一个效应。
grand_mean <- mean(d$eggs)
ab_totals <- tapply(d$eggs, AB_code, sum)
ac_totals <- tapply(d$eggs, AC_code, sum)
bc_totals <- tapply(d$eggs, BC_code, sum)
ab_means <- ab_totals / 4
ac_means <- ac_totals / 4
bc_means <- bc_totals / 4
# 两组各有4个读数，均数与总均数之差要分别平方，再按组内行数加权。
ab_ss <- 4 * (ab_means[1] - grand_mean)^2 + 4 * (ab_means[2] - grand_mean)^2
ac_ss <- 4 * (ac_means[1] - grand_mean)^2 + 4 * (ac_means[2] - grand_mean)^2
bc_ss <- 4 * (bc_means[1] - grand_mean)^2 + 4 * (bc_means[2] - grand_mean)^2

column_totals <- rbind(AB = ab_totals, AC = ac_totals, BC = bc_totals)
column_names <- c("第3列 AB", "第5列 AC", "第6列 BC")
level1_totals <- column_totals[, 1]
level2_totals <- column_totals[, 2]
ss_values <- c(ab_ss, ac_ss, bc_ss)
column_summary <- data.frame(column = column_names,
                             level1_total = level1_totals,
                             level2_total = level2_totals,
                             SS = ss_values, row.names = NULL)
column_summary

# 第5列还代表BD，第6列还代表AD。若这些交互都可以忽略，
# 两列各有1个自由度，合并它们的平方和就可以估计误差。
error_ss <- ac_ss + bc_ss
error_df <- 2
error_ms <- error_ss / error_df
error_summary <- data.frame(SSE = error_ss, error_df = error_df, MSE = error_ms)
error_summary

# 问题6：完整ANOVA与手算F怎样互相核对？ ----
# 完整模型含四个主效应和A:B交互项。先看图5对应的完整anova表，再用pf取F分布右尾概率。
# AB的分子自由度为1；AC、BC合并为误差，分母自由度为2。
anova_fit <- aov(eggs ~ A + B + C + D + A:B, data = d)
anova_table <- anova(anova_fit)
anova_table
# 对照 A:B 和 Residuals 两行。先读平方和、自由度和均方，再读F与P。
# 第3列也对应CD，只有在CD可忽略时，才能把这里的结果单独归于AB。
# 做通常的F检验还需误差独立、均值为0、方差相同且服从正态分布。
# 用第5节的结果独立计算一次，pf的lower.tail = FALSE取F分布右尾概率。
ab_df <- 1
ab_ms <- ab_ss / ab_df
ab_f <- ab_ms / error_ms
ab_p <- pf(ab_f, df1 = ab_df, df2 = error_df, lower.tail = FALSE)
hand_ab <- data.frame(SS_AB = ab_ss, df_AB = ab_df, MS_AB = ab_ms,
                      SSE = error_ss, error_df = error_df, MSE = error_ms,
                      F_AB = ab_f, P_AB = ab_p)
hand_ab

# 从完整模型的 A:B 行读P值。alpha 是分析前选定的检验水准。
# 在上述模型假定下，TRUE 表示拒绝“两个含氧量下温度效应相同”的原假设。
p_model <- anova_table["A:B", "Pr(>F)"]
alpha <- 0.05
reject_null <- p_model < alpha
p_model
reject_null

# 问题7：补第9种设计后，AB与CD怎样按档号比较？ ----
# 第9行的条件是(5, 0.5, 10, 8)。产卵数用NA表示尚未观测。
# 四个实际值先用match查回已知levels中的档号，再比较档号，避免跨单位直接比较。
new_run <- data.frame(run = 9, temp = 5, oxygen = 0.5,
                      water = 10, ph = 8, eggs = NA_real_)
# 合并原8行和第9行，只为逐行核对设计；NA行仍不进入任何拟合。
comparison_data <- rbind(data_by_run, new_run)
comparison_A_code <- match(comparison_data$temp, temp_levels)
comparison_B_code <- match(comparison_data$oxygen, oxygen_levels)
comparison_C_code <- match(comparison_data$water, water_levels)
comparison_D_code <- match(comparison_data$ph, ph_levels)
comparison_AB_code <- ifelse(comparison_A_code == comparison_B_code, 1, 2)
comparison_CD_code <- ifelse(comparison_C_code == comparison_D_code, 1, 2)
comparison_AB_relation <- ifelse(comparison_AB_code == 1, "同档", "异档")
comparison_CD_relation <- ifelse(comparison_CD_code == 1, "同档", "异档")
comparison_with_new <- data.frame(comparison_data,
                                  A_code = comparison_A_code,
                                  B_code = comparison_B_code,
                                  C_code = comparison_C_code,
                                  D_code = comparison_D_code,
                                  AB = comparison_AB_code,
                                  CD = comparison_CD_code,
                                  AB_relation = comparison_AB_relation,
                                  CD_relation = comparison_CD_relation)
comparison_with_new

# 变式操作：把本节开头new_run中的ph从8改成6，再从本节开头重新运行。
# 只改变第9行的条件，不填写eggs；此时第9行的CD应从“异档”变成“同档”，而AB不变。
