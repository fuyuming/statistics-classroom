# 统计课堂 62 · 三因素方差分析与逐项简化模型（UTF-8）
# 用100人的热感觉评分复算表2至表4，再用 report 比较全模型和简化模型。
# 数据来自颜艳、王彤主编《医学统计学》第5版例11-3、表11-11。
# 在 RStudio 打开同目录的“统计课堂62.Rproj”，按问题1至6运行。
# 前5节用 R 自带包。首次运行第6节前，在控制台执行 install.packages("report")。
# 结果在控制台和环境窗格中，不写文件。命令行可在本目录运行 Rscript --vanilla run62.R。

# 问题1　100个人的评分差异，多少在组内，多少在组间？ ----
# 每人占一行。A 是军装 suit，B 是环境 env，C 是活动状态 state，score 的单位是分。
# dry、wet 分别表示干燥、潮湿，rest、move 分别表示静坐、活动。
# 打开项目后，工作目录就是 heat.csv 所在文件夹。head 默认显示前6人。
# 若在其他目录用 Rscript 执行，改到脚本所在目录查找这份数据。
data_dir <- getwd()
if (!file.exists(file.path(data_dir, "heat.csv"))) {
  script_arg <- grep("^--file=", commandArgs(), value = TRUE)
  if (length(script_arg) > 0) {
    script_path <- sub("^--file=", "", script_arg[1])
    data_dir <- dirname(normalizePath(script_path))
  }
}
# stringsAsFactors = FALSE 让三列中文含义对应的英文代码按文本读入。
heat <- read.csv(file.path(data_dir, "heat.csv"), stringsAsFactors = FALSE)
head(heat)

# 练习时只把下一行的 0 改成 1，从问题1开头重跑。每次重新读取原表，CSV 保持不变。
score_shift <- 0
heat$score <- heat$score + score_shift
factors <- c("suit", "env", "state")
# table 交叉统计三列的组合人数。两个活动状态下各有5行军装、2列环境。
counts <- with(heat, table(suit, env, state))
counts
# 本篇的分解要求组合齐全、每组人数相等且评分无缺失。若条件不符就停止计算。
stopifnot(!anyNA(heat), all(dim(counts) == c(5, 2, 2)), all(counts == counts[1]))

# $ 取出一列。每个人减去同一个总均数，逐个平方，再把100项相加，得总平方和。
grand_mean <- mean(heat$score)
total_ss <- sum((heat$score - grand_mean)^2)
# interaction 把三列合成组名。sep 指定分隔符，drop 略去未出现的组合。
# ave 按组计算均数，再把均数放回组内每个人所在的行，因此 cell_mean 仍有100项。
cell_id <- interaction(heat[factors], sep = "|", drop = TRUE)
cell_mean <- ave(heat$score, cell_id, FUN = mean)
# 看表1第1组。== 找出组名相同的行，方括号只取这些人的评分及组均数。
first_group <- cell_id == "A1|dry|rest"
first_scores <- heat$score[first_group]
first_scores
cell_mean[first_group]
# 原表5人均数为0.18。各人减本组均数得到组内偏差，组均数减总均数得到组间偏差。
# 同一个组均数在5个人的行上各出现一次，所以计算组间平方和时已计入组人数。
within_ss <- sum((heat$score - cell_mean)^2)
between_ss <- sum((cell_mean - grand_mean)^2)
grand_mean
total_ss
within_ss
between_ss
# 原表应有 350.565184 = 34.388440 + 316.176744。平方和的单位为分²。
# aggregate 对每个组合只保留一个均数，便于逐组核对表1。
cell_means <- aggregate(score ~ suit + env + state, data = heat, FUN = mean)
cell_means

# 问题2　表2中“组间SS”和“效应SS”为什么不同？ ----
# 每个名字对应一种分组方法。比如 env:state 只按环境和活动分组，先不区分军装。
term_groups <- list(
  suit = "suit", env = "env", state = "state",
  `suit:env` = c("suit", "env"),
  `suit:state` = c("suit", "state"),
  `env:state` = c("env", "state"),
  `suit:env:state` = factors
)
terms <- names(term_groups)
# 预留7个带名字的位置。每一轮用 [[term]] 找到列名，用 heat[cols] 选出这些列。
raw_group_ss <- setNames(numeric(length(terms)), terms)
for (term in terms) {
  cols <- term_groups[[term]]
  grouping <- interaction(heat[cols], sep = "|", drop = TRUE)
  fitted_group_mean <- ave(heat$score, grouping, FUN = mean)
  raw_group_ss[term] <- sum((fitted_group_mean - grand_mean)^2)
}

# 以 B×C 为例，分成4组所得的305.926568还包含 B、C 两个主效应。
# 减去9.922500和283.316224，剩下12.687844才归 B×C。另两对同理。
effect_ss <- raw_group_ss
effect_ss["suit:env"] <- raw_group_ss["suit:env"] - raw_group_ss["suit"] - raw_group_ss["env"]
effect_ss["suit:state"] <- raw_group_ss["suit:state"] - raw_group_ss["suit"] - raw_group_ss["state"]
effect_ss["env:state"] <- raw_group_ss["env:state"] - raw_group_ss["env"] - raw_group_ss["state"]
# 前6项包含3个主效应和3个二因素交互。逐项扣除后，剩下的1.608226归三因素交互。
lower_terms <- terms[1:6]
effect_ss["suit:env:state"] <- between_ss - sum(effect_ss[lower_terms])
# unname 去掉向量附带的名字，第一列 term 已经标出了各行。对照表2的两列 SS。
ss_table <- data.frame(term = terms, raw_group_ss = unname(raw_group_ss), ss = unname(effect_ss))
ss_table
sum(effect_ss)

# 问题3　怎样计算表3的 F 和 P，怎样读出三因素交互？ ----
# dim(counts) 依次给出 A、B、C 的水平数。每个因素的均数扣除总均数后少1个独立量。
levels_n <- dim(counts)
df_a <- levels_n[1] - 1
df_b <- levels_n[2] - 1
df_c <- levels_n[3] - 1
# 交互自由度是各自独立对比数的乘积。A×B×C 有 4×1×1 = 4 个独立对比。
df <- c(df_a, df_b, df_c, df_a * df_b, df_a * df_c, df_b * df_c, df_a * df_b * df_c)
names(df) <- terms
# 100人估计20个组均数，还剩80个误差自由度。每项均方 MS 都等于自身 SS 除以 df。
error_df <- nrow(heat) - length(counts)
error_ms <- within_ss / error_df
ms <- effect_ss / df
F_value <- ms / error_ms
# pf 的两个自由度依次是该项的 df 和误差 df。lower.tail = FALSE 取右尾概率。
p_value <- pf(F_value, df, error_df, lower.tail = FALSE)
anova_manual <- data.frame(term = terms, df = unname(df), ss = unname(effect_ss),
                           ms = unname(ms), F = unname(F_value), p = unname(p_value))
anova_manual

# aov 拟合全模型 M0。星号展开3个主效应、3个二因素交互和1个三因素交互。
# anova 列出检验结果。关闭星号后，直接比较最后一列和本例的检验水准0.05。
options(show.signif.stars = FALSE)
m0 <- aov(score ~ suit * env * state, data = heat)
anova_native <- anova(m0)
anova_native
# 方括号里逗号前选行、逗号后选列。看这一行，判断 B×C 是否随军装而变。
three_way <- anova_native["suit:env:state", c("F value", "Pr(>F)")]
three_way
# 原表 F(4,80) 约0.935，P 约0.448。证据不足以说明5种军装下的 B×C 不同。
# 再看 env:state 行。它检验平均的 B×C 是否为0，两行回答的问题不同。

# 问题4　按层级每次只删一项，什么时候停？ ----
# 本节复现正文的探索性分析。先确定哪些项允许删，再比较这些项的 P 值。
# drop1 用 F 检验逐一试删。-1 排除不删项的首行，5:6 保留 F、P 列。
# M0 含三因素交互时，其下的三个主效应、三个二因素交互都必须保留。
candidates0 <- drop1(m0, test = "F")[-1, 5:6]
candidates0
# M0 只有 A×B×C 可试删。原表 P 约0.448，大于0.05，先去掉它。
# update 沿用原数据和公式。两个点分别表示原公式左右两边，减号后只写本次删除项。
m1 <- update(m0, . ~ . - suit:env:state)
candidates1 <- drop1(m1, test = "F")[-1, 5:6]
candidates1
# M1 中 A×C 的 P 约0.489，高于 A×B 的0.345。按本例规则先去掉 A×C，重新拟合。
m2 <- update(m1, . ~ . - suit:state)
candidates2 <- drop1(m2, test = "F")[-1, 5:6]
candidates2
# M2 中 A×B 的 P 变为约0.342，仍大于0.05。B×C 的 P 小于0.001，只去掉 A×B。
m3 <- update(m2, . ~ . - suit:env)
candidates3 <- drop1(m3, test = "F")[-1, 5:6]
candidates3
# M3 允许试删的 A 与 B×C 均达到0.05检验水准。保留 B×C 就要保留 B、C，故在此停止。
# 换数据时须重新判断研究目的和每轮结果。这里没有自动选择模型。

# 问题5　表4中残差怎样变化，20组拟合均数又怎样变化？ ----
# 每次先传简化模型，再传删项前的模型。读第2行的 F 和 P，核对问题4对应的候选项。
step01 <- anova(m1, m0)
step01
step12 <- anova(m2, m1)
step12
step23 <- anova(m3, m2)
step23

# sapply 对四个模型依次执行同一操作。deviance 在这里取残差平方和，df.residual 取残差自由度。
models <- list(M0 = m0, M1 = m1, M2 = m2, M3 = m3)
RSS <- sapply(models, deviance)
residual_df <- sapply(models, df.residual)
residual_ms <- RSS / residual_df
# 每次从当前模型的方差分析表中取 env:state 行的 F 值。
bc_F <- sapply(models, function(m) anova(m)["env:state", "F value"])
model_table <- data.frame(RSS, residual_df, residual_ms, bc_F)
model_table
# 练习。删 A×B 前用 M2 的残差均方作分母。算出约1.143，再和 step23 的第2行核对。
ab_ms <- effect_ss["suit:env"] / df["suit:env"]
ab_F <- ab_ms / residual_ms["M2"]
ab_F

# unique 对相同条件只保留一行。predict 在同一组20个条件下分别计算 M0 和 M3 的拟合均数。
grid <- unique(heat[factors])
grid$full <- predict(m0, newdata = grid)
grid$reduced <- predict(m3, newdata = grid)
grid
# 找 A1、dry、rest。原表 full 为0.1800，reduced 为0.2356。评分整体加1时，两列都应增加1。

# 问题6　report 怎样分别报告 M0 和 M3？ ----
# 双冒号表示调用 report 包的 report 函数。传入 aov 拟合对象，每一条对应一个效应。
# 全模型最后一条就是三因素交互检验。正式报告这一问题，读 M0 的结果。
report_full <- report::report(m0)
report_full
# M3 已删去三因素交互，最后一条是 B×C。两份原始英文报告可对照同目录 txt 文件。
report_reduced <- report::report(m3)
report_reduced
# 偏η²的分母只加该效应平方和与当前模型残差平方和。M0 的三因素交互约为0.045。
ss_three <- effect_ss["suit:env:state"]
eta_three <- ss_three / (ss_three + RSS["M0"])
eta_three
# 这里的 B×C 平方和保持不变。M0 到 M3 的残差平方和增大，偏η²从约0.27降到0.24。
ss_bc <- effect_ss["env:state"]
eta_bc <- ss_bc / (ss_bc + RSS)
eta_bc
