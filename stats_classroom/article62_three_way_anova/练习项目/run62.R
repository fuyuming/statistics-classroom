# 统计课堂62：三因素方差分析的平方和分解（UTF-8）
# 先按README安装 report 包。在本目录运行，或用 Rscript --vanilla run62.R。

# 问题1：读入数据，计算总均数、总平方和、组内和组间平方和 ----
root <- getwd()
if (!file.exists(file.path(root, "heat.csv"))) {
  file_arg <- grep("^--file=", commandArgs(), value = TRUE)
  if (length(file_arg)) root <- dirname(normalizePath(sub("^--file=", "", file_arg[1])))
}
heat <- read.csv(file.path(root, "heat.csv"))
head(heat)
# 这套手算需要完整、每组人数相同的析因设计。table 会列出每种组合的人数。
counts <- with(heat, table(suit, env, state))
stopifnot(length(counts) == 20, all(counts == counts[1]), !anyNA(heat))
factors <- c("suit", "env", "state")
grand_mean <- mean(heat$score)
total_ss <- sum((heat$score - grand_mean)^2)
cell_id <- interaction(heat[factors], drop = TRUE, sep = "|")
cell_mean <- ave(heat$score, cell_id, FUN = mean)
within_ss <- sum((heat$score - cell_mean)^2)
between_ss <- sum((cell_mean - grand_mean)^2)
cell_means <- aggregate(score ~ suit + env + state, heat, mean)
grand_mean
total_ss
within_ss
between_ss
cell_means

# 问题2：按 A、B、C、AB、AC、BC、ABC 分组，分解组间平方和 ----
# interaction 生成分组编号；ave 把每组均数回填到该组的每位受试者。
terms <- c("suit", "env", "state", "suit:env", "suit:state", "env:state", "suit:env:state")
term_groups <- list(suit = "suit", env = "env", state = "state",
                    `suit:env` = c("suit", "env"),
                    `suit:state` = c("suit", "state"),
                    `env:state` = c("env", "state"),
                    `suit:env:state` = factors)
raw_group_ss <- setNames(numeric(length(terms)), terms)
for (term in terms) {
  grouping <- interaction(heat[term_groups[[term]]], drop = TRUE, sep = "|")
  fitted_group_mean <- ave(heat$score, grouping, FUN = mean)
  raw_group_ss[term] <- sum((fitted_group_mean - grand_mean)^2)
}
# AB、AC、BC 分别减掉两个相关主效应。三因素项再减去前6个效应。
effect_ss <- raw_group_ss
effect_ss["suit:env"] <- raw_group_ss["suit:env"] - raw_group_ss["suit"] - raw_group_ss["env"]
effect_ss["suit:state"] <- raw_group_ss["suit:state"] - raw_group_ss["suit"] - raw_group_ss["state"]
effect_ss["env:state"] <- raw_group_ss["env:state"] - raw_group_ss["env"] - raw_group_ss["state"]
effect_ss["suit:env:state"] <- between_ss - sum(effect_ss[terms[1:6]])
ss_table <- data.frame(term = terms, raw_group_ss = unname(raw_group_ss), ss = unname(effect_ss))
ss_table

# 问题3：按水平数计算 df、MS、F 和右尾 P，并用原生 aov 核验 ----
levels_n <- sapply(heat[factors], function(x) length(unique(x)))
df <- c(levels_n - 1, (levels_n[1] - 1) * (levels_n[2] - 1),
        (levels_n[1] - 1) * (levels_n[3] - 1), (levels_n[2] - 1) * (levels_n[3] - 1),
        prod(levels_n - 1))
names(df) <- terms
error_df <- nrow(heat) - prod(levels_n)
error_ms <- within_ss / error_df
ms <- effect_ss / df
F_value <- ms / error_ms
# 分子自由度随效应变化，分母用组内自由度。FALSE 表示取右尾。
p_value <- pf(F_value, df, error_df, lower.tail = FALSE)
anova_manual <- data.frame(term = terms, df = unname(df), ss = unname(effect_ss),
                           ms = unname(ms), F = unname(F_value), p = unname(p_value))
anova_manual
# 星号展开3个主效应、3个二因素交互和三因素交互。
m0 <- aov(score ~ suit * env * state, data = heat)
anova_native <- anova(m0)
anova_native
three_way <- anova_native["suit:env:state", c("F value", "Pr(>F)")]
three_way


# 问题4：按文章逐次查看当前模型允许试删的项 ----
# 这里只按原例的顺序演示。对新资料需重新判断研究目的、模型层级及当前检验。
options(show.signif.stars = FALSE)
# drop1 给出逐一试删的结果。删去表示不改模型的首行，保留第5、6列 F 和 P。
drop1(m0, test = "F")[-1, 5:6]
# 两个点沿用原公式的左右两边，减号后是此次实际删去的一项。
m1 <- update(m0, . ~ . - suit:env:state)
drop1(m1, test = "F")[-1, 5:6]
m2 <- update(m1, . ~ . - suit:state)
drop1(m2, test = "F")[-1, 5:6]
m3 <- update(m2, . ~ . - suit:env)
drop1(m3, test = "F")[-1, 5:6]

# 问题5：两两比较相邻模型，用删项前的残差均方作分母 ----
# 一次传两个模型。先放简单模型，再放多一项的模型。
anova(m1, m0)
anova(m2, m1)
anova(m3, m2)
models <- list(M0=m0, M1=m1, M2=m2, M3=m3)
# sapply 依次对四个模型取残差平方和、自由度、环境与状态交互的 F 值。
RSS <- sapply(models, deviance)
residual_df <- sapply(models, df.residual)
residual_ms <- RSS / residual_df
bc_F <- sapply(models, function(m) anova(m)["env:state","F value"])
model_table <- data.frame(RSS, residual_df, residual_ms, bc_F)
model_table
# 每个条件只取一行，一共20行。predict 返回该条件的拟合均数。
grid <- unique(heat[factors])
grid$full <- predict(m0, newdata=grid)
grid$reduced <- predict(m3, newdata=grid)
grid

# 问题6：用 report 报告全模型和简化模型 ----
# 首次使用请在控制台执行 install.packages("report")。前5节只需R自带包。
# 传入 aov 对象，得到各效应整体的 F 检验。最后一条交互对应 M0 的三因素项。
report_full <- report::report(m0)
report_full
# M3 没有三因素交互，最后一个交互项是环境与活动状态。
report_reduced <- report::report(m3)
report_reduced
# 用当前效应与当前模型残差的平方和复算偏 eta 平方。分母不是总平方和。
eta_three <- effect_ss["suit:env:state"] / (effect_ss["suit:env:state"] + deviance(m0))
eta_three
eta_bc <- effect_ss["env:state"] / (effect_ss["env:state"] + RSS)
eta_bc
