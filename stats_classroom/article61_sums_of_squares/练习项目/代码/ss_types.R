# 统计课堂61　Ⅰ型、Ⅱ型与Ⅲ型平方和
# 在 RStudio 里打开“统计课堂61.Rproj”，依次运行各节。对象名独占一行时直接运行该行。
# 第5节需要 car。第一次使用请在控制台运行 install.packages("car")。

# 1. 每种组分都出现3次，瘤系和剂量的分配一样吗？ ----
yd <- read.csv("数据/youden.csv")
# line、dose、component 表示三个分类因素。剂量按水平比较，不假设每增加1单位的作用相同。
yd$line <- factor(yd$line)
yd$dose <- factor(yd$dose)
yd$component <- factor(yd$component)
yd
# 表内的0表示这种搭配没有出现，和表1中剂量为0是两件事。
line_counts <- with(yd, table(line, component))
dose_counts <- with(yd, table(dose, component))
# 对照正文表2和表3。各行总数即使不同，只要各列占比相同，两个主效应仍正交。
dose_counts
line_counts

# 2. 先放组分和后放组分，哪一行的平方和变了？ ----
# 加号表示三个主效应同时保留。这里只改变加入次序，不改数据或交互项。
y_first <- lm(response ~ component + line + dose, data = yd)
y_last <- lm(response ~ line + dose + component, data = yd)
# 对一个 lm 对象调用 anova()，得到顺序平方和。[, 1:2] 保留所有行的前两列。
anova(y_first)[, 1:2]
anova(y_last)[, 1:2]
# 读 component 行的 F 和 Pr(>F)。第二张表先扣除了瘤系和剂量的影响。
test_rows <- c("Df", "Sum Sq", "F value", "Pr(>F)")
first_test <- anova(y_first)["component", test_rows]
last_test <- anova(y_last)["component", test_rows]
first_test
last_test
# all.equal 允许浮点计算的微小差异。两个完整模型为同一只鼠给出的预测值是否相同？
same_fits <- all.equal(fitted(y_first), fitted(y_last))
same_fits

# 3. 这两个组分平方和分别是哪两个 RSS 的差？ ----
# 公式右侧只写1表示只估计一个总均数。只放组分时则分别估计四个组分的均数。
mean_fit <- lm(response ~ 1, data = yd)
comp_fit <- lm(response ~ component, data = yd)
bg <- lm(response ~ line + dose, data = yd)
# 正文截图中的 y 是实测值，另外两列是未含组分和已含组分的预测值。
pred <- data.frame(y = yd$response, bg = fitted(bg), full = fitted(y_last))
round(pred, 3)
# deviance 对普通最小二乘 lm 返回残差平方和。直接平方求和可以核对。
rss <- c(bg = deviance(bg), full = deviance(y_last))
round(rss, 3)
full_by_hand <- sum((pred$y - pred$full)^2)
full_by_hand
# 每一行比较一对模型。保留未舍入的数计算，最后才取两位小数。
before <- c(first = deviance(mean_fit), last = deviance(bg))
after <- c(first = deviance(comp_fit), last = deviance(y_last))
rss_steps <- data.frame(before, after, reduction = before - after)
round(rss_steps, 2)
# 比较嵌套模型时，分析记录必须相同。Df 是增加组分后少掉的残差自由度。
adjusted_test <- anova(bg, y_last)
adjusted_test
df_added <- df.residual(bg) - df.residual(y_last)
df_error <- df.residual(y_last)
ms_error <- deviance(y_last) / df_error
F_component <- (rss_steps["last", "reduction"] / df_added) / ms_error
# lower.tail = FALSE 取右尾，结果与 adjusted_test 的第二行比较。
P_component <- pf(F_component, df_added, df_error, lower.tail = FALSE)
F_component
P_component

# 4. 同8个人都听了四种声音，改变顺序还会怎样？ ----
sound <- read.csv("数据/sound.csv")
# 1表示对每一行单独编秩，并列取平均。t() 让受试者重新排在行上，声音在列上。
ranks <- t(apply(sound[c("A", "B", "C", "D")], 1, rank, ties.method = "average"))
ranks
subject_means <- rowMeans(ranks)
rank_sums <- colSums(ranks)
subject_means
rank_sums
n <- nrow(ranks)
k <- ncol(ranks)
# as.vector 逐列展开。因此受试者编号整列重复4次，每个声音标签连续重复8次。
z <- data.frame(subject = factor(rep(sound$subject, times = k)),
                condition = factor(rep(colnames(ranks), each = n)),
                rank_value = as.vector(ranks))
sound_first <- lm(rank_value ~ condition + subject, data = z)
sound_last <- lm(rank_value ~ subject + condition, data = z)
# 只用这两张表核对秩的分解。这里的平方和与 Friedman 检验统计量不同。
rank_order <- c(first = anova(sound_first)["condition", "Sum Sq"],
                last = anova(sound_last)["condition", "Sum Sq"])
round(rank_order, 4)
ss_total <- sum((ranks - mean(ranks))^2)
ss_condition <- sum((rank_sums - mean(rank_sums))^2) / n
ss_subject <- k * sum((subject_means - mean(ranks))^2)
ss_error <- ss_total - ss_condition - ss_subject
rank_parts <- c(total = ss_total, sound = ss_condition, subject = ss_subject, error = ss_error)
rank_parts

# 5. 把待检验因素调到最后，会得到和Ⅱ型、Ⅲ型相同的结果吗？ ----
# 对照大写 A 的 Anova() 和第2节的小写 anova()。两例都没有交互项，所有主效应都能估计。
tab2 <- car::Anova(y_first, type = 2)
tab3 <- car::Anova(y_first, type = 3)
term <- c("component", "line", "dose")
ss <- data.frame(II = tab2[term, "Sum Sq"], III = tab3[term, "Sum Sq"], row.names = term)
round(ss, 2)
# 截距不属于围绕总均数的变异。只加三项和残差，和第3节的总平方和比较。
sum_check <- c(total = deviance(mean_fit), sequential = sum(anova(y_first)[["Sum Sq"]]),
               adjusted = sum(ss$II) + deviance(y_first))
round(sum_check, 2)
sound_II <- car::Anova(sound_first, type = 2)
sound_III <- car::Anova(sound_first, type = 3)
sound_check <- c(rank_order, II = sound_II["condition", "Sum Sq"],
                 III = sound_III["condition", "Sum Sq"])
round(sound_check, 4)

# 对照正文第七节的表8。下面三种调用都不指定平方和类型。
# summary(aov(...)) 返回列表，[[1]] 是第一张方差分析表。这个模型的组分在第1或第3行。
aov_first <- aov(response ~ component + line + dose, data = yd)
aov_last <- aov(response ~ line + dose + component, data = yd)
aov_table_first <- summary(aov_first)[[1]]
aov_table_last <- summary(aov_last)[[1]]
# 对单个 lm 模型，小写 anova 默认按顺序给Ⅰ型。大写 Anova 来自 car，默认给Ⅱ型。
default_ss <- data.frame(
  first = c(anova(y_first)["component", "Sum Sq"], aov_table_first[1, "Sum Sq"],
            car::Anova(y_first)["component", "Sum Sq"]),
  last = c(anova(y_last)["component", "Sum Sq"], aov_table_last[3, "Sum Sq"],
           car::Anova(y_last)["component", "Sum Sq"]),
  row.names = c("anova", "summary(aov)", "car::Anova"))
round(default_ss, 2)

# 只想回答“调整另外两项后，组分之间还有差别吗”，就保留组分在前，明写Ⅱ型。
fit <- lm(response ~ component +
  line + dose, data = yd)
ans <- car::Anova(fit, type = 2)
# 第1列是平方和，第4列是P值。看 component 行，与第3节嵌套模型的检验核对。
round(ans[, c(1, 4)], 3)

# 6. 两种涂层条件下，打磨的平均差应该怎样合并？ ----
# 假设断裂力的单位为 N。每行两个均数依次对应未打磨、打磨。由各组均数和件数算表7，缺少组内变异，不能据此算 F。
uncoated_means <- c(10, 14)
coated_means <- c(20, 16)
layer_counts <- c(未涂层 = 2, 涂层 = 6)
layer_differences <- c(未涂层 = diff(uncoated_means), 涂层 = diff(coated_means))
layer_differences
# 独立且等方差，每层两组件数相同。这种分配下，Ⅱ型对应的差按每层的每格件数加权。
weighted_type2_difference <- weighted.mean(layer_differences, layer_counts)
# 保留交互、两因素都用和为零的编码时，Ⅲ型打磨主效应对应两层等权的差。
equal_type3_difference <- mean(layer_differences)
weighted_type2_difference
equal_type3_difference

# 表6中每行两个格子的件数相同。先看打磨与未打磨两列中涂层的比例。
coated_share <- layer_counts[2] / sum(layer_counts)
coated_share
# 四个独立的格均数有一个共同的组内方差。下列运算只用这个等方差假设，
# 无须构造16个试件的原始值。一个自由度的对比平方和等于对比值的平方除以方差系数。
# 格均数的方差是组内方差的 1/n。独立均数做差，两个方差相加。
# 每列总计8件，两列涂层比例相同，打磨的Ⅰ型（两种顺序）和Ⅱ型平方和一致。
column_n <- sum(layer_counts)
ss_polish <- weighted_type2_difference^2 / (2 / column_n)
# 每一行两组均数之差的方差系数是2/n。两行的差各乘1/2再相加，
# 方差系数要分别乘(1/2)^2。这是和为零编码的Ⅲ型在本例中检验的等权差。
row_diff_factor <- 2 / layer_counts
ss_polish_equal <- equal_type3_difference^2 / (sum(row_diff_factor) / 4)
# 涂层作用看两行均数之差。每行两格等大，一行的总件数是每格的2倍。
row_means <- c(mean(uncoated_means), mean(coated_means))
ss_coating <- diff(row_means)^2 / sum(1 / (2 * layer_counts))
# 交互作用看两行打磨差之差。两行互相独立，相减后仍把方差系数相加。
ss_interaction <- diff(layer_differences)^2 / sum(row_diff_factor)
# 比例相同保证这个例子的两个主效应正交。Ⅰ型计算均把交互项放在最后。
# 第四列只有打磨行改变，因为两种涂层条件下的试件数不同，而两列各有8件。
ss_common <- c(ss_polish, ss_coating, ss_interaction)
ss_table <- data.frame(I_A_first = ss_common, I_B_first = ss_common, II = ss_common,
                       III = c(ss_polish_equal, ss_coating, ss_interaction),
                       row.names = c("打磨", "涂层", "交互作用"))
round(ss_table, 2)
# 把 layer_counts 的2和6对调，重跑本节。加权差变号后，平方和是否也改变？
