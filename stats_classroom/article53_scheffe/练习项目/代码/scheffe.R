# 统计课堂53：Scheffé 线性对比（新手分节练习）
# 目标：从三组原始力值读数计算三个示例对比、普通 t 和 Scheffé 区间。
# 数据是本篇构造的假设教学数据；单位是 N；UTF-8；依赖 R 自带 stats。
# 在 RStudio 打开 Rproj，Ctrl/Cmd+Enter 逐节运行，或 Source 全文；结果只显示在控制台。

## 1. 先读数据：每一行是一个独立试件 -------------------------------
# 依次试项目根目录和代码目录的上一级；file.exists 返回是否存在的逻辑值。
csv_candidates <- c("data.csv", file.path("..", "data.csv"))
# 方括号先保留存在的路径，[1]取第一个；都不存在时得到NA。
csv_path <- csv_candidates[file.exists(csv_candidates)][1]
if (is.na(csv_path)) stop("找不到 data.csv：请从项目根目录或代码目录运行。")
# read.csv返回数据框；stringsAsFactors=FALSE先保留组别为文字，再规定顺序。
dat <- read.csv(csv_path, stringsAsFactors = FALSE)
cat("数据列：", paste(names(dat), collapse = ", "), "\n")
print(head(dat))
if (anyNA(dat)) stop("数据含缺失值，请先处理后再分析。")
if (!all(c("id", "group", "force_N") %in% names(dat))) stop("缺少必要字段。")
dat$group <- factor(dat$group, levels = c("A", "B", "C")) # factor 固定组的顺序
if (anyNA(dat$group) || nlevels(droplevels(dat$group)) != 3) stop("必须恰有 A、B、C 三组。")
means <- tapply(dat$force_N, dat$group, mean) # tapply 按组分组后求均值
ns <- table(dat$group) # table 统计每组有多少个观测
cat("组均值：", paste(names(means), as.numeric(means), collapse = "; "), "\n")
cat("样本量：", paste(names(ns), as.numeric(ns), collapse = "; "), "\n")

## 2. 从组内偏差得到共同方差 MSE -------------------------------
fit <- aov(force_N ~ group, data = dat) # aov 拟合单因素方差分析模型
k <- length(means)
N <- nrow(dat)
nu <- N - k # 每组估计一个均数，因此留下N-k个误差自由度
resid_values <- residuals(fit) # residuals 是每个读数减去所属组均值
SSE <- sum(resid_values^2) # 逐个平方后求和，得到组内误差平方和
MSE <- SSE / nu
cat("SSE=", SSE, "  nu=", nu, "  MSE=", MSE, "\n", sep = "")

## 3. 逐行计算普通 t：系数、估计、标准误 -------------------------
alpha <- 0.05  # 改成 0.01 可练习 99% 校准
# rbind把三组系数按行合并；每行按A、B、C排列，每行的和应为0。
contrasts <- rbind(
  "对比1" = c(-1, 1, 0),
  "对比2" = c(-1, 0, 1),
  "对比3" = c(-1, 0.5, 0.5)
)
colnames(contrasts) <- names(means)
if (alpha <= 0 || alpha >= 1) stop("alpha 必须在 0 和 1 之间。")
if (any(abs(rowSums(contrasts)) > 1e-12)) stop("每行对比系数必须加总为 0。")
cat("\n当前系数（列顺序 A、B、C）：\n")
print(contrasts)
t_crit <- qt(1 - alpha / 2, df = nu) # qt 返回 t 分布分位点；.975 对应双侧5%
# list预留三份结果；rows[[i]]存第i份数值，ci[1]和ci[2]是下限与上限。
rows <- vector("list", nrow(contrasts))
for (i in seq_len(nrow(contrasts))) { # seq_len 生成安全的 1,2,3 下标
  cc <- contrasts[i, ] # [i, ] 取出第 i 行；cc^2 是逐元素平方
  estimate <- sum(cc * means)
  se <- sqrt(MSE * sum(cc^2 / as.numeric(ns)))
  t_value <- estimate / se
  p_t <- 2 * pt(-abs(t_value), df = nu) # pt 是左尾；乘2得到双侧 P
  ci <- estimate + c(-1, 1) * t_crit * se
  rows[[i]] <- c(estimate = estimate, SE = se, t = t_value, p_t = p_t,
                 t_low = ci[1], t_high = ci[2])
}
ordinary <- as.data.frame(do.call(rbind, rows)) # rbind 合并各行；do.call 批量传入
rownames(ordinary) <- rownames(contrasts)

## 4. 用 Scheffé 共同临界值校准整族对比 ---------------------------
# qf输入左侧累计概率1-alpha，返回F分位点；alpha=.05时取.95。
# df1=k-1是组间自由度，df2=nu是误差自由度；pf的lower.tail=FALSE取右尾。
S <- sqrt((k - 1) * qf(1 - alpha, df1 = k - 1, df2 = nu))
ordinary$scheffe_low <- ordinary$estimate - S * ordinary$SE
ordinary$scheffe_high <- ordinary$estimate + S * ordinary$SE
ordinary$p_scheffe <- pf((ordinary$t / sqrt(k - 1))^2,
                         df1 = k - 1, df2 = nu, lower.tail = FALSE)
cat("\nalpha=", alpha, "  t_crit=", t_crit, "  Scheffe_S=", S, "\n", sep = "")
print(round(ordinary, 8))
cat("普通区间是单个对比的", 100 * (1 - alpha),
    "%区间；Scheffé区间保护整族零和线性对比。\n", sep = "")

## 5. 判断随输入改变，并回顾整体 ANOVA ---------------------------
for (nm in rownames(ordinary)) {
  row <- ordinary[nm, ] # 按行名取结果；$p_t和$p_scheffe取这行的两种P值
  ordinary_text <- if (row$p_t < alpha) "普通 t：拒绝H0" else "普通 t：不拒绝H0"
  scheffe_text <- if (row$p_scheffe < alpha) "Scheffé：拒绝H0" else "Scheffé：不拒绝H0"
  cat(nm, "（对比为0）：", ordinary_text, "；", scheffe_text, "。\n", sep = "")
}
# anova返回整体方差分析表；[1]取工艺这一行，后一行是残差。
anova_tab <- anova(fit)
cat("整体 ANOVA F=", anova_tab$`F value`[1],
    "，P=", anova_tab$`Pr(>F)`[1], "（整体检验，不是某一对比。）\n", sep = "")
cat("每个对比的 H0 是该加权均值差等于0；Scheffé 调整 P 用于整族校准，\n",
    "不表示单项统计量本身服从一个新的 F 分布。\n", sep = "")
