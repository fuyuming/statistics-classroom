# 第11篇第三节：两个情境的P都约为0.06，区间有多宽？
# 差值和标准误的单位均为g/L。从本篇文件夹或code目录运行。
csv_name <- "hemoglobin_examples.csv"
data_dir <- if (dir.exists("data")) "data" else "../data"
result <- read.csv(file.path(data_dir, csv_name))

# 按原文的正态近似，差值除以标准误后计算双侧P。
result$z <- result$difference / result$se
result$p <- 2 * pnorm(-abs(result$z))

# 把1.96个标准误加到或减去差值，得到区间的两端。
result$lower <- result$difference - 1.96 * result$se
result$upper <- result$difference + 1.96 * result$se
result$width <- result$upper - result$lower
print(result, row.names = FALSE)
