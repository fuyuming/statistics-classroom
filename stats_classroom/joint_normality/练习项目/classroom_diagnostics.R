# 课件 R05 的 R 版诊断接口，由 article_joint.R 直接调用。
classroom_contrasts <- function(readings) {
  # 第1列是编号。四列测量保持同一人一行。
  time_names <- names(readings)[-1]
  times <- as.matrix(readings[, time_names])
  # MARGIN=1 指逐行，从后三列各减去同一人第一列的值。
  differences <- sweep(times[, 2:4], MARGIN = 1, STATS = times[, 1], FUN = "-")
  colnames(differences) <- paste(time_names[2:4], time_names[1], sep = "-")
  differences
}

show_classroom_diagnostics <- function(differences) {
  cat("表4逐列部分：W为统计量，P为检验的P值。\n")
  for (contrast in colnames(differences)) {
    # 每次传入一列。返回的 statistic 是W，p.value 是相应的P值。
    one_column <- shapiro.test(differences[, contrast])
    cat(sprintf("%s | W=%.10f | P=%.10f\n",
                contrast, one_column$statistic, one_column$p.value))
  }

  if (!requireNamespace("rstatix", quietly = TRUE)) {
    cat('安装 rstatix 后可复算联合诊断。在 R 运行 install.packages("rstatix")。\n')
    return(invisible(NULL))
  }
  # 一个数据框同时传入三列。每行仍是同一人的三个基本差值。
  joint <- rstatix::mshapiro_test(as.data.frame(differences))
  cat(sprintf("表4三列联合 | W=%.10f | P=%.10f\n", joint$statistic, joint$p.value))
  if (joint$p.value < 0.05) {
    cat("按0.05，联合诊断给出偏离的证据。\n")
  } else {
    cat("按0.05，未检出显著偏离。小样本还要结合差值图和测量背景判断。\n")
  }
}
