#!/usr/bin/env Rscript
# MATLAB调用的透明后端：Shapiro-Wilk使用R原生stats::shapiro.test。
args <- commandArgs(trailingOnly=TRUE)
if (length(args) != 2) stop("用法：Rscript shapiro_check.R 输入CSV 输出CSV")
input_csv <- args[1]
output_csv <- args[2]
d <- read.csv(input_csv, stringsAsFactors=FALSE)
if (!all(c("group", "value") %in% names(d))) stop("CSV必须含group和value列")
if (any(!is.finite(d$value)) || any(d$value <= 0)) stop("value必须为有限正数")
rows <- list()
for (g in c("A", "B", "C")) {
  x <- d$value[d$group == g]
  y <- log(x)
  raw_test <- shapiro.test(x)
  log_test <- shapiro.test(y)
  rows[[length(rows)+1]] <- data.frame(group=g, scale="raw", n=length(x), W=unname(raw_test$statistic), p=raw_test$p.value)
  rows[[length(rows)+1]] <- data.frame(group=g, scale="ln", n=length(y), W=unname(log_test$statistic), p=log_test$p.value)
}
result <- do.call(rbind, rows)
write.csv(result, output_csv, row.names=FALSE, quote=FALSE)
write.table(result, file="", row.names=FALSE, sep="\t", quote=FALSE)
