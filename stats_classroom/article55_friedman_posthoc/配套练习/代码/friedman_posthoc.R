# 统计课堂55：八人四声音反应率；可按# %%顺序运行。
# %% 1. 读取全表、n/g与输入检查
raw <- read.csv("数据/颜书例8-9.csv", check.names = FALSE)
# raw[, -1]去掉subject列；as.matrix后乘10，并在转换前检查有限性。
names <- names(raw)[-1]; x <- round(as.matrix(raw[, -1]) * 10)
if (any(!is.finite(as.matrix(raw[, -1])))) stop("反应率必须是有限数")
n <- nrow(x); g <- ncol(x)
if (n != 8 || g != 4 || any(!is.finite(x)) || anyNA(raw)) stop("需要8行、4列且无缺失")
print(raw); cat(sprintf("输入检查通过：n=%d，g=%d；0.1个百分点转整数。\n", n, g))

# %% 2. 行内秩、秩和与均秩
# apply(...,1,...)逐行编秩；转置恢复“受试者×声音”矩阵。
ranks <- t(apply(x, 1, rank, ties.method = "average"))
# colSums按声音列求秩和R。
rank_sums <- colSums(ranks); mean_ranks <- rank_sums/n
print(ranks); cat("秩和R：", rank_sums, "\n均秩：", mean_ranks, "\n")

# %% 3. Friedman整体统计量：无并列推导、实际并列修正与原生函数
R0 <- n*(g+1)/2; M <- sum((rank_sums-R0)^2); ss0_row <- g*(g^2-1)/12; ss0_total <- n*ss0_row
Q0 <- M/(ss0_total/(g-1)); actual_total_ss <- sum((ranks-(g+1)/2)^2); C <- actual_total_ss/ss0_total
Q <- M/(actual_total_ss/(g-1)); P <- pchisq(Q,g-1,lower.tail=FALSE)
cat(sprintf("R0=%.1f；M=%.4f；无并列行SS0=%.1f；总SS0=%.1f；Q0=%.7f\n",R0,M,ss0_row,ss0_total,Q0))
cat(sprintf("实际行内总SS=%.1f；C=%.7f；Q=%.7f；df=%d；P=%.10g\n",actual_total_ss,C,Q,g-1,P)); print(friedman.test(x))
cat("含义：整体检验尚未定位具体配对。\n")

# %% 4. 平方和分解：SSbetween、SSE、df与MS
ss_between <- M/n; sse <- actual_total_ss-ss_between; df_error <- (n-1)*(g-1); ms <- sse/df_error
cat(sprintf("SSbetween=M/n=%.7f；SSE=%.7f；df=%d；MS=%.8f\n",ss_between,sse,df_error,ms))

# %% 5. 六对教材q、跨度s与5%临界值
# combn(g,2)返回1-based列索引的六个不重复配对；qtukey给95%分位临界值。
ord <- rank(rank_sums, ties.method = "first")
# 每一列保存一对声音。例如第三列是1、4，即A和D。
pairs <- combn(g, 2)
outq <- data.frame()
for (a in seq_len(ncol(pairs))) {
  i <- pairs[1, a]
  j <- pairs[2, a]
  s <- abs(ord[i] - ord[j]) + 1
  q <- abs(rank_sums[i] - rank_sums[j]) / sqrt(n * ms)
  crit <- qtukey(.95, s, df_error)
  outq <- rbind(outq, data.frame(pair = paste(names[c(i, j)], collapse = "-"),
                                 span = s, q = q, critical = crit))
}
print(outq,row.names=FALSE); cat("秩距2/3/4的5%临界值约为2.941/3.565/3.942；教材MS≈0.693时q为舍入对照。\n")

# %% 6. 单独展示A-D：差值、绝对差秩、正负秩和与极端符号数
signed_detail <- function(values,i,j) {
  # 输入：整数化二维values与两列索引i/j；返回d,w,pos,neg,extreme,total,p七项。
  d <- values[,j]-values[,i]; d0 <- d[d!=0] # 布尔选择删除零差
  if (length(d0)==0) return(list(d=d,w=numeric(),pos=0,neg=0,extreme=1,total=1,p=1))
  w <- rank(abs(d0),ties.method="average"); pos <- sum(w[d0>0]); neg <- sum(w[d0<0])
  obs <- abs(pos-neg); total <- 2^length(d0)
  # expand.grid生成全部2^m符号；矩阵乘法逐组合将符号乘秩后求和。
  # 一行是一种完整的符号组合，每列对应一个非零差值。
  signs <- expand.grid(rep(list(c(-1, 1)), length(w)))
  sums <- as.matrix(signs) %*% w
  extreme <- sum(abs(sums)>=obs)
  list(d=d,w=w,pos=pos,neg=neg,extreme=extreme,total=total,p=extreme/total)
}
ad <- signed_detail(x,1,4); ad_wfull <- rep(NA,n); ad_wfull[ad$d!=0] <- ad$w; print(data.frame(subject=raw$subject,`D-A`=ad$d/10,absDiffRank=ad_wfull)); cat(sprintf("A-D：正秩和=%.1f；负秩和=%.1f；极端/总符号数=%d/%d；双侧原始P=%.6f\n",ad$pos,ad$neg,ad$extreme,ad$total,ad$p))

# %% 7. 通用六对双侧符号枚举：零差、m与2^m
rawp <- numeric(ncol(pairs))
for (a in seq_len(ncol(pairs))) {
  result <- signed_detail(x, pairs[1, a], pairs[2, a])
  rawp[a] <- result$p
}
pair_table <- data.frame(pair=paste(names[pairs[1,]],names[pairs[2,]],sep="-"),rawP=rawp); print(pair_table,row.names=FALSE)
cat("每对删除零差、对m个非零差编平均秩并枚举2^m个符号；P为极端比例。\n")

# %% 8. Bonferroni调整与动态判定
pair_table$multiplier <- 6
pair_table$Bonferroni <- pmin(1, rawp * pair_table$multiplier)
pair_table$pass <- pair_table$Bonferroni <= .05
print(pair_table,row.names=FALSE)
cat("Bonferroni：每个原始P乘6并截断到1；动态判断Bonferroni<=0.05：",paste(pair_table$pair[pair_table$pass],collapse=", "),"\n")

# %% 9. 数值统一乘10的不变性练习
scaled <- x*10; scaled_ranks <- t(apply(scaled,1,rank,ties.method="average")); scaled_rawp <- numeric(ncol(pairs))
for (a in seq_len(ncol(pairs))) scaled_rawp[a] <- signed_detail(scaled,pairs[1,a],pairs[2,a])$p
scaled_sums <- colSums(scaled_ranks); scaled_M <- sum((scaled_sums-R0)^2); scaled_ss <- sum((scaled_ranks-(g+1)/2)^2); scaled_Q <- scaled_M/(scaled_ss/(g-1)); scaled_ms <- (scaled_ss-scaled_M/n)/df_error
scaled_q <- numeric(ncol(pairs)); for (a in seq_len(ncol(pairs))) scaled_q[a] <- abs(scaled_sums[pairs[1,a]]-scaled_sums[pairs[2,a]])/sqrt(n*scaled_ms)
cat("统一乘10后行内秩不变：",isTRUE(all.equal(ranks,scaled_ranks)),"；Q不变：",isTRUE(all.equal(Q,scaled_Q)),"；MS不变：",isTRUE(all.equal(ms,scaled_ms)),"；q不变：",isTRUE(all.equal(outq$q,scaled_q)),"；六对原始P不变：",isTRUE(all.equal(rawp,scaled_rawp)),"；Bonferroni不变：",isTRUE(all.equal(pair_table$Bonferroni,pmin(1,scaled_rawp*6))),"；不改写CSV。\n")
