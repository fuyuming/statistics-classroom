# 图2 helper：固定一对Q2与四组最大q的右尾曲线。
plot_q2_q4 <- function(q_obs, qcrit, df, save_results=FALSE, output_file=NULL) {
  q <- seq(0, max(8, qcrit + 2), length.out=500)
  p2 <- 2 * pt(-q / sqrt(2), df)
  p4 <- ptukey(q, nmeans=4, df=df, lower.tail=FALSE)
  if (save_results && !is.null(output_file)) png(output_file, width=1170, height=960, res=180, pointsize=18)
  plot_family <- if (save_results) "Noto Sans CJK SC" else "sans"
  par(mar=c(4.8,5.0,1.5,1.2), family=plot_family, cex.axis=0.9, cex.lab=1.0, cex.main=0.85)
  plot(q, p4, type="l", lwd=3, col="#175A9C", xlab="q门槛", ylab="右尾概率", ylim=c(0,1), las=1)
  lines(q, p2, lwd=3, col="#D14E3F")
  abline(v=q_obs, lty=2, col="gray35")
  points(q_obs, ptukey(q_obs,4,df,lower.tail=FALSE), pch=19, col="#175A9C")
  points(q_obs, 2*pt(-q_obs/sqrt(2),df), pch=19, col="#D14E3F")
  legend("topright", legend=c("Q2：固定一对", "Q4：4组任一对的最大q"), col=c("#D14E3F","#175A9C"), lwd=3, bty="n", cex=0.78)
  text(q_obs, .73, sprintf("q=%.4f", q_obs), pos=4, cex=0.82)
  text(q_obs, .24, sprintf("Q2 P=%.5f", 2*pt(-q_obs/sqrt(2),df)), pos=4, col="#D14E3F", cex=0.82)
  text(q_obs, .11, sprintf("Q4 P=%.5f", ptukey(q_obs,4,df,lower.tail=FALSE)), pos=4, col="#175A9C", cex=0.82)
  title(main=sprintf("df=%d：两种Q分布的右尾", df))
  if (save_results && !is.null(output_file)) dev.off()
  invisible(NULL)
}
