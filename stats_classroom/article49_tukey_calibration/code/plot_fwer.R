# 图1：误差线为Monte Carlo标准误；科学结论不依赖本次随机比例。
plot_fwer <- function(fwer, save_results = FALSE, output_file = NULL) {
  if (save_results) {
    png(output_file, width = 1170, height = 960, res = 180, pointsize = 20)
  }
  font <- if (save_results) "Noto Sans CJK SC" else "sans"
  par(mar = c(5, 4.6, 2.3, 0.8), family = font)
  values <- t(as.matrix(fwer[, c("Tukey", "SNK")]))
  errors <- t(as.matrix(fwer[, c("Tukey_mc_se", "SNK_mc_se")]))
  centers <- barplot(
    values, beside = TRUE, names.arg = c("四组全相等", "两对分别相等"),
    col = c("#175A9C", "#D14E3F"), ylim = c(0, 0.14),
    ylab = "至少一次误拒真零的比例", xlab = "真实均数配置",
    cex.axis = 0.85, cex.names = 0.85, cex.lab = 0.85,
    yaxt = "n", border = NA
  )
  axis(2, at = seq(0, 0.14, 0.02), labels = paste0(seq(0, 14, 2), "%"),
       las = 1, cex.axis = 0.85)
  abline(h = 0.05, lty = 2, col = "#666666", lwd = 1.5)
  arrows(centers, values - errors, centers, values + errors,
         angle = 90, code = 3, length = 0.04, lwd = 1.3)
  text(centers, values + errors + 0.009,
       labels = sprintf("%.2f%%", 100 * values), cex = 0.80)
  legend("topleft", legend = c("Tukey", "SNK-Q"),
         fill = c("#175A9C", "#D14E3F"), bty = "n", cex = 0.85)
  title("全零与部分零下的整族误报", cex.main = 0.90)
  if (save_results) dev.off()
  invisible(NULL)
}
