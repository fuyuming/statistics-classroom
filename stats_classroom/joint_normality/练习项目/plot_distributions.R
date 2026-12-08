# 由主脚本第2节调用。用已经算出的组合、理论方差和区间概率作图。
plot_distributions <- function(combinations, theory_variances,
                               sum_edges, sum_probabilities, zero_probability) {
  old_layout <- par(no.readonly = TRUE)
  on.exit(par(old_layout))
  blue <- "#1976A7"
  orange <- "#A64F27"

  # 图2：三张直方图的横轴和密度轴同尺度，便于比较宽窄。
  bin_edges <- seq(-4, 4, by = 0.25)
  curve_x <- seq(-4, 4, length.out = 501)
  par(mfrow = c(3, 1), mar = c(3.0, 4.9, 2.2, 0.8))
  for (i in seq_along(combinations)) {
    values <- combinations[[i]]
    in_view <- values >= min(bin_edges) & values <= max(bin_edges)
    histogram <- hist(values[in_view], breaks = bin_edges, plot = FALSE, right = FALSE)
    # 分母用所有行。横轴截在 ±4 时，也不把区间内的样本重新归一到100%。
    histogram$density <- histogram$counts / (length(values) * diff(bin_edges))
    title <- sprintf("%s   N(0, %.0f)", names(combinations)[i], theory_variances[i])
    horizontal_label <- if (i == length(combinations)) "Value" else ""
    plot(histogram, freq = FALSE, col = "#B7D5E5", border = "white",
         xlim = c(-4, 4), ylim = c(0, 0.52), main = title,
         xlab = horizontal_label, ylab = "Density", xaxs = "i", yaxs = "i")
    # dnorm 的 sd 参数需要标准差，取理论方差的平方根。
    density <- dnorm(curve_x, sd = sqrt(theory_variances[i]))
    lines(curve_x, density, col = blue, lwd = 2)
  }

  # 图3：蓝柱和0处橙点都用概率轴。蓝柱只计连续部分。
  par(mfrow = c(1, 1), mar = c(4.2, 4.3, 2.6, 1.2))
  plot(NA_real_, xlim = range(sum_edges), ylim = c(0, 0.6),
       xlab = "X + Y", ylab = "Theoretical probability (%)", main = "Random sign",
       xaxs = "i", yaxs = "i", yaxt = "n")
  probability_ticks <- seq(0, 0.5, 0.1)
  axis(2, at = probability_ticks, labels = 100 * probability_ticks, las = 1)
  left <- head(sum_edges, -1)
  right <- tail(sum_edges, -1)
  rect(left + 0.10, 0, right - 0.10, sum_probabilities, col = blue, border = NA)
  segments(0, 0, 0, zero_probability, col = orange, lwd = 2)
  points(0, zero_probability, pch = 16, col = orange)
  text(0.45, zero_probability + 0.025,
       sprintf("Exactly 0: %.0f%%", zero_probability * 100), adj = 0, col = orange)
}
