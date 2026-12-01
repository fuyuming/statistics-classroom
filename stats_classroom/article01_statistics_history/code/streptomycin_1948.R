# 后来随文章补配的教学复算：MRC 1948 链霉素试验六个月死亡率。
args <- commandArgs(trailingOnly = FALSE)
file_arg <- grep("^--file=", args, value = TRUE)
script_dir <- if (length(file_arg)) dirname(normalizePath(sub("^--file=", "", file_arg[1]))) else getwd()
data_file <- file.path(dirname(script_dir), "data", "mrc_streptomycin_1948.csv")
if (!file.exists(data_file)) data_file <- file.path("data", "mrc_streptomycin_1948.csv")
dat <- read.csv(data_file, stringsAsFactors = FALSE)

dat$risk <- dat$deaths / dat$patients
s <- dat[dat$group == "streptomycin", ]
c <- dat[dat$group == "bed_rest_control", ]
risk_difference <- c$risk - s$risk
relative_risk <- s$risk / c$risk

cat(sprintf("streptomycin: %d/%d = %.6f (%.1f%%)\n", s$deaths, s$patients, s$risk, 100*s$risk))
cat(sprintf("bed-rest control: %d/%d = %.6f (%.1f%%)\n", c$deaths, c$patients, c$risk, 100*c$risk))
cat(sprintf("risk difference (control - streptomycin) = %.6f (%.1f%%)\n", risk_difference, 100*risk_difference))
cat(sprintf("relative risk (streptomycin/control) = %.6f\n", relative_risk))
