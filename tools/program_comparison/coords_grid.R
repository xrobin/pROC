# coords of binormal smoothed curves (linear interpolation between the n
# points of the curve) against the fitted curve. Run rockit.R first.
source("tools/program_comparison/lib.R")
data(aSAH)
dat <- readRDS(file.path(sw, "kit_data.rds"))
inputs <- c(0.001, 0.005, 0.01, 0.05, 0.1, 0.5, 0.9, 0.95, 0.99, 0.995, 0.999)
E1 <- E2 <- NULL
ab <- NULL
for (d in dat) {
  s <- tryCatch(smooth(roc(controls = d$neg, cases = d$pos, direction = "<", quiet = TRUE)), error = function(e) NULL)
  if (is.null(s)) next
  a <- coef(s)[[1]]
  b <- coef(s)[[2]]
  ab <- rbind(ab, c(a, b))
  E1 <- rbind(E1, abs(coords(s, inputs, input = "specificity", ret = "sensitivity")[, 1] - pnorm(a + b * qnorm(1 - inputs)))) # se at sp
  E2 <- rbind(E2, abs(coords(s, inputs, input = "sensitivity", ret = "specificity")[, 1] - pnorm((a - qnorm(inputs)) / b)))
} # sp at se
colnames(E1) <- colnames(E2) <- inputs
cat(nrow(E1), "binormal fits; b from", signif(min(ab[, 2]), 2), "to", signif(max(ab[, 2]), 2), "\nerror of the sensitivity at a given specificity (columns): median, 95%, max\n")
print(signif(apply(E1, 2, quantile, c(0.5, 0.95, 1)), 2))
cat("error of the specificity at a given sensitivity: median, 95%, max\n")
print(signif(apply(E2, 2, quantile, c(0.5, 0.95, 1)), 2))
for (nm in c("s100b", "ndka", "wfns")) {
  s <- smooth(roc(aSAH$outcome, as.numeric(aSAH[[nm]]), quiet = TRUE))
  a <- coef(s)[[1]]
  b <- coef(s)[[2]]
  cat(nm, ": a", round(a, 3), "b", round(b, 3), "| sp at se 0.999:", signif(coords(s, 0.999, input = "sensitivity", ret = "specificity")[1, 1], 4), "exact", signif(pnorm((a - qnorm(0.999)) / b), 4), "| sp at se 0.99:", signif(coords(s, 0.99, input = "sensitivity", ret = "specificity")[1, 1], 4), "exact", signif(pnorm((a - qnorm(0.99)) / b), 4), "| se at sp 0.99:", signif(coords(s, 0.99, input = "specificity", ret = "sensitivity")[1, 1], 4), "exact", signif(pnorm(a + b * qnorm(0.01)), 4), "\n")
}
