# PARTAREA (partial area of a binormal curve) and DESIGNROC (sample size
# and power) against the binormal partial AUC and power.roc.test
source("tools/program_comparison/lib.R")
## PARTAREA
set.seed(20270106)
dv <- numeric(0)
for (i in 1:200) {
  a <- round(runif(1, 0, 3.5), 4)
  b <- round(exp(runif(1, log(0.4), log(2.5))), 4)
  f1 <- round(runif(1, 0, 0.6), 3)
  f2 <- round(runif(1, f1 + 0.02, 1), 3)
  inp <- file.path(sw, "partarea.in")
  writeLines(c("1", sprintf("%.4f 0.05 %.4f 0.03 0.01", a, b), paste(f1, f2), "N"), inp)
  o <- suppressWarnings(system2("timeout", c("10", file.path(bin, "partarea")), stdin = inp, stdout = TRUE, stderr = TRUE))
  l <- grep("THE PARTIAL AREA IS", o, value = TRUE)
  if (!length(l)) next
  ex <- integrate(function(x) pnorm(a + b * qnorm(x)), f1, f2, rel.tol = 1e-12)$value
  dv <- rbind(dv, c(partarea = num(sub("WITH.*", "", l))[1] - ex, pROC = binormal_partial_auc(a, b, c(1 - f1, 1 - f2), "specificity") - ex))
}
cat("partial area of", nrow(dv), "binormal curves, error against numerical integration: max abs\n")
print(signif(apply(abs(dv), 2, max), 3))
cat("95% quantile\n")
print(signif(apply(abs(dv), 2, quantile, 0.95), 3))
## DESIGNROC
set.seed(20270107)
out <- NULL
for (i in 1:200) {
  index <- sample(1:2, 1)
  A1 <- round(runif(1, 0.8, 3), 3)
  B1 <- round(exp(runif(1, log(0.5), log(2))), 3)
  A2 <- round(A1 - runif(1, 0.3, 0.8), 3)
  B2 <- round(exp(runif(1, log(0.5), log(2))), 3)
  rn <- round(runif(1, 0, 0.8), 2)
  ra <- round(runif(1, 0, 0.8), 2)
  kappa <- sample(c(0.5, 1, 2, 4), 1)
  power <- sample(c(0.8, 0.9), 1)
  f <- c(0, sample(c(0.05, 0.1, 0.2, 0.4), 1))
  if (runif(1) < 0.3) f[1] <- 0.02
  area <- function(a, b) if (index == 1) pnorm(a / sqrt(1 + b^2)) else integrate(function(x) pnorm(a + b * qnorm(x)), f[1], f[2], rel.tol = 1e-12)$value
  delta <- area(A1, B1) - area(A2, B2)
  if (delta < 0.01) next
  inp <- file.path(sw, "designroc.in")
  writeLines(c(index, paste(A1, B1), kappa, if (index == 2) paste(f, collapse = " "), paste(A2, B2), paste(A1, B1), paste(rn, ra), "0.025", "2", power, "2", "2", "2"), inp)
  o <- suppressWarnings(system2("timeout", c("20", file.path(bin, "designroc")), stdin = inp, stdout = TRUE, stderr = TRUE))
  j <- grep("THE REQUIRED SAMPLE SIZE IS", o)
  if (!length(j)) next
  d <- num(o[j + 1])[1]
  pl <- list(A1 = A1, B1 = B1, A2 = A2, B2 = B2, rn = rn, ra = ra, delta = delta)
  if (index == 2) pl <- c(pl, list(FPR11 = f[1], FPR12 = f[2], FPR21 = f[1], FPR22 = f[2]))
  r <- quiet_try(power.roc.test(pl, power = power, kappa = kappa))
  # power mode at DESIGNROC's sample size
  writeLines(c(index, paste(A1, B1), kappa, if (index == 2) paste(f, collapse = " "), paste(A2, B2), paste(A1, B1), paste(rn, ra), "0.025", "1", round(d, 2), "2", "2", "2"), inp)
  o2 <- suppressWarnings(system2("timeout", c("20", file.path(bin, "designroc")), stdin = inp, stdout = TRUE, stderr = TRUE))
  pw <- num(sub(".*IS", "", grep("THE ESTIMATED POWER IS", o2, value = TRUE)[1]))[1]
  r2 <- quiet_try(power.roc.test(pl, ncases = round(d, 2), kappa = kappa))
  out <- rbind(out, data.frame(index, f1 = f[1], n.designroc = d, n.proc = if (r$error) NA else r$value$ncases, pw.designroc = pw, pw.proc = if (r2$error) NA else r2$value$power, err = if (r$error) r$value else ""))
}
saveRDS(out, file.path(sw, "designroc.rds"))
cat("\nDESIGNROC:", nrow(out), "designs; pROC errors:", sum(is.na(out$n.proc)), "\n")
print(table(out$err[out$err != ""]))
out$ratio <- out$n.designroc / out$n.proc
out$kind <- ifelse(out$index == 1, "full area", ifelse(out$f1 == 0, "partial area from FPR 0", "partial area from FPR 0.02"))
print(aggregate(cbind(ratio, dpower = abs(pw.designroc - pw.proc)) ~ kind, out, function(v) round(c(min = min(v), median = median(v), max = max(v)), 4)))
