# Proper fits with a flat likelihood (vcov NA in pROC): the matrix of ROC-kit
# against the pseudo-inverse of the information of pROC, and the profile
# likelihood of d_a for aSAH s100b. Run rockit.R first.
source("tools/program_comparison/lib.R")
ns <- asNamespace("pROC")
data(aSAH)
res <- readRDS(file.path(sw, "kit.rds"))
dat <- readRDS(file.path(sw, "kit_data.rds"))
pinv <- function(f, da = f$da, c = f$c) {
  info <- ns$proper_binormal_information(da, c, f$cutpoints, f$categories$controls, f$categories$cases)
  e <- eigen(info, symmetric = TRUE)
  n <- length(e$values)
  ratio <- e$values[n] / e$values[n - 1]
  keep <- seq_len(n - 1)
  pv <- (e$vectors[, keep] %*% (t(e$vectors[, keep]) / e$values[keep]))[1:2, 1:2]
  full <- tryCatch(solve(info)[1:2, 1:2], error = function(e) matrix(NA, 2, 2))
  list(ratio = ratio, pseudo = c(pv[1, 1], pv[1, 2], pv[2, 2]), full = c(full[1, 1], full[1, 2], full[2, 2]), dir = e$vectors[1:2, n])
}
cat("s100b: ROC-kit d_a 0.00004 c -0.38397, matrix 0.008335 0.001055 0.005416\n")
s <- suppressWarnings(smooth(roc(aSAH$outcome, aSAH$s100b, quiet = TRUE), method = "proper"))
f <- s$proper
p <- pinv(f)
cat("pROC d_a", signif(f$da, 4), "c", signif(f$c, 5), " eigenvalue ratio", signif(p$ratio, 3), "\n  pseudo-inverse block:", signif(p$pseudo, 4), "\n  full inverse block:  ", signif(p$full, 4), "\n  flat direction (d_a, c):", signif(p$dir, 3), "\n")
p0 <- pinv(f, da = 4e-5, c = -0.38397)
cat("  at ROC-kit's d_a and c: ratio", signif(p0$ratio, 3), " pseudo-inverse block:", signif(p0$pseudo, 4), " full:", signif(p0$full, 4), "\n\n")
T <- NULL
for (i in which(sapply(res, function(x) !is.null(x$out$proper) && !x$out$proper$proc$error))) {
  x <- res[[i]]$out$proper
  d <- dat[[i]]
  s <- suppressWarnings(smooth(roc(controls = d$neg, cases = d$pos, direction = "<", quiet = TRUE), method = "proper"))
  f <- s$proper
  if (is.null(f) || is.na(f$logLik)) next
  p <- pinv(f)
  k <- x$kit
  pk <- pinv(f, da = max(k[["p1"]], 1e-8), c = k[["p2"]])
  T <- rbind(T, data.frame(i = i, da.proc = f$da, da.kit = k[["p1"]], c = f$c, ratio = p$ratio, na = is.na(x$proc$value[["v11"]]), kit.v11 = k[["v11"]], kit.v22 = k[["v22"]], pseudo.v11 = p$pseudo[1], pseudo.v22 = p$pseudo[3], pseudo.kit.v11 = pk$pseudo[1], pseudo.kit.v22 = pk$pseudo[3], full.v11 = p$full[1]))
}
T <- T[T$kit.v11 != -666, ]
fl <- T[T$na, ]
cat("flat fits (pROC vcov NA):", nrow(fl), " d_a pROC range", signif(range(fl$da.proc), 2), " d_a ROC-kit range", signif(range(fl$da.kit), 2), "\n")
near <- fl[fl$da.proc < 0.2, ]
rel <- function(kit, proc) signif(quantile(abs(kit - proc) / kit, c(0.5, 0.95, 1)), 2)
cat("  of these, d_a < 0.2 in pROC:", nrow(near), "; relative difference with the pseudo-inverse at the fit of pROC, median, 95%, max\n")
cat("    var(d_a):", rel(near$kit.v11, near$pseudo.v11), "\n    var(c):  ", rel(near$kit.v22, near$pseudo.v22), "\n")
print(signif(head(fl[order(fl$da.proc), c("da.proc", "da.kit", "c", "ratio", "kit.v11", "pseudo.v11", "pseudo.kit.v11", "full.v11", "kit.v22", "pseudo.v22", "pseudo.kit.v22")], 12), 3), row.names = FALSE)
cat("not flat: n", sum(!T$na), " smallest d_a", signif(min(T$da.proc[!T$na]), 3), " largest d_a among flat", signif(max(fl$da.proc), 3), "\n")
print(table(flat = T$na, "d_a < 0.2" = T$da.proc < 0.2))
s <- suppressWarnings(smooth(roc(aSAH$outcome, aSAH$s100b, quiet = TRUE), method = "proper"))
f <- s$proper
k <- f$categories$controls
l <- f$categories$cases
prof <- function(da, st) {
  nll <- function(p) {
    v <- tryCatch(ns$proper_binormal_loglik(p[-1], da, p[1], k, l), error = function(e) -Inf)
    if (is.finite(v)) -v else 1e10
  }
  o <- optim(st, nll, method = "BFGS", control = list(maxit = 5000, reltol = 1e-14))
  list(ll = -o$value, par = o$par)
}
st <- c(f$c, f$cutpoints)
cat("maximum", f$logLik, " d_a", f$da, " c", f$c, " AUC", ns$proper_binormal_auc(f$da, f$c), "\n")
for (da in c(1e-4, 0.01, 0.05, 0.1, 0.2, 0.3, 0.5, 0.7, 0.9, 1.1, 1.3)) {
  p <- prof(da, st)
  st <- p$par
  cat(sprintf("d_a %.4f  profile logLik %.5f  drop %.4f  c %.4f  AUC %.4f\n", da, p$ll, f$logLik - p$ll, p$par[1], ns$proper_binormal_auc(da, p$par[1])))
}
