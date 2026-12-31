# Paired rating data: the fit to every category (CORROC2) against the fit to
# truth-state runs (pROC), for the correlations and the test.
# Arguments: tag, n per class, mean of the cases of the second test,
# correlation, number of datasets, e.g. H0_n40 40 1.5 0.6 1000
source("tools/program_comparison/lib.R")
args <- commandArgs(TRUE)
tag <- args[1]
n <- as.integer(args[2])
mu2 <- as.numeric(args[3])
rho0 <- as.numeric(args[4])
N <- as.integer(args[5])
trace("binormal_paired_fit", exit = quote(assign("last_fit", returnValue(), envir = globalenv())), where = asNamespace("pROC"), print = FALSE)
set.seed(20270111)
cuts <- c(-1.5, -1, -0.5, 0.5, 1.5, 2, 2.5)
mu <- c(1.5, mu2)
res <- vector("list", N)
inp <- file.path(sw, paste0("ms_", tag, ".in"))
out <- file.path(sw, paste0("ms_", tag, ".out"))
for (i in seq_len(N)) {
  lat <- function(m) {
    z1 <- rnorm(n)
    z2 <- rho0 * z1 + sqrt(1 - rho0^2) * rnorm(n)
    cbind(m[1] + z1, m[2] + z2)
  }
  l <- rbind(lat(c(0, 0)), lat(mu))
  resp <- rep(0:1, c(n, n))
  x <- as.integer(factor(findInterval(l[, 1], cuts)))
  y <- as.integer(factor(findInterval(l[, 2], cuts)))
  writeLines(c("NO", "X", paste(max(x), max(x)), "Y", paste(max(y), max(y)), paste(x[resp == 0], y[resp == 0]), "*END", paste(x[resp == 1], y[resp == 1]), "*END", "AREA"), inp)
  suppressWarnings(system2("timeout", c("20", file.path(bin, "corroc2")), stdin = inp, stdout = out, stderr = out))
  o <- readLines(out, warn = FALSE)
  fin <- grep("FINAL ESTIMATES OF THE PARAMETERS", o)
  st <- grep("STATISTIC VALUE IS", o)
  f <- if (length(fin) && length(st)) {
    fin <- fin[length(fin)]
    rr <- num(gsub("R\\(NEGATIVE CASES\\)=|R\\(POSITIVE CASES\\)=", "", o[fin + 2]))
    ar <- num(gsub("AREA\\(X\\)=|AREA\\(Y\\)=", "", grep("AREA\\(X\\)=", o, value = TRUE)))
    sd2 <- num(gsub(".*AREA\\(X\\)=|STD DEV OF AREA\\(Y\\)=", "", grep("STD DEV OF AREA\\(X\\)", o, value = TRUE)))
    c(r.neg = rr[1], r.pos = rr[2], areax = ar[1], areay = ar[2], sdx = sd2[1], sdy = sd2[2], corr = num(sub(".*=", "", grep("CORRELATION OF AREA", o, value = TRUE)))[1], z = num(sub(".*IS", "", o[st]))[1])
  } else {
    NULL
  }
  p <- quiet_try({
    s1 <- smooth(roc(resp, ordered(x), levels = 0:1, direction = "<", quiet = TRUE))
    s2 <- smooth(roc(resp, ordered(y), levels = 0:1, direction = "<", quiet = TRUE))
    t <- roc.test(s1, s2, method = "ml", paired = TRUE)
    g <- last_fit
    c(
      r.neg = unname(g$rho[1]), r.pos = unname(g$rho[2]), areax = g$auc[1], areay = g$auc[2], sdx = sqrt(g$vcov[1, 1]), sdy = sqrt(g$vcov[2, 2]), corr = g$vcov[1, 2] / sqrt(g$vcov[1, 1] * g$vcov[2, 2]), z = unname(t$statistic),
      merged = (length(s1$binormal$cutpoints) + 1 < max(x)) || (length(s2$binormal$cutpoints) + 1 < max(y))
    )
  })
  res[[i]] <- list(corroc = f, proc = p)
}
saveRDS(res, file.path(sw, paste0("ms_", tag, ".rds")))
ok <- sapply(res, function(x) length(x$corroc) == 8 && !anyNA(x$corroc))
pe <- sapply(res, function(x) x$proc$error)
cat("\n#####", tag, ": n =", n, "per class, true AUCs", round(pnorm(mu / sqrt(2)), 4), ", true correlations", rho0, ",", N, "datasets, 8-point scale\n")
print(table("every category (CORROC2)" = ifelse(ok, "ok", "failed"), "runs (pROC)" = ifelse(pe, "error", "ok")))
both <- res[ok & !pe]
mg <- sapply(both, function(x) x$proc$value[["merged"]] == 1)
cat("fitted by both:", length(both), ", with merged categories:", sum(mg), "\n")
C <- t(sapply(both[mg], function(x) x$corroc))
P <- t(sapply(both[mg], function(x) x$proc$value[1:8]))
truth <- diff(rev(pnorm(mu / sqrt(2))))
summ <- function(M) {
  d <- M[, "areax"] - M[, "areay"]
  se <- sqrt(M[, "sdx"]^2 + M[, "sdy"]^2 - 2 * M[, "corr"] * M[, "sdx"] * M[, "sdy"])
  c(
    rmse.r.neg = sqrt(mean((M[, "r.neg"] - rho0)^2)), bias.r.neg = mean(M[, "r.neg"]) - rho0, rmse.r.pos = sqrt(mean((M[, "r.pos"] - rho0)^2)), bias.r.pos = mean(M[, "r.pos"]) - rho0,
    bias.diff = mean(d) - truth, sd.diff = sd(d), mean.se.diff = mean(se), reject.5pct = mean(abs(M[, "z"]) > qnorm(0.975))
  )
}
print(round(rbind("every category (CORROC2)" = summ(C), "runs (pROC)" = summ(P)), 4))
cat("Z: correlation between the two", round(cor(C[, "z"], P[, "z"]), 4), "; max abs difference", round(max(abs(C[, "z"] - P[, "z"])), 3), "; decisions at 5% that differ:", sum((abs(C[, "z"]) > qnorm(0.975)) != (abs(P[, "z"]) > qnorm(0.975))), "\n")
