# CORROC2 (two paired curves, rating data) against the paired
# roc.test(method = "ml")
source("tools/program_comparison/lib.R")
trace("binormal_paired_fit", exit = quote(assign("last_fit", returnValue(), envir = globalenv())), where = asNamespace("pROC"), print = FALSE)
set.seed(20261231)
N <- 400
res <- vector("list", N)
for (i in seq_len(N)) {
  nn <- sample(c(20, 40, 80, 200), 1)
  np <- sample(c(20, 40, 80, 200), 1)
  K <- sample(3:8, 2, replace = TRUE)
  mu <- runif(2, 0.3, 2.5)
  sd <- exp(runif(2, log(0.6), log(2)))
  rho <- runif(2, -0.3, 0.9)
  lat <- function(n, r, m, s) {
    z1 <- rnorm(n)
    z2 <- r * z1 + sqrt(1 - r^2) * rnorm(n)
    cbind(m[1] + s[1] * z1, m[2] + s[2] * z2)
  }
  ln <- lat(nn, rho[1], c(0, 0), c(1, 1))
  lp <- lat(np, rho[2], mu, sd)
  cat2 <- function(j) {
    cuts <- sort(runif(K[j] - 1, -1.2, mu[j] + 1.2 * sd[j]))
    v <- findInterval(c(ln[, j], lp[, j]), cuts) + 1
    as.integer(factor(v))
  }
  x <- cat2(1)
  y <- cat2(2)
  resp <- rep(0:1, c(nn, np))
  if (max(x) < 3 || max(y) < 3) {
    res[[i]] <- list(skip = TRUE)
    next
  }
  inp <- file.path(sw, "corroc.in")
  out <- file.path(sw, "corroc.out")
  writeLines(c("NO", "X", paste(max(x), max(x)), "Y", paste(max(y), max(y)), paste(x[resp == 0], y[resp == 0]), "*END", paste(x[resp == 1], y[resp == 1]), "*END", "AREA"), inp)
  system2(file.path(bin, "corroc2"), stdin = inp, stdout = out, stderr = out)
  o <- readLines(out, warn = FALSE)
  fin <- grep("FINAL ESTIMATES OF THE PARAMETERS", o)
  st <- grep("STATISTIC VALUE IS", o)
  f <- if (length(fin) && length(st)) {
    fin <- fin[length(fin)]
    ab <- num(gsub("AX=|BX=|AY=|BY=", "", o[fin + 1]))
    rr <- num(gsub("R\\(NEGATIVE CASES\\)=|R\\(POSITIVE CASES\\)=", "", o[fin + 2]))
    ll <- num(sub(".*=", "", grep("LOGL =", o[fin:length(o)], value = TRUE)[1]))
    ar <- num(gsub("AREA\\(X\\)=|AREA\\(Y\\)=", "", grep("AREA\\(X\\)=", o, value = TRUE)))
    sd2 <- num(gsub(".*AREA\\(X\\)=|STD DEV OF AREA\\(Y\\)=", "", grep("STD DEV OF AREA\\(X\\)", o, value = TRUE)))
    c(ax = ab[1], bx = ab[2], ay = ab[3], by = ab[4], r.neg = rr[1], r.pos = rr[2], logl = ll, areax = ar[1], areay = ar[2], sdx = sd2[1], sdy = sd2[2], corr = num(sub(".*=", "", grep("CORRELATION OF AREA", o, value = TRUE))), z = num(sub(".*IS", "", o[st])), p = num(sub("AND ONE.*", "", o[st + 1])))
  } else {
    NULL
  }
  r1 <- roc(resp, ordered(x), levels = 0:1, direction = "<", quiet = TRUE)
  r2 <- roc(resp, ordered(y), levels = 0:1, direction = "<", quiet = TRUE)
  p <- quiet_try({
    s1 <- smooth(r1)
    s2 <- smooth(r2)
    t <- roc.test(s1, s2, method = "ml", paired = TRUE)
    g <- last_fit
    c(
      ax = g$a[1], bx = g$b[1], ay = g$a[2], by = g$b[2], r.neg = unname(g$rho[1]), r.pos = unname(g$rho[2]), logl = g$logLik, areax = g$auc[1], areay = g$auc[2], sdx = sqrt(g$vcov[1, 1]), sdy = sqrt(g$vcov[2, 2]), corr = g$vcov[1, 2] / sqrt(g$vcov[1, 1] * g$vcov[2, 2]), z = unname(t$statistic), p = t$p.value,
      merged = (length(s1$binormal$cutpoints) + 1 < max(x)) || (length(s2$binormal$cutpoints) + 1 < max(y))
    )
  })
  res[[i]] <- list(x = x, y = y, resp = resp, corroc = f, msg = if (is.null(f)) paste(tail(trimws(o[nzchar(trimws(o))]), 2), collapse = " | "), proc = p)
}
saveRDS(res, file.path(sw, "corroc.rds"))
res <- Filter(function(x) is.null(x$skip), res)
ok <- sapply(res, function(x) !is.null(x$corroc))
pe <- sapply(res, function(x) x$proc$error)
pw <- sapply(res, function(x) length(setdiff(x$proc$warnings, character(0))) > 0)
cat("datasets", length(res), "\n")
print(table(CORROC2 = ifelse(ok, "ok", "failed"), pROC = ifelse(pe, "error", ifelse(pw, "warning", "ok"))))
both <- res[ok & !pe]
print(table(sapply(both, function(x) length(x$corroc))))
bad <- both[sapply(both, function(x) length(x$corroc)) != 14]
if (length(bad)) print(bad[[1]]$corroc)
both <- both[sapply(both, function(x) length(x$corroc)) == 14]
mg <- sapply(both, function(x) x$proc$value[["merged"]] == 1)
D <- t(sapply(both, function(x) abs(x$corroc - x$proc$value[names(x$corroc)])))
for (m in c(FALSE, TRUE)) {
  cat("\n", if (m) "merged categories" else "no merged categories", "(n =", sum(mg == m), "): max, then 95% quantile of abs difference\n")
  print(signif(rbind(apply(D[mg == m, , drop = FALSE], 2, max, na.rm = TRUE), apply(D[mg == m, , drop = FALSE], 2, quantile, 0.95, na.rm = TRUE)), 3))
}
cat("\nCORROC2 failures:\n")
print(table(substr(sapply(res[!ok], function(x) x$msg), 1, 100), ifelse(pe[!ok], "pROC error", "pROC ok")))
cat("\npROC errors:\n")
print(table(substr(sapply(res[pe], function(x) x$proc$value), 1, 100), ifelse(ok[pe], "CORROC2 ok", "CORROC2 failed")))
cat("\npROC warnings:\n")
print(table(substr(unlist(lapply(res[!pe], function(x) unique(x$proc$warnings))), 1, 110)))
# the datasets that one of the two programs does not fit
k <- 0
for (x in res[ok & pe]) {
  k <- k + 1
  saveRDS(x, file.path(sw, sprintf("corroc_noconv_%d.rds", k)))
  cat("\n--- pROC:", x$proc$value, "\n")
  cat("X by truth:\n")
  print(table(truth = x$resp, x = x$x))
  cat("Y by truth:\n")
  print(table(truth = x$resp, y = x$y))
  print(signif(x$corroc, 5))
  s1 <- smooth(roc(x$resp, ordered(x$x), levels = 0:1, direction = "<", quiet = TRUE))
  s2 <- smooth(roc(x$resp, ordered(x$y), levels = 0:1, direction = "<", quiet = TRUE))
  cat("single fits: ", round(c(coef(s1), coef(s2)), 4), " runs", length(s1$binormal$cutpoints) + 1, length(s2$binormal$cutpoints) + 1, " levels", max(x$x), max(x$y), "\n")
  cat("cor controls/cases:", round(c(cor(x$x[x$resp == 0], x$y[x$resp == 0]), cor(x$x[x$resp == 1], x$y[x$resp == 1])), 3), "\n")
}
cat("\n=== CORROC2 failed, pROC ok\n")
for (x in res[!ok & !pe]) {
  cat(substr(x$msg, 1, 100), "\n")
  print(signif(x$proc$value[c("ax", "bx", "ay", "by", "r.neg", "r.pos", "areax", "areay", "z", "p", "merged")], 4))
}
