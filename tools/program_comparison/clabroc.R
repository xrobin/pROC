# CLABROC (two paired curves, continuous data) against the paired
# roc.test(method = "ml"), on the categories of CLABROC and on the raw values
source("tools/program_comparison/lib.R")
trace("binormal_paired_fit", exit = quote(assign("last_fit", returnValue(), envir = globalenv())), where = asNamespace("pROC"), print = FALSE)
set.seed(20270101)
N <- 300
res <- vector("list", N)
for (i in seq_len(N)) {
  nn <- sample(c(20, 40, 80, 200), 1)
  np <- sample(c(20, 40, 80, 200), 1)
  mu <- runif(2, 0.3, 2.5)
  sd <- exp(runif(2, log(0.6), log(2)))
  rho <- runif(2, -0.3, 0.9)
  dg <- sample(c(4, 1), 1, prob = c(3, 1))
  lat <- function(n, r, m, s) {
    z1 <- rnorm(n)
    z2 <- r * z1 + sqrt(1 - r^2) * rnorm(n)
    round(cbind(m[1] + s[1] * z1, m[2] + s[2] * z2), dg)
  }
  d <- rbind(lat(nn, rho[1], c(0, 0), c(1, 1)), lat(np, rho[2], mu, sd))
  resp <- rep(0:1, c(nn, np))
  f4 <- function(v) formatC(v, format = "f", digits = 4)
  inp <- file.path(sw, "clabroc.in")
  out <- file.path(sw, "clabroc.out")
  writeLines(c("NO", "X", "LARGE", "Y", "LARGE", paste(f4(d[resp == 0, 1]), f4(d[resp == 0, 2])), "*", paste(f4(d[resp == 1, 1]), f4(d[resp == 1, 2])), "*", "AREA"), inp)
  code <- suppressWarnings(system2("timeout", c("20", file.path(bin, "clabroc")), stdin = inp, stdout = out, stderr = out))
  o <- readLines(out, warn = FALSE)
  st <- grep("STATISTIC VALUE IS", o)
  f <- NULL
  p <- NULL
  binok <- NA
  if (length(st)) {
    g <- function(pat, k = 1) num(sub(".*=", "", grep(pat, o, value = TRUE)[k]))[1]
    ar <- num(gsub("AREA\\(X\\)=|AREA\\(Y\\)=", "", grep("AREA\\(X\\)=", o, value = TRUE)))
    sd2 <- num(gsub("S.D.\\(AREAX\\)=|S.D.\\(AREAY\\)=", "", grep("S.D.\\(AREAX\\)", o, value = TRUE)))
    f <- c(ax = g(" A = ", 1), bx = g(" B = ", 1), ay = g(" A = ", 2), by = g(" B = ", 2), r.neg = g("FOR ACTUALLY NEGATIVE CASES = ", 1), r.pos = g("FOR ACTUALLY POSITIVE CASES = ", 1), areax = ar[1], areay = ar[2], sdx = sd2[1], sdy = sd2[2], corr = g("CORRELATION OF AREA"), z = num(sub(".*IS", "", o[st]))[1], p = num(sub("AND ONE.*", "", o[st + 1]))[1])
    crit <- function(from, to) {
      l <- o[from:to]
      l <- l[grepl("^ +-?[0-9.]+ +\\( *[0-9.]+, *[0-9.]+\\)", l)]
      sapply(l, function(z) num(z)[1], USE.NAMES = FALSE)
    }
    ix <- tail(grep("FOR CONDITION X:", o), 1)
    iy <- tail(grep("FOR CONDITION Y:", o), 1)
    ie <- tail(grep("STATISTICAL SIGNIFICANCE OF THE DIFFERENCE", o), 1)
    bx <- findInterval(d[, 1], sort(crit(ix, iy)))
    by <- findInterval(d[, 2], sort(crit(iy, ie)))
    # CLABROC's own operating points, to check that the binning is the same
    ops <- function(first) {
      i0 <- grep("OPERATING POINTS CORRESPONDING", o)[first]
      i1 <- if (first == 1) grep("OPERATING POINTS CORRESPONDING", o)[2] else grep("PROCEDURE|FINAL ESTIMATES", o)[1]
      l <- o[i0:(i1 - 1)]
      list(fpf = num(paste(sub("FPF:", "", grep("FPF:", l, value = TRUE)), collapse = " ")), tpf = num(paste(sub("TPF:", "", grep("TPF:", l, value = TRUE)), collapse = " ")))
    }
    mine <- function(b) {
      lv <- sort(unique(b), decreasing = TRUE)
      list(fpf = c(0, sapply(lv, function(v) mean(b[resp == 0] >= v))), tpf = c(0, sapply(lv, function(v) mean(b[resp == 1] >= v))))
    }
    same <- function(a, b) length(a$fpf) == length(b$fpf) && max(abs(a$fpf - b$fpf), abs(a$tpf - b$tpf)) < 1e-4
    binok <- same(ops(1), mine(bx)) && same(ops(2), mine(by))
    p <- quiet_try({
      s1 <- smooth(roc(resp, ordered(bx), levels = 0:1, direction = "<", quiet = TRUE))
      s2 <- smooth(roc(resp, ordered(by), levels = 0:1, direction = "<", quiet = TRUE))
      t <- roc.test(s1, s2, method = "ml", paired = TRUE)
      g2 <- last_fit
      c(
        ax = g2$a[1], bx = g2$b[1], ay = g2$a[2], by = g2$b[2], r.neg = unname(g2$rho[1]), r.pos = unname(g2$rho[2]), areax = g2$auc[1], areay = g2$auc[2], sdx = sqrt(g2$vcov[1, 1]), sdy = sqrt(g2$vcov[2, 2]), corr = g2$vcov[1, 2] / sqrt(g2$vcov[1, 1] * g2$vcov[2, 2]), z = unname(t$statistic), p = t$p.value,
        merged = (length(s1$binormal$cutpoints) + 1 < length(unique(bx))) || (length(s2$binormal$cutpoints) + 1 < length(unique(by)))
      )
    })
  }
  # pROC on the raw values, as a user would call it
  raw <- quiet_try({
    s1 <- smooth(roc(resp, d[, 1], levels = 0:1, direction = "<", quiet = TRUE))
    s2 <- smooth(roc(resp, d[, 2], levels = 0:1, direction = "<", quiet = TRUE))
    t <- roc.test(s1, s2, method = "ml", paired = TRUE)
    c(areax = last_fit$auc[1], areay = last_fit$auc[2], z = unname(t$statistic), p = t$p.value)
  })
  res[[i]] <- list(d = d, resp = resp, clabroc = f, msg = if (is.null(f)) paste(c(if (code == 124) "TIMEOUT", tail(trimws(o[nzchar(trimws(o))]), 2)), collapse = " | "), binok = binok, proc = p, raw = raw)
}
saveRDS(res, file.path(sw, "clabroc.rds"))
ok <- sapply(res, function(x) !is.null(x$clabroc))
pe <- sapply(res, function(x) is.null(x$proc) || x$proc$error)
re <- sapply(res, function(x) x$raw$error)
print(table(CLABROC = ifelse(ok, "ok", "failed"), "pROC on raw values" = ifelse(re, "error", "ok")))
cat("binning reproduced:", sum(sapply(res[ok], function(x) isTRUE(x$binok))), "of", sum(ok), "\n")
both <- res[ok & !pe & sapply(res, function(x) isTRUE(x$binok))]
mg <- sapply(both, function(x) x$proc$value[["merged"]] == 1)
D <- t(sapply(both, function(x) abs(x$clabroc - x$proc$value[names(x$clabroc)])))
for (m in c(FALSE, TRUE)) {
  if (any(mg == m)) {
    cat("\npROC on CLABROC's categories,", if (m) "merged" else "none merged", "(n =", sum(mg == m), "): max, then 95% quantile of abs difference\n")
    print(signif(rbind(apply(D[mg == m, , drop = FALSE], 2, max, na.rm = TRUE), apply(D[mg == m, , drop = FALSE], 2, quantile, 0.95, na.rm = TRUE)), 3))
  }
}
br <- res[ok & !re]
R <- t(sapply(br, function(x) abs(x$clabroc[c("areax", "areay", "z", "p")] - x$raw$value)))
cat("\npROC on the raw values vs CLABROC (n =", length(br), "): quantiles 50%, 95%, max of abs difference\n")
print(signif(apply(R, 2, quantile, c(0.5, 0.95, 1), na.rm = TRUE), 3))
cat("\nCLABROC failures:\n")
print(table(substr(sapply(res[!ok], function(x) x$msg), 1, 110), ifelse(re[!ok], "pROC raw error", "pROC raw ok")))
cat("\npROC errors on raw values:\n")
print(table(substr(sapply(res[re], function(x) x$raw$value), 1, 100), ifelse(ok[re], "CLABROC ok", "CLABROC failed")))
cat("\npROC errors on CLABROC's categories:\n")
print(table(substr(unlist(lapply(res[ok], function(x) if (!is.null(x$proc) && x$proc$error) x$proc$value)), 1, 100)))
cat("\npROC warnings on raw values:\n")
print(table(substr(unlist(lapply(res[!re], function(x) unique(x$raw$warnings))), 1, 110)))
# by size of the smaller class, and decisions at 5%
mn <- sapply(res, function(x) min(table(x$resp)))
dz <- sapply(res, function(x) abs(x$clabroc[["z"]] - x$raw$value[["z"]]))
dp <- sapply(res, function(x) abs(x$clabroc[["p"]] - x$raw$value[["p"]]))
da <- sapply(res, function(x) max(abs(x$clabroc[c("areax", "areay")] - x$raw$value[c("areax", "areay")])))
ncat <- sapply(res, function(x) NA)
print(aggregate(cbind(dAUC = da, dZ = dz, dp = dp) ~ smaller.class, data.frame(smaller.class = mn, da, dz, dp), function(v) round(c(median = median(v), q95 = unname(quantile(v, 0.95)), max = max(v)), 3)))
# decisions at 5%
pc <- sapply(res, function(x) x$clabroc[["p"]])
pp <- sapply(res, function(x) x$raw$value[["p"]])
print(table(CLABROC = pc < 0.05, pROC = pp < 0.05))
