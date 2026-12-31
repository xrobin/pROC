# INDROC (two independent curves, rating data) against the unpaired
# roc.test(method = "ml") and roc.test(method = "metz.kronman")
source("tools/program_comparison/lib.R")
set.seed(20270103)
N <- 300
res <- vector("list", N)
gen <- function() {
  repeat {
    d <- drop_empty(sim_rating(sample(c(15, 30, 60, 150), 1), sample(c(15, 30, 60, 150), 1), sample(3:11, 1), runif(1, 0.3, 2.5), exp(runif(1, log(0.6), log(2)))))
    if (length(d$neg) >= 3) {
      return(d)
    }
  }
}
for (i in seq_len(N)) {
  d1 <- gen()
  d2 <- gen()
  f <- list()
  for (test in c("AREA", "BIVARIATE")) {
    inp <- file.path(sw, "indroc.in")
    out <- file.path(sw, "indroc.out")
    writeLines(c(rocfit_block("X", d1), rocfit_block("Y", d2), test), inp)
    system2("timeout", c("10", file.path(bin, "indroc")), stdin = inp, stdout = out, stderr = out)
    o <- readLines(out, warn = FALSE)
    st <- grep("STATISTIC.*VALUE IS", o)
    f[[test]] <- if (length(st)) c(stat = num(sub(".*IS", "", o[st]))[1], p = num(sub("AND ONE.*", "", sub(".*P-LEVEL OF", "", o[st + 1])))[1]) else paste(tail(trimws(o[nzchar(trimws(o))]), 1), collapse = "")
  }
  p <- quiet_try({
    s1 <- smooth(from_counts(d1$neg, d1$pos))
    s2 <- smooth(from_counts(d2$neg, d2$pos))
    t1 <- roc.test(s1, s2, method = "ml", paired = FALSE)
    t2 <- roc.test(s1, s2, method = "metz.kronman", paired = FALSE)
    c(z = unname(t1$statistic), pz = t1$p.value, chi = unname(t2$statistic), pchi = t2$p.value, merged = (length(s1$binormal$cutpoints) + 1 < length(d1$neg)) || (length(s2$binormal$cutpoints) + 1 < length(d2$neg)))
  })
  res[[i]] <- list(d1 = d1, d2 = d2, indroc = f, proc = p)
}
saveRDS(res, file.path(sw, "indroc.rds"))
ok <- sapply(res, function(x) is.numeric(x$indroc$AREA) && is.numeric(x$indroc$BIVARIATE))
pe <- sapply(res, function(x) x$proc$error)
print(table(INDROC = ifelse(ok, "ok", "failed"), pROC = ifelse(pe, "error", "ok")))
# INDROC prints a one-tailed p-value
both <- res[ok & !pe]
mg <- sapply(both, function(x) x$proc$value[["merged"]] == 1)
D <- t(sapply(both, function(x) abs(c(x$indroc$AREA[1], 2 * x$indroc$AREA[2], x$indroc$BIVARIATE) - x$proc$value[1:4])))
colnames(D) <- c("Z", "p(Z)", "chi2", "p(chi2)")
for (m in c(FALSE, TRUE)) {
  cat(if (m) "merged categories" else "no merged categories", "(n =", sum(mg == m), "): max, then 95% quantile of abs difference\n")
  print(signif(rbind(apply(D[mg == m, , drop = FALSE], 2, max, na.rm = TRUE), apply(D[mg == m, , drop = FALSE], 2, quantile, 0.95, na.rm = TRUE)), 3))
}
i <- which(!mg)[order(-D[!mg, "Z"])[1:2]]
for (j in i) {
  x <- both[[j]]
  cat("\nX neg", x$d1$neg, "pos", x$d1$pos, "| Y neg", x$d2$neg, "pos", x$d2$pos, "\n")
  print(signif(rbind(INDROC = c(x$indroc$AREA[1], 2 * x$indroc$AREA[2], x$indroc$BIVARIATE), pROC = x$proc$value[1:4]), 6))
  for (d in list(x$d1, x$d2)) {
    inp <- file.path(sw, "r.in")
    out <- file.path(sw, "r.out")
    writeLines(rocfit_block("S", d), inp)
    system2(file.path(bin, "rocfit"), stdin = inp, stdout = out, stderr = out)
    f <- parse_rocfit(readLines(out))
    p <- proc_fit(from_counts(d$neg, d$pos))$value
    print(signif(rbind(ROCFIT = f$v, pROC = p[names(f$v)]), 6))
  }
}
cat("\npROC errors:\n")
print(table(substr(sapply(res[pe], function(x) x$proc$value), 1, 100), ifelse(ok[pe], "INDROC ok", "INDROC failed")))
cat("INDROC failed, pROC ok:", sum(!ok & !pe), "\n")
print(table(substr(unlist(lapply(res[!ok & !pe], function(x) unlist(Filter(is.character, x$indroc)))), 1, 100)))
