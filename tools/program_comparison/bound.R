# Small, highly correlated paired rating data: the paired fit at the bound
# of a correlation, against CORROC2
source("tools/program_comparison/lib.R")
trace("binormal_paired_fit", exit = quote(assign("last_fit", returnValue(), envir = globalenv())), where = asNamespace("pROC"), print = FALSE)
set.seed(20270112)
N <- 600
out <- character(N)
zc <- zp <- rep(NA_real_, N)
cuts <- c(0, 1, 2)
for (i in seq_len(N)) {
  n <- sample(c(12, 20, 30), 1)
  r <- sample(c(0.9, 0.97, -0.9), 1)
  lat <- function(m) {
    z1 <- rnorm(n)
    z2 <- r * z1 + sqrt(1 - r^2) * rnorm(n)
    cbind(m + z1, sign(r) * m + z2)
  }
  l <- rbind(lat(0), lat(1.3))
  resp <- rep(0:1, c(n, n))
  x <- as.integer(factor(findInterval(l[, 1], cuts)))
  y <- as.integer(factor(findInterval(l[, 2], if (r < 0) c(-2, -1, 0) else cuts)))
  if (max(x) < 3 || max(y) < 3) {
    out[i] <- "skipped"
    next
  }
  p <- quiet_try({
    s1 <- smooth(roc(resp, ordered(x), levels = 0:1, direction = "<", quiet = TRUE))
    s2 <- smooth(roc(resp, ordered(y), levels = 0:1, direction = "<", quiet = TRUE))
    roc.test(s1, s2, method = "ml", paired = TRUE)
  })
  if (p$error && !grepl("smoothable", p$value)) saveRDS(list(x = x, y = y, resp = resp, msg = p$value), file.path(sw, sprintf("bound_err_%03d.rds", i)))
  out[i] <- if (p$error) substr(p$value, 1, 60) else if (any(grepl("at its limit", p$warnings))) paste("limit:", sub(".*correlation of ", "", grep("at its limit", p$warnings, value = TRUE)[1])) else "fitted"
  if (!p$error) {
    zp[i] <- p$value$statistic
    if (r > 0) {
      inp <- file.path(sw, "bs.in")
      writeLines(c("NO", "X", paste(max(x), max(x)), "Y", paste(max(y), max(y)), paste(x[resp == 0], y[resp == 0]), "*END", paste(x[resp == 1], y[resp == 1]), "*END", "AREA"), inp)
      o <- suppressWarnings(system2("timeout", c("20", file.path(bin, "corroc2")), stdin = inp, stdout = TRUE, stderr = TRUE))
      st <- grep("STATISTIC VALUE IS", o)
      if (length(st)) zc[i] <- num(sub(".*IS", "", o[st]))[1]
      if (length(st) && abs(zc[i] - zp[i]) > 0.1 && grepl("at its limit", paste(p$warnings, collapse = ""))) {
        g <- last_fit
        fin <- grep("FINAL ESTIMATES OF THE PARAMETERS", o)
        fin <- fin[length(fin)]
        cat("\n### dataset", i, "n", n, "\n")
        print(table(x[resp == 0], y[resp == 0]))
        print(table(x[resp == 1], y[resp == 1]))
        cat("pROC: a b", round(c(g$a, g$b), 4), "rho", g$rho, "AUC", round(g$auc, 4), "Z", zp[i], "logLik", g$logLik, "runs", length(s1$binormal$cutpoints) + 1, length(s2$binormal$cutpoints) + 1, "\n")
        writeLines(o[fin + 0:2])
        writeLines(grep("LOGL =|AREA\\(X\\)=|STATISTIC VALUE", o, value = TRUE))
      }
    }
  }
}
print(table(out))
lim <- grepl("^limit", out)
s1 <- !is.na(zc)
cat("at the limit, CORROC2 also answers:", sum(lim & s1), "; max abs difference of Z:", signif(max(abs(zc - zp)[lim & s1]), 3), "; 95% quantile:", signif(quantile(abs(zc - zp)[lim & s1], 0.95), 3), "\n")
cat("not at the limit, CORROC2 answers:", sum(!lim & s1), "; max abs difference of Z:", signif(max(abs(zc - zp)[!lim & s1]), 3), "\n")
cat("non-finite Z in pROC:", sum(!is.finite(zp) & out != "skipped" & !grepl("smoothable|converge", out)), "\n")
