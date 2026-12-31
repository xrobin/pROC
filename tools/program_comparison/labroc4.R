# LABROC4 (one curve, continuous data) against smooth(method = "binormal")
source("tools/program_comparison/lib.R")
wr <- function(x) {
  x <- formatC(x, format = "f", digits = 4)
  c(tapply(x, (seq_along(x) - 1) %/% 5, paste, collapse = " "), "*")
}
set.seed(20261230)
N <- 500
res <- vector("list", N)
for (i in seq_len(N)) {
  nn <- sample(c(8, 15, 30, 60, 150, 320), 1, prob = c(1, 1, 1, 1, 1, 0.3))
  np <- sample(c(8, 15, 30, 60, 150, 320), 1, prob = c(1, 1, 1, 1, 1, 0.3))
  mu <- runif(1, 0, 3)
  sd <- exp(runif(1, log(0.5), log(2.5)))
  dg <- sample(c(4, 1, 0), 1)
  small <- runif(1) < 0.3
  neg <- round(rnorm(nn), dg)
  pos <- round(rnorm(np, mu, sd), dg)
  if (runif(1) < 0.2) {
    neg <- round(exp(neg), 4)
    pos <- round(exp(pos), 4)
  }
  if (small) {
    neg <- -neg
    pos <- -pos
  }
  inp <- file.path(sw, "labroc.in")
  out <- file.path(sw, "labroc.out")
  writeLines(c("SIM", if (small) "SMALL" else "LARGE", wr(neg), wr(pos)), inp)
  code <- suppressWarnings(system2("timeout", c("10", file.path(bin, "labroc4")), stdin = inp, stdout = out, stderr = out))
  o <- readLines(out, warn = FALSE)
  if (code == 124) {
    file.copy(inp, file.path(sw, sprintf("labroc_hang_%03d.in", i)))
    o <- c(o, "TIMEOUT (10 s)")
  }
  g <- function(pat) {
    l <- grep(pat, o, value = TRUE)
    if (length(l)) num(sub(".*=", "", l[1]))[1] else NA
  }
  fin <- grep("FINAL ESTIMATES OF THE BINORMAL", o)
  f <- if (length(fin)) {
    ab <- num(gsub("A =|B =", "", o[fin[1] + 1]))
    c(a = ab[1], b = ab[2], sa = g("STD. ERROR \\(A\\)"), sb = g("STD. ERROR \\(B\\)"), corr = g("CORR\\(A,B\\)"), auc = g("A-SUB-Z\\) ="), se = g("ERROR OF A-SUB-Z"), trap = g("WILCOXON\\) AREA"), se.trap = g("ERROR OF TRAPEZOIDAL"))
  } else {
    NULL
  }
  r <- roc(controls = neg, cases = pos, direction = if (small) ">" else "<", quiet = TRUE)
  p <- quiet_try({
    s <- smooth(r)
    v <- vcov(s)
    c(a = unname(coef(s)[1]), b = unname(coef(s)[2]), sa = sqrt(v[1, 1]), sb = sqrt(v[2, 2]), corr = v[1, 2] / sqrt(v[1, 1] * v[2, 2]), auc = as.numeric(auc(s)), se = sqrt(var(s)), trap = as.numeric(auc(r)), se.trap = sqrt(var(r, method = "hanley.mcneil.exp")), runs = length(s$binormal$cutpoints) + 1)
  })
  res[[i]] <- list(n = c(nn, np), labroc = f, msg = if (is.null(f)) paste(tail(trimws(o[nzchar(trimws(o))]), 2), collapse = " | "), labroc5 = any(grepl("LARGE AMOUNT OF INPUT DATA", o)), proc = p)
}
saveRDS(res, file.path(sw, "labroc.rds"))
ok <- sapply(res, function(x) !is.null(x$labroc))
pe <- sapply(res, function(x) x$proc$error)
l5 <- sapply(res, function(x) x$labroc5)
print(table(LABROC4 = ifelse(ok, ifelse(l5, "ok (LABROC5)", "ok"), "failed"), pROC = ifelse(pe, "error", "ok")))
both <- res[ok & !pe & !l5]
D <- t(sapply(both, function(x) abs(x$labroc - x$proc$value[names(x$labroc)])))
cat("\nmax abs difference (n =", length(both), "):\n")
print(signif(apply(D, 2, max, na.rm = TRUE), 3))
cat("99% quantile:\n")
print(signif(apply(D, 2, quantile, 0.99, na.rm = TRUE), 3))
cat("datasets with a, b, auc or se differing by more than 1.5e-4:", sum(apply(D[, c("a", "b", "auc", "se")] > 1.5e-4, 1, any)), "\n")
b5 <- res[ok & !pe & l5]
if (length(b5)) {
  D5 <- t(sapply(b5, function(x) abs(x$labroc - x$proc$value[names(x$labroc)])))
  cat("\nmore than 400 runs, LABROC5 categories (n =", length(b5), "), max abs difference:\n")
  print(signif(apply(D5, 2, max, na.rm = TRUE), 3))
}
cat("\nLABROC4 failures:\n")
print(table(substr(sapply(res[!ok], function(x) x$msg), 1, 130), ifelse(pe[!ok], "pROC error", "pROC ok")))
cat("\npROC errors:\n")
print(table(substr(sapply(res[pe], function(x) x$proc$value), 1, 100), ifelse(ok[pe], "LABROC4 ok", "LABROC4 failed")))
cat("\npROC warnings:\n")
print(table(substr(unlist(lapply(res[!pe], function(x) unique(x$proc$warnings))), 1, 110)))
# largest differences
res <- readRDS(file.path(sw, "labroc.rds"))
ok <- sapply(res, function(x) !is.null(x$labroc))
pe <- sapply(res, function(x) x$proc$error)
both <- res[ok & !pe]
D <- sapply(both, function(x) max(abs(x$labroc[c("a", "b")] - x$proc$value[c("a", "b")])))
cat("sizes of the 27 largest:\n")
print(table(sapply(both[order(-D)[1:27]], function(x) paste(sort(x$n), collapse = "/"))))
cat("\nlargest:\n")
for (i in order(-D)[1:3]) {
  x <- both[[i]]
  cat("n", x$n, "\n")
  print(signif(rbind(LABROC4 = x$labroc, pROC = x$proc$value[names(x$labroc)]), 6))
}
# more than 400 truth-state runs: LABROC5 categories
set.seed(20270110)
wr <- function(v) c(formatC(v, format = "f", digits = 4), "*")
R <- NULL
for (i in 1:12) {
  nn <- sample(c(500, 800), 1)
  np <- sample(c(500, 800), 1)
  neg <- round(rnorm(nn), 4)
  pos <- round(rnorm(np, runif(1, 0.3, 2), exp(runif(1, log(0.6), log(2)))), 4)
  inp <- file.path(sw, "labroc5.in")
  writeLines(c("SIM", "LARGE", wr(neg), wr(pos)), inp)
  o <- suppressWarnings(system2("timeout", c("60", file.path(bin, "labroc4")), stdin = inp, stdout = TRUE, stderr = TRUE))
  g <- function(pat) {
    l <- grep(pat, o, value = TRUE)
    if (length(l)) num(sub(".*=", "", l[1]))[1] else NA
  }
  fin <- grep("FINAL ESTIMATES OF THE BINORMAL", o)
  if (!length(fin)) {
    cat("LABROC failed:", tail(o, 2), "\n")
    next
  }
  ab <- num(gsub("A =|B =", "", o[fin[1] + 1]))
  r <- roc(controls = neg, cases = pos, direction = "<", quiet = TRUE)
  s <- smooth(r)
  R <- rbind(R, data.frame(n = paste(nn, np, sep = "/"), runs = length(s$binormal$cutpoints) + 1, labroc5 = any(grepl("LABROC5", o)), a.lab = ab[1], a.proc = coef(s)[[1]], b.lab = ab[2], b.proc = coef(s)[[2]], auc.lab = g("A-SUB-Z\\) ="), auc.proc = as.numeric(auc(s)), se.lab = g("ERROR OF A-SUB-Z"), se.proc = sqrt(var(s))))
}
print(R, digits = 4, row.names = FALSE)
cat("max abs difference: a", signif(max(abs(R$a.lab - R$a.proc)), 2), " b", signif(max(abs(R$b.lab - R$b.proc)), 2), " AUC", signif(max(abs(R$auc.lab - R$auc.proc)), 2), " SE", signif(max(abs(R$se.lab - R$se.proc)), 2), "\n")
