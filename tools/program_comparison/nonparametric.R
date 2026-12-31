# Nonparametric programs against the DeLong and unbiased variances of pROC:
# delong.for, the nonparametric functions of the ROC-kit library,
# multivariateRoc.s and the published output of OBUMRM
source("tools/program_comparison/lib.R")
## 1. delong.for: up to 12 modalities, integer categories, up to 300 per class
set.seed(20270104)
md <- 0
ma <- 0
n1 <- 0
for (i in 1:150) {
  M <- sample(2:6, 1)
  K <- sample(2:10, 1)
  nn <- sample(5:300, 1)
  np <- sample(5:300, 1)
  resp <- rep(0:1, c(nn, np))
  base <- rnorm(nn + np)
  x <- sapply(1:M, function(j) {
    z <- runif(1, 0, 0.9) * base + rnorm(nn + np) + resp * runif(1, -0.5, 2)
    as.integer(cut(z, c(-Inf, sort(runif(K - 1, -1, 2)), Inf)))
  })
  d <- file.path(sw, "delong")
  unlink(d, recursive = TRUE)
  dir.create(d)
  writeLines(c("1", M, K, nn, np, apply(x[resp == 0, , drop = FALSE], 1, paste, collapse = " "), apply(x[resp == 1, , drop = FALSE], 1, paste, collapse = " ")), file.path(d, "in.txt"))
  old <- setwd(d)
  system2(file.path(bin, "delong"), stdin = "in.txt", stdout = "screen.txt", stderr = "screen.txt")
  setwd(old)
  if (!file.exists(file.path(d, "DELONG.OUT"))) next
  o <- readLines(file.path(d, "DELONG.OUT"))
  ar <- sapply(grep("WMW ESTIMATE", o, value = TRUE), function(z) num(sub(".*:", "", z)), USE.NAMES = FALSE)
  cm <- do.call(rbind, lapply(o[(grep("COVARIANCE MATRIX", o) + 1):(grep("COVARIANCE MATRIX", o) + M)], num))
  rs <- lapply(1:M, function(j) roc(resp, x[, j], levels = 0:1, direction = "<", quiet = TRUE))
  Sg <- outer(1:M, 1:M, Vectorize(function(a, b) if (a == b) var(rs[[a]]) else suppressMessages(cov(rs[[a]], rs[[b]]))))
  md <- max(md, abs(cm - Sg))
  ma <- max(ma, abs(ar - sapply(rs, auc)))
  n1 <- n1 + 1
}
cat("delong.for:", n1, "datasets; max abs difference: AUC", signif(ma, 3), "(printed to 4 decimals), covariance matrix", signif(md, 3), "(printed to 6 decimals)\n")
## 2. ROC-kit nonparametric with random missing values
runnp <- function(neg, pos) {
  f <- file.path(sw, c("np_neg.txt", "np_pos.txt"))
  write.table(neg, f[1], row.names = FALSE, col.names = FALSE, quote = FALSE)
  write.table(pos, f[2], row.names = FALSE, col.names = FALSE, quote = FALSE)
  o <- system2("java", c(paste0("-Djava.library.path=", programs, "/jar"), "-cp", paste0(programs, "/jar:", programs, "/java"), "NP", f, "col"), stdout = TRUE, stderr = FALSE, env = paste0("LD_LIBRARY_PATH=", programs, "/gf/usr/lib/x86_64-linux-gnu"))
  o <- o[grepl("^roc", o)]
  t(sapply(o, function(z) as.numeric(regmatches(z, gregexpr("-?[0-9]+\\.[0-9]+(E-?[0-9]+)?", z))[[1]])[c(1, 2, 5, 8, 6)], USE.NAMES = FALSE))
}
set.seed(20270105)
mz <- 0
mg <- 0
mgc <- 0
nz <- 0
fails <- 0
for (i in 1:150) {
  nn <- sample(8:150, 1)
  np <- sample(8:150, 1)
  resp <- rep(0:1, c(nn, np))
  base <- rnorm(nn + np)
  dg <- sample(c(1, 3), 1)
  x <- round(cbind(runif(1, 0, 0.9) * base + rnorm(nn + np) + resp * runif(1, 0, 2), runif(1, 0, 0.9) * base + rnorm(nn + np) + resp * runif(1, 0, 2)), dg)
  miss <- i > 50
  if (miss) {
    x[sample(nn + np, round(runif(1, 0.05, 0.3) * (nn + np))), 1] <- NA
    x[sample(nn + np, round(runif(1, 0.05, 0.3) * (nn + np))), 2] <- NA
  }
  if (any(colSums(!is.na(x[resp == 0, ])) < 3) || any(colSums(!is.na(x[resp == 1, ])) < 3)) next
  k <- try(runnp(x[resp == 0, ], x[resp == 1, ]), silent = TRUE)
  if (inherits(k, "try-error") || nrow(k) != 2) {
    fails <- fails + 1
    next
  }
  r1 <- roc(resp, x[, 1], levels = 0:1, direction = "<", quiet = TRUE)
  r2 <- roc(resp, x[, 2], levels = 0:1, direction = "<", quiet = TRUE)
  pz <- c(auc(r1), auc(r2), var(r1), var(r2), suppressMessages(cov(r1, r2, method = "delong")))
  mz <- max(mz, abs(k[2, ] - pz) / pmax(1, 0))
  nz <- nz + 1
  pu <- c(var(r1, method = "unbiased"), var(r2, method = "unbiased"))
  mg <- max(mg, abs(k[1, 3:4] - pu))
  if (!miss) mgc <- max(mgc, abs(k[1, 5] - suppressMessages(cov(r1, r2, method = "unbiased"))))
}
cat("ROC-kit nonparametric:", nz, "datasets (100 with missing values),", fails, "failed; max abs difference: Zhou & Gatsonis vs DeLong (AUCs, variances, covariance)", signif(mz, 3), "; Gallas vs unbiased variances", signif(mg, 3), "; covariance on complete data", signif(mgc, 3), "\n")
## 3. exact binomial interval: all k for n up to 60
o <- system2("java", c(paste0("-Djava.library.path=", programs, "/jar"), "-cp", paste0(programs, "/jar:", programs, "/java"), "CIgrid", "60"), stdout = TRUE, stderr = FALSE, env = paste0("LD_LIBRARY_PATH=", programs, "/gf/usr/lib/x86_64-linux-gnu"))
g <- read.table(text = o[grepl("^[0-9]", o)])
names(g) <- c("n", "k", "lo", "hi", "err")
ref <- t(mapply(function(n, k) binom.test(k, n)$conf.int, g$n, g$k))
cat("ROC-kit exact interval,", nrow(g), "(n, k) pairs: max abs difference with binom.test", signif(max(abs(as.matrix(g[, c("lo", "hi")]) - ref)[g$err == 0, ]), 3), "; errors flagged:", sum(g$err != 0), "for n =", unique(g$n[g$err != 0]), "\n")
r <- roc(controls = c(1, 1, 2, 3, 3, 4, 5, 6, 7, 8), cases = c(2, 4, 5, 5, 6, 7, 8, 9, 9, 9), direction = "<", quiet = TRUE)
ci <- confint(r, "thresholds", thresholds = 4.5, method = "clopper.pearson")
print(ci)
## 4. multivariateRoc.s
# multivariateRoc.s is S-PLUS code: "_" assigns, and its example is commented
l <- gsub("\r", "", readLines(file.path(code, "multivariateRoc.s")))
example <- sub("^###", "", grep("^###\\s*(group <-|ordinal <-|[0-9]+,|,[0-9]+)", l, value = TRUE))
functions <- sub("^(\\s*[A-Za-z0-9.]+(\\[[^]]*\\])?)_", "\\1<-", l[!grepl("^###", l)])
eval(parse(text = c(example, functions)))
cmp <- function(group, x, C) {
  u <- u.contrast(group, x, C)
  rs <- lapply(seq_len(ncol(x)), function(j) roc(group, x[, j], levels = 0:1, direction = "<", quiet = TRUE))
  t <- suppressMessages(roc.test(rs, contrast = C, method = "delong"))
  Sg <- outer(seq_along(rs), seq_along(rs), Vectorize(function(a, b) if (a == b) var(rs[[a]]) else suppressMessages(cov(rs[[a]], rs[[b]]))))
  list(u = u, t = t, d = c(area = max(abs(u$area - sapply(rs, auc))), var = max(abs(u$Var - C %*% Sg %*% t(C))), stat = abs(u$chi.square[1] - (if (nrow(C) == 1) unname(t$statistic)^2 else unname(t$statistic))) / u$chi.square[1], df = if (nrow(C) == 1) 0 else abs(u$chi.square[2] - unname(t$parameter)), p = abs(u$chi.square[3] - t$p.value)))
}
C2 <- rbind(c(1 / 3, 1 / 3, 1 / 3, -1 / 2, -1 / 2), c(0, 0, 0, 1 / 2, -1 / 2))
r <- cmp(group, ordinal, C2)
cat("prostate example (5 readers, 99 patients)\nS-PLUS: areas", round(r$u$area, 5), "\n        chi2, df, p:", signif(r$u$chi.square, 6), " (header of the file: p = 0.036)\n")
print(r$t)
print(signif(r$d, 3))
r1 <- cmp(group, ordinal, diag(5))
cat("SEs S-PLUS:", round(sqrt(diag(r1$u$Var)), 6), "\n    pROC:  ", round(sapply(1:5, function(j) sqrt(var(roc(group, ordinal[, j], levels = 0:1, direction = "<", quiet = TRUE)))), 6), "\n")
set.seed(20270108)
D <- NULL
for (i in 1:200) {
  M <- sample(2:6, 1)
  n <- sample(20:200, 1)
  g <- rbinom(n, 1, runif(1, 0.3, 0.7))
  if (min(table(factor(g, 0:1))) < 5) next
  base <- rnorm(n)
  x <- sapply(1:M, function(j) round(runif(1, 0, 0.9) * base + rnorm(n) + g * runif(1, 0, 2), sample(0:2, 1)))
  l <- sample(1:(M - 1), 1)
  C <- matrix(rnorm(l * M), l, M)
  C <- C - rowMeans(C)
  D <- rbind(D, cmp(g, x, C)$d)
}
cat("\n", nrow(D), "random datasets with random contrasts: max abs difference (stat: relative)\n")
print(signif(apply(D, 2, max), 3))
print(warnings())
## 5. OBUMRM: the reader-specific estimates of its published outputs
for (f in c("formAordin", "formAcont")) {
  l <- gsub("\r", "", readLines(file.path(code, paste0(f, ".dat"))))
  nn <- as.integer(l[6])
  nr <- as.integer(l[8])
  np <- as.integer(l[9])
  d <- l[-(1:9)]
  d <- d[nzchar(trimws(d))]
  x <- t(sapply(strsplit(trimws(d), " +"), as.numeric))
  stopifnot(nrow(x) == nr * (nn + np))
  resp <- rep(0:1, c(nn, np))
  o <- gsub("\r", "", readLines(file.path(code, paste0(f, "_out.dat"))))
  pub <- t(sapply(grep("^Reader +[0-9]", o, value = TRUE), function(z) num(gsub("[()]", " ", z))[-1], USE.NAMES = FALSE))
  mine <- t(sapply(seq_len(nr), function(r) {
    xx <- x[(r - 1) * (nn + np) + seq_len(nn + np), ]
    r1 <- roc(resp, xx[, 1], levels = 0:1, direction = "<", quiet = TRUE)
    r2 <- roc(resp, xx[, 2], levels = 0:1, direction = "<", quiet = TRUE)
    c(auc(r1), sqrt(var(r1)), auc(r2), sqrt(var(r2)), roc.test(r1, r2, paired = TRUE)$p.value)
  }))
  cat("\n", f, ":", nn, "controls,", np, "cases,", nr, "readers. Published OBUMRM output | pROC (DeLong)\n")
  print(cbind(pub, round(mine, 4)), digits = 4)
  cat("max abs difference:", signif(max(abs(pub - mine)), 3), "\n")
}
# written by the ROC-kit library in the working directory
unlink("fort.1954")
