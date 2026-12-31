# The ROC-kit library (LabROC: binormal, PropROC: proper binormal) against
# smooth(method = "binormal") and smooth(method = "proper")
source("tools/program_comparison/lib.R")
kit <- function(neg, pos, rng) {
  f <- file.path(sw, c("kit_neg.txt", "kit_pos.txt"))
  writeLines(formatC(neg, format = "f", digits = 6), f[1])
  writeLines(formatC(pos, format = "f", digits = 6), f[2])
  o <- suppressWarnings(system2("timeout", c("60", "java", paste0("-Djava.library.path=", programs, "/jar"), "-cp", paste0(programs, "/jar:", programs, "/java"), "Kit", f, formatC(rng, format = "f", digits = 6)),
    stdout = TRUE, stderr = TRUE,
    env = paste0("LD_LIBRARY_PATH=", programs, "/gf/usr/lib/x86_64-linux-gnu")
  ))
  o[!grepl("Picked up|amd64", o)]
}
pk <- function(o, model) {
  k <- o[grepl(paste0("^", model), o)]
  if (length(k) < 7) {
    return(NULL)
  }
  kn <- num(gsub("p1|p2|v11|v12|v22", "", k[1]))
  kt <- t(sapply(k[4:7], function(z) num(z)[c(2, 4)], USE.NAMES = FALSE))
  er <- c(num(sub(".*err", "", k[2])), num(sub(".*err", "", k[3])))
  c(p1 = kn[1], p2 = kn[2], auc = kn[3], var.auc = kn[4], v11 = kn[5], v12 = kn[6], v22 = kn[7], pauc.tpf = num(k[2])[1], pauc.fpf = num(k[3])[1], tpf = kt[, 1], fpf = kt[, 2], err = sum(abs(er)))
}
set.seed(20270102)
N <- 150
res <- vector("list", N)
for (i in seq_len(N)) {
  nn <- sample(c(10, 20, 40, 100, 250), 1)
  np <- sample(c(10, 20, 40, 100, 250), 1)
  mu <- runif(1, 0, 2.5)
  sd <- exp(runif(1, log(0.5), log(2.5)))
  kind <- sample(c("cont", "tied", "rating"), 1)
  neg <- rnorm(nn)
  pos <- rnorm(np, mu, sd)
  if (kind == "tied") {
    neg <- round(neg, 1)
    pos <- round(pos, 1)
  } else if (kind == "rating") {
    cuts <- sort(runif(sample(2:8, 1), -1, mu + sd))
    neg <- findInterval(neg, cuts) + 1
    pos <- findInterval(pos, cuts) + 1
  } else {
    neg <- round(neg, 6)
    pos <- round(pos, 6)
  }
  f1 <- round(runif(1, 0, 0.5), 3)
  f2 <- round(runif(1, f1 + 0.05, 1), 3)
  t1 <- round(runif(1, 0, 0.9), 3)
  t2 <- round(runif(1, t1 + 0.05, 1), 3)
  o <- kit(neg, pos, c(f1, f2, t1, t2))
  r <- roc(controls = neg, cases = pos, direction = "<", quiet = TRUE)
  fp <- c(0.05, 0.1, 0.2, 0.5)
  out <- list()
  for (m in c("binormal", if (i <= 70) "proper")) {
    k <- pk(o, if (m == "binormal") "LabROC" else "PropROC")
    p <- quiet_try({
      s <- smooth(r, method = m)
      v <- vcov(s)
      c(
        p1 = unname(coef(s)[1]), p2 = unname(coef(s)[2]), auc = as.numeric(auc(s)), var.auc = var(s), v11 = v[1, 1], v12 = v[1, 2], v22 = v[2, 2],
        pauc.tpf = as.numeric(auc(s, partial.auc = c(t2, t1), partial.auc.focus = "sensitivity")), pauc.fpf = as.numeric(auc(s, partial.auc = c(1 - f1, 1 - f2), partial.auc.focus = "specificity")),
        tpf = coords(s, 1 - fp, input = "specificity", ret = "sensitivity")[, 1], fpf = 1 - coords(s, 1 - fp, input = "sensitivity", ret = "specificity")[, 1]
      )
    })
    out[[m]] <- list(kit = k, proc = p)
  }
  res[[i]] <- list(kind = kind, n = c(nn, np), rng = c(f1, f2, t1, t2), out = out, raw = if (is.null(out$binormal$kit)) tail(o, 3))
}
saveRDS(res, file.path(sw, "kit.rds"))
for (m in c("binormal", "proper")) {
  rr <- Filter(function(x) !is.null(x$out[[m]]), res)
  ok <- sapply(rr, function(x) {
    k <- x$out[[m]]$kit
    # -666 and -1 are the values of the library for "not computed", and it
    # returns a variance of 0 for a binormal AUC below 0.5
    !is.null(k) && !any(k[c("var.auc", "v11", "pauc.tpf", "pauc.fpf")] %in% c(-666, -1)) && k[["var.auc"]] > 0
  })
  pe <- sapply(rr, function(x) x$out[[m]]$proc$error)
  pw <- sapply(rr, function(x) length(x$out[[m]]$proc$warnings) > 0)
  cat("\n=====", m, "\n")
  print(table("ROC-kit" = ifelse(ok, "ok", "no result"), pROC = ifelse(pe, "error", ifelse(pw, "warning", "ok"))))
  both <- rr[ok & !pe]
  D <- t(sapply(both, function(x) {
    k <- x$out[[m]]$kit
    p <- x$out[[m]]$proc$value
    abs(k[names(p)] - p) / c(1, 1, 1, 1, 1, 1, 1, rep(1, length(p) - 7))
  }))
  cat("max abs difference (n =", length(both), "), then 95% quantile:\n")
  print(signif(rbind(apply(D, 2, max, na.rm = TRUE), apply(D, 2, quantile, 0.95, na.rm = TRUE)), 2))
  cat("NA in pROC where ROC-kit has a value:\n")
  print(colSums(t(sapply(both, function(x) is.na(x$out[[m]]$proc$value)))))
  cat("pROC errors:\n")
  print(table(substr(sapply(rr[pe], function(x) x$out[[m]]$proc$value), 1, 100), ifelse(ok[pe], "ROC-kit ok", "ROC-kit no result")))
  cat("pROC warnings:\n")
  print(table(substr(unlist(lapply(rr[!pe], function(x) unique(x$out[[m]]$proc$warnings))), 1, 120)))
  cat("ROC-kit no result, pROC ok:", sum(!ok & !pe), "\n")
}
# details of the binormal fits
res <- readRDS(file.path(sw, "kit.rds"))
m <- "binormal"
pe <- sapply(res, function(x) x$out[[m]]$proc$error)
cat("pROC error, ROC-kit output:\n")
for (x in res[pe][1:3]) {
  cat(x$kind, x$n, "|", x$out[[m]]$proc$value, "\n")
  print(signif(x$out[[m]]$kit[1:9], 5))
}
both <- res[!pe]
dv <- sapply(both, function(x) abs(x$out[[m]]$kit[["var.auc"]] - x$out[[m]]$proc$value[["var.auc"]]))
cat("\nlargest var.auc differences:\n")
for (i in order(-dv)[1:3]) {
  x <- both[[i]]
  cat(x$kind, x$n, "range", x$rng, "\n")
  print(signif(rbind(kit = x$out[[m]]$kit[1:9], pROC = x$out[[m]]$proc$value[1:9]), 6))
}
cat("\nvar.auc ratio kit/pROC quantiles:", signif(quantile(sapply(both, function(x) x$out[[m]]$kit[["var.auc"]] / x$out[[m]]$proc$value[["var.auc"]]), c(0, .05, .5, .95, 1)), 5), "\n")
dt <- sapply(both, function(x) max(abs(x$out[[m]]$kit[paste0("tpf", 1:4)] - x$out[[m]]$proc$value[paste0("tpf", 1:4)])))
cat("\nlargest tpf differences:\n")
for (i in order(-dt)[1:2]) {
  x <- both[[i]]
  k <- x$out[[m]]$kit
  p <- x$out[[m]]$proc$value
  cat(x$kind, x$n, "a b", k[1:2], "\n")
  print(signif(rbind(kit = k[paste0("tpf", 1:4)], pROC = p[paste0("tpf", 1:4)], exact = pnorm(p[["p1"]] + p[["p2"]] * qnorm(c(0.05, 0.1, 0.2, 0.5)))), 6))
}
# details of the proper fits
res <- readRDS(file.path(sw, "kit.rds"))
m <- "proper"
rr <- Filter(function(x) !is.null(x$out[[m]]), res)
K <- t(sapply(rr, function(x) x$out[[m]]$kit[1:7]))
P <- t(sapply(rr, function(x) x$out[[m]]$proc$value[1:7]))
flat <- is.na(P[, "v11"])
below <- K[, "auc"] < 0.5 | K[, "var.auc"] == 0 | K[, "v11"] == -666
cat("ROC-kit sentinel or AUC < 0.5:", sum(below), " pROC vcov NA:", sum(flat), " both:", sum(below & flat), "\n")
d <- abs(K - P)
colnames(d) <- colnames(K)
cat("\nnot flat, not sentinel (n =", sum(!flat & !below), "): max abs difference\n")
print(signif(apply(d[!flat & !below, , drop = FALSE], 2, max), 3))
cat("flat (pROC vcov NA), not sentinel (n =", sum(flat & !below), "): max abs difference of da, c, auc, var.auc\n")
print(signif(apply(d[flat & !below, 1:4, drop = FALSE], 2, max), 3))
cat("\nlargest auc differences overall:\n")
for (i in order(-d[, "auc"])[1:4]) {
  x <- rr[[i]]
  cat(x$kind, x$n, "| warnings:", substr(paste(unique(x$out[[m]]$proc$warnings), collapse = " / "), 1, 90), "\n")
  print(signif(rbind(kit = K[i, ], pROC = P[i, ]), 6))
}
cat("\nlargest var.auc differences:\n")
for (i in order(-d[, "var.auc"])[1:3]) {
  x <- rr[[i]]
  cat(x$kind, x$n, "| warnings:", substr(paste(unique(x$out[[m]]$proc$warnings), collapse = " / "), 1, 90), "\n")
  print(signif(rbind(kit = K[i, ], pROC = P[i, ]), 6))
}
# the datasets, saved for proper_vcov.R and coords_grid.R, and the likelihood
# of the proper fits where the AUCs differ
res <- readRDS(file.path(sw, "kit.rds"))
set.seed(20270102)
N <- 150
dat <- vector("list", N)
for (i in seq_len(N)) {
  nn <- sample(c(10, 20, 40, 100, 250), 1)
  np <- sample(c(10, 20, 40, 100, 250), 1)
  mu <- runif(1, 0, 2.5)
  sd <- exp(runif(1, log(0.5), log(2.5)))
  kind <- sample(c("cont", "tied", "rating"), 1)
  neg <- rnorm(nn)
  pos <- rnorm(np, mu, sd)
  if (kind == "tied") {
    neg <- round(neg, 1)
    pos <- round(pos, 1)
  } else if (kind == "rating") {
    cuts <- sort(runif(sample(2:8, 1), -1, mu + sd))
    neg <- findInterval(neg, cuts) + 1
    pos <- findInterval(pos, cuts) + 1
  } else {
    neg <- round(neg, 6)
    pos <- round(pos, 6)
  }
  f1 <- round(runif(1, 0, 0.5), 3)
  f2 <- round(runif(1, f1 + 0.05, 1), 3)
  t1 <- round(runif(1, 0, 0.9), 3)
  t2 <- round(runif(1, t1 + 0.05, 1), 3)
  dat[[i]] <- list(neg = neg, pos = pos, kind = kind, n = c(nn, np), rng = c(f1, f2, t1, t2))
}
cat("regenerated designs identical:", all(sapply(seq_len(N), function(i) identical(dat[[i]]$n, res[[i]]$n) && dat[[i]]$kind == res[[i]]$kind && all(dat[[i]]$rng == res[[i]]$rng))), "\n")
saveRDS(dat, file.path(sw, "kit_data.rds"))
for (i in which(sapply(res, function(x) !is.null(x$out$proper) && !x$out$proper$proc$error && abs(x$out$proper$kit[["auc"]] - x$out$proper$proc$value[["auc"]]) > 5e-5 && x$out$proper$kit[["v11"]] != -666))) {
  d <- dat[[i]]
  cat("\n#", i, d$kind, d$n, " neg", tabulate(d$neg), "| pos", tabulate(d$pos), "\n")
  s <- suppressWarnings(smooth(roc(controls = d$neg, cases = d$pos, direction = "<", quiet = TRUE), method = "proper"))
  f <- s$proper
  k <- f$categories$controls
  l <- f$categories$cases
  prof <- function(da, c0) {
    nll <- function(p) {
      v <- proper_binormal_loglik(p, da, c0, k, l)
      if (is.finite(v)) -v else 1e10
    }
    best <- Inf
    for (st in list(f$cutpoints, proper_binormal_start_v(da, c0, k, l))) {
      o <- try(optim(st, nll, method = "BFGS", control = list(maxit = 5000, reltol = 1e-15)), silent = TRUE)
      if (!inherits(o, "try-error")) best <- min(best, o$value)
    }
    -best
  }
  kk <- res[[i]]$out$proper$kit
  cat(sprintf("pROC    da %.5f c %.5f auc %.6f logLik %.6f\n", f$da, f$c, proper_binormal_auc(f$da, f$c), f$logLik))
  cat(sprintf("ROC-kit da %.5f c %.5f auc %.6f logLik (profiled over the cut-points with pROC's likelihood) %.6f\n", kk[["p1"]], kk[["p2"]], proper_binormal_auc(kk[["p1"]], kk[["p2"]]), prof(kk[["p1"]], kk[["p2"]])))
}
# written by the ROC-kit library in the working directory
unlink("fort.1954")
