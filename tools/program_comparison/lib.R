# Helpers of the comparison of pROC with other ROC programs
# (tools/program_comparison.md). Run the scripts from the package root:
#   PROGRAMS=<folder built by build.sh> Rscript tools/program_comparison/rocfit.R
# PROC_REFERENCES is the clone of pROC-references (default ../pROC-references).
suppressMessages(devtools::load_all(".", quiet = TRUE))
data(aSAH)
programs <- Sys.getenv("PROGRAMS")
if (!dir.exists(file.path(programs, "bin"))) {
  stop("Set PROGRAMS to the folder built by tools/program_comparison/build.sh.")
}
bin <- file.path(programs, "bin")
code <- file.path(Sys.getenv("PROC_REFERENCES", "../pROC-references"), "code")
# intermediate files and saved results
sw <- file.path(programs, "results")
dir.create(sw, showWarnings = FALSE)
# rating data from counts per category (higher = more positive)
from_counts <- function(neg, pos) {
  roc(c(rep(0, sum(neg)), rep(1, sum(pos))), ordered(c(rep(seq_along(neg), neg), rep(seq_along(pos), pos))), levels = 0:1, direction = "<", quiet = TRUE)
}
num <- function(x) as.numeric(regmatches(x, gregexpr("-?[0-9]*\\.[0-9]+(E[-+]?[0-9]+)?|-?[0-9]+", x))[[1]])
# random rating table: latent binormal, K categories
sim_rating <- function(nn, np, K, mu, sd) {
  cuts <- sort(runif(K - 1, -1.5, mu + 1.5 * sd))
  list(neg = tabulate(findInterval(rnorm(nn), cuts) + 1, K), pos = tabulate(findInterval(rnorm(np, mu, sd), cuts) + 1, K))
}
drop_empty <- function(d) {
  keep <- d$neg + d$pos > 0
  list(neg = d$neg[keep], pos = d$pos[keep])
}
quiet_try <- function(expr) {
  w <- character(0)
  v <- withCallingHandlers(tryCatch(expr, error = function(e) structure(conditionMessage(e), class = "err")), warning = function(c) {
    w <<- c(w, conditionMessage(c))
    invokeRestart("muffleWarning")
  })
  list(value = v, warnings = w, error = inherits(v, "err"))
}
proc_fit <- function(r) {
  quiet_try({
    s <- smooth(r, method = "binormal")
    v <- vcov(s)
    c(a = unname(coef(s)[1]), b = unname(coef(s)[2]), va = v[1, 1], cov = v[1, 2], vb = v[2, 2], auc = as.numeric(auc(s)), se = sqrt(var(s)), logl = s$binormal$logLik, ncut = length(s$binormal$cutpoints))
  })
}
rocfit_block <- function(title, d) {
  k <- length(d$neg)
  c(title, paste(k, k), paste(c(sum(d$neg), d$neg), collapse = " "), paste(c(sum(d$pos), d$pos), collapse = " "))
}
parse_rocfit <- function(o) {
  if (any(grepl("DEGENERATE", o))) {
    return(list(status = "degenerate", msg = paste(trimws(grep("DEGENERATE", o, value = TRUE)), collapse = " | ")))
  }
  if (any(grepl("DOES NOT CONVERGE", o))) {
    return(list(status = "noconv"))
  }
  fin <- grep("FINAL VALUES", o)
  if (!length(fin)) {
    return(list(status = "other", msg = paste(tail(o[nzchar(trimws(o))], 3), collapse = " | ")))
  }
  fin <- fin[1]
  vc <- grep("VARIANCE-COVARIANCE", o)[1]
  ab <- num(o[fin + 1])
  va <- num(sub("^ *A ", "", o[vc + 1]))
  vb <- num(sub("^ *B ", "", o[vc + 2]))
  ar <- num(grep("AREA =", o, value = TRUE)[1])
  ll <- grep("LOGL=", o)
  ll <- num(o[ll[ll > fin][1]])
  list(status = "ok", v = c(a = ab[1], b = ab[2], va = va[1], cov = va[2], vb = vb[2], auc = ar[1], se = ar[2], logl = ll[1]))
}
