# The bootstrap code paths exercised by test-bootstrap.R, and the expectations
# in helper-bootstrap-expected.R are generated from this same list by
# tools/gen_bootstrap_expected.R. Keeping one list means the tests and the
# generated expectations can never drift apart.
#
# boot.n is deliberately tiny: these are characterisation tests, pinning the
# RNG draw order, the aggregation and the output shape, not the statistical
# properties of the bootstrap. They must stay cheap enough to run on CRAN.

bootstrap.B <- 10

# Compact, structure-aware signature of a bootstrap result.
bootstrap.sig <- function(x) {
  if (inherits(x, "htest")) {
    c(unname(x$statistic), x$p.value)
  } else if (inherits(x, "confint.roc")) {
    c(x$lower, x$upper)
  } else if (is.list(x) && !is.data.frame(x) && !is.matrix(x)) {
    as.numeric(unlist(x))
  } else {
    as.numeric(x)
  }
}

bootstrap.shape <- function(x) {
  d <- dim(x)
  if (is.null(d)) length(x) else d
}

bootstrap.cases <- list(
  ## ---- confint: auc ----------------------------------------------------
  confint.auc.strat = quote(confint(r.wfns, "auc", method = "bootstrap", boot.n = bootstrap.B)),
  confint.auc.nonstrat = quote(confint(r.wfns, "auc", method = "bootstrap", boot.n = bootstrap.B, boot.stratified = FALSE)),
  confint.auc.percent = quote(confint(r.wfns.percent, "auc", method = "bootstrap", boot.n = bootstrap.B)),
  confint.auc.continuous = quote(confint(r.s100b, "auc", method = "bootstrap", boot.n = bootstrap.B)),
  confint.auc.partial = quote(confint(auc(r.s100b, partial.auc = c(1, 0.9)), "auc", method = "bootstrap", boot.n = bootstrap.B)),
  confint.auc.conflevel = quote(confint(r.s100b, "auc", method = "bootstrap", boot.n = bootstrap.B, level = 0.90)),
  confint.auc.smooth = quote(confint(smooth(r.ndka), "auc", method = "bootstrap", boot.n = bootstrap.B)),
  confint.auc.smooth.ns = quote(confint(smooth(r.ndka), "auc", method = "bootstrap", boot.n = bootstrap.B, boot.stratified = FALSE)),

  ## ---- confint: se / sp -----------------------------------------------
  confint.se.strat = quote(confint(r.s100b, "se", specificities = c(0.1, 0.5, 0.9), boot.n = bootstrap.B)),
  confint.se.nonstrat = quote(confint(r.s100b, "se", specificities = c(0.1, 0.5, 0.9), boot.n = bootstrap.B, boot.stratified = FALSE)),
  confint.se.percent = quote(confint(r.s100b.percent, "se", specificities = c(10, 50, 90), boot.n = bootstrap.B)),
  confint.se.smooth = quote(confint(smooth(r.ndka), "se", specificities = c(0.1, 0.5, 0.9), boot.n = bootstrap.B)),
  confint.sp.strat = quote(confint(r.s100b, "sp", sensitivities = c(0.1, 0.5, 0.9), boot.n = bootstrap.B)),
  confint.sp.nonstrat = quote(confint(r.s100b, "sp", sensitivities = c(0.1, 0.5, 0.9), boot.n = bootstrap.B, boot.stratified = FALSE)),
  confint.sp.smooth = quote(confint(smooth(r.ndka), "sp", sensitivities = c(0.1, 0.5, 0.9), boot.n = bootstrap.B)),

  ## ---- confint: thresholds ---------------------------------------------
  confint.thr.strat = quote(confint(r.s100b, "thresholds", thresholds = c(0.1, 0.3, 0.5), boot.n = bootstrap.B)),
  confint.thr.nonstrat = quote(confint(r.s100b, "thresholds", thresholds = c(0.1, 0.3, 0.5), boot.n = bootstrap.B, boot.stratified = FALSE)),

  ## ---- confint: coords -------------------------------------------------
  confint.coords.sp = quote(confint(r.s100b, "coords",
    x = c(0.1, 0.5, 0.9), input = "specificity",
    ret = c("sensitivity", "ppv"), boot.n = bootstrap.B
  )),
  confint.coords.nonstrat = quote(confint(r.s100b, "coords",
    x = c(0.1, 0.5, 0.9), input = "specificity",
    ret = c("sensitivity", "ppv"), boot.n = bootstrap.B,
    boot.stratified = FALSE
  )),
  confint.coords.best = quote(confint(r.s100b, "coords",
    x = "best", ret = c("sensitivity", "specificity"),
    boot.n = bootstrap.B
  )),

  ## ---- var / cov ------------------------------------------------------
  var.boot = quote(var(r.s100b, method = "bootstrap", boot.n = bootstrap.B)),
  var.boot.ns = quote(var(r.s100b, method = "bootstrap", boot.n = bootstrap.B, boot.stratified = FALSE)),
  var.boot.smooth = quote(var(smooth(r.ndka), method = "bootstrap", boot.n = bootstrap.B)),
  cov.boot = quote(cov(r.s100b, r.ndka, method = "bootstrap", boot.n = bootstrap.B)),
  cov.boot.ns = quote(cov(r.s100b, r.ndka, method = "bootstrap", boot.n = bootstrap.B, boot.stratified = FALSE)),

  ## ---- roc.test -------------------------------------------------------
  roctest.boot = quote(roc.test(r.s100b, r.ndka, method = "bootstrap", boot.n = bootstrap.B)),
  roctest.boot.ns = quote(roc.test(r.s100b, r.ndka, method = "bootstrap", boot.n = bootstrap.B, boot.stratified = FALSE)),
  roctest.venk = quote(roc.test(r.s100b, r.ndka, method = "venkatraman", boot.n = bootstrap.B)),

  ## ---- paths of the replicate wrapper not pinned above -----------------
  ## (cluster F decision on PR #148, generated before the refactor)
  roctest.smooth = quote(roc.test(smooth(r.s100b), smooth(r.ndka, method = "density"), boot.n = bootstrap.B)),
  roctest.smooth.ns = quote(roc.test(smooth(r.s100b), smooth(r.ndka), method = "bootstrap", boot.n = bootstrap.B, boot.stratified = FALSE)),
  cov.smooth = quote(cov(smooth(r.s100b), smooth(r.ndka), method = "bootstrap", boot.n = bootstrap.B)),
  roctest.unpaired = quote(roc.test(r.s100b, roc(aSAH$outcome[1:70], aSAH$wfns[1:70], quiet = TRUE),
    method = "bootstrap", paired = FALSE, boot.n = bootstrap.B
  )),
  roctest.unpaired.ns = quote(roc.test(r.s100b, roc(aSAH$outcome[1:70], aSAH$wfns[1:70], quiet = TRUE),
    method = "bootstrap", paired = FALSE, boot.n = bootstrap.B,
    boot.stratified = FALSE
  )),
  # Both curves lose a class in some resamples (3 cases in 30, 2 in 10)
  roctest.lost.class = quote(roc.test(
    roc(c(rep(0, 27), rep(1, 3)), c(1:27, 20.5, 25.5, 28), quiet = TRUE),
    roc(c(rep(0, 8), rep(1, 2)), c(1:8, 4.5, 9), quiet = TRUE),
    method = "bootstrap", paired = FALSE, boot.stratified = FALSE, boot.n = 50
  )),
  roctest.sp = quote(roc.test(r.s100b, r.ndka, method = "specificity", specificity = 0.9, boot.n = bootstrap.B)),
  roctest.pauc.percent = quote(roc.test(
    roc(aSAH$outcome, aSAH$s100b, percent = TRUE, partial.auc = c(100, 80), partial.auc.correct = TRUE, quiet = TRUE),
    roc(aSAH$outcome, aSAH$ndka, percent = TRUE, partial.auc = c(100, 80), partial.auc.correct = TRUE, quiet = TRUE),
    method = "bootstrap", boot.n = bootstrap.B
  )),
  confint.coords.smooth = quote(confint(smooth(r.ndka), "coords",
    x = c(0.5, 0.9), input = "specificity",
    ret = c("sensitivity", "specificity"), boot.n = bootstrap.B
  )),
  confint.coords.random = quote(confint(r.s100b, "coords",
    x = "best", best.policy = "random",
    ret = c("sensitivity", "specificity"), boot.n = bootstrap.B
  ))
)

# Run one case reproducibly. Warnings are expected on some paths (NA replicates,
# ties) and are not what these tests are about.
bootstrap.run <- function(name, seed = 42) {
  set.seed(seed)
  withCallingHandlers(eval(bootstrap.cases[[name]], envir = parent.frame()),
    warning = function(w) invokeRestart("muffleWarning")
  )
}
