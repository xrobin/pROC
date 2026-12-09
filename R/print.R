# pROC: Tools Receiver operating characteristic (ROC curves) with
# (partial) area under the curve, confidence intervals and comparison.
# Copyright (C) 2010-2014 Xavier Robin, Alexandre Hainard, Natacha Turck,
# Natalia Tiberti, Frédérique Lisacek, Jean-Charles Sanchez
# and Markus Müller
#
# This program is free software: you can redistribute it and/or modify
# it under the terms of the GNU General Public License as published by
# the Free Software Foundation, either version 3 of the License, or
# (at your option) any later version.
#
# This program is distributed in the hope that it will be useful,
# but WITHOUT ANY WARRANTY; without even the implied warranty of
# MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the
# GNU General Public License for more details.
#
# You should have received a copy of the GNU General Public License
# along with this program.  If not, see <http://www.gnu.org/licenses/>.

print.smooth.roc <- function(x, digits = max(3, getOption("digits") - 3), call = TRUE, ...) {
  # do we print the call?
  if (call) {
    cat("\nCall:\n", deparse(x$call), "\n\n", sep = "")
  }
  # Always print number of patients, controls, thresholds, levels?
  # (not available for curves built with numeric densities)
  if (!is.null(attr(x, "roc"))) {
    print_dataline(attr(x, "roc")) # take this from original roc
  }

  # Smoothing
  cat("Smoothing: ")
  if (is.null(x$smoothing.args)) {
    cat("density with controls: ", as.character(x$call[match("density.controls", names(x$call))]), "; and cases: ", as.character(x$call[match("density.cases", names(x$call))]), "\n", sep = "")
  } else if (x$smoothing.args$method == "density") {
    cat("density (bandwidth: ", x$smoothing.args$bw, "; adjust: ", ifelse(is.null(x$smoothing.args$adjust), 1, x$smoothing.args$adjust), ")\n", sep = "")
  } else if (x$smoothing.args$method == "fitdistr") {
    cat("fitting ", x$fit.controls$densfun, " distribution for controls:\n", sep = "")
    print(x$fit.controls$estimate)
    cat("fitting ", x$fit.cases$densfun, " distribution for cases:\n", sep = "")
    print(x$fit.cases$estimate)
  } else if (x$smoothing.args$method == "binormal") {
    # a and b of TPF = pnorm(a + b * qnorm(FPF))
    cat("binormal (a: ", format(x$binormal$a, digits = digits), "; b: ", format(x$binormal$b, digits = digits), ")\n", sep = "")
  } else if (x$smoothing.args$method == "proper") {
    cat("proper (d_a: ", format(x$proper$da, digits = digits), "; c: ", format(x$proper$c, digits = digits), ")\n", sep = "")
  } else {
    cat(x$smoothing.args$method, "\n")
  }

  # AUC if exists
  if (!is.null(x$auc)) {
    print(x$auc, digits = digits, ...)
  } else {
    cat("Area under the curve not computed.\n")
  }

  # CI if exists, print it
  if (!is.null(x$ci)) {
    print(x$ci, digits = digits, ...)
  }

  invisible(x)
}

print.multiclass.roc <- function(x, digits = max(3, getOption("digits") - 3), call = TRUE, ...) {
  # do we print the call?
  if (call) {
    cat("\nCall:\n", deparse(x$call), "\n\n", sep = "")
  }
  # get predictor name
  if (!is.null(x$predictor.name)) { # stored by the formula method
    predictor.name <- x$predictor.name
  } else if ("predictor" %in% names(x$call)) {
    predictor.name <- as.character(x$call[match("predictor", names(x$call))])
  } else if (!is.null(x$call$formula)) {
    predictor.name <- attr(terms(as.formula(x$call$formula), data = x$data), "term.labels")
  }
  # Get response
  if (!is.null(x$response.name)) { # stored by the formula method
    response.name <- x$response.name
  } else if ("response" %in% names(x$call)) {
    response.name <- as.character(x$call[match("response", names(x$call))])
  } else if (!is.null(x$call$formula)) {
    formula.attrs <- attributes(terms(as.formula(x$call$formula), data = x$data))
    response.name <- rownames(formula.attrs$factors)[formula.attrs$response]
  }
  if (inherits(x, "ordered.multiclass.roc")) {
    cat("Data: ", predictor.name, " with ", length(x$levels), " ordered levels of ", response.name, ": ", paste(x$levels, collapse = paste0(" ", x$rocs[[1]]$direction, " ")), ".\n", sep = "")
  } else {
    cat("Data: ", predictor.name, " with ", length(x$levels), " levels of ", response.name, ": ", paste(x$levels, collapse = ", "), ".\n", sep = "")
  }

  # AUC if exists
  if (!is.null(x$auc)) {
    print(x$auc, digits = digits, ...)
    print_multiclass_aucs(x$auc, digits = digits)
  } else {
    cat("Multi-class area under the curve not computed.\n")
  }

  # CI if exists, print it
  if (!is.null(x$ci)) {
    print(x$ci, digits = digits, ...)
  }

  invisible(x)
}

print.mv.multiclass.roc <- function(x, digits = max(3, getOption("digits") - 3), call = TRUE, ...) {
  # do we print the call?
  if (call) {
    cat("\nCall:\n", deparse(x$call), "\n\n", sep = "")
  }
  # get predictor name
  if (!is.null(x$predictor.name)) { # stored by the formula method
    predictor.name <- x$predictor.name
  } else if ("predictor" %in% names(x$call)) {
    predictor.name <- as.character(x$call[match("predictor", names(x$call))])
  } else if (!is.null(x$call$formula)) {
    predictor.name <- attr(terms(as.formula(x$call$formula), data = x$data), "term.labels")
  }
  # Get response
  if (!is.null(x$response.name)) { # stored by the formula method
    response.name <- x$response.name
  } else if ("response" %in% names(x$call)) {
    response.name <- as.character(x$call[match("response", names(x$call))])
  } else if (!is.null(x$call$formula)) {
    formula.attrs <- attributes(terms(as.formula(x$call$formula), data = x$data))
    response.name <- rownames(formula.attrs$factors)[formula.attrs$response]
  }
  cat("Data: multivariate predictor ", paste(predictor.name, collapse = ", "), " with ", length(x$levels), " levels of ", response.name, ": ", paste(x$levels, collapse = ", "), ".\n", sep = "")

  # AUC if exists
  if (!is.null(x$auc)) {
    print(x$auc, digits = digits, ...)
    print_multiclass_aucs(x$auc, digits = digits)
  } else {
    cat("Multi-class area under the curve not computed.\n")
  }

  # CI if exists, print it
  if (!is.null(x$ci)) {
    print(x$ci, digits = digits, ...)
  }

  invisible(x)
}

print.roc <- function(x, digits = max(3, getOption("digits") - 3), call = TRUE, ...) {
  # do we print the call?
  if (call) {
    cat("\nCall:\n", deparse(x$call), "\n\n", sep = "")
  }
  # Always print number of patients, controls, thresholds, levels?
  print_dataline(x)

  # AUC if exists
  if (!is.null(x$auc)) {
    print(x$auc, digits = digits, ...)
  } else {
    cat("Area under the curve not computed.\n")
  }

  # CI if exists, print it
  if (!is.null(x$ci)) {
    print(x$ci, digits = digits, ...)
  }

  invisible(x)
}

print.basic.auc <- function(x, digits = max(3, getOption("digits") - 3), ...) {
  if (identical(attr(x, "partial.auc"), FALSE)) {
    cat("Area under the curve: ", signif(x, digits = digits), ifelse(attr(x, "percent"), "%", ""), "\n", sep = "")
  } else {
    cat(ifelse(identical(attr(x, "partial.auc.correct"), TRUE), "Corrected p", "P"), "artial area under the curve", sep = "")
    cat(" (", attr(x, "partial.auc.focus"), " ", attr(x, "partial.auc")[1], ifelse(attr(x, "percent"), "%", ""), "-", attr(x, "partial.auc")[2], ifelse(attr(x, "percent"), "%", ""), ")", sep = "")
    cat(": ", signif(x, digits = digits), ifelse(attr(x, "percent"), "%", ""), "\n", sep = "")
  }
  invisible(x)
}

print.aupr <- function(x, digits = max(3, getOption("digits") - 3), ...) {
  print_pr_area(x, "PR", digits)
}

print.auprg <- function(x, digits = max(3, getOption("digits") - 3), ...) {
  print_pr_area(x, "PRG", digits)
}

# An area under the PR or PRG curve, with the level of the cases, whose
# precision it is (unless the curve was built from 'cases' and 'controls'),
# and the prevalence
print_pr_area <- function(x, curve, digits) {
  roc <- attr(x, "roc")
  percent <- ifelse(attr(x, "percent"), "%", "")
  cat("Area under the ", curve, " curve: ", signif(x, digits = digits), percent, " (",
    if (!isFALSE(roc$response.given)) paste0("cases: '", roc$levels[2], "', "),
    "prevalence ", signif(roc_utils_prevalence(roc), digits = digits), percent, ")\n",
    sep = ""
  )
  invisible(x)
}

# A VUS, with the order of the classes and the VUS of an uninformative
# predictor
print.vus <- function(x, digits = max(3, getOption("digits") - 3), ...) {
  mc <- attr(x, "roc")
  percent <- ifelse(attr(x, "percent"), "%", "")
  cat("Volume under the ROC surface: ", signif(x, digits = digits), percent, " (",
    paste(mc$levels, collapse = paste0(" ", vus_direction(mc), " ")),
    ", chance level ", signif(volume_chance(x), digits = digits), percent, ")\n",
    sep = ""
  )
  invisible(x)
}

print.hum <- function(x, digits = max(3, getOption("digits") - 3), ...) {
  percent <- ifelse(attr(x, "percent"), "%", "")
  cat("Hypervolume under the manifold: ", signif(x, digits = digits), percent, " (",
    length(attr(x, "roc")$levels), " classes, chance level ", signif(volume_chance(x), digits = digits), percent, ")\n",
    sep = ""
  )
  invisible(x)
}

print.multiclass.auc <- function(x, digits = max(3, getOption("digits") - 3), ...) {
  percent <- ifelse(attr(x, "percent"), "%", "")
  partial <- !identical(attr(x, "partial.auc"), FALSE)
  # What is not the default: partial AUC, one-vs-rest, score, average
  details <- c(
    if (partial) paste0(attr(x, "partial.auc.focus"), " ", attr(x, "partial.auc")[1], percent, "-", attr(x, "partial.auc")[2], percent),
    if (attr(x, "versus") == "rest") "one-vs-rest",
    if (identical(attr(x, "score"), "difference")) "AUC\u03bc",
    if (attr(x, "average") != "macro") paste(attr(x, "average"), "average")
  )
  cat("Multi-class ", if (partial && identical(attr(x, "partial.auc.correct"), TRUE)) "corrected ",
    if (partial) "partial ", "area under the curve",
    if (length(details) > 0) paste0(" (", paste(details, collapse = ", "), ")"),
    ": ", signif(x, digits = digits), percent, "\n",
    sep = ""
  )
  invisible(x)
}

# The AUC of each pair or class of a multiclass AUC, if it has them
print_multiclass_aucs <- function(x, digits) {
  aucs <- attr(x, "aucs")
  if (!is.null(aucs)) {
    cat(if (attr(x, "versus") == "rest") "AUC of each class" else "AUC of each pair",
      if (attr(x, "percent")) " (%)", ":\n",
      sep = ""
    )
    print(vapply(aucs, function(auc) format(signif(auc, digits = digits)), character(1)), quote = FALSE)
  }
}

print.mv.multiclass.auc <- print.multiclass.auc

# The level of a CI, as "95% CI" or "95% one-sided CI"
print_ci_level <- function(x) {
  # A confint without any parm has no sides attribute
  one.sided <- !is.null(attr(x, "sides")) && attr(x, "sides") != "two.sided"
  cat(attr(x, "conf.level") * 100, "% ", if (one.sided) "one-sided ", "CI", sep = "")
}

# The area (auc, aupr or auprg object) of a ci.auc, ci.aupr or ci.auprg
roc_utils_ci_area <- function(ci) {
  attr(ci, sub("ci.", "", class(ci)[1], fixed = TRUE))
}

print.ci.auc <- print.ci.aupr <- print.ci.auprg <- function(x, digits = max(3, getOption("digits") - 3), ...) {
  signif.ci <- signif(x, digits = digits)
  percent <- ifelse(attr(roc_utils_ci_area(x), "percent"), "%", "")
  print_ci_level(x)
  cat(": ")
  cat(signif.ci[1], percent, "-", signif.ci[3], percent, sep = "")
  cat(" (", print_ci_method(x), ")\n", sep = "")
  invisible(x)
}

# How a CI was computed, from its attributes. Only the CIs of areas and
# parameters record a method: the others are bootstrapped.
print_ci_method <- function(x) {
  # The logit scale is shown; the AUC scale, the default, is not
  logit <- ifelse(identical(attr(x, "scale"), "logit"), ", logit scale", "")
  if (identical(attr(x, "method"), "delong")) {
    paste0("DeLong", logit)
  } else if (identical(attr(x, "method"), "ml")) {
    paste0("maximum likelihood", logit)
  } else if (identical(attr(x, "method"), "binomial")) {
    paste0("binomial, k = ", attr(x, "k"))
  } else {
    paste0(attr(x, "boot.n"), " ", ifelse(attr(x, "boot.stratified"), "stratified", "non-stratified"), " bootstrap replicates")
  }
}

# The level and method as the ci objects print them, then the data frame.
# Without any parm no CI was computed: there is no method.
print.confint.roc <- function(x, digits = max(3, getOption("digits") - 3), ...) {
  print_ci_level(x)
  if (!is.null(attr(x, "sides"))) {
    cat(" (", print_ci_method(x), ")", sep = "")
  }
  cat(":\n")
  print.data.frame(x, digits = digits, ...)
  invisible(x)
}

print.ci.thresholds <- function(x, digits = max(3, getOption("digits") - 3), ...) {
  print_ci_level(x)
  cat(" (", attr(x, "boot.n"), " ", ifelse(attr(x, "boot.stratified"), "stratified", "non-stratified"), " bootstrap replicates):\n", sep = "")
  # unname: the row names (thresholds) can be NA
  signif.sp <- unname(signif(x$specificity, digits = digits))
  signif.se <- unname(signif(x$sensitivity, digits = digits))
  print(data.frame(thresholds = attr(x, "thresholds"), sp.low = signif.sp[, 1], sp.median = signif.sp[, 2], sp.high = signif.sp[, 3], se.low = signif.se[, 1], se.median = signif.se[, 2], se.high = signif.se[, 3]), row.names = FALSE)
  invisible(x)
}

print.ci.sp <- function(x, digits = max(3, getOption("digits") - 3), ...) {
  print_ci_level(x)
  cat(" (", attr(x, "boot.n"), " ", ifelse(attr(x, "boot.stratified"), "stratified", "non-stratified"), " bootstrap replicates):\n", sep = "")
  signif.sp <- signif(x, digits = digits)
  print(data.frame(se = attr(x, "sensitivities"), sp.low = signif.sp[, 1], sp.median = signif.sp[, 2], sp.high = signif.sp[, 3]), row.names = FALSE)
  invisible(x)
}

print.ci.se <- function(x, digits = max(3, getOption("digits") - 3), ...) {
  print_ci_level(x)
  cat(" (", attr(x, "boot.n"), " ", ifelse(attr(x, "boot.stratified"), "stratified", "non-stratified"), " bootstrap replicates):\n", sep = "")
  signif.se <- signif(x, digits = digits)
  print(data.frame(sp = attr(x, "specificities"), se.low = signif.se[, 1], se.median = signif.se[, 2], se.high = signif.se[, 3]), row.names = FALSE)
  invisible(x)
}

print.ci.parameters <- function(x, digits = max(3, getOption("digits") - 3), ...) {
  print_ci_level(x)
  cat(" (maximum likelihood):\n")
  print(signif(unclass(remove.ci.attributes(x)), digits = digits))
  invisible(x)
}

print.ci.coords <- function(x, digits = max(3, getOption("digits") - 3), ...) {
  print_ci_level(x)
  cat(" (", attr(x, "boot.n"), " ", ifelse(attr(x, "boot.stratified"), "stratified", "non-stratified"), " bootstrap replicates):\n", sep = "")

  table <- do.call(cbind, x)
  table <- signif(table, digits = digits)
  table <- cbind(x = attr(x, "x"), as.data.frame(table))

  colnames.grid <- expand.grid(c("low", "median", "high"), attr(x, "ret"))
  colnames.vec <- paste(colnames.grid$Var2, colnames.grid$Var1, sep = ".")
  # No input with x = "best" on a smoothed curve
  colnames(table) <- c(if (is.null(attr(x, "input"))) "x" else attr(x, "input"), colnames.vec)
  if (anyDuplicated(attr(x, "x")) || anyNA(attr(x, "x"))) {
    # data.frame row names must be unique and not NA (x can be repeated or NA)
    rownames(table) <- NULL
  } else {
    rownames(table) <- attr(x, "x")
  }

  print(table, row.names = length(attr(x, "ret")) > 1)
  invisible(x)
}

print_dataline <- function(x) {
  if (!is.null(x$weights)) {
    on.exit({
      sizes <- roc_utils_class_sizes(x)
      cat("Observation weights: ", format(sizes[["controls"]]), " controls, ", format(sizes[["cases"]]), " cases.\n", sep = "")
    })
  }
  # Case / Controls call
  if ("cases" %in% names(x$call) && "controls" %in% names(x$call)) {
    cat("Data: ", length(x$controls), " controls ", x$direction, " ", length(x$cases), " cases.\n", sep = "")
  } else {
    if ("predictor.name" %in% names(x)) {
      predictor.name <- x$predictor.name
    } else if ("predictor" %in% names(x$call)) {
      predictor.name <- as.character(x$call[match("predictor", names(x$call))])
    } else {
      predictor.name <- "(unknown)"
    }
    # Get response
    if ("response.name" %in% names(x)) {
      response.name <- x$response.name
    } else if ("response" %in% names(x$call)) {
      response.name <- as.character(x$call[match("response", names(x$call))])
    } else if ("x" %in% names(x$call)) {
      response.name <- as.character(x$call[match("x", names(x$call))])
    } else {
      response.name <- "(unknown)"
    }
    cat("Data: ", predictor.name, " in ", length(x$controls), " controls (", response.name, " ", as.character(x$levels[1]), ") ", x$direction, " ", length(x$cases), " cases (", response.name, " ", as.character(x$levels[2]), ").\n", sep = "")
  }
}
