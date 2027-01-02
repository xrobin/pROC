# pROC: Tools Receiver operating characteristic (ROC curves) with
# (partial) area under the curve, confidence intervals and comparison.
# Copyright (C) 2011-2014 Xavier Robin, Alexandre Hainard, Natacha Turck,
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

power.roc.test <- function(...) {
  UseMethod("power.roc.test")
}

power.roc.test.auc <- function(roc1, roc2, ...) {
  if (missing(roc1)) { # given as 'auc = ': dispatched here on its class
    stop("An 'auc' object is taken as its ROC curve ('roc1'). Pass as.numeric() of it as 'auc1' to use its value as the expected AUC.")
  }
  roc <- roc_utils_with_auc(roc1, keep.curve = TRUE)
  # Dispatch again: the curve of an auc can be a smoothed curve
  power.roc.test(roc, roc2, ...)
}

power.roc.test.smooth.roc <- function(roc1, roc2, ...) {
  power.roc.test.roc(roc1, roc2, ...)
}

# The curve that holds the observations: a smoothed curve has none
power_roc_test_observed <- function(roc) {
  if (inherits(roc, "smooth.roc")) attr(roc, "roc") else roc
}

# Curves smoothed from numeric densities have no variance
power_roc_test_stop_if_numeric_density <- function(roc) {
  if (inherits(roc, "smooth.roc")) {
    roc_utils_stop_if_numeric_density(roc, "the power of")
  }
}

# The variance of 'method' is that of the curves, whatever 'kappa'
power_roc_test_warn_kappa <- function(method) {
  warning(sprintf("'kappa' cannot be taken into account in the variance with method=\"%s\": the ratio of controls to cases of the ROC curves is used.", method))
}

power.roc.test.roc <- function(roc1, roc2, sig.level = 0.05, power = NULL, kappa = NULL,
                               alternative = c("two.sided", "one.sided", "equivalence"), mu = NULL,
                               reuse.auc = TRUE, method = c("delong", "bootstrap", "obuchowski", "ml", "hanley.mcneil", "hanley.mcneil.exp"),
                               paired = NULL, ncontrols = NULL, ncases = NULL,
                               paired.na.action = NULL,
                               thresholds = NULL, rate = c("sensitivity", "specificity"),
                               width = NULL, prevalence = NULL, ...) {
  roc_utils_stop_if_not_curve(roc1, "roc1")
  roc_utils_stop_if_weighted(roc1, "power.roc.test")
  power_roc_test_stop_if_numeric_density(roc1)
  paired <- roc_utils_check_paired(paired)
  paired.na.action <- roc_utils_check_paired_na_action(paired.na.action)
  if (!is.null(power) && (!roc_utils_is_single_number(power) || power < 0 || power > 1)) {
    stop("'power' must be a single number ranging from 0 to 1")
  }
  if (!is.null(sig.level) && (!roc_utils_is_single_number(sig.level) || sig.level < 0 || sig.level > 1)) {
    stop("'sig.level' must be a single number ranging from 0 to 1")
  }
  if (!is.null(kappa) && (!roc_utils_is_single_number(kappa) || kappa < 0)) {
    stop("'kappa' must be a single positive number")
  }
  alternative <- match.arg(alternative)
  # The sample size of a confidence interval, or its width with 'width = NULL'
  ci <- !missing(width)
  if (is.null(thresholds)) {
    given <- c(rate = !missing(rate), prevalence = !is.null(prevalence))
    if (any(given)) {
      stop(sprintf("%s can only be given with 'thresholds'.", paste0("'", names(given)[given], "'", collapse = ", ")))
    }
    if (!is.null(ncases) && (!roc_utils_is_single_number(ncases) || ncases <= 0)) {
      stop("'ncases' must be a single positive number")
    }
    if (!is.null(ncontrols) && (!roc_utils_is_single_number(ncontrols) || ncontrols <= 0)) {
      stop("'ncontrols' must be a single positive number")
    }
    if (ci) {
      if (!missing(roc2) && !is.null(roc2)) {
        stop("'width' is only available for one ROC curve.")
      }
      if (alternative == "equivalence") {
        stop("alternative = \"equivalence\" is not available with 'width'.")
      }
      # Without planned numbers, the width is that of the curve
      power_roc_test_check_width(width, !is.null(ncases) || !is.null(ncontrols) || is.null(width), sig.level, power, mu, power_roc_test_auc_numbers)
    }
  } else {
    # The sensitivities or specificities at fixed thresholds
    rate <- match.arg(rate)
    given <- c(
      kappa = !is.null(kappa), method = !missing(method) && !is.null(method),
      ncontrols = rate == "sensitivity" && !is.null(ncontrols), ncases = rate == "specificity" && !is.null(ncases)
    )
    if (any(given)) {
      stop(sprintf("%s cannot be given for the %s at 'thresholds'.", paste0("'", names(given)[given], "'", collapse = ", "), rate))
    }
    if (alternative == "equivalence") {
      stop("alternative = \"equivalence\" is not available with 'thresholds'.")
    }
    power_roc_test_warn_ignored(...)
    rocs <- list(roc1)
    if (!missing(roc2) && !is.null(roc2)) {
      if (inherits(roc2, "auc")) {
        roc2 <- roc_utils_with_auc(roc2, keep.curve = TRUE)
      }
      roc_utils_stop_if_not_curve(roc2, "roc2")
      roc_utils_stop_if_weighted(roc2, "power.roc.test")
      rocs[[2]] <- roc2
    } else if (isTRUE(paired)) {
      stop("'roc2' is missing for paired test")
    }
    if (any(vapply(rocs, inherits, logical(1), "smooth.roc"))) {
      stop("'thresholds' are not available for smoothed ROC curves.")
    }
    thresholds <- as.list(thresholds)
    if (length(thresholds) != length(rocs)) {
      stop("'thresholds' must give one threshold for each ROC curve.")
    }
    thresholds <- lapply(seq_along(rocs), function(i) power_roc_test_threshold(rocs[[i]], thresholds[[i]], i))
    rocs.are.paired <- FALSE
    if (length(rocs) == 2) {
      rocs.are.paired <- roc_utils_paired(roc1, roc2, paired, paired.na.action)
    }
    rates <- power_roc_test_curve_rates(rocs, rocs.are.paired, thresholds, rate)
    n <- if (rate == "sensitivity") ncases else ncontrols
    # Without planned numbers, those of the curves, or the sample size for
    # a given 'width', or 'power' and 'sig.level'
    if (is.null(n) && (if (ci) is.null(width) else is.null(power) || is.null(sig.level))) {
      n <- rates$n
    }
    # 'mu' and 'width' are on the scale of roc1
    scale <- if (roc1$percent) 100 else 1
    result <- power_roc_test_rates(rate, rates$rates, n, sig.level, power, alternative,
      mu = if (is.numeric(mu)) mu / scale else mu, disagreement = rates$disagreement,
      width = if (is.numeric(width)) width / scale else width, ci = ci, prevalence = prevalence
    )
    return(result)
  }
  mu <- roc_test_check_mu(mu, alternative)
  # A planned study with 'ncases' and 'ncontrols' for each curve
  planned <- !is.null(ncases) || !is.null(ncontrols)
  if (planned && !is.null(power) && !is.null(sig.level)) {
    stop("'power' or 'sig.level' must be NULL with 'ncases' or 'ncontrols'.")
  }
  if (!is.null(ncases) && !is.null(ncontrols)) {
    if (!is.null(kappa)) {
      stop("'kappa' cannot be given with both 'ncontrols' and 'ncases'.")
    }
    kappa <- ncontrols / ncases
  }
  # Let cov and var choose the method if missing (ie bootstrap for partial AUC)
  if (missing(method) || is.null(method)) {
    method <- NULL
  } else {
    method <- match.arg(method)
  }
  if (isTRUE(method %in% c("obuchowski", "hanley.mcneil.exp"))) {
    # its variance under the null hypothesis is that of no difference
    roc_test_stop_if_mu(mu, sprintf("method = \"%s\"", method))
  }

  roc1 <- roc_utils_with_auc(roc1, reuse.auc, ...)
  if (!is.null(attr(roc1$auc, "partial.auc.correct")) && attr(roc1$auc, "partial.auc.correct")) {
    stop("Cannot compute power with corrected partial AUCs")
  }
  # 'mu' is on the scale of roc1, as in roc.test, and so is 'width'
  if (!is.null(mu) && roc1$percent) {
    mu <- mu / 100
  }
  if (!is.null(width) && roc1$percent) {
    width <- width / 100
  }
  roc1 <- roc_utils_unpercent(roc1)

  if (!missing(roc2) && !is.null(roc2)) {
    if (inherits(roc2, "auc")) {
      roc2 <- roc_utils_with_auc(roc2, keep.curve = TRUE)
    }
    if (inherits(roc2, c("roc", "smooth.roc"))) {
      roc_utils_stop_if_weighted(roc2, "power.roc.test")
      power_roc_test_stop_if_numeric_density(roc2)
      roc2 <- roc_utils_with_auc(roc2, reuse.auc, ...)
      if (!is.null(attr(roc2$auc, "partial.auc.correct")) && attr(roc2$auc, "partial.auc.correct")) {
        stop("Cannot compute power with corrected partial AUCs")
      }
      roc2 <- roc_utils_unpercent(roc2)

      rocs.are.paired <- roc_utils_paired(roc1, roc2, paired, paired.na.action)

      if (is.null(power) && is.null(sig.level)) {
        stop("'sig.level' or 'power' must be provided.")
      }
      # Formula 2 of Obuchowski and McClish (1997), with the AUCs and their
      # variances and covariance of 'method'. 'kappa' applies to the sample
      # size only, and to planned numbers of cases and controls.
      size <- planned || (!is.null(power) && !is.null(sig.level))
      if (rocs.are.paired) {
        # the curves as paired (with 'paired.na.action'), which cov pairs
        # again with all their observations
        input1 <- roc1 <- attr(rocs.are.paired, "roc1")
        input2 <- roc2 <- attr(rocs.are.paired, "roc2")
        covvar <- covvar(roc1, roc2, method,
          kappa = if (size) kappa, input1 = input1, input2 = input2,
          pairing = attr(rocs.are.paired, "pairing"), ...
        )
        # the curves compared (paired on the patients of both with Obuchowski)
        roc1 <- covvar$roc1
        roc2 <- covvar$roc2
      } else {
        covvar <- covvar_unpaired(roc1, roc2, method, kappa = kappa, size = size, ...)
      }
      # Unpaired curves of different sizes have two numbers: the variances
      # are for those of roc1
      if (is.null(kappa)) {
        kappa <- covvar$n[["controls"]][1] / covvar$n[["cases"]][1]
      }
      if (!planned) {
        ncontrols <- covvar$n[["controls"]]
        ncases <- covvar$n[["cases"]]
      } else if (is.null(ncases)) {
        ncases <- ncontrols / kappa
      } else if (is.null(ncontrols)) {
        ncontrols <- kappa * ncases
      }
      solved <- power_roc_test_solve(ncases[1], sig.level, power,
        v0 = var0.delta.covvar(covvar), va = var_delta_covvar(covvar),
        d = covvar$auc[1] - covvar$auc[2], null = if (is.null(mu)) 0 else mu, alternative = alternative
      )
      sig.level <- solved$sig.level
      power <- solved$power
      if (!is.null(solved$nd)) {
        ncases <- solved$nd
        ncontrols <- kappa * ncases
      }
      # The AUCs that were compared
      roc1$auc[] <- covvar$auc[1]
      roc2$auc[] <- covvar$auc[2]
      return(structure(c(list(ncases = ncases, ncontrols = ncontrols, auc1 = roc1$auc, auc2 = roc2$auc), if (!is.null(mu)) list(mu = mu), list(sig.level = sig.level, power = power, alternative = alternative, method = power_roc_test_title(covvar$method, two = TRUE, paired = rocs.are.paired))), class = "power.htest"))
    } else {
      roc_utils_stop_if_not_curve(roc2, "roc2")
    }
  } else {
    if (isTRUE(paired)) {
      stop("'roc2' is missing for paired test")
    }
    observed <- power_roc_test_observed(roc1)
    if (planned && is.null(kappa)) {
      kappa <- length(observed$controls) / length(observed$cases)
    }
    if (!planned) {
      ncontrols <- length(observed$controls)
      ncases <- length(observed$cases)
    } else if (is.null(ncases)) {
      ncases <- ncontrols / kappa
    } else if (is.null(ncontrols)) {
      ncontrols <- kappa * ncases
    }
    # 'kappa' applies to the sample size only, and to planned numbers
    size <- if (ci) !is.null(width) else !is.null(power) && !is.null(sig.level)
    if (is.null(kappa) || !(planned || size)) {
      kappa <- ncontrols / ncases
    }
    if (size) {
      ncontrols <- ncases <- NULL
    }
    if (isTRUE(method %in% c("obuchowski", "hanley.mcneil.exp"))) {
      if (method == "hanley.mcneil.exp") {
        hanley_mcneil_stop_if_unsupported(roc1, call = NULL)
      } else if (inherits(roc1, "smooth.roc")) {
        stop(roc_utils_no_obuchowski_smooth)
      }
      if (ci) {
        # Assigned first: its error names the function that evaluates it
        expected <- power_roc_test_expected_auc(roc1$auc, two = FALSE)
        v <- var_theta_power(as.numeric(expected), kappa, method)
        return(power_roc_test_auc_ci(roc1$auc, v, ncases, ncontrols, kappa, width, sig.level, alternative, method))
      }
      return(power.roc.test.numeric(ncontrols = ncontrols, ncases = ncases, auc1 = roc1$auc, auc2 = NULL, auc = NULL, sig.level = sig.level, power = power, alternative = alternative, kappa = kappa, method = method, ...))
    }

    if (ci) {
      variance <- var_per_case(roc1, method, kappa = kappa, ...)
      return(power_roc_test_auc_ci(roc1$auc, variance$v, ncases, ncontrols, kappa, width, sig.level, alternative, variance$method))
    }

    # Power of roc.test(roc1), which divides the difference with the
    # absence of discrimination by its standard error estimated from the
    # data: the variance of the AUC is used in both terms, as with two
    # curves (Jung, 2024, Eqs. 4-5)
    if (is.null(power) && is.null(sig.level)) {
      stop("'sig.level' or 'power' must be provided.")
    }
    variance <- var_per_case(roc1, method, kappa = kappa, ...)
    solved <- power_roc_test_solve(ncases, sig.level, power,
      v0 = variance$v, va = variance$v, d = as.numeric(roc1$auc),
      null = if (is.null(mu)) roc_utils_min_partial_auc(attr(roc1$auc, "partial.auc"), FALSE) else mu,
      alternative = alternative
    )
    sig.level <- solved$sig.level
    power <- solved$power
    if (!is.null(solved$nd)) {
      ncases <- solved$nd
      ncontrols <- kappa * ncases
    }
    return(structure(c(list(ncases = ncases, ncontrols = ncontrols, auc = roc1$auc), if (!is.null(mu)) list(mu = mu), list(sig.level = sig.level, power = power, method = power_roc_test_title(variance$method, two = FALSE))), class = "power.htest"))
  }
}

# The title of the result: the test of roc.test whose power is computed
# (Obuchowski's method and Hanley and McNeil's exponential model are no test
# of roc.test: their null variance is that of no difference), named as
# power.t.test does
power_roc_test_title <- function(method, two, paired = FALSE) {
  sprintf(
    "%s for %s %s%sROC curve%s power calculation",
    c(
      delong = "DeLong's test", bootstrap = "Bootstrap test", ml = "Wald test", obuchowski = "Obuchowski's method",
      hanley.mcneil = "Hanley and McNeil's test", hanley.mcneil.exp = "Hanley and McNeil's method with the exponential model"
    )[[method]],
    if (two) "two" else "one",
    if (paired) "correlated " else "",
    if (method == "ml") "binormal " else "",
    if (two) "s" else ""
  )
}

# v: n_cases * var(roc), a function of the ratio of controls to cases only
# kappa: the ratio at which it is computed (defaults to the observed one)
# method: the method of the variance
var_per_case <- function(roc, method, kappa = NULL, ...) {
  observed <- power_roc_test_observed(roc)
  ncases <- length(observed$cases)
  v <- var(roc, method = method, ...) * ncases
  if (is.null(method)) {
    # the method var() chose
    method <- if (roc_utils_has_ml(roc)) {
      "ml"
    } else if (inherits(roc, "smooth.roc") || has.partial.auc(roc$auc)) {
      "bootstrap"
    } else {
      "delong"
    }
  }
  if (!is.null(kappa) && kappa != length(observed$controls) / ncases) {
    if (method == "delong") {
      v <- var_per_case_delong(roc, kappa)
    } else {
      power_roc_test_warn_kappa(method)
    }
  }
  list(v = v, method = method)
}

# n_cases * var(roc) of DeLong with kappa controls per case:
# var(X) + var(Y) / kappa (structural components)
var_per_case_delong <- function(roc, kappa) {
  V <- delongPlacements(roc)
  var(V$X) + var(V$Y) / kappa
}

power.roc.test.numeric <- function(auc1 = NULL, auc2 = NULL, ncontrols = NULL, ncases = NULL, sig.level = 0.05, power = NULL, kappa = 1, alternative = c("two.sided", "one.sided"), mu = NULL,
                                   method = c("obuchowski", "hanley.mcneil.exp"), ..., auc = NULL,
                                   sensitivity1 = NULL, sensitivity2 = NULL, specificity1 = NULL, specificity2 = NULL,
                                   disagreement = NULL, width = NULL, prevalence = NULL) {
  # The arguments after '...' are matched by their exact names only: the
  # abbreviations of 'sig.level' and 'power' stay unambiguous
  rates <- list(sensitivity1 = sensitivity1, sensitivity2 = sensitivity2, specificity1 = specificity1, specificity2 = specificity2)
  rates <- rates[!vapply(rates, is.null, logical(1))]
  if (length(rates) == 0) {
    given <- c(disagreement = !is.null(disagreement), prevalence = !is.null(prevalence))
    if (any(given)) {
      stop(sprintf("%s can only be given with sensitivities or specificities.", paste0("'", names(given)[given], "'", collapse = ", ")))
    }
  } else {
    # Expected sensitivities or specificities
    rate <- unique(sub("[12]$", "", names(rates)))
    if (length(rate) == 2) {
      stop("Sensitivities and specificities cannot both be given: the cases and the controls are computed separately.")
    }
    first <- paste0(rate, 1)
    if (!first %in% names(rates)) {
      stop(sprintf("'%s' must be provided with '%s2'.", first, rate))
    }
    given <- c(
      auc1 = !is.null(auc1), auc2 = !is.null(auc2), auc = !is.null(auc), kappa = !missing(kappa), method = !missing(method),
      ncontrols = rate == "sensitivity" && !is.null(ncontrols), ncases = rate == "specificity" && !is.null(ncases)
    )
    if (any(given)) {
      stop(sprintf("%s cannot be given with '%s'.", paste0("'", names(given)[given], "'", collapse = ", "), first))
    }
    for (name in names(rates)) {
      if (!roc_utils_is_single_number(rates[[name]]) || rates[[name]] < 0 || rates[[name]] > 1) {
        stop(sprintf("'%s' must be a single number ranging from 0 to 1", name))
      }
    }
    power_roc_test_warn_ignored(...)
    if (!is.null(power) && (!roc_utils_is_single_number(power) || power < 0 || power > 1)) {
      stop("'power' must be a single number ranging from 0 to 1")
    }
    if (!is.null(sig.level) && (!roc_utils_is_single_number(sig.level) || sig.level < 0 || sig.level > 1)) {
      stop("'sig.level' must be a single number ranging from 0 to 1")
    }
    result <- power_roc_test_rates(rate, unlist(rates, use.names = FALSE), if (rate == "sensitivity") ncases else ncontrols,
      sig.level, power, match.arg(alternative),
      mu = mu, disagreement = disagreement, width = width, ci = !missing(width), prevalence = prevalence
    )
    return(result)
  }
  # Superseded 'auc': after '...', it is matched by its exact name only
  auc.name <- if (is.null(auc)) "auc1" else "auc"
  if (!is.null(auc)) {
    if (!is.null(auc1)) {
      stop("'auc' and 'auc1' cannot both be given.")
    }
    auc1 <- auc
  }
  roc_test_stop_if_mu(mu, "power.roc.test without a ROC curve")
  # "hanley.mcneil" counts Q1 and Q2 on a curve: matched as with a curve,
  # so that it and its abbreviations are not taken for "hanley.mcneil.exp"
  method <- if (missing(method)) "obuchowski" else match.arg(method, c("obuchowski", hanley_mcneil_methods))
  if (method == "hanley.mcneil") {
    stop("method = \"hanley.mcneil\" requires a ROC curve. Use method = \"hanley.mcneil.exp\" or \"obuchowski\" instead.")
  }
  if (!is.null(ncases) && (!roc_utils_is_single_number(ncases) || ncases < 0)) {
    stop("'ncases' must be a single positive number")
  }
  if (!is.null(ncontrols) && (!roc_utils_is_single_number(ncontrols) || ncontrols < 0)) {
    stop("'ncontrols' must be a single positive number")
  }
  if (!is.null(kappa) && (!roc_utils_is_single_number(kappa) || kappa < 0)) {
    stop("'kappa' must be a single positive number")
  }
  if (!is.null(power) && (!roc_utils_is_single_number(power) || power < 0 || power > 1)) {
    stop("'power' must be a single number ranging from 0 to 1")
  }
  if (!is.null(sig.level) && (!roc_utils_is_single_number(sig.level) || sig.level < 0 || sig.level > 1)) {
    stop("'sig.level' must be a single number ranging from 0 to 1")
  }
  two <- !is.null(auc2)
  if (two && is.null(auc1)) {
    stop("'auc1' must be provided with 'auc2'.")
  }
  auc1 <- power_roc_test_expected_auc(auc1, two)
  auc2 <- power_roc_test_expected_auc(auc2, two)
  auc <- auc1

  if (is.null(ncontrols) && !is.null(ncases) && !is.null(kappa)) {
    ncontrols <- kappa * ncases
  } else if (is.null(ncases) && !is.null(ncontrols) && !is.null(kappa)) {
    ncases <- ncontrols / kappa
  }

  alternative <- match.arg(alternative)
  if (!missing(width)) {
    if (two) {
      stop("'width' is only available for one ROC curve.")
    }
    if (is.null(auc)) {
      stop("'auc1' must be provided with 'width'.")
    }
    if (!roc_utils_is_single_number(auc) || auc < 0 || auc > 1) {
      stop(sprintf("'%s' must be a single number ranging from 0 to 1", auc.name))
    }
    power_roc_test_check_width(width, !is.null(ncases) || !is.null(ncontrols), sig.level, power, mu, power_roc_test_auc_numbers)
    if (is.null(width)) {
      if (is.null(ncontrols) || is.null(ncases)) {
        stop("'ncontrols' and 'ncases' (or one of these with 'kappa') must be provided.")
      }
      kappa <- ncontrols / ncases
    } else if (is.null(kappa)) {
      stop("'kappa' must be provided.")
    }
    return(power_roc_test_auc_ci(auc, var_theta_power(auc, kappa, method), ncases, ncontrols, kappa, width, sig.level, alternative, method))
  }
  if (alternative == "two.sided" && !is.null(sig.level)) {
    sig.level <- sig.level / 2
  }

  if (is.null(auc)) {
    if (is.null(ncontrols) || is.null(ncases)) {
      stop("'ncontrols' and 'ncases' (or one of these with 'kappa') or 'auc1' must be provided.")
    } else if (is.null(power)) {
      stop("'power' or 'auc1' must be provided.")
    } else if (is.null(sig.level)) {
      stop("'sig.level' or 'auc1' must be provided.")
    }
    kappa <- ncontrols / ncases
    zalpha <- qnorm(1 - sig.level)
    zbeta <- qnorm(power)

    tryCatch(
      root <- uniroot(power_roc_test_optimize_auc_function, interval = c(0.5, 1 - tolerance_power_auc), ncontrols = ncontrols, ncases = ncases, zalpha = zalpha, zbeta = zbeta, method = method),
      error = function(e) {
        stop(sprintf("AUC could not be solved:\n%s", e))
      }
    )
    auc <- root$root
  } else if (is.null(ncases) && is.null(ncontrols)) {
    if (is.null(power)) {
      stop("'power' or 'ncontrols' and 'ncases' (or one of these with 'kappa') must be provided.")
    } else if (is.null(kappa)) {
      stop("'kappa' must be provided.")
    } else if (is.null(auc)) {
      stop("'auc1' or 'ncases' and 'ncontrols' must be provided.")
    } else if (is.null(sig.level)) {
      stop("'sig.level' or 'ncases' and 'ncontrols' must be provided.")
    }

    v <- var_auc_power(auc1, auc2, kappa, method)
    ncases <- solve_nd(
      zalpha = qnorm(1 - sig.level),
      zbeta = qnorm(power),
      v0 = v$v0,
      va = v$va,
      delta = v$delta
    )
    ncontrols <- kappa * ncases
  } else if (is.null(power)) {
    if (is.null(ncontrols) || is.null(ncases)) {
      stop("'ncontrols' and 'ncases' (or one of these with 'kappa') must be provided.")
    } else if (is.null(auc)) {
      stop("'auc1' or 'power' must be provided.")
    } else if (is.null(sig.level)) {
      stop("'sig.level' or 'power' must be provided.")
    }

    kappa <- ncontrols / ncases
    v <- var_auc_power(auc1, auc2, kappa, method)
    zbeta <- solve_zbeta(
      nd = ncases,
      zalpha = qnorm(1 - sig.level),
      v0 = v$v0,
      va = v$va,
      delta = v$delta
    )
    power <- pnorm(zbeta)
  } else if (is.null(sig.level)) {
    if (is.null(ncontrols) || is.null(ncases)) {
      stop("'ncontrols' and 'ncases' (or one of these with 'kappa') must be provided.")
    } else if (is.null(auc)) {
      stop("'auc1' or 'sig.level' must be provided.")
    } else if (is.null(power)) {
      stop("'power' or 'sig.level' must be provided.")
    }

    kappa <- ncontrols / ncases
    v <- var_auc_power(auc1, auc2, kappa, method)
    zalpha <- solve_zalpha(
      nd = ncases,
      zbeta = qnorm(power),
      v0 = v$v0,
      va = v$va,
      delta = v$delta
    )
    sig.level <- 1 - pnorm(zalpha)
  } else {
    stop("One of 'power', 'sig.level', 'auc1', or both 'ncases' and 'ncontrols' must be NULL.")
  }
  if (alternative == "two.sided") {
    sig.level <- sig.level * 2
  }
  aucs <- if (two) list(auc1 = auc1, auc2 = auc2) else list(auc = auc)
  # as power.roc.test of two curves
  alternative <- if (two) list(alternative = alternative)
  return(structure(c(list(ncases = ncases, ncontrols = ncontrols), aucs, list(sig.level = sig.level, power = power), alternative, list(method = power_roc_test_title(method, two = two))), class = "power.htest"))
}

# The value of an expected AUC (NULL stays NULL) given as a number or as the
# AUC of a curve
# two: TRUE for the AUCs of two curves
power_roc_test_expected_auc <- function(auc, two) {
  roc_utils_stop_if_pr_area(auc, "power.roc.test")
  if (!is.null(auc) && inherits(auc, "basic.auc")) {
    # The formulas without a curve are for the full AUC
    if (has.partial.auc(auc)) {
      stop(simpleError(sprintf("Power calculation for %s is only available for the full AUC.", if (two) "two ROC curves" else "one ROC curve"), sys.call(-1)))
    }
    # The auc of a percent curve is on the 0-100 scale. That of a curve
    # without observations is only its value.
    auc <- if (inherits(auc, "auc")) roc_utils_unpercent(auc) else as.numeric(auc) / ifelse(attr(auc, "percent"), 100, 1)
  }
  auc
}

# The variances per case under the null (v0) and alternative (va)
# hypotheses, and the difference to detect (delta), of the expected AUC
# auc1 of one curve against 0.5, or of the expected AUCs auc1 and auc2 of
# two unpaired curves, with kappa controls per case. With two curves, both
# have the AUC of the first under the null hypothesis:
# - "hanley.mcneil.exp": Equation 3 of Hanley and McNeil (1982, p. 35);
# - "obuchowski": Formula 2 of Obuchowski and McClish (1997, p. 1530) for
#   the full AUC, with B = 1 and A derived from the AUC as in their
#   Example 2 (pp. 1539-1540), without covariance for unpaired curves. Their
#   Equation 4, of which Equation 3 of Obuchowski et al. (2004) used for one
#   curve is the case B = 1 with rounded constants.
var_auc_power <- function(auc1, auc2, kappa, method) {
  theta1 <- as.numeric(auc1)
  if (is.null(auc2)) {
    return(list(v0 = var_theta_power(0.5, kappa, method), va = var_theta_power(theta1, kappa, method), delta = theta1 - 0.5))
  }
  theta2 <- as.numeric(auc2)
  v <- function(theta) {
    if (method == "obuchowski") var_params_obuchowski(sqrt(2) * qnorm(theta), 1, kappa) else var_theta_hanley_mcneil(theta, kappa)
  }
  list(v0 = 2 * v(theta1), va = v(theta1) + v(theta2), delta = theta1 - theta2)
}

# n_cases * var of the AUC theta with kappa controls per case, for the power
# of one curve: Obuchowski et al. (2004), Eq. 3, or Hanley and McNeil (1982),
# Eq. 2 in Formula 1. At theta = 0.5, the variance under the null hypothesis.
var_theta_power <- function(theta, kappa, method) {
  if (method == "obuchowski") var_theta_obuchowski(theta, kappa) else var_theta_hanley_mcneil(theta, kappa)
}

# Warns of the arguments in '...' where nothing takes them
power_roc_test_warn_ignored <- function(...) {
  if (length(list(...)) > 0) {
    warning(paste("The following arguments were ignored:", paste(names(list(...)), collapse = ", ")), call. = FALSE)
  }
}

# The numbers of an AUC in the messages of power_roc_test_check_width
power_roc_test_auc_numbers <- "'ncases' (or 'ncontrols')"

# Checks the arguments of the sample size of a confidence interval
# has.n: whether the sample size is known
# numbers: its arguments, for the message
power_roc_test_check_width <- function(width, has.n, sig.level, power, mu, numbers) {
  if (!is.null(mu) || !is.null(power)) {
    stop("'mu' and 'power' must be NULL with 'width'.", call. = FALSE)
  }
  if (is.null(sig.level)) {
    stop("'sig.level' must be provided with 'width'.", call. = FALSE)
  }
  if (has.n != is.null(width)) {
    stop(sprintf("Exactly one of %s and 'width' must be NULL.", numbers), call. = FALSE)
  }
  if (!is.null(width) && (!roc_utils_is_single_number(width) || width <= 0)) {
    stop("'width' must be a single positive number", call. = FALSE)
  }
}

# The sample size n or the half-width 'width', whichever is NULL, of the Wald
# confidence interval of level 1 - sig.level of an estimate of variance v / n:
# n = z^2 v / width^2 (Zhou et al., 2011, Eq. 6.2, p. 195)
power_roc_test_solve_width <- function(n, width, v, sig.level, alternative) {
  z <- qnorm(1 - sig.level / if (alternative == "two.sided") 2 else 1)
  # A one-sided interval of level below 0.5 has no width
  z[which(z < 0)] <- NaN
  if (is.null(n)) {
    n <- z^2 * v / width^2
  } else {
    width <- z * sqrt(v / n)
  }
  list(n = n, width = width)
}

# The sample size or the half-width of the confidence interval of one AUC
# (Zhou et al., 2011, pp. 196-198)
# v: n_cases * var(auc) with kappa controls per case, of the variance 'method'
# ncases, ncontrols: NULL to compute them
power_roc_test_auc_ci <- function(auc, v, ncases, ncontrols, kappa, width, sig.level, alternative, method) {
  solved <- power_roc_test_solve_width(ncases, width, v, sig.level, alternative)
  variance <- c(
    delong = "DeLong", bootstrap = "bootstrap", ml = "maximum-likelihood", obuchowski = "Obuchowski",
    hanley.mcneil = "Hanley and McNeil", hanley.mcneil.exp = "Hanley and McNeil's exponential model"
  )[[method]]
  structure(list(
    ncases = solved$n, ncontrols = if (is.null(ncontrols)) kappa * solved$n else ncontrols,
    auc = auc, width = solved$width, sig.level = sig.level, alternative = alternative,
    method = sprintf("Confidence interval of one AUC sample size calculation (%s variance)", variance)
  ), class = "power.htest")
}

# The power of tests of sensitivities or specificities at fixed thresholds
# (rate = "sensitivity" or "specificity"), which are proportions of the cases
# or of the controls, or the sample size of their confidence interval.
# rates: the expected rate of one test, or those of two tests
# n: the number of cases (sensitivity) or controls (specificity)
# The one of n, sig.level and power that is NULL is solved with
# power_roc_test_solve(), from the variances per observation under the null
# (v0) and alternative (va) hypotheses:
# - one rate against the value 'mu': v0 = mu (1 - mu) and
#   va = rate (1 - rate), the binomial variance V = theta (1 - theta) in
#   formula T1 of Obuchowski (1998, pp. 373 and 377);
# - two unpaired rates, with n for each test: v0 = 2 m (1 - m) with m their
#   mean, and va = rate1 (1 - rate1) + rate2 (1 - rate2) (Obuchowski, 1998,
#   Eq. 4.2, p. 378: the sample size without continuity correction). With
#   the numbers n1 and n2 of the two tests in n (one of them NA to compute
#   it), n of the formula is such that n2 = n n1 / (2 n1 - n) (Eq. 4.3,
#   p. 378, where n has the continuity correction; without it in Eq. 6.17
#   of Zhou et al., 2011, p. 206), i.e. n = 2 n1 n2 / (n1 + n2);
# - two paired rates, with the probability 'disagreement' (psi) that the
#   two tests disagree: v0 = psi and va = psi - delta^2, for McNemar's test
#   (Connor, 1987, Eqs. 2 and 3, p. 208). psi ranges from |delta| to
#   rate1 + rate2 or 2 - rate1 - rate2, whichever is smaller (p. 209).
# ci = TRUE: n or the half-width 'width' of the confidence interval of level
# 1 - sig.level of one rate instead, whichever is NULL:
# n = z^2 rate (1 - rate) / width^2 (Buderer, 1996, Steps 2 and 4,
# pp. 897-898).
# 'prevalence' adds the total number of patients: n / prevalence for a
# sensitivity, n / (1 - prevalence) for a specificity (Steps 3 and 5,
# p. 898).
power_roc_test_rates <- function(rate, rates, n, sig.level, power, alternative,
                                 mu = NULL, disagreement = NULL, width = NULL, ci = FALSE, prevalence = NULL) {
  two <- length(rates) == 2
  n.name <- if (rate == "sensitivity") "ncases" else "ncontrols"
  plural <- if (rate == "sensitivity") "sensitivities" else "specificities"
  if (!is.null(prevalence) && (!roc_utils_is_single_number(prevalence) || prevalence <= 0 || prevalence >= 1)) {
    stop("'prevalence' must be a single number between 0 and 1.", call. = FALSE)
  }
  if (!two && !is.null(disagreement)) {
    stop(sprintf("'disagreement' needs two %s.", plural), call. = FALSE)
  }
  unpaired <- two && is.null(disagreement)
  # The numbers of two unpaired tests
  numbers <- if (unpaired && length(n) == 2) n
  if (!is.null(numbers)) {
    if (!is.numeric(n) || sum(is.na(n)) > 1 || any(n <= 0, na.rm = TRUE)) {
      stop(sprintf("'%s' must be one positive number, or two for unpaired tests, of which one can be NA.", n.name), call. = FALSE)
    }
    n <- if (anyNA(n)) NULL else 2 / sum(1 / n)
  } else if (!is.null(n) && (!roc_utils_is_single_number(n) || n <= 0)) {
    stop(sprintf(
      if (unpaired) "'%s' must be one positive number, or two for unpaired tests, of which one can be NA." else "'%s' must be a single positive number",
      n.name
    ), call. = FALSE)
  }
  values <- if (two) stats::setNames(as.list(rates), paste0(rate, 1:2)) else stats::setNames(list(rates), rate)
  note <- NULL
  if (ci) {
    if (two) {
      stop(sprintf("'width' is only available for one %s.", rate), call. = FALSE)
    }
    power_roc_test_check_width(width, !is.null(n), sig.level, power, mu, sprintf("'%s'", n.name))
    solved <- power_roc_test_solve_width(n, width, rates * (1 - rates), sig.level, alternative)
    n <- solved$n
    values$width <- solved$width
    title <- sprintf("Confidence interval of one %s sample size calculation", rate)
  } else {
    if (!two) {
      if (is.null(mu)) {
        stop(sprintf("'mu' (the %s under the null hypothesis) or 'width' must be provided for one %s.", rate, rate), call. = FALSE)
      }
      if (!roc_utils_is_single_number(mu) || mu < 0 || mu > 1) {
        stop(sprintf("'mu' must be a single %s.", rate), call. = FALSE)
      }
      v0 <- mu * (1 - mu)
      va <- rates * (1 - rates)
      d <- rates
      values$mu <- mu
      title <- sprintf("Test of a proportion for one %s power calculation", rate)
    } else {
      roc_test_stop_if_mu(mu, paste("two", plural))
      d <- rates[1] - rates[2]
      if (is.null(disagreement)) {
        v0 <- 2 * mean(rates) * (1 - mean(rates))
        va <- sum(rates * (1 - rates))
        title <- sprintf("Test of two proportions for two unpaired %s power calculation", plural)
        if (is.null(numbers)) {
          note <- sprintf("%s is the number for *each* test", n.name)
        }
      } else {
        bounds <- c(abs(d), min(sum(rates), 2 - sum(rates)))
        if (!roc_utils_is_single_number(disagreement) ||
          disagreement < bounds[1] - tolerance_disagreement || disagreement > bounds[2] + tolerance_disagreement) {
          stop(sprintf(
            "'disagreement' must be a single number ranging from %s to %s for these %s.",
            format(bounds[1]), format(bounds[2]), plural
          ), call. = FALSE)
        }
        v0 <- disagreement
        va <- disagreement - d^2
        values$disagreement <- disagreement
        title <- sprintf("McNemar's test for two paired %s power calculation", plural)
      }
    }
    if (sum(is.null(n), is.null(power), is.null(sig.level)) != 1) {
      stop(sprintf("Exactly one of '%s', 'power' and 'sig.level' must be NULL.", n.name), call. = FALSE)
    }
    solved <- power_roc_test_solve(n, sig.level, power, v0 = v0, va = va, d = d, null = if (two) 0 else mu, alternative = alternative)
    sig.level <- solved$sig.level
    power <- solved$power
    if (!is.null(solved$nd)) {
      n <- solved$nd
    }
    if (!is.null(numbers)) {
      if (anyNA(numbers)) {
        fixed <- numbers[!is.na(numbers)]
        other <- 1 / (2 / n - 1 / fixed)
        # No number for the other test reaches the power
        other[which(other < 0)] <- NaN
        numbers[is.na(numbers)] <- other
      }
      n <- numbers
    }
  }
  total <- if (!is.null(prevalence)) {
    list(n = n / if (rate == "sensitivity") prevalence else 1 - prevalence, prevalence = prevalence)
  }
  structure(c(
    stats::setNames(list(n), n.name), total, values,
    list(sig.level = sig.level), if (!ci) list(power = power), list(alternative = alternative, method = title),
    if (!is.null(note)) list(note = note)
  ), class = "power.htest")
}

# The threshold of the curve number i of power.roc.test, checked, as the
# value that its observations are compared to: the threshold of a numeric
# predictor, or the rank of that of an ordered predictor
power_roc_test_threshold <- function(roc, threshold, i) {
  if (roc_utils_is_ordered_roc(roc)) {
    if (length(threshold) != 1 || is.na(threshold) || !(is.character(threshold) || is.ordered(threshold))) {
      stop(sprintf("The threshold of roc%d must be a single level of its ordered predictor, as character or ordered.", i), call. = FALSE)
    }
    return(roc_utils_threshold_rank(roc$thresholds[roc_utils_thr_idx(roc, threshold)], roc$direction))
  }
  if (!is.numeric(threshold) || length(threshold) != 1 || is.na(threshold)) {
    stop(sprintf("The threshold of roc%d must be a single number.", i), call. = FALSE)
  }
  threshold
}

# The sensitivities or specificities ('rate') of the one or two empirical
# curves 'rocs' at the fixed 'thresholds' (power_roc_test_threshold), with the
# number n of cases or controls they come from (that of each curve if it
# differs between unpaired curves). Paired curves (are.paired, from roc_utils_paired) are
# compared on the patients in both curves, with the proportion of them on
# which the two tests disagree.
power_roc_test_curve_rates <- function(rocs, are.paired, thresholds, rate) {
  class <- if (rate == "sensitivity") "cases" else "controls"
  # Whether the test is positive for the observations of the curve i
  positive <- function(i, observations) {
    if (roc_utils_is_ordered_roc(rocs[[i]])) {
      observations <- as.integer(observations)
    }
    if (rocs[[i]]$direction == "<") observations >= thresholds[[i]] else observations <= thresholds[[i]]
  }
  if (are.paired) {
    rocs <- attributes(are.paired)[c("roc1", "roc2")]
    pairing <- attr(are.paired, "pairing")[[class]]
    pairing <- pairing[stats::complete.cases(pairing), , drop = FALSE]
    results <- lapply(1:2, function(i) positive(i, rocs[[i]][[class]][pairing[, i]]))
  } else {
    results <- lapply(seq_along(rocs), function(i) positive(i, rocs[[i]][[class]]))
  }
  n <- lengths(results)
  list(
    rates = vapply(results, function(result) mean(result == (rate == "sensitivity")), numeric(1)),
    disagreement = if (are.paired) mean(results[[1]] != results[[2]]),
    n = unique(n)
  )
}

power.roc.test.list <- function(parslist, ncontrols = NULL, ncases = NULL, sig.level = 0.05, power = NULL, kappa = 1, alternative = c("two.sided", "one.sided"), ...) {
  if (!is.null(ncases) && (!roc_utils_is_single_number(ncases) || ncases < 0)) {
    stop("'ncases' must be a single positive number")
  }
  if (!is.null(ncontrols) && (!roc_utils_is_single_number(ncontrols) || ncontrols < 0)) {
    stop("'ncontrols' must be a single positive number")
  }
  if (!is.null(kappa) && (!roc_utils_is_single_number(kappa) || kappa < 0)) {
    stop("'kappa' must be a single positive number")
  }
  if (!is.null(power) && (!roc_utils_is_single_number(power) || power < 0 || power > 1)) {
    stop("'power' must be a single number ranging from 0 to 1")
  }
  if (!is.null(sig.level) && (!roc_utils_is_single_number(sig.level) || sig.level < 0 || sig.level > 1)) {
    stop("'sig.level' must be a single number ranging from 0 to 1")
  }


  if (is.null(ncontrols) && !is.null(ncases) && !is.null(kappa)) {
    ncontrols <- kappa * ncases
  } else if (is.null(ncases) && !is.null(ncontrols) && !is.null(kappa)) {
    ncases <- ncontrols / kappa
  }

  power_roc_test_warn_ignored(...)

  alternative <- match.arg(alternative)
  if (alternative == "two.sided" && !is.null(sig.level)) {
    sig.level <- sig.level / 2
  }

  required <- c("A1", "B1", "A2", "B2", "rn", "ra", "delta")
  if (any(!required %in% names(parslist))) {
    stop(paste("Missing parameter(s):", paste(required[!required %in% names(parslist)], collapse = ", ")))
  }
  # Partial AUC: all four FPR bounds are needed, in any order within a curve.
  # The Obuchowski formulas expect the upper bound first.
  fpr.names <- c("FPR11", "FPR12", "FPR21", "FPR22")
  fpr.given <- !vapply(fpr.names, function(name) is.null(parslist[[name]]), logical(1))
  if (any(fpr.given)) {
    if (!all(fpr.given)) {
      stop(paste("Missing parameter(s) for partial AUC:", paste(fpr.names[!fpr.given], collapse = ", ")))
    }
    fpr1 <- c(parslist$FPR11, parslist$FPR12)
    fpr2 <- c(parslist$FPR21, parslist$FPR22)
    parslist$FPR11 <- max(fpr1)
    parslist$FPR12 <- min(fpr1)
    parslist$FPR21 <- max(fpr2)
    parslist$FPR22 <- min(fpr2)
    # The null hypothesis is defined for one FPR range only
    if (parslist$FPR11 != parslist$FPR21 || parslist$FPR12 != parslist$FPR22) {
      stop("The FPR ranges of the two ROC curves must be identical.")
    }
  }

  if (is.null(ncases) && is.null(ncontrols)) {
    if (is.null(power)) {
      stop("'power' or 'ncontrols' and 'ncases' (or one of these with 'kappa') must be provided.")
    } else if (is.null(kappa)) {
      stop("'kappa' must be provided.")
    } else if (is.null(sig.level)) {
      stop("'sig.level' or 'ncases' and 'ncontrols' must be provided.")
    }

    zalpha <- qnorm(1 - sig.level)
    zbeta <- qnorm(power)
    ncases <- ncases.obuchowski.params(parslist, zalpha, zbeta, kappa)
    ncontrols <- kappa * ncases
  } else if (is.null(power)) {
    if (is.null(ncontrols) || is.null(ncases)) {
      stop("'ncontrols' and 'ncases' (or one of these with 'kappa') must be provided.")
    } else if (is.null(sig.level)) {
      stop("'sig.level' or 'power' must be provided.")
    }
    kappa <- ncontrols / ncases

    zalpha <- qnorm(1 - sig.level)
    zbeta <- zbeta.obuchowski.params(parslist, zalpha, ncases, kappa)
    power <- pnorm(zbeta)
  } else if (is.null(sig.level)) {
    if (is.null(ncontrols) || is.null(ncases)) {
      stop("'ncontrols' and 'ncases' (or one of these with 'kappa') must be provided.")
    } else if (is.null(power)) {
      stop("'power' or 'sig.level' must be provided.")
    }
    kappa <- ncontrols / ncases

    zbeta <- qnorm(power)
    zalpha <- zalpha.obuchowski.params(parslist, zbeta, ncases, kappa)
    sig.level <- 1 - pnorm(zalpha)
  } else {
    stop("One of 'power', 'sig.level', 'auc', or both 'ncases' and 'ncontrols' must be NULL.")
  }
  if (alternative == "two.sided") {
    sig.level <- sig.level * 2
  }
  return(structure(list(ncases = ncases, ncontrols = ncontrols, sig.level = sig.level, power = power, method = power_roc_test_title("obuchowski", two = TRUE, paired = !isTRUE(all(c(parslist$rn, parslist$ra) == 0)))), class = "power.htest"))
}


#### HIDDEN FUNCTIONS ####

power_roc_test_optimize_auc_function <- function(x, ncontrols, ncases, zalpha, zbeta, method) {
  kappa <- ncontrols / ncases
  Vtheta <- var_theta_power(x, kappa, method)
  (zalpha * sqrt(var_theta_power(0.5, kappa, method)) + zbeta * sqrt(Vtheta))^2 / (x - 0.5)^2 - ncases
}

# Compute variance of a delta from a 'covvar' list (see 'covvar' below)
var_delta_covvar <- function(covvar) {
  covvar$var1 + covvar$var2 - 2 * covvar$cov12
}

# Compute variance of a delta from a 'covvar' list (see 'covvar' below)
# under the null hypothesis
# var0 is this variance with Obuchowski: both curves with the parameters of
# roc1, taken as reference.
var0.delta.covvar <- function(covvar) {
  if (!is.null(covvar$var0)) {
    covvar$var0
  } else {
    # DeLong and bootstrap: roc.test divides the difference by its standard
    # error estimated from the data, so the variance of the difference is used
    # in both terms (Jung, 2024, Eqs. 4-5)
    var_delta_covvar(covvar)
  }
}

# Variances and covariances of the binormal parameters in parslist, with
# the variance of the difference under the null hypothesis (both curves with
# the parameters of roc1) as var0
covvar_params_obuchowski <- function(parslist, kappa) {
  var1 <- var_params_obuchowski(parslist$A1, parslist$B1, kappa, parslist$FPR11, parslist$FPR12)
  cov0 <- cov_params_obuchowski(parslist$A1, parslist$B1, parslist$A1, parslist$B1, parslist$rn, parslist$ra, kappa, parslist$FPR11, parslist$FPR12, parslist$FPR11, parslist$FPR12)
  list(
    var1 = var1,
    var2 = var_params_obuchowski(parslist$A2, parslist$B2, kappa, parslist$FPR21, parslist$FPR22),
    cov12 = cov_params_obuchowski(parslist$A1, parslist$B1, parslist$A2, parslist$B2, parslist$rn, parslist$ra, kappa, parslist$FPR11, parslist$FPR12, parslist$FPR21, parslist$FPR22),
    var0 = 2 * var1 - 2 * cov0
  )
}

# Compute the number of cases with Obuchowski formula from params
ncases.obuchowski.params <- function(parslist, zalpha, zbeta, kappa) {
  covvar <- covvar_params_obuchowski(parslist, kappa)
  v0 <- var0.delta.covvar(covvar)
  va <- var_delta_covvar(covvar)
  nd <- solve_nd(
    zalpha = zalpha,
    zbeta = zbeta,
    v0 = v0, va = va,
    delta = parslist$delta
  )
  return(nd)
}

# Compute the z alpha with Obuchowski formula from params
zalpha.obuchowski.params <- function(parslist, zbeta, ncases, kappa) {
  covvar <- covvar_params_obuchowski(parslist, kappa)
  v0 <- var0.delta.covvar(covvar)
  va <- var_delta_covvar(covvar)
  zalpha <- solve_zalpha(
    nd = ncases,
    zbeta = zbeta,
    v0 = v0, va = va,
    delta = parslist$delta
  )
  return(zalpha)
}

# Compute the z beta with Obuchowski formula from params
zbeta.obuchowski.params <- function(parslist, zalpha, ncases, kappa) {
  covvar <- covvar_params_obuchowski(parslist, kappa)
  v0 <- var0.delta.covvar(covvar)
  va <- var_delta_covvar(covvar)
  zbeta <- solve_zbeta(
    nd = ncases,
    zalpha = zalpha,
    v0 = v0, va = va,
    delta = parslist$delta
  )
  return(zbeta)
}

# Solves the power of roc.test for the one of nd (the number of cases),
# sig.level and power that is NULL (nd is then returned, NULL otherwise),
# with the expected difference (or AUC of one curve) d, its variance per
# case under the null (v0) and alternative (va) hypotheses, and its value
# 'null' under the null hypothesis, or the equivalence bounds.
# Without equivalence, Formula 2 of Obuchowski and McClish (1997), with
# d - null in place of the difference (Chen et al., 2012, Eq. 5).
power_roc_test_solve <- function(nd, sig.level, power, v0, va, d, null, alternative) {
  if (alternative == "equivalence") {
    return(power_roc_test_tost(nd, sig.level, power, va, d, null))
  }
  delta <- d - null
  if (!is.null(sig.level) && alternative == "two.sided") {
    sig.level <- sig.level / 2
  }
  solved <- list(nd = NULL)
  if (is.null(power)) {
    power <- pnorm(solve_zbeta(nd = nd, zalpha = qnorm(1 - sig.level), v0 = v0, va = va, delta = delta))
  } else if (is.null(sig.level)) {
    sig.level <- 1 - pnorm(solve_zalpha(nd = nd, zbeta = qnorm(power), v0 = v0, va = va, delta = delta))
  } else {
    solved$nd <- solve_nd(zalpha = qnorm(1 - sig.level), zbeta = qnorm(power), v0 = v0, va = va, delta = delta)
  }
  if (alternative == "two.sided") {
    sig.level <- sig.level * 2
  }
  c(solved, list(sig.level = sig.level, power = power))
}

# The power of the two one-sided tests of equivalence of roc.test, with the
# equivalence bounds 'bounds' and the variance va of d per case, for the one
# of nd, sig.level and power that is NULL, as power_roc_test_solve. The
# power is P(T_L >= t and T_U <= -t), with T_L and T_U the statistics of
# the two tests (Phillips, 1990, Eqs. 3-5, p. 138). roc.test compares them
# to the normal distribution: they are then the same standard normal
# variable shifted by (d - bounds) / se, which gives
#   Phi((upper - d) / se - z) - Phi((lower - d) / se + z), or 0 if negative,
# with z the quantile 1 - sig.level of the normal distribution. Each test is
# at sig.level. The sample size and the level are found by solving this
# power (p. 141); a sample size exists only for d within the bounds.
power_roc_test_tost <- function(nd, sig.level, power, va, d, bounds) {
  tost <- function(nd, sig.level) {
    se <- sqrt(va / nd)
    z <- qnorm(1 - sig.level)
    max(0, pnorm((bounds[2] - d) / se - z) - pnorm((bounds[1] - d) / se + z))
  }
  solved <- list(nd = NULL)
  inside <- d > bounds[1] && d < bounds[2]
  if (is.null(power)) {
    power <- tost(nd, sig.level)
  } else if (is.na(va) || va <= 0) {
    # Without variance, the test rejects at any level and sample size
    # inside the bounds, and never outside. NA without a variance and NaN
    # with a negative one, as the other alternatives.
    value <- if (is.na(va)) NA_real_ else if (va < 0 || !inside) NaN else 0
    if (is.null(sig.level)) {
      sig.level <- value
    } else {
      solved$nd <- value
    }
  } else if (is.null(sig.level)) {
    # the power increases from 0 at sig.level = 0 to 1 at sig.level = 1
    sig.level <- stats::uniroot(function(alpha) tost(nd, alpha) - power, c(0, 1), tol = 1e-12)$root
  } else if (!inside || power <= max(0, 2 * sig.level - 1)) {
    # Inside the bounds, the power increases with the sample size from
    # max(0, 2 * sig.level - 1) to 1: a power at or below that has no
    # sample size, as with the other alternatives
    solved$nd <- NaN
  } else if (power == 1 || sig.level == 0) {
    solved$nd <- Inf
  } else {
    solved$nd <- stats::uniroot(function(n) tost(n, sig.level) - power, c(1e-6, 1), extendInt = "upX", tol = 1e-10)$root
  }
  c(solved, list(sig.level = sig.level, power = power))
}

solve_zbeta <- function(nd, zalpha, v0, va, delta) {
  # Solve for z_\beta in Obuchowski formula:
  # See formula 2 in Obuchowsk & McClish 1997  (2 ROC curves)
  # or formula 2 in Obuchowski et al 2004 (1 ROC curve)
  # z_beta = (sqrt(nd * delta ^ 2) - z_alpha * sqrt(v0)) / sqrt(va)
  # @param nd: number of diseased patients (or abornmal, N_A in Obuchowsk & McClish 1997)
  # @param zalpha: upper \alpha (sig.level) percentile of the standard normal distribution
  # @param v0 the null variance associated with z_alpha
  # @param va: the alternative variance associated with z_beta
  # @param delta: the difference in AUC
  return((sqrt(nd * delta^2) - zalpha * sqrt(v0)) / sqrt(va))
}

solve_nd <- function(zalpha, zbeta, v0, va, delta) {
  # Solve for number of diseased (abnormal) patients in Obuchowski formula:
  # See formula 2 in Obuchowsk & McClish 1997  (2 ROC curves)
  # or formula 2 in Obuchowski et al 2004 (1 ROC curve)
  # @param zalpha: upper \alpha (sig.level) percentile of the standard normal distribution
  # @param zbeta: upper \beta (power) percentile of the standard normal distribution
  # @param v0 the null variance associated with z_alpha
  # @param va: the alternative variance associated with z_beta
  # @param delta: the difference in AUC
  root <- zalpha * sqrt(v0) + zbeta * sqrt(va)
  # A negative root (a power below about half the level) has no sample size
  root[which(root < 0)] <- NaN
  return(root^2 / delta^2)
}

solve_zalpha <- function(nd, zbeta, v0, va, delta) {
  # Solve for z_\alpha in Obuchowski formula:
  # See formula 2 in Obuchowsk & McClish 1997  (2 ROC curves)
  # or formula 2 in Obuchowski et al 2004 (1 ROC curve)
  # z_alpha = (sqrt(nd * delta ^ 2) - z_beta * sqrt(va)) / sqrt(v0)
  # @param nd: number of diseased patients (or abornmal, N_A in Obuchowsk & McClish 1997)
  # @param zbeta: upper \beta (power) percentile of the standard normal distribution
  # @param v0 the null variance associated with z_alpha
  # @param va: the alternative variance associated with z_beta
  # @param delta: the difference in AUC
  # Not a bug: a power the sample exceeds at any level gives a one-sided
  # level above 0.5, so a two-sided 'sig.level' above 1, as power.t.test does
  # (power.t.test(n = 5, delta = 0.01, power = 0.99, sig.level = NULL): 1.98)
  return((sqrt(nd * delta^2) - zbeta * sqrt(va)) / sqrt(v0))
}

# AUCs of two ROC curves with their variances and covariance (times the
# number of cases): var and cov, in a single run with the bootstrap, or
# the paired fit with ML
# roc1, roc2: the curves paired by power.roc.test.roc
# input1, input2: the curves as paired (with all their observations by
# default), which cov pairs again, and which the paired fit uses
# pairing: the positions of the observations of each patient in roc1 and
# roc2 (roc_utils_pair)
# kappa: ratio of controls to cases at which the variances are computed
# (defaults to the observed one)
covvar <- function(roc1, roc2, method, kappa = NULL, input1, input2, pairing, ...) {
  cov12 <- cov(input1, input2, boot.return = TRUE, method = method, paired = TRUE, ...)
  bootstrapped <- !is.null(attr(cov12, "resampled.values"))
  # ML is the other method of smoothed curves
  ml <- !bootstrapped && inherits(roc1, "smooth.roc")
  if (is.null(method)) {
    # The method cov() chose
    method <- if (bootstrapped) "bootstrap" else if (ml) "ml" else "delong"
  }
  if (method == "obuchowski") {
    # cov() compared the patients of both curves only
    rocs <- roc_utils_complete_pair(roc1, roc2)
    roc1 <- rocs[[1]]
    roc2 <- rocs[[2]]
  }
  auc <- c(as.numeric(roc1$auc), as.numeric(roc2$auc))
  observed <- power_roc_test_observed(roc1)
  n <- c(controls = length(observed$controls), cases = length(observed$cases))
  if (method %in% c("delong", "bootstrap")) {
    # the patients in either curve, as with ML
    n <- c(controls = nrow(pairing$controls), cases = nrow(pairing$cases))
  }
  if (bootstrapped) {
    var1 <- var(attr(cov12, "resampled.values")[1, ])
    var2 <- var(attr(cov12, "resampled.values")[2, ])
    attr(cov12, "resampled.values") <- NULL
  } else if (ml) {
    # roc.test compares the AUCs of the paired fit to all the observations,
    # with the covariance matrix that cov12 comes from: cov fitted the same
    # observations, and warned
    fit <- binormal_paired_fit(attr(input1, "roc"), attr(input2, "roc"), input1$binormal, input2$binormal, pairing, warn = FALSE)
    auc <- fit$auc
    # n * var is that of a study with the same proportions of paired and
    # unpaired controls and cases: the expected information is a sum of
    # terms for each of them, each multiplied by their number (Metz, Herman
    # and Roe, 1998, p. 120)
    n <- fit$n
    var1 <- fit$vcov[1, 1]
    var2 <- fit$vcov[2, 2]
  } else {
    var1 <- var(roc1, method = method, ...)
    var2 <- var(roc2, method = method, ...)
  }
  ncases <- n[["cases"]]
  covvar <- list(var1 = var1 * ncases, var2 = var2 * ncases, cov12 = cov12 * ncases)
  observed.kappa <- n[["controls"]] / ncases
  if (!is.null(kappa) && kappa != observed.kappa) {
    # Variances for a design with kappa controls per case: n_cases * var is
    # a function of kappa only
    if (method == "delong") {
      S <- delong_cov_per_case(roc1, roc2, pairing, kappa)
      covvar <- list(var1 = S[1, 1], var2 = S[2, 2], cov12 = S[1, 2])
    } else if (method == "obuchowski") {
      covvar <- list(
        var1 = var_roc_obuchowski(roc1, kappa),
        var2 = var_roc_obuchowski(roc2, kappa),
        cov12 = cov_roc_obuchowski(roc1, roc2, kappa)
      )
    } else {
      power_roc_test_warn_kappa(method)
      kappa <- observed.kappa
    }
  } else {
    kappa <- observed.kappa
  }
  if (method == "obuchowski") {
    covvar$var0 <- 2 * covvar$var1 - 2 * cov0.roc.obuchowski(roc1, roc2, kappa)
  }
  covvar$auc <- auc
  # the curves compared, with these AUCs
  covvar$roc1 <- roc1
  covvar$roc2 <- roc2
  covvar$n <- n
  covvar$method <- method
  return(covvar)
}

# The DeLong covariance matrix of two paired curves (delong_partial), times
# the number of cases M, for a design with kappa controls per case and the
# proportions of cases and of controls in either or both curves observed in
# 'pairing': M S_kl = M m_kl / (m_k m_l) xi10 + M n_kl / (n_k n_l) xi01,
# where M m_kl / (m_k m_l) = p_kl / (p_k p_l) with the proportions p of the
# cases, and M n_kl / (n_k n_l) = q_kl / (q_k q_l kappa) with those q of the
# controls.
delong_cov_per_case <- function(roc1, roc2, pairing, kappa) {
  V <- lapply(list(roc1, roc2), delongPlacements)
  if (!anyNA(unlist(pairing))) {
    # every patient in both curves: the structural components
    covariance <- stats::cov(V[[1]]$X, V[[2]]$X) + stats::cov(V[[1]]$Y, V[[2]]$Y) / kappa
    return(matrix(c(var_per_case_delong(roc1, kappa), covariance, covariance, var_per_case_delong(roc2, kappa)), 2))
  }
  terms <- delong_partial(V, pairing)
  terms$cases$xi * terms$cases$scale + terms$controls$xi * terms$controls$scale / kappa
}

# As covvar(), for two unpaired ROC curves: the variances of the unpaired
# roc.test, without covariance (Obuchowski et al., 2004, p. 1124)
# size: TRUE for the sample size, of a study with as many cases, and 'kappa'
# controls per case, for both curves (Obuchowski and McClish, 1997, p. 1531):
# the variance of each curve is multiplied by its number of cases. Otherwise
# the variances of the curves as they are are both multiplied by the number
# of cases of roc1.
covvar_unpaired <- function(roc1, roc2, method, kappa, size,
                            boot.n = 2000, boot.stratified = TRUE,
                            progress = getOption("pROCProgress", interactive()),
                            parallel = FALSE, cl = NULL, ...) {
  rocs <- list(roc1, roc2)
  observed <- lapply(rocs, power_roc_test_observed)
  ncases <- vapply(observed, function(roc) length(roc$cases), integer(1))
  ncontrols <- vapply(observed, function(roc) length(roc$controls), integer(1))
  observed.kappa <- ncontrols / ncases
  cases <- if (size) ncases else ncases[c(1, 1)]
  kappa <- if (!size) observed.kappa else rep(if (is.null(kappa)) observed.kappa[1] else kappa, 2)
  roc_utils_warn_deprecated_parallel(parallel)
  if (isTRUE(method %in% c("obuchowski", hanley_mcneil_methods))) {
    if (method == "obuchowski") {
      stop_if_different_fpr_obuchowski(roc1, roc2)
    }
    auc <- vapply(rocs, function(roc) as.numeric(roc$auc), numeric(1))
    if (method == "hanley.mcneil.exp") {
      for (roc in rocs) {
        hanley_mcneil_stop_if_unsupported(roc, call = NULL)
      }
      # The variances for large samples of Equation 3 of Hanley and McNeil
      # (1982, p. 35)
      v <- var_theta_hanley_mcneil(auc, observed.kappa) / ncases
    } else {
      # var() checks the curves
      v <- vapply(rocs, function(roc) var(roc, method = method, ...), numeric(1))
    }
  } else {
    # The method, AUCs and variances of roc.test for a list of curves
    x <- roc_utils_list_rocs(rocs, FALSE, "the power of")
    if (any(vapply(x$curves, roc_utils_is_perfect_curve, logical(1)))) {
      warning("var() of a ROC curve with AUC == 1 is always 0 and can be misleading.")
    }
    method <- roc_utils_list_method(x, method, c("delong", "bootstrap", "ml"))
    calcs <- roc_utils_list_calcs(x, method, boot.n, boot.stratified, progress, cl)
    auc <- calcs$theta
    v <- diag(calcs$S)
  }
  v <- v * cases
  if (any(kappa != observed.kappa)) {
    # n_cases * var is a function of kappa only
    if (method == "delong") {
      v <- mapply(var_per_case_delong, rocs, kappa)
    } else if (method == "obuchowski") {
      v <- mapply(var_roc_obuchowski, rocs, kappa)
    } else if (method == "hanley.mcneil.exp") {
      v <- var_theta_hanley_mcneil(auc, kappa)
    } else {
      power_roc_test_warn_kappa(method)
    }
  }
  # One number of cases and controls for curves of the same size
  each <- if (ncases[1] == ncases[2] && ncontrols[1] == ncontrols[2]) 1 else 1:2
  covvar <- list(
    var1 = v[1], var2 = v[2], cov12 = 0, auc = auc,
    n = list(controls = ncontrols[each], cases = ncases[each]), method = method
  )
  if (method == "obuchowski") {
    # roc2 with the parameters of roc1
    covvar$var0 <- v[1] + var_roc_obuchowski(roc1, kappa[2]) * cases[2] / ncases[2]
  } else if (method == "hanley.mcneil.exp") {
    # roc2 with the AUC of roc1, as 2 V1 in Equation 3
    covvar$var0 <- v[1] + var_theta_hanley_mcneil(auc[1], kappa[2]) * cases[2] / ncases[2]
  }
  covvar
}
