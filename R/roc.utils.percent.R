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

roc_utils_unpercent <- function(x) {
  UseMethod("roc_utils_unpercent")
}

roc_utils_unpercent.roc <- function(x) {
  if (x$percent) {
    # The rates of the curve built with percent = FALSE (k / n): those of the
    # percent curve (100 * k / n) divided by 100 are not always exact
    weights <- roc_utils_class_weights(x)
    fraction <- roc_cc_nochecks(x$controls, x$cases,
      percent = FALSE, direction = x$direction, smooth = FALSE, auc = FALSE,
      weights.controls = weights$controls, weights.cases = weights$cases
    )
    fields <- c("sensitivities", "specificities", "thresholds")
    x[fields] <- fraction[fields]
    x <- roc_utils_unpercent_fields(x)
    if (!is.null(x$auc)) {
      # The AUC of the converted curve, with the same specification. Only its
      # value and specification are read: not its curve. An undefined (NA)
      # corrected partial AUC stays NA.
      auc <- x$auc
      attr(auc, "roc") <- NULL
      auc <- roc_utils_unpercent(auc)
      if (is.na(auc)) {
        attr(auc, "roc") <- roc_utils_bare_curve(x)
      } else {
        auc <- do.call("auc", c(list(x), bootstrap.auc.args(auc), allow.invalid.partial.auc.correct = TRUE))
      }
      x$auc <- auc
    }
  }
  return(x)
}

roc_utils_unpercent.clustered.roc <- roc_utils_unpercent.roc

# A multiclass curve, rebuilt from its observations as a curve
roc_utils_unpercent.multiclass.roc <- function(x) {
  if (x$percent) {
    spec <- x$auc
    if (is.numeric(attr(spec, "partial.auc"))) {
      attr(spec, "partial.auc") <- attr(spec, "partial.auc") / 100
    }
    undefined <- is.na(x$auc)
    x$percent <- FALSE
    x <- multiclass_resample(x, seq_along(x$response))
    x$auc <- multiclass_auc_as(x, spec)
    if (undefined) {
      # An undefined (NA) corrected partial AUC stays NA
      x$auc[] <- NA_real_
    }
  }
  x
}
roc_utils_unpercent.mv.multiclass.roc <- roc_utils_unpercent.multiclass.roc

roc_utils_unpercent.smooth.roc <- function(x) {
  if (x$percent) {
    if (!is.null(x$auc)) {
      x$auc <- roc_utils_unpercent(x$auc)
    }
    x$sensitivities <- x$sensitivities / 100
    x$specificities <- x$specificities / 100
    x <- roc_utils_unpercent_fields(x)
    if (!is.null(attr(x, "roc"))) {
      # the curve a smoothed curve was built from
      attr(x, "roc") <- roc_utils_unpercent(attr(x, "roc"))
    }
  }
  return(x)
}

roc_utils_unpercent.clustered.smooth.roc <- roc_utils_unpercent.smooth.roc

# The fields that empirical and smoothed curves convert alike
roc_utils_unpercent_fields <- function(x) {
  x$percent <- FALSE
  if (!is.null(x$call)) {
    x$call$percent <- FALSE
  }
  if (!is.null(x$ci)) {
    x$ci <- roc_utils_unpercent(x$ci)
  }
  x
}

roc_utils_unpercent.auc <- function(x) {
  if (attr(x, "percent")) {
    newx <- x / 100
    attributes(newx) <- attributes(x)
    x <- newx
    attr(x, "percent") <- FALSE
    if (is.numeric(attr(x, "partial.auc"))) {
      attr(x, "partial.auc") <- attr(x, "partial.auc") / 100
    }
    if (!is.null(attr(x, "roc"))) {
      attr(x, "roc") <- roc_utils_unpercent(attr(x, "roc"))
    }
  }
  return(x)
}

roc_utils_unpercent.clustered.auc <- roc_utils_unpercent.auc

roc_utils_unpercent.ci.auc <- function(x) {
  if (attr(attr(x, "auc"), "percent")) {
    x[] <- x / 100
    attr(x, "auc") <- roc_utils_unpercent(attr(x, "auc"))
  }
  return(x)
}

roc_utils_unpercent.ci.thresholds <- function(x) {
  if (attr(x, "roc")$percent) {
    x$sensitivity[] <- x$sensitivity / 100
    x$specificity[] <- x$specificity / 100
    attr(x, "roc") <- roc_utils_unpercent(attr(x, "roc"))
  }
  return(x)
}

roc_utils_unpercent.ci.sp <- function(x) {
  if (attr(x, "roc")$percent) {
    x[] <- x / 100
    attr(x, "sensitivities") <- attr(x, "sensitivities") / 100
    rownames(x) <- attr(x, "sensitivities")
    attr(x, "roc") <- roc_utils_unpercent(attr(x, "roc"))
  }
  return(x)
}

roc_utils_unpercent.ci.se <- function(x) {
  if (attr(x, "roc")$percent) {
    x[] <- x / 100
    attr(x, "specificities") <- attr(x, "specificities") / 100
    rownames(x) <- attr(x, "specificities")
    attr(x, "roc") <- roc_utils_unpercent(attr(x, "roc"))
  }
  return(x)
}

# the parameters do not depend on the scale of the curve
roc_utils_unpercent.ci.parameters <- function(x) {
  attr(x, "roc") <- roc_utils_unpercent(attr(x, "roc"))
  return(x)
}

# A ci.coords cannot be converted: the callers compute on the curve, so drop it
roc_utils_unpercent.ci.coords <- function(x) {
  NULL
}
