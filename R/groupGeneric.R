# pROC: Tools Receiver operating characteristic (ROC curves) with
# (partial) area under the curve, confidence intervals and comparison.
# Copyright (C) 2014 Xavier Robin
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

# A single function for all classes: R only dispatches to the method when
# both operands have identical methods (e.g. an auc and a ci.auc)
Ops.basic.auc <- Ops.aupr <- Ops.auprg <- Ops.vus <- Ops.hum <- Ops.ci.se <- Ops.ci.sp <- Ops.ci.parameters <- Ops.ci.auc <- Ops.ci.aupr <- Ops.ci.auprg <- function(e1, e2) {
  e1 <- remove.auc.ci.attributes(e1)
  # e2 is missing for unary operators
  if (!missing(e2)) {
    e2 <- remove.auc.ci.attributes(e2)
  }
  NextMethod()
}

Math.basic.auc <- Math.aupr <- Math.auprg <- Math.vus <- Math.hum <- function(x, ...) {
  attributes(x) <- NULL
  NextMethod()
}


Math.ci.se <- Math.ci.sp <- Math.ci.parameters <- Math.ci.auc <- Math.ci.aupr <- Math.ci.auprg <- function(x, ...) {
  x <- remove.ci.attributes(x)
  NextMethod()
}

remove.auc.ci.attributes <- function(x) {
  if (inherits(x, c("basic.auc", "aupr", "auprg", "vus", "hum"))) {
    attributes(x) <- NULL
  } else if (inherits(x, c("ci.se", "ci.sp", "ci.parameters", "ci.auc", "ci.aupr", "ci.auprg"))) {
    x <- remove.ci.attributes(x)
  }
  return(x)
}

remove.ci.attributes <- function(ci) {
  attr(ci, "conf.level") <- NULL
  attr(ci, "sides") <- NULL
  attr(ci, "boot.n") <- NULL
  attr(ci, "boot.stratified") <- NULL
  attr(ci, "specificities") <- NULL
  attr(ci, "sensitivities") <- NULL
  attr(ci, "roc") <- NULL
  attr(ci, "method") <- NULL
  attr(ci, "scale") <- NULL
  attr(ci, "auc") <- NULL
  attr(ci, "aupr") <- NULL
  attr(ci, "auprg") <- NULL
  class(ci) <- class(ci)[-(1:2)]
  return(ci)
}
