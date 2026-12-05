# pROC: Tools Receiver operating characteristic (ROC curves) with
# (partial) area under the curve, confidence intervals and comparison.
# Copyright (C) 2026 Xavier Robin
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

ci.aupr <- function(...) {
  UseMethod("ci.aupr")
}

ci.auprg <- function(...) {
  UseMethod("ci.auprg")
}

ci.aupr.roc <- function(roc, ...) {
  ci.aupr(aupr(roc), ...)
}

ci.auprg.roc <- function(roc, ...) {
  ci.auprg(auprg(roc), ...)
}

ci.aupr.aupr <- function(aupr,
                         conf.level = 0.95,
                         method = "bootstrap",
                         boot.n = 2000,
                         boot.stratified = TRUE,
                         progress = getOption("pROCProgress", interactive()),
                         cl = NULL,
                         sides = c("two.sided", "lower", "upper"),
                         ...) {
  chkDots(...)
  roc_utils_pr_method(method)
  ci <- ci_pr_area(aupr, conf.level, boot.n, boot.stratified, progress, cl, match.arg(sides), roc_utils_ci_perfect_area)
  structure(ci, class = c("ci.aupr", "ci"))
}

ci.auprg.auprg <- function(auprg,
                           conf.level = 0.95,
                           method = "bootstrap",
                           boot.n = 2000,
                           boot.stratified = TRUE,
                           progress = getOption("pROCProgress", interactive()),
                           cl = NULL,
                           sides = c("two.sided", "lower", "upper"),
                           ...) {
  chkDots(...)
  roc_utils_pr_method(method)
  ci <- ci_pr_area(auprg, conf.level, boot.n, boot.stratified, progress, cl, match.arg(sides), roc_utils_ci_perfect_area)
  structure(ci, class = c("ci.auprg", "ci"))
}

# The warning of ci.aupr and ci.auprg for a perfect curve
roc_utils_ci_perfect_area <- "ci() of a ROC curve with AUC == 1 is always 1-1 and can be misleading."
