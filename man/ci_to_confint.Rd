\encoding{UTF-8}
\name{ci_to_confint}
\alias{ci_to_confint}

\title{From \code{ci} to \code{confint}}

\description{This help page describes why \code{\link{ci}} and the
specific \code{ci} functions are superseded by
\code{\link[=confint.roc]{confint}}, how to replace them, and the
upcoming changes.}

\section{Background information}{
\code{\link{ci}} returns a different kind of object for each kind of
confidence interval:

\preformatted{
roc1 <- roc(aSAH$outcome, aSAH$s100b)

class(ci(roc1))
# [1] "ci.auc"  "ci"      "numeric"
class(ci(roc1, of = "se", specificities = c(0.9, 0.95)))
# [1] "ci.se"  "ci"     "matrix" "array"
class(ci(roc1, of = "coords", x = c(0.9, 0.95), input = "specificity",
         ret = c("se", "ppv")))
# [1] "ci.coords" "ci"        "list"
}

A vector, a matrix, or a list of matrices. This is the problem that
\code{\link{coords}} had until pROC 1.16 (see \link{coords_transpose}):
the type of the result is difficult to guess, and the data are difficult
to get out. The list of matrices of \code{\link{ci.coords}} prints as a
table whose columns do not exist in the object:

\preformatted{
ci(roc1, of = "coords", x = c(0.9, 0.95), input = "specificity",
   ret = c("se", "ppv"), boot.n = 500)
# 95\% CI (500 stratified bootstrap replicates):
#      specificity sensitivity.low sensitivity.median sensitivity.high ppv.low
# 0.9         0.90          0.2311             0.3902           0.6249  0.5678
# 0.95        0.95          0.1951             0.3415           0.4878  0.6897
#      ppv.median ppv.high
# 0.9      0.6897   0.7806
# 0.95     0.7955   0.8475
}

The median is also confusing: with the DeLong and maximum-likelihood
methods it is the estimate, but with the bootstrap it is the median of the
replicates, which is not the AUC or the coordinate of the curve.

\code{ci} on an \code{auc} object ignores \code{of} without a warning:
\code{ci(auc(roc1), of = "se")} returns the confidence interval of the AUC.

Finally, \code{ci} is specific to pROC, while R's generic function for
confidence intervals is \code{\link[stats]{confint}}.
}

\section{confint}{
\code{\link[=confint.roc]{confint}} methods compute the same intervals as
\code{ci}, for every curve and area that \code{ci} takes. They return a
data frame every time, with one row per interval:

\preformatted{
confint(roc1)
# 95\% CI (DeLong):
#   parm  lower  upper
# 1  auc 0.6301 0.8326

confint(smooth(roc1))
# 95\% CI (maximum likelihood):
#   parm  lower  upper
# 1  auc 0.6320 0.8345
# 2    a 0.3570 1.1211
# 3    b 0.4186 0.8598

confint(roc1, "coords", x = c(0.9, 0.95), input = "specificity",
        ret = c("se", "ppv"), boot.n = 500)
# 95\% CI (500 stratified bootstrap replicates):
#         input    x        parm  lower  upper
# 1 specificity 0.90 sensitivity 0.2311 0.6249
# 2 specificity 0.95 sensitivity 0.1951 0.4878
# 3 specificity 0.90         ppv 0.5678 0.7806
# 4 specificity 0.95         ppv 0.6897 0.8475
}

\itemize{
  \item The bounds of each interval are in \code{lower} and \code{upper}.
    \code{parm} says what the interval is of, and \code{input} and
    \code{x} where on the curve.
  \item The level and the method are printed above the table.
  \item \code{confint} reads \code{parm}: \code{confint(auc(roc1), "se")}
    returns the confidence intervals of the sensitivities.
  \item \code{confint} of a curve computes the intervals of its full
    AUC, and \code{confint} of an \code{auc} object those of that AUC.
    It never uses an AUC stored in the curve, and has no partial AUC
    arguments: the interval of a partial AUC is
    \code{confint(auc(roc1, partial.auc = c(1, 0.8)))}.
  \item An argument that \code{confint} does not have gives a warning,
    instead of being ignored.
  \item The intervals are drawn with
    \code{\link[=polygon.confint.roc]{polygon}} (a band),
    \code{\link[=arrows.confint.roc]{arrows}} (bars and crosses) and
    \code{\link[=text.confint.roc]{text}} (the label of an area with its
    interval) in base graphics, and with \code{\link{geom_ribbon_confint}},
    \code{\link{geom_errorbar_confint}} and \code{\link{geom_text_confint}}
    with \pkg{ggplot2}.
}
}

\section{Replacements}{
\describe{
  \item{\code{ci(x)}, \code{ci(x, of = "auc")},
    \code{ci.auc(x)}}{\code{confint(x)}, \code{confint(x, "auc")}.}
  \item{\code{ci.aupr(x)}, \code{ci.auprg(x)}}{\code{confint(aupr(x))},
    \code{confint(auprg(x))}, or \code{confint(x)} if \code{x} is an
    \dQuote{aupr} or \dQuote{auprg} object.}
  \item{\code{ci(x, of = "se")}, \code{ci.se(x)}}{\code{confint(x, "se")},
    and so on for \dQuote{sp}, \dQuote{coords}, \dQuote{thresholds} and
    \dQuote{parameters}.}
  \item{\code{conf.level}}{\code{level}.}
  \item{The partial AUC arguments (\code{partial.auc},
    \code{partial.auc.focus}, \code{partial.auc.correct}), and
    \code{reuse.auc}}{\code{confint(auc(x, partial.auc = ...))}.}
  \item{The other arguments (\code{method}, \code{boot.n}, \code{sides},
    \code{specificities}, \code{x}, \dots)}{unchanged, but they must be
    named in full.}
  \item{\code{plot(ci1)} on a \code{ci.se}, \code{ci.sp},
    \code{ci.coords} or \code{ci.thresholds}}{\code{polygon(confint1)}
    in \code{panel.first} of \code{\link{plot.roc}}, or
    \code{arrows(confint1)}.}
  \item{The \code{ci}, \code{ci.type} and \code{ci.col} arguments of
    \code{plot.roc}}{the same functions (see \link{all_in_one_calls}).}
}

What does not carry over:
\itemize{
  \item The median. The estimate is given by \code{\link{auc}} or
    \code{\link{coords}}.
  \item The crosses of the intervals of thresholds are centred on the
    point of the curve, not on the median of the bootstrap replicates.
  \item \code{ci} on raw data or a formula, and the CI stored in a curve
    by \code{roc(ci = TRUE)}: build the curve with \code{\link{roc}} first
    (see \link{all_in_one_calls}).
  \item The deprecated \code{parallel} argument: use \code{cl}.
}
}

\section{Changes in 1.20}{
\enumerate{
  \item Addition of the \code{confint} methods, and of the
    \code{polygon}, \code{arrows} and \code{text} methods and
    \pkg{ggplot2} layers that draw them.
  \item \code{ci} and the specific \code{ci} functions
    (\code{\link{ci.auc}}, \code{\link{ci.se}}, \code{\link{ci.sp}},
    \code{\link{ci.coords}}, \code{\link{ci.thresholds}},
    \code{\link{ci.aupr}} and \code{\link{ci.auc.multiclass.roc}}), and
    the \code{\link{plot.ci}} methods, are superseded: they keep working
    without a warning.
}
}

\section{Changes in future versions}{
\enumerate{
  \item \code{ci} and the specific \code{ci} functions will be
    deprecated: they will keep working, with a warning that shows the
    \code{confint} call.
  \item Later, \code{ci}, the specific \code{ci} functions, their classes
    and their \code{plot} methods will be removed. The functions that draw
    the intervals of \code{confint} keep their names and arguments.
}
}

\section{See also}{
\href{https://github.com/xrobin/pROC/issues/203}{The GitHub issue tracking the changes described in this manual page}.
}
