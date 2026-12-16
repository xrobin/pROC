\encoding{UTF-8}
\name{all_in_one_calls}
\alias{all_in_one_calls}

\title{All-in-one calls and their modular replacements}

\description{This help page describes the all-in-one calls of pROC, which
are superseded, and the modular calls that replace them.}

\section{Background information}{
Since its first version, pROC can perform many operations in a single
call. \code{\link{roc}} can smooth the curve, compute a partial AUC and its
confidence interval, and plot the result, with one \code{\dots} shared by
\code{\link[=smooth.roc]{smooth}}, \code{\link{auc}}, \code{\link{ci}} and
\code{\link{plot.roc}}:

\preformatted{
roc(aSAH$outcome, aSAH$s100b, percent = TRUE,
    # smoothing
    smooth = TRUE, smooth.method = "density", kernel = "epanechnikov",
    # partial AUC
    auc = TRUE, partial.auc = c(100, 90), partial.auc.focus = "sensitivity",
    partial.auc.correct = TRUE,
    # confidence interval
    ci = TRUE, boot.n = 100, conf.level = 0.9, boot.stratified = FALSE,
    # plot
    plot = TRUE, grid = TRUE, auc.polygon = TRUE, max.auc.polygon = TRUE,
    print.auc = TRUE, print.thres = "best", col = "darkblue", main = "S100B")
}

In addition, \code{\link{auc}}, \code{\link{ci}}, \code{\link{roc.test}},
\code{\link{plot.roc}} and other functions can build the curve from raw
data, and settings such as the partial AUC or the CI are stored in the
curve and reused later by other functions.

With these calls, an argument can reach the wrong function, or be
partially matched to an argument of another function. Settings stored in
the curve also take precedence over explicit arguments:

\preformatted{
r1 <- roc(aSAH$outcome, aSAH$s100b)
ci.auc(r1, partial.auc = c(1, 0.8))
# 95\% CI: 0.6301-0.8326 (DeLong)
}

This is the CI of the full AUC (0.731), not of the partial AUC: \code{r1}
already contains the full AUC, which \code{ci.auc} reuses
(\code{reuse.auc = TRUE} by default), and \code{partial.auc} is ignored.

Besides being confusing, these calls make the code difficult to maintain:
each function must accept and pass on the arguments of the others, so a
change to one function can break calls to another. A quarter of all the
bugs fixed in pROC 1.20 came from them.
}

\section{The modular calls}{
Each function does one thing:
\itemize{
  \item \code{\link{roc}} builds the empirical curve, and computes its
    full AUC.
  \item \code{\link[=smooth.roc]{smooth}} smooths it.
  \item \code{\link{density_roc}} builds the curve of two densities.
  \item Only \code{\link{auc}} takes the partial AUC arguments. A partial
    AUC is an \code{auc} object, which is passed on to
    \code{\link[=confint.roc]{confint}}, \code{\link{var}}, \code{\link{cov}},
    \code{\link{roc.test}}, \code{\link{power.roc.test}} or
    \code{\link{coords}}.
  \item \code{\link[=plot.roc]{plot}} draws the curve. Add-on functions draw
    the rest: \code{\link[=polygon.auc]{polygon}}, \code{\link{max_polygon}},
    \code{\link[=text.auc]{text}}, \code{\link[=points.roc]{points}},
    and \code{polygon} and
    \code{\link[=arrows.confint.roc]{arrows}} on the confidence
    intervals of \code{\link[=confint.roc]{confint}}. Given an
    \code{auc} object, they use its partial AUC.
}

The call above becomes:

\preformatted{
roc1 <- roc(aSAH$outcome, aSAH$s100b, percent = TRUE)
smoothed <- smooth(roc1, method = "density", kernel = "epanechnikov")
pauc <- auc(smoothed, partial.auc = c(100, 90),
            partial.auc.focus = "sensitivity", partial.auc.correct = TRUE)
confint1 <- confint(pauc, boot.n = 100, level = 0.9, boot.stratified = FALSE)
plot(smoothed, grid = TRUE, col = "darkblue", main = "S100B",
     panel.first = {
       max_polygon(pauc)
       polygon(pauc)
     })
points(pauc, "best")
text(confint1, col = "darkblue")
}

and the partial AUC CI of the second example is:

\preformatted{
confint(auc(r1, partial.auc = c(1, 0.8)))
}
}

\section{Replacements}{
\describe{
  \item{\code{roc(smooth = TRUE)}, with \code{smooth.method},
    \code{smooth.n} and \code{density}}{\code{smooth(roc1, method =,
    n =, density =)}.}
  \item{\code{density.controls} and \code{density.cases} of
    \code{roc}}{\code{\link{density_roc}(density.controls =,
    density.cases =)}.}
  \item{Numeric \code{density}, \code{density.controls} and
    \code{density.cases} of \code{smooth}}{\code{density_roc(density.controls =,
    density.cases =, percent = roc1$percent, direction = roc1$direction)}.}
  \item{\code{roc(ci = TRUE)}, with \code{ci.method}}{\code{confint(roc1,
    method =)}, or \code{confint(auc1)}, \code{confint(auc1, "coords")} or
    \code{confint(auc1, "thresholds")} for a partial AUC.}
  \item{\code{roc(plot = TRUE)}}{\code{plot(roc1)}.}
  \item{\code{plot.roc(roc1)} and \code{lines.roc(roc1)}}{\code{plot(roc1)}
    and \code{lines(roc1)}.}
  \item{\code{auc} of \code{roc}}{leave the default: \code{roc} computes
    the full AUC.}
  \item{\code{ret} of \code{roc.data.frame} and
    \code{roc_}}{\code{coords(roc1)}, or \code{coords(roc1, ret = "all")}
    for \dQuote{all_coords}.}
  \item{The partial AUC arguments (\code{partial.auc},
    \code{partial.auc.focus} and \code{partial.auc.correct}) of
    \code{roc}, \code{multiclass.roc}, \code{ci}, \code{ci.auc},
    \code{var}, \code{cov}, \code{roc.test}, \code{power.roc.test} and
    \code{plot.roc}}{\code{auc1 <- auc(roc1, partial.auc =)}, then
    pass \code{auc1} to these functions, or for \code{plot.roc} to the
    add-on functions below.}
  \item{\code{reuse.auc}}{pass an \code{auc} object, to the add-on
    functions for \code{plot.roc}.}
  \item{\code{reuse.auc} and \code{reuse.ci} of \code{smooth}}{call
    \code{auc} and \code{confint} on the smoothed curve.}
  \item{\code{return.paired.rocs}, \code{reuse.auc}, \code{reuse.ci} and
    \code{reuse.smooth} of \code{are.paired}}{build the curves with
    \code{\link{roc}} on the observations complete in both predictors,
    then call \code{smooth}, \code{auc} and \code{confint} on them; or
    pass \code{paired.na.action = na.omit} to \code{\link{roc.test}},
    \code{\link{cov}} and \code{\link{power.roc.test}}.}
  \item{The default and formula methods of \code{auc}, \code{ci},
    \code{ci.*}, \code{roc.test}, \code{plot.roc} and
    \code{lines.roc}}{build the curve with \code{\link{roc}} first.}
  \item{The \dQuote{auc} field of a curve, passed to a function that
    needs the curve, such as \code{var(roc1$auc)}}{\code{var(auc(roc1))}
    or \code{var(roc1)}.}
  \item{\code{has.partial.auc} of a curve}{\code{has.partial.auc(auc1)}.}
  \item{\code{ignore.partial.auc} of \code{coords}}{pass the curve
    instead of its \code{auc} object.}
  \item{\code{print.auc} of \code{plot.roc}}{\code{text(auc1)} or,
    with its confidence interval, \code{text(confint1)}.}
  \item{\code{auc.polygon} and \code{max.auc.polygon} of
    \code{plot.roc}}{\code{polygon(auc1)} and
    \code{max_polygon(auc1)}, in \code{panel.first} to draw them
    under the curve.}
  \item{\code{print.thres} of \code{plot.roc}}{\code{points(roc1,
    thresholds)}, or \code{points(auc1, thresholds)} to search the
    thresholds within a partial AUC.}
  \item{\code{ci}, \code{ci.type} and \code{ci.col} of
    \code{plot.roc}, and \code{plot(ci, type = "shape")} of a
    \code{ci.se} or \code{ci.sp}}{with the confidence intervals of
    \code{confint}, \code{polygon(confint1)} in \code{panel.first},
    \code{arrows(confint1)} and \code{text(confint1)}.}
}
The styling arguments of the display arguments (such as
\code{print.auc.cex} or \code{auc.polygon.col}) are the arguments of the
add-on functions (\code{cex} of \code{text}, \code{col} of
\code{polygon}).
}

\section{Reuse of the AUC}{
With a \dQuote{roc} or \dQuote{smooth.roc} curve instead of an \code{auc}
object, \code{\link{ci.auc}}, \code{\link{var}}, \code{\link{cov}},
\code{\link{roc.test}}, \code{\link{power.roc.test}} and
\code{\link{plot.roc}} use the \dQuote{auc} field of the curve if
\code{reuse.auc=TRUE} (default). If the curve has no \dQuote{auc} field, or
with \code{reuse.auc=FALSE}, they call \code{\link{auc}} with their
\code{\dots}, where the partial AUC arguments (\code{partial.auc},
\code{partial.auc.focus} and \code{partial.auc.correct}) can be given.
When the \dQuote{auc} field is used, these arguments are ignored, without
a warning.
}

\section{Changes in 1.20}{
\enumerate{
  \item \code{\link{power.roc.test}} accepts \code{auc} objects, and so
    do \code{\link[=confint.roc]{confint}} and the superseded
    \code{\link{ci.coords}} and \code{\link{ci.thresholds}}.
  \item Add-on functions draw what the display arguments of
    \code{plot.roc} draw, and take an \code{auc} object for a partial
    AUC: \code{\link[=polygon.auc]{polygon}} and \code{\link{max_polygon}}
    (\code{auc.polygon} and \code{max.auc.polygon}),
    \code{\link[=text.auc]{text}} methods (\code{print.auc}) and
    \code{\link[=points.roc]{points}} methods (\code{print.thres}).
    \code{polygon} and \code{\link[=arrows.confint.roc]{arrows}} draw
    the confidence intervals of \code{\link[=confint.roc]{confint}}
    (\code{ci.type} of \code{plot.roc}, and \code{plot(ci)}).
  \item \code{\link{plot.roc}} gains \code{panel.first} and
    \code{panel.last} arguments, to draw the add-on functions under or
    over the curve.
  \item \code{\link{density_roc}} builds the curve of two densities
    (\code{density.controls} and \code{density.cases} of \code{roc},
    numeric densities of \code{smooth}).
  \item The all-in-one calls listed in \sQuote{Replacements} are
    superseded: they keep working without a warning.
}
}

\section{Changes in future versions}{
\enumerate{
  \item The all-in-one calls listed in \sQuote{Replacements}, except the
    display arguments, will be deprecated: they will keep working, with a warning that shows
    the replacement call.
  \item The display arguments of \code{plot.roc}
    (\code{print.auc}, \code{auc.polygon}, \code{max.auc.polygon} and
    \code{print.thres}, with their styling arguments) will stay superseded, without a warning. They will
    keep working for the full curve.
  \item \code{plot(ci, type = "shape")} of a \code{ci.se} or
    \code{ci.sp} follows \code{\link{ci}}, which is
    superseded by \code{\link[=confint.roc]{confint}} (see \link{ci_to_confint}).
  \item Later, the deprecated arguments and methods will be removed. The
    \dQuote{auc} field of \dQuote{roc}, \dQuote{smooth.roc} and
    \dQuote{multiclass.roc} objects will become a plain number, without a
    copy of the curve.
}
}

\section{See also}{
\href{https://github.com/xrobin/pROC/issues/149}{The GitHub issue tracking the changes described in this manual page}.
}
