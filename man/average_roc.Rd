\encoding{UTF-8}
\name{average_roc}
\alias{average_roc}
\alias{print.average.roc}
\alias{confint.average.roc}

\title{
  Average ROC curves
}
\description{
  This function averages several ROC curves, for instance those of the
  folds of a cross-validation, into one curve. \code{confint} computes
  the binomial confidence intervals of the average.
}
\usage{
average_roc(rocs, method = c("vertical", "horizontal", "threshold"))
\S3method{confint}{average.roc}(object, parm, level = 0.95, ...,
  k = object$curves)
}

\arguments{
  \item{rocs}{a list of ROC curves, as returned by \code{\link{roc}} or
    \code{\link[=smooth.roc]{smooth}}, with the same \code{percent}.
  }
  \item{method}{how the curves are averaged, see the Details section.
    \code{"threshold"} needs \dQuote{roc} objects with the same
    \code{direction}.
  }
  \item{object}{an average curve from \code{average_roc}.}
  \item{parm}{what the confidence intervals are of: what was averaged,
    that is \dQuote{se} (\code{method = "vertical"}), \dQuote{sp}
    (\dQuote{horizontal}) or \dQuote{thresholds} (\dQuote{threshold}).
    It can be left out.
  }
  \item{level}{the confidence level.}
  \item{\dots}{where to compute the intervals: \code{specificities}
    (\code{method = "vertical"}) or \code{sensitivities}
    (\dQuote{horizontal}), by default from 0 to 1 (or 100 with
    \code{percent}) by 0.1 (or 10), or \code{thresholds}
    (\dQuote{threshold}), by default 11 of those of the average curve at
    regular intervals of their ranks.
  }
  \item{k}{the number of observations of the binomial distribution: by
    default, the number of curves that were averaged.
  }
}

\details{
  Three methods are available:
  \describe{
    \item{\dQuote{vertical}}{the sensitivities of the curves are averaged
      at each specificity (Fawcett, 2006, section 8.1).}
    \item{\dQuote{horizontal}}{the specificities of the curves are averaged
      at each sensitivity.}
    \item{\dQuote{threshold}}{the sensitivities and the specificities of the
      curves are averaged at each threshold (Fawcett, 2006, section 8.2).
      The thresholds are those of the predictors of all the curves taken
      together, which must therefore be on the same scale.}
  }

  The curves are not sampled at regular intervals: the vertical and
  horizontal averages are computed at every specificity or sensitivity of
  the curves, and the threshold average at every threshold. Between two
  points, the ROC curves are interpolated linearly. Where a curve is
  vertical (or horizontal with \code{method = "horizontal"}), its whole
  step is averaged, so that the area under the vertical and horizontal
  averages is the mean of the areas under the curves.

  The curves have the same weight, whatever their number of observations.

  \code{confint} assumes that each averaged sensitivity or specificity
  is a binomial proportion \eqn{\mu}{mu} observed on \code{k} trials
  (Macskassy and Provost, 2004, section 3.2): its interval is
  \deqn{\mu \pm z \sqrt{\mu (1 - \mu) / k}}{mu +- z * sqrt(mu * (1 - mu) / k)}
  with \eqn{z} the normal quantile of \code{level}, bounded to the
  interval from 0 to 1 (or 100). With \code{method = "threshold"}, both
  the specificity and the sensitivity of each threshold have an interval.
  The intervals only depend on the average and on \code{k}, not on how
  much the curves differ.
}

\value{
  A list of class \code{c("average.roc", "basic.roc")} with the following
  fields:
  \item{sensitivities}{the sensitivities defining the average curve.}
  \item{specificities}{the specificities defining the average curve.}
  \item{thresholds}{with \code{method = "threshold"} only, the thresholds
    at which the curves were averaged.}
  \item{direction}{with \code{method = "threshold"} only, the direction of
    the curves.}
  \item{predictor.values}{with \code{method = "threshold"} and numeric
    predictors only, the distinct values of the predictors of all the
    curves, sorted.}
  \item{percent}{the \code{percent} of the curves.}
  \item{method}{the averaging method.}
  \item{curves}{the number of curves that were averaged.}
  \item{call}{how the function was called. See \code{\link{match.call}} for
    more details.}
  \item{auc}{the area under the average curve, a numeric of class
    \dQuote{basic.auc}.}

  The average curve has coordinates (\code{\link{coords}}), an area
  (\code{\link{auc}}) and can be plotted (\code{\link[=plot.roc]{plot}},
  \code{\link[=lines.roc]{lines}}, \code{\link{ggroc}}) like a smoothed
  curve. It holds no observations: no variance, bootstrap or test is
  available.

  \code{confint} returns a data frame of class \dQuote{confint.roc}
  with one row per interval, as described in
  \code{\link[=confint.roc]{confint}}, which
  \code{\link[=arrows.confint.roc]{arrows}} and
  \code{\link{geom_errorbar_confint}} draw as bars, and
  \code{\link[=polygon.confint.roc]{polygon}} as a band (not with
  \code{method = "threshold"}).
}

\references{
  Tom Fawcett (2006) ``An introduction to ROC analysis''. \emph{Pattern
    Recognition Letters} \bold{27}, 861--874. DOI:
  \doi{10.1016/j.patrec.2005.10.010}.

  Sofus A. Macskassy and Foster Provost (2004) ``Confidence bands for ROC
    curves: methods and an empirical study''. \emph{Proceedings of the
    First Workshop on ROC Analysis in AI (ROCAI-2004)}.
}

\seealso{
  \code{\link{roc}}, \code{\link{auc}}, \code{\link{coords}},
  \code{\link[=confint.roc]{confint}}
}

\examples{
data(aSAH)

# One curve per fold
fold <- rep(1:5, length.out = nrow(aSAH))
rocs <- lapply(1:5, function(k) {
  roc(outcome ~ s100b, aSAH[fold == k, ], levels = c("Good", "Poor"),
      direction = "<")
})

average <- average_roc(rocs)
average
auc(average, partial.auc = c(1, 0.9))
coords(average, 0.9, input = "specificity")

# Plot the average over the curves of the folds
plot(average, lwd = 3)
for (r in rocs) lines(r, col = "grey", lwd = 1)

# Other methods
lines(average_roc(rocs, method = "horizontal"), col = "blue")
lines(average_roc(rocs, method = "threshold"), col = "red")

# Binomial confidence intervals
confint(average)
confint(average, specificities = c(0.9, 0.8), k = 41)
plot(average)
arrows(confint(average))

# With ggplot2: the curves of the folds, their average and its intervals
if (requireNamespace("ggplot2", quietly = TRUE)) {
  names(rocs) <- paste("Fold", 1:5)
  ggroc(c(rocs, list(Average = average)), aes = c("colour", "linewidth")) +
    ggplot2::scale_colour_manual(values = c(rep("grey60", 5), "black")) +
    ggplot2::scale_linewidth_manual(values = c(rep(0.4, 5), 1.2)) +
    geom_errorbar_confint(confint(average))
}
}

\keyword{univar}
\keyword{nonparametric}
\keyword{utilities}
\keyword{roc}
