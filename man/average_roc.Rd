\encoding{UTF-8}
\name{average_roc}
\alias{average_roc}
\alias{print.average.roc}
\alias{confint.average.roc}
\alias{quantile.average.roc}
\alias{boxplot.average.roc}

\title{
  Average ROC curves
}
\description{
  This function averages several ROC curves, for instance those of the
  folds of a cross-validation, into one curve. \code{confint} computes
  the binomial confidence intervals of the average, and \code{quantile}
  and \code{boxplot} show how much the curves differ.
}
\usage{
average_roc(rocs, method = c("vertical", "horizontal", "threshold"))
\S3method{confint}{average.roc}(object, parm, level = 0.95, ...,
  k = object$curves)
\S3method{quantile}{average.roc}(x, probs = seq(0, 1, 0.25), ..., type = 1)
\S3method{boxplot}{average.roc}(x, specificities, sensitivities, thresholds,
  ..., add = FALSE)
}

\arguments{
  \item{rocs}{a list of ROC curves, as returned by \code{\link{roc}} or
    \code{\link[=smooth.roc]{smooth}}, with the same \code{percent}.
  }
  \item{method}{how the curves are averaged, see the Details section.
    \code{"threshold"} needs \dQuote{roc} objects with the same
    \code{direction}.
  }
  \item{object, x}{an average curve from \code{average_roc}.}
  \item{parm}{what the confidence intervals are of: what was averaged,
    that is \dQuote{se} (\code{method = "vertical"}), \dQuote{sp}
    (\dQuote{horizontal}) or \dQuote{thresholds} (\dQuote{threshold}).
    It can be left out.
  }
  \item{level}{the confidence level.}
  \item{specificities, sensitivities, thresholds}{where to compute the
    intervals, quantiles or boxplots, given in \code{\dots} to
    \code{confint} and \code{quantile}: \code{specificities}
    (\code{method = "vertical"}) or \code{sensitivities}
    (\dQuote{horizontal}), by default from 0 to 1 (or 100 with
    \code{percent}) by 0.1 (or 10), or \code{thresholds}
    (\dQuote{threshold}), by default 11 of those of the average curve at
    regular intervals of their ranks. Only the argument of the method
    can be given.
  }
  \item{\dots}{for \code{confint} and \code{quantile}, the points
    (see above). For \code{boxplot}, further arguments passed to
    \code{\link{boxplot}}, such as \code{col}. The width of the boxes,
    \code{boxwex}, is 0.04 (or 4 with \code{percent}) by default. Their
    positions (\code{at}) and directions (\code{horizontal}) are set by
    the points and the method.
  }
  \item{k}{the number of observations of the binomial distribution: by
    default, the number of curves that were averaged.
  }
  \item{probs}{the probabilities of the quantiles, passed to
    \code{\link{quantile}}.
  }
  \item{type}{the type of the quantiles, passed to
    \code{\link{quantile}}.
  }
  \item{add}{if \code{FALSE}, the average curve is plotted with
    \code{plot(x)} before the boxplots, without other arguments. For
    titles, labels or limits, plot it first and add the boxplots:
    \code{plot(x, main = "Folds"); boxplot(x, add = TRUE)}.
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
  much the curves differ. They also assume that the curves are
  independent, which the folds of a cross-validation are not: there is
  no unbiased estimator of the variance of K-fold cross-validation valid
  under all distributions, and estimators that do not take into account
  the correlations of the errors due to the overlap between training and
  test sets \dQuote{grossly underestimate variance} (Bengio and
  Grandvalet, 2004).

  \code{quantile} and \code{boxplot} describe the curves that were
  averaged at the same points as \code{confint}: their sensitivities at
  \code{specificities} (\code{method = "vertical"}), their
  specificities at \code{sensitivities} (\dQuote{horizontal}), or both
  at \code{thresholds} (\dQuote{threshold}). Each curve is taken at a
  point as the average is, so that the mean of the curves is the average
  curve. The default \code{type = 1} is the inverse of the empirical
  distribution function: the quantiles are values of the curves, and
  \code{probs = c(0.025, 0.975)} gives the empirical band of Macskassy
  and Provost (2004, section 3.2), which holds at least 95\% of the
  curves at each point. \code{boxplot} draws vertical boxes of the
  sensitivities at their specificity and horizontal boxes of the
  specificities at their sensitivity (both with
  \code{method = "threshold"}, as the bars of Fawcett, 2006, figure 9d),
  in the coordinates of the plot of the curve.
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
  \item{runs}{a list with the \code{sensitivities} and the
    \code{specificities} of each curve that was averaged; with
    \code{method = "threshold"}, at the \code{thresholds} of the
    average.}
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

  \code{quantile} returns a data frame with one row per point and
  coordinate, with the columns \code{input}, \code{x} and \code{parm}
  of \code{confint} and one column per probability, named as by
  \code{\link{quantile}}.

  \code{boxplot} returns invisibly a list with the statistics of
  \code{\link{boxplot}} of each coordinate, named \dQuote{sensitivity}
  and/or \dQuote{specificity}. \code{\link{geom_boxplot_average}} draws
  the same boxplots on a \code{\link{ggroc}} plot.
}

\references{
  Yoshua Bengio and Yves Grandvalet (2004) ``No unbiased estimator of the
    variance of K-fold cross-validation''. \emph{Journal of Machine
    Learning Research} \bold{5}, 1089--1105.

  Tom Fawcett (2006) ``An introduction to ROC analysis''. \emph{Pattern
    Recognition Letters} \bold{27}, 861--874. DOI:
  \doi{10.1016/j.patrec.2005.10.010}.

  Sofus A. Macskassy and Foster Provost (2004) ``Confidence bands for ROC
    curves: methods and an empirical study''. \emph{Proceedings of the
    First Workshop on ROC Analysis in AI (ROCAI-2004)}.
}

\seealso{
  \code{\link{roc}}, \code{\link{auc}}, \code{\link{coords}},
  \code{\link[=confint.roc]{confint}}, \code{\link{quantile}},
  \code{\link{boxplot}}, \code{\link{geom_boxplot_average}}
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

# How much the folds differ
quantile(average, c(0.025, 0.975))
boxplot(average)
boxplot(average_roc(rocs, method = "threshold"), col = "lightgrey")

# With ggplot2: the curves of the folds, their average and its intervals
if (requireNamespace("ggplot2", quietly = TRUE)) {
  names(rocs) <- paste("Fold", 1:5)
  ggroc(c(rocs, list(Average = average)), aes = c("colour", "linewidth")) +
    ggplot2::scale_colour_manual(values = c(rep("grey60", 5), "black")) +
    ggplot2::scale_linewidth_manual(values = c(rep(0.4, 5), 1.2)) +
    geom_errorbar_confint(confint(average))
  ggroc(average) + geom_boxplot_average(average)
}
}

\keyword{univar}
\keyword{nonparametric}
\keyword{utilities}
\keyword{roc}
