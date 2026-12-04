\encoding{UTF-8}
\name{average.roc}
\alias{average.roc}
\alias{print.average.roc}

\title{
  Average ROC curves
}
\description{
  This function averages several ROC curves, for instance those of the
  folds of a cross-validation, into one curve.
}
\usage{
average.roc(rocs, method = c("vertical", "horizontal", "threshold"))
}

\arguments{
  \item{rocs}{a list of ROC curves, as returned by \code{\link{roc}} or
    \code{\link[=smooth.roc]{smooth}}, with the same \code{percent}.
  }
  \item{method}{how the curves are averaged, see the Details section.
    \code{"threshold"} needs \dQuote{roc} objects with the same
    \code{direction}.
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
  curve. It holds no observations: no variance, confidence interval or
  test is available.
}

\references{
  Tom Fawcett (2006) ``An introduction to ROC analysis''. \emph{Pattern
    Recognition Letters} \bold{27}, 861--874. DOI:
  \doi{10.1016/j.patrec.2005.10.010}.
}

\seealso{
  \code{\link{roc}}, \code{\link{auc}}, \code{\link{coords}}
}

\examples{
data(aSAH)

# One curve per fold
fold <- rep(1:5, length.out = nrow(aSAH))
rocs <- lapply(1:5, function(k) {
  roc(outcome ~ s100b, aSAH[fold == k, ], levels = c("Good", "Poor"),
      direction = "<")
})

average <- average.roc(rocs)
average
auc(average, partial.auc = c(1, 0.9))
coords(average, 0.9, input = "specificity")

# Plot the average over the curves of the folds
plot(average, lwd = 3)
for (r in rocs) lines(r, col = "grey", lwd = 1)

# Other methods
lines(average.roc(rocs, method = "horizontal"), col = "blue")
lines(average.roc(rocs, method = "threshold"), col = "red")
}

\keyword{univar}
\keyword{nonparametric}
\keyword{utilities}
\keyword{roc}
