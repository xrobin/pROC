\encoding{UTF-8}
\name{arrows}
\alias{arrows}
\alias{arrows.default}
\alias{arrows.confint.roc}

\title{
  Add confidence interval bars to a ROC plot
}
\description{
  Add the bars of the confidence intervals computed with
  \code{\link[=confint.roc]{confint}} at points of a curve, or the
  crosses of those of thresholds or of the best point, to an existing
  base graphics ROC plot.
}
\usage{
arrows(x0, ...)
\S3method{arrows}{confint.roc}(x0, length = 0.05, angle = 90, code = 3, ...)
\S3method{arrows}{default}(x0, ...)
}

\arguments{
  \item{x0}{the confidence intervals at points of a curve, from
    \code{\link[=confint.roc]{confint}}.
  }
  \item{length, angle, code}{the \code{length} (in inches),
    \code{angle} and \code{code} of
    \code{\link[graphics]{arrows}}. The defaults draw a flat cap at
    both ends of each bar, which extends 0.05 inch on each side of it.
  }
  \item{\dots}{further arguments for
    \code{\link[graphics]{arrows}}, such as \code{col}, \code{lty}
    or \code{lwd}. For the default method, all its arguments.
  }
}

\details{
  \code{arrows} is a generic over the \code{\link[graphics]{arrows}}
  function of the \pkg{graphics} package, which is its default method:
  anything that is not a result of \code{confint} is drawn by it, with
  the same arguments.

  A result of \code{\link[=confint.roc]{confint}} is drawn from its
  rows by \code{\link[graphics]{arrows}}, according to what its columns
  hold:
  \itemize{
    \item the sensitivity at given specificities (\code{confint(x,
      "se")}): a vertical bar at each specificity;
    \item the specificity at given sensitivities (\code{confint(x,
      "sp")}): a horizontal bar at each sensitivity;
    \item the specificity and the sensitivity of thresholds
      (\code{confint(x, "thresholds")}), or of the best point
      (\code{confint(x, "coords", x = "best")}; both are needed for each
      point): a cross centred on that point of the curve. Only the
      specificity and the sensitivity are drawn: the interval of the
      threshold is not, and other coordinates are left out with a
      warning. The best point is that of the \code{best.method} and
      \code{best.weights} of the result, within its partial AUC if it
      has one, and must be a single point;
    \item another coordinate at a numeric \code{x} (\code{confint(x,
      "coords")}): a vertical bar at each \code{x}, for the first
      coordinate (with a warning if there are several), whatever the
      axes of the plot.
  }

  An interval of zero length (equal bounds), which
  \code{\link[graphics]{arrows}} would skip with a warning, is drawn as
  a flat tick: the cap of the default bar, whatever \code{angle} and
  \code{code}.

  It must be called on an existing plot (\code{\link{dev.cur}() == 1} is
  an error), and only adds to it. The objects of the superseded
  \code{\link{ci}} are not drawn by \code{arrows} (see
  \link{ci_to_confint}).
}

\value{
  Returns \code{x0} invisibly. The default method returns what
  \code{\link[graphics]{arrows}} returns.
}

\seealso{
  \code{\link[=confint.roc]{confint}},
  \code{\link[=polygon.confint.roc]{polygon}} for the band,
  \code{\link{plot.roc}}, \code{\link{geom_errorbar_confint}}
}
\examples{
data(aSAH)
roc1 <- roc(aSAH$outcome, aSAH$s100b)
\dontrun{
ci_se <- confint(roc1, "se")
ci_th <- confint(roc1, "thresholds", thresholds = "best")}\dontshow{
ci_se <- confint(roc1, "se", boot.n = 10)
ci_th <- confint(roc1, "thresholds", thresholds = "best", boot.n = 10)}

# A bar at each specificity
plot(roc1)
arrows(ci_se)

# A cross at the best threshold, with longer caps
plot(roc1)
arrows(ci_th, col = "red", length = 0.1)
\dontrun{
# The intervals of the coordinates of the best point, as a cross too
arrows(confint(roc1, "coords", x = "best"))}
}
\keyword{aplot}
\keyword{roc}
