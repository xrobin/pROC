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
  crosses of those of thresholds, to an existing base graphics ROC plot.
}
\usage{
arrows(...)
\S3method{arrows}{confint.roc}(x0, length = NULL, col = par("fg"), ...)
\S3method{arrows}{default}(...)
}

\arguments{
  \item{x0}{the confidence intervals at points of a curve, from
    \code{\link[=confint.roc]{confint}}.
  }
  \item{length}{half the length of the caps of the bars, in the units
    of the axis they are parallel to. By default 1\% of the axis; for
    the intervals of another coordinate at a numeric \code{x}, a fifth
    of the mean distance between the points.
  }
  \item{col}{color of the bars.}
  \item{\dots}{further arguments for \code{\link{segments}}. For the
    default method, the arguments of \code{\link[graphics]{arrows}}.
  }
}

\details{
  \code{arrows} is a generic over the \code{\link[graphics]{arrows}}
  function of the \pkg{graphics} package, which is its default method:
  anything that is not a result of \code{confint} is drawn by it, with
  the same arguments.

  A result of \code{\link[=confint.roc]{confint}} is drawn from its
  rows, according to what its columns hold:
  \itemize{
    \item the sensitivity at given specificities (\code{confint(x,
      "se")}): a vertical bar at each specificity;
    \item the specificity at given sensitivities (\code{confint(x,
      "sp")}): a horizontal bar at each sensitivity;
    \item the specificity and the sensitivity of thresholds
      (\code{confint(x, "thresholds")}; both are needed for each
      threshold): a cross centred on the point of the curve at each
      threshold;
    \item another coordinate at a numeric \code{x} (\code{confint(x,
      "coords")}): a vertical bar at each \code{x}, for the first
      coordinate (with a warning if there are several), whatever the
      axes of the plot.
  }

  It must be called on an existing plot (\code{\link{dev.cur}() == 1} is
  an error), and only adds to it. The objects of \code{\link{ci}} are
  not drawn by \code{arrows}, but by \code{\link{plot.ci}}.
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

# A cross at the best threshold
plot(roc1)
arrows(ci_th, col = "red")
}
\keyword{aplot}
\keyword{roc}
