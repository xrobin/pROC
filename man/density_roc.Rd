\encoding{UTF-8}
\name{density_roc}
\alias{density_roc}
\alias{print.density.roc}

\title{
  Build a ROC curve from densities
}
\description{
  This function builds the ROC curve of two densities: of the controls
  and of the cases, at the same points.
}
\usage{
density_roc(density.controls, density.cases, percent = FALSE,
  direction = c("auto", "<", ">"))
}

\arguments{
  \item{density.controls, density.cases}{two numeric vectors of the same
    length: the density of the controls and of the cases at the same,
    increasing and equally spaced values of the predictor. Negative values
    are set to 0, as \code{\link{density}} does.
  }
  \item{percent}{if the sensitivities, specificities and AUC must be
    given in percent (\code{TRUE}) or in fraction (\code{FALSE}, default).
  }
  \item{direction}{in which direction to make the comparison:
    \dQuote{<} if the predictor values of the controls are lower than
    those of the cases, \dQuote{>} if they are higher. With
    \dQuote{auto} (default), the curve is built with \dQuote{<} and
    turned to \dQuote{>} if its AUC is below that of the diagonal (0.5).
  }
}

\details{
  Each value of the predictor is a point of the curve. With direction
  \dQuote{<}, its specificity is the share of the density of the controls
  below this value, and its sensitivity the share of the density of the
  cases at this value and above it (with \dQuote{>}, above it, and at
  this value and below it). The densities need not sum to 1.

  To smooth a curve with the densities of its own observations, use
  \code{\link[=smooth.roc]{smooth}} with \code{method = "density"}
  instead.
}

\value{
  A list of class \code{c("density.roc", "basic.roc")} with the following
  fields:
  \item{sensitivities}{the sensitivities defining the curve.}
  \item{specificities}{the specificities defining the curve.}
  \item{percent}{if the sensitivities, specificities and AUC are
    reported in percent, as defined in argument.}
  \item{direction}{the direction of the comparison: as defined in
    argument, or the direction chosen with \dQuote{auto}.}
  \item{call}{how the function was called. See \code{\link{match.call}} for
    more details.}
  \item{auc}{the area under the curve, a numeric of class
    \dQuote{basic.auc}.}

  The curve holds no observations: what is available for it is described
  in \code{\link{average_roc}}, which can also average it. It has no
  confidence interval.
}

\seealso{
  \code{\link{roc}}, \code{\link[=smooth.roc]{smooth}},
  \code{\link{auc}}, \code{\link{coords}}
}

\examples{
# The binormal curve of controls N(0, 1) and cases N(1.5, 1)
x <- seq(-4, 6, length.out = 500)
curve <- density_roc(dnorm(x), dnorm(x, mean = 1.5))
curve
# its theoretical AUC
pnorm(1.5 / sqrt(2))

auc(curve, partial.auc = c(1, 0.9))
coords(curve, 0.9, input = "specificity")

plot(curve)
points(curve, "best")
}

\keyword{univar}
\keyword{nonparametric}
\keyword{utilities}
\keyword{roc}
