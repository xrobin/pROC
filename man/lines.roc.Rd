\encoding{UTF-8}
\name{lines.roc}
\alias{lines.roc}
\alias{lines.basic.roc}
\alias{lines.roc.roc}
\alias{lines.roc.basic.roc}
\alias{lines.smooth.roc}
\alias{lines.roc.smooth.roc}
\alias{lines.roc.default}
\alias{lines.roc.formula}

\title{
  Add a ROC line to a ROC plot
}
\description{
  This convenience function adds a ROC line to a ROC curve.
}
\usage{
\S3method{lines}{basic.roc}(x, ...)
\S3method{lines.roc}{basic.roc}(x, lwd=2, ...)
\S3method{lines.roc}{formula}(x, data, ..., subset, na.action)
\S3method{lines.roc}{default}(x, predictor, ...)

}
		   
\arguments{
  \item{x}{a roc object from the \link{roc} function or a smooth.roc
    object from the \link[=smooth.roc]{smooth} function (for
    lines.basic.roc), or, superseded (see \link{all_in_one_calls}), a
    formula (for lines.roc.formula) or a response vector (for
    lines.roc.default).
  }
  \item{predictor, data}{arguments for the \link{roc} function.
    Superseded: build the curve with \code{\link{roc}} first (see
    \link{all_in_one_calls}).}
  \item{subset,na.action}{arguments for \code{\link{model.frame}}, with
    the superseded formula method.}
  \item{lwd}{line width (see \code{\link{par}}).}
  \item{\dots}{graphical parameters for \code{\link{lines}}, and
    especially \code{type} (see \code{\link{plot.default}}) and
    arguments for \code{\link{par}} such as \code{col} (color),
    \code{lty} (line type) or line characteristics \code{lend},
    \code{ljoin} and \code{lmitre}.
  }
}

\details{
  \code{lines} is called on the curve (\code{lines.basic.roc}), with the
  arguments of \code{lines.roc.basic.roc}. Calling \code{lines.roc} on
  the curve is superseded (see \link{all_in_one_calls}), like its formula
  and default methods.
}

\value{
This function returns the ROC curve invisibly: a list of class \dQuote{roc},
or \dQuote{smooth.roc} for a smoothed curve. See \code{\link{roc}} and
\code{\link[=smooth.roc]{smooth}} for more details.
}

\seealso{
\code{\link{roc}}, \code{\link{plot.roc}}
}
\examples{
data(aSAH)
roc1 <- roc(aSAH$outcome, aSAH$s100b)
roc2 <- roc(aSAH$outcome, aSAH$wfns)

# We need a plot to be ready
plot(roc1, type = "n") # but don't actually plot the curve

# Add the line
lines(roc1, type = "b", pch = 21, col = "blue", bg = "grey")

# Add the line of another ROC curve
lines(roc2, type = "o", pch = 19, col = "red")

# Without using 'lines':
plot(roc1, type = "b", pch = 21, col = "blue", bg = "grey")
}

\keyword{univar}
\keyword{nonparametric}
\keyword{utilities}
\keyword{aplot}
\keyword{hplot}
\keyword{roc}

