\encoding{UTF-8}
\name{ci.thresholds}
\alias{ci.thresholds}
\alias{ci.thresholds.auc}
\alias{ci.thresholds.default}
\alias{ci.thresholds.formula}
\alias{ci.thresholds.roc}
\alias{ci.thresholds.smooth.roc}

\title{
  Compute the confidence interval of thresholds
}

\description{
  This function computes the confidence interval (CI) of the sensitivity
  and specificity of the thresholds given in argument.

  Superseded by \code{\link[=confint.roc]{confint}(x, "thresholds")} (see
  \link{ci_to_confint}).
}

\usage{
# ci.thresholds(...)
\S3method{ci.thresholds}{auc}(auc, ...)
\S3method{ci.thresholds}{roc}(roc, conf.level=0.95, boot.n=2000,
boot.stratified=TRUE, thresholds = "local maximas",
progress = getOption("pROCProgress", interactive()), parallel=FALSE, cl = NULL,
sides = c("two.sided", "lower", "upper"), ...) 
\S3method{ci.thresholds}{formula}(formula, data, ..., subset, na.action)
\S3method{ci.thresholds}{smooth.roc}(smooth.roc, ...)
\S3method{ci.thresholds}{default}(response, predictor, ...)
}
		   
\arguments{
  \item{roc}{a \dQuote{roc} object from the \code{\link{roc}} function.}
  \item{auc}{an \dQuote{auc} object from the \code{\link{auc}}
    function, whose curve is used with its (partial) AUC specification.
  }
  \item{smooth.roc}{not available for \link[=smooth.roc]{smoothed} ROC
    curves, available only to catch the error and provide a clear error
    message.
  }
  \item{response, predictor}{arguments for the \code{\link{roc}} function.
    Superseded: build the curve with \code{\link{roc}} first (see
    \link{all_in_one_calls}).}
  \item{formula, data}{a formula (and possibly a data object) of type
	response~predictor for the \code{\link{roc}} function.
    Superseded, like \code{response}.
  }
  \item{subset, na.action}{arguments for \code{\link{model.frame}},
    used with \code{formula} and \code{data} to build the \code{\link{roc}} curve.
    Superseded, like \code{formula}.
  }
  \item{conf.level}{the confidence level, as a fraction: \code{level} of \code{\link[=confint.roc]{confint}}.}
  \item{sides, thresholds, boot.n, boot.stratified, progress, cl}{as in \code{\link[=confint.roc]{confint}}.}
  \item{parallel}{DEPRECATED. A value other than \code{FALSE} will produce a warning.
    The argument will be removed in a future version.}
  \item{\dots}{further arguments passed to or from other methods,
    especially arguments for \code{\link{roc}} and \code{ci.thresholds.roc}
    when calling \code{ci.thresholds.default} or \code{ci.thresholds.formula}.
    For \code{ci.thresholds.auc}, the arguments of \code{ci.thresholds.roc}.
    Arguments \code{best.method} and \code{best.weights} to \code{\link{coords}}.
  }
}

\details{
  \code{ci.thresholds.formula} and \code{ci.thresholds.default} build the ROC curve
  with \code{\link{roc}} first (superseded, see \link{all_in_one_calls}).
  The intervals are computed as by \code{confint(x, "thresholds")}: see
  the \sQuote{Points of the curve} and \sQuote{Bootstrap} sections of
  \code{\link{confint.roc}}.
}

\value{
  A list of length 2 and class \dQuote{ci.thresholds}, \dQuote{ci} and \dQuote{list} (in this order), with the confidence
  intervals of the CI and the following items:
  \item{specificity}{a matrix of CI for the specificity. Row (names) are the
	thresholds, the first column the lower bound, the 2nd column the
	median and the 3rd column the upper bound.
  }
  \item{sensitivity}{same than specificity.}
  Additionally, the list has the following attributes: 
  \item{conf.level}{the width of the CI, in fraction.}
  \item{sides}{the sides of the CI.}
  \item{boot.n}{the number of bootstrap replicates.}
  \item{boot.stratified}{whether or not the bootstrapping was stratified.}
  \item{thresholds}{the thresholds, as given in argument.}
  \item{roc}{the object of class \dQuote{\link{roc}} that was used to
	compute the CI, without its \code{auc} and \code{ci}.
  }
}

\seealso{
  \code{\link{roc}},
  \code{\link{ci}}
}

\examples{
data(aSAH)
roc1 <- roc(aSAH$outcome, aSAH$s100b)

# All local maxima thresholds
\dontrun{
ci1 <- ci.thresholds(roc1)}\dontshow{
ci1 <- ci.thresholds(roc1, boot.n = 10)}
ci1

# Plot the CI on the curve
plot(roc1)
plot(ci1)

# Specific thresholds, and another confidence level
\dontrun{
ci.thresholds(roc1, thresholds = c(0.5, 1, 2), conf.level = 0.9)}\dontshow{
ci.thresholds(roc1, thresholds = c(0.5, 1, 2), conf.level = 0.9, boot.n = 10)}
}

\keyword{univar}
\keyword{nonparametric}
\keyword{utilities}
\keyword{roc}
