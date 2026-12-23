\encoding{UTF-8}
\name{ci.se}
\alias{ci.se}
\alias{ci.se.default}
\alias{ci.se.formula}
\alias{ci.se.roc}
\alias{ci.se.smooth.roc}

\title{
  Compute the confidence interval of sensitivities at given specificities
}

\description{
  This function computes the confidence interval (CI) of the sensitivity
  at the given specificity points.

  Superseded by \code{\link[=confint.roc]{confint}(x, "se")} (see
  \link{ci_to_confint}).
}

\usage{
# ci.se(...)
\S3method{ci.se}{roc}(roc, specificities = seq(0, 100, 10) / ifelse(roc$percent,
1, 100), conf.level=0.95, boot.n=2000, boot.stratified=TRUE,
progress = getOption("pROCProgress", interactive()), parallel=FALSE, cl = NULL,
sides = c("two.sided", "lower", "upper"), method = NULL, ...) 
\S3method{ci.se}{smooth.roc}(smooth.roc, specificities = seq(0, 100, 10) /
ifelse(smooth.roc$percent, 1, 100), conf.level=0.95, boot.n=2000,
boot.stratified=TRUE, progress = getOption("pROCProgress", interactive()),
parallel=FALSE, cl = NULL,
sides = c("two.sided", "lower", "upper"), method = NULL, ...)
\S3method{ci.se}{formula}(formula, data, ..., subset, na.action)
\S3method{ci.se}{default}(response, predictor, ...)
}
		   
\arguments{
  \item{roc, smooth.roc}{a \dQuote{roc} object from the
	\code{\link{roc}} function, or a \dQuote{smooth.roc} object from the
	\code{\link[=smooth.roc]{smooth}} function.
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
  \item{specificities}{on which specificities to evaluate the CI.
  }
  \item{conf.level}{the confidence level, as a fraction: \code{level} of \code{\link[=confint.roc]{confint}}.}
  \item{sides, method, boot.n, boot.stratified, progress, cl}{as in \code{\link[=confint.roc]{confint}}.}
  \item{parallel}{DEPRECATED. A value other than \code{FALSE} will produce a warning.
    The argument will be removed in a future version.}
  \item{\dots}{further arguments passed to or from other methods,
    especially arguments for \code{\link{roc}} and \code{ci.se.roc}
    when calling \code{ci.se.default} or \code{ci.se.formula}.
  }
}

\details{
  \code{ci.se.formula} and \code{ci.se.default} build the ROC curve
  with \code{\link{roc}} first (superseded, see \link{all_in_one_calls}).
  The intervals are computed as by \code{confint(x, "se")}: see
  the \sQuote{Points of the curve} and \sQuote{Bootstrap} sections of
  \code{\link{confint.roc}}.
}

\value{
  A matrix of class \dQuote{ci.se}, \dQuote{ci} and \dQuote{matrix} (in this order)
  containing the given sensitivities. Row (names) are the
  specificities, the first column the lower bound, the 2nd column the
  median (the point of the curve with \code{method="ml"}) and the 3rd column the upper bound.

  Additionally, the list has the following attributes: 
  \item{conf.level}{the width of the CI, in fraction.}
  \item{sides}{the sides of the CI.}
  \item{method}{the method of the CI: \dQuote{bootstrap} or \dQuote{ml}.}
  \item{boot.n}{the number of bootstrap replicates (not with \code{method="ml"}).}
  \item{boot.stratified}{whether or not the bootstrapping was stratified
    (not with \code{method="ml"}).}
  \item{specificities}{the specificities as given in argument.}
  \item{roc}{the object of class \dQuote{\link{roc}} that was used to
	compute the CI, without its \code{auc} and \code{ci}.
  }
}

\seealso{
  \code{\link{roc}},
  \code{\link{ci}},
  \code{\link{ci.sp}},
  \code{\link{plot.ci}}
}

\examples{
data(aSAH)
roc1 <- roc(aSAH$outcome, aSAH$s100b)

# Sensitivity at the default specificities
\dontrun{
ci1 <- ci.se(roc1)}\dontshow{
ci1 <- ci.se(roc1, boot.n = 10)}
ci1

# Plot the CI on the curve
plot(roc1)
plot(ci1)

# Specific specificities, and another confidence level
\dontrun{
ci.se(roc1, c(.95, .9, .85), conf.level = 0.9)}\dontshow{
ci.se(roc1, c(.95, .9, .85), conf.level = 0.9, boot.n = 10)}

# Smoothed curves
ci.se(smooth(roc1))
\dontrun{
ci.se(smooth(roc1, method = "density"))}\dontshow{
ci.se(smooth(roc1, method = "density"), boot.n = 10)}
}

\keyword{univar}
\keyword{nonparametric}
\keyword{utilities}
\keyword{roc}
