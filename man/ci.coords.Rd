\encoding{UTF-8}
\name{ci.coords}
\alias{ci.coords}
\alias{ci.coords.auc}
\alias{ci.coords.default}
\alias{ci.coords.formula}
\alias{ci.coords.roc}
\alias{ci.coords.smooth.roc}

\title{
  Compute the confidence interval of arbitrary coordinates
}

\description{
  This function computes the confidence interval (CI) of the coordinates
  of a ROC curves with the \code{\link{coords}} function.

  Superseded by \code{\link[=confint.roc]{confint}(x, "coords")} (see
  \link{ci_to_confint}).
}

\usage{
# ci.coords(...)
\S3method{ci.coords}{auc}(auc, ...)
\S3method{ci.coords}{roc}(roc, x,
input="threshold",
ret=c("threshold", "specificity", "sensitivity"),
best.method=c("youden", "closest.topleft"), best.weights=c(1, 0.5),
best.policy = c("unique.stop", "stop", "omit", "random"),
conf.level=0.95, boot.n=2000,
boot.stratified=TRUE,
progress = getOption("pROCProgress", interactive()), cl = NULL,
sides = c("two.sided", "lower", "upper"),
interpolate = c("linear", "conservative", "nearest"), ...) 
\S3method{ci.coords}{formula}(formula, data, ..., subset, na.action)
\S3method{ci.coords}{smooth.roc}(smooth.roc, x,
input, ret=c("specificity", "sensitivity"),
best.method=c("youden", "closest.topleft"), best.weights=c(1, 0.5),
best.policy = c("unique.stop", "stop", "omit", "random"),
conf.level=0.95, boot.n=2000,
boot.stratified=TRUE,
progress = getOption("pROCProgress", interactive()), cl = NULL,
sides = c("two.sided", "lower", "upper"),
interpolate = c("linear", "conservative", "nearest"), ...)
\S3method{ci.coords}{default}(response, predictor, ...)
}
		   
\arguments{
  \item{auc, roc, smooth.roc}{a \dQuote{roc} object from the
	\code{\link{roc}} function, a \dQuote{smooth.roc} object from the
	\code{\link[=smooth.roc]{smooth}} function, or an \dQuote{auc} object
	from the \code{\link{auc}} function, whose curve is used with its
	(partial) AUC specification.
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
  \item{x, ret, best.method, best.weights, interpolate, input, best.policy, sides, boot.n, boot.stratified, progress, cl}{as in \code{\link[=confint.roc]{confint}}.}
  \item{conf.level}{the confidence level, as a fraction: \code{level} of \code{\link[=confint.roc]{confint}}.}
  \item{\dots}{further arguments passed to or from other methods,
    especially arguments for \code{\link{roc}} and \code{ci.coords.roc}
    when calling \code{ci.coords.default} or \code{ci.coords.formula}.
    For \code{ci.coords.auc}, the arguments of \code{ci.coords.roc} or
    \code{ci.coords.smooth.roc}.
  }
}

\details{
  \code{ci.coords.formula} and \code{ci.coords.default} build the ROC curve
  with \code{\link{roc}} first (superseded, see \link{all_in_one_calls}).
  The intervals are computed as by \code{confint(x, "coords")}: see
  the \sQuote{Points of the curve} and \sQuote{Bootstrap} sections of
  \code{\link{confint.roc}}.
}

\value{
  \bold{Note:} changed in version 1.16.
  
  A list of the same length as \code{ret} and named as \code{ret}, and of 
  class \dQuote{ci.coords}, \dQuote{ci} and \dQuote{list} (in this order).
  
  Each element of the list is a matrix of the confidence intervals with
  rows given by \code{x} and with 3 columns, the lower bound of the CI, 
  the median, and the upper bound of the CI.
  
  Additionally, the list has the following attributes: 
  
  \item{conf.level}{the width of the CI, in fraction.}
  \item{sides}{the sides of the CI.}
  \item{boot.n}{the number of bootstrap replicates.}
  \item{boot.stratified}{whether or not the bootstrapping was stratified.}
  \item{input}{the input coordinate, as given in argument.}
  \item{x}{the coordinates used to calculate the CI, as given in argument.}
  \item{ret}{the return values, as given in argument or substituted by
  	\code{\link{coords}}.}
  \item{best.method, best.weights, best.policy, interpolate}{the corresponding
    arguments, as given in argument (\code{best.policy} and
    \code{interpolate} matched; \code{interpolate} is \dQuote{linear}
    with \code{x="precision-recall"}).}
  \item{roc}{the object of class \dQuote{\link{roc}} that was used to
	compute the CI, without its \code{auc} and \code{ci}.
  }
}

\seealso{
  \code{\link{roc}},
  \code{\link{coords}},
  \code{\link{ci}}
}

\examples{
data(aSAH)
roc1 <- roc(aSAH$outcome, aSAH$s100b)

# Specificity, PPV and true positives at the best threshold
\dontrun{
ci.coords(roc1, x = "best", input = "threshold",
          ret = c("specificity", "ppv", "tp"))}\dontshow{
ci.coords(roc1, x = "best", input = "threshold",
          ret = c("specificity", "ppv", "tp"), boot.n = 10)}

# At given sensitivities
\dontrun{
ci.coords(roc1, x = c(0.1, 0.5, 0.9), input = "sensitivity",
          ret = c("specificity", "ppv"))}\dontshow{
ci.coords(roc1, x = c(0.1, 0.5, 0.9), input = "sensitivity",
          ret = c("specificity", "ppv"), boot.n = 10)}

# Smoothed curves are bootstrapped as well
\dontrun{
ci.coords(smooth(roc1), x = 0.9, input = "sensitivity", ret = "specificity")}\dontshow{
ci.coords(smooth(roc1), x = 0.9, input = "sensitivity", ret = "specificity",
          boot.n = 10)}
}

\keyword{univar}
\keyword{nonparametric}
\keyword{utilities}
\keyword{roc}
