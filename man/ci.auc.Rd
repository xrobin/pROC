\encoding{UTF-8}
\name{ci.auc}
\alias{ci.auc}
\alias{ci.auc.auc}
\alias{ci.auc.default}
\alias{ci.auc.formula}
\alias{ci.auc.roc}
\alias{ci.auc.smooth.roc}

\title{
  Compute the confidence interval of the AUC
}

\description{
  This function computes the confidence interval (CI) of an area under
  the curve (AUC).

  Superseded by \code{\link[=confint.roc]{confint}(x)} (see
  \link{ci_to_confint}).
}

\usage{
# ci.auc(...)
\S3method{ci.auc}{roc}(roc, conf.level=0.95, method=c("delong",
"bootstrap"), boot.n = 2000, boot.stratified = TRUE, reuse.auc=TRUE,
progress = getOption("pROCProgress", interactive()), parallel=FALSE, cl = NULL,
sides = c("two.sided", "lower", "upper"), ..., scale = c("auc", "logit"))
\S3method{ci.auc}{smooth.roc}(smooth.roc, conf.level=0.95, boot.n=2000,
boot.stratified=TRUE, reuse.auc=TRUE,
progress = getOption("pROCProgress", interactive()), parallel=FALSE, cl = NULL,
sides = c("two.sided", "lower", "upper"), ...,
method = NULL, scale = c("auc", "logit"))
\S3method{ci.auc}{auc}(auc, ...)
\S3method{ci.auc}{formula}(formula, data, ..., subset, na.action)
\S3method{ci.auc}{default}(response, predictor, ...)
}
		   
\arguments{
  \item{roc, smooth.roc}{a \dQuote{roc} object from the
	\code{\link{roc}} function, or a \dQuote{smooth.roc} object from the
	\code{\link[=smooth.roc]{smooth}} function.
  }
  \item{auc}{an \dQuote{auc} object from the \code{\link{auc}} function.}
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
  \item{method, scale, sides, boot.n, boot.stratified, progress, cl}{as in \code{\link[=confint.roc]{confint}}.}
  \item{reuse.auc}{if \code{TRUE} (default) and the \dQuote{roc} object
    contains an \dQuote{auc} field, re-use these specifications for the
    test. If false, use optional \code{\dots} arguments to
	\code{\link{auc}}. See \sQuote{AUC specification}.
    Superseded: pass an \code{auc} object instead (see
    \link{all_in_one_calls}).
  }
  \item{parallel}{DEPRECATED. A value other than \code{FALSE} will produce a warning.
    The argument will be removed in a future version.}
  \item{\dots}{further arguments passed to or from other methods,
    especially arguments for \code{\link{roc}} and \code{ci.auc.roc}
    when calling \code{ci.auc.default} or \code{ci.auc.formula}.
    Arguments for \code{\link{auc}} if applicable.
  }
}

\details{
  \code{ci.auc.formula} and \code{ci.auc.default} build the ROC curve
  with \code{\link{roc}} first (superseded, see \link{all_in_one_calls}).
  The intervals are computed as by \code{confint(x)}: see
  the \sQuote{Areas under the ROC curve} and \sQuote{Bootstrap} sections of
  \code{\link{confint.roc}}.
}

\section{AUC specification}{
  For a partial AUC, pass an \code{auc} object from \code{\link{auc}}
  instead of a curve. With a curve, the \dQuote{auc} field of the curve is
  used, or the partial AUC arguments in \code{\dots}, depending on
  \code{reuse.auc}: this is superseded (see \link{all_in_one_calls}).
}

\value{
A numeric vector of length 3 and class \dQuote{ci.auc}, \dQuote{ci} and \dQuote{numeric} (in this order), with the lower
bound, the central value and the upper bound of the CI, and the following attributes:
\item{conf.level}{the width of the CI, in fraction.}
\item{sides}{the sides of the CI.}
\item{method}{the method employed.}
\item{boot.n}{the number of bootstrap replicates.}
\item{boot.stratified}{whether or not the bootstrapping was stratified.}
\item{scale}{the scale of the CI (\dQuote{auc} or \dQuote{logit}) with
  \code{method="delong"}, \code{"unbiased"}, \code{"ml"}, \code{"hanley.mcneil"} and
  \code{"hanley.mcneil.exp"}, \code{NULL} with
  \code{method="bootstrap"}.}
\item{auc}{an object of class \dQuote{\link{auc}} stored for reference about the
  computed AUC details (partial, percent, ...)}

The central value is the AUC itself with \code{method="delong"},
\code{"unbiased"}, \code{"ml"}, \code{"hanley.mcneil"} and \code{"hanley.mcneil.exp"}, and the
median of the bootstrapped AUCs with \code{method="bootstrap"}.

The \code{aucs} item is not included in this list since version 1.2 for
consistency reasons.
}
\seealso{
  \code{\link{roc}}, \code{\link{auc}}, \code{\link[=confint.roc]{confint}}
}

\examples{
data(aSAH)
roc1 <- roc(aSAH$outcome, aSAH$s100b)

# The CI of the full AUC uses DeLong's method, no bootstrap involved
ci.auc(roc1)

# You can also write:
ci(roc1)
ci(auc(roc1))

# One-sided CI: a lower confidence bound
ci.auc(roc1, sides = "lower")

# Partial AUC: pass an auc object. The CI is bootstrapped
auc1 <- auc(roc1, partial.auc = c(1, .8), partial.auc.focus = "se",
            partial.auc.correct = TRUE)
\dontrun{
ci.auc(auc1)}\dontshow{
ci.auc(auc1, boot.n = 10)}

# Binormal and proper smoothed curves: ML method
ci.auc(smooth(roc1))

# Other smoothed curves are bootstrapped
\dontrun{
ci.auc(smooth(roc1, method = "density"))}\dontshow{
ci.auc(smooth(roc1, method = "density"), boot.n = 10)}
}

\keyword{univar}
\keyword{nonparametric}
\keyword{utilities}
\keyword{roc}
