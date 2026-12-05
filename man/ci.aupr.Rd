\encoding{UTF-8}
\name{ci.aupr}
\alias{ci.aupr}
\alias{ci.aupr.aupr}
\alias{ci.aupr.roc}
\alias{ci.auprg}
\alias{ci.auprg.auprg}
\alias{ci.auprg.roc}

\title{
  Compute the confidence interval of the area under the precision-recall
  and precision-recall-gain curves
}

\description{
  These functions compute the bootstrap confidence interval (CI) of an
  area under the precision-recall curve (\code{\link{aupr}}) or under
  the precision-recall-gain curve (\code{\link{auprg}}).

  Superseded by \code{\link[=confint.roc]{confint}(aupr)} (see
  \link{ci_to_confint}).
}

\usage{
# ci.aupr(...)
\S3method{ci.aupr}{aupr}(aupr, conf.level=0.95, method="bootstrap", boot.n=2000,
boot.stratified=TRUE, progress=getOption("pROCProgress", interactive()),
cl=NULL, sides=c("two.sided", "lower", "upper"), ...)
\S3method{ci.aupr}{roc}(roc, ...)
# ci.auprg(...)
\S3method{ci.auprg}{auprg}(auprg, conf.level=0.95, method="bootstrap", boot.n=2000,
boot.stratified=TRUE, progress=getOption("pROCProgress", interactive()),
cl=NULL, sides=c("two.sided", "lower", "upper"), ...)
\S3method{ci.auprg}{roc}(roc, ...)
}

\arguments{
  \item{aupr, auprg}{an \dQuote{aupr} object from the \code{\link{aupr}}
    function, or an \dQuote{auprg} object from the \code{\link{auprg}}
    function.
  }
  \item{roc}{a \dQuote{roc} object from the \code{\link{roc}} function,
    whose area is computed first.
  }
  \item{conf.level}{the confidence level, as a fraction: \code{level} of \code{\link[=confint.roc]{confint}}.}
  \item{method, boot.n, boot.stratified, progress, cl, sides}{as in \code{\link[=confint.roc]{confint}}.}
  \item{\dots}{arguments for \code{ci.aupr.aupr} or
    \code{ci.auprg.auprg} when calling the \code{roc} methods. Not used
    otherwise.
  }
}

\details{
  The intervals are computed as by \code{confint(aupr(x))} or
  \code{confint(auprg(x))}: see the \sQuote{Areas under the precision-recall
  and precision-recall-gain curves} and \sQuote{Bootstrap} sections of
  \code{\link{confint.roc}}.
}

\value{
  A numeric vector of length 3 and class \dQuote{ci.aupr} or
  \dQuote{ci.auprg}, and \dQuote{ci} (in this order),
  with the lower bound, the median and the upper bound of the CI, and
  the following attributes:
  \item{conf.level}{the width of the CI, in fraction.}
  \item{sides}{the sides of the CI.}
  \item{method}{the method employed, \dQuote{bootstrap}.}
  \item{boot.n}{the number of bootstrap replicates.}
  \item{boot.stratified}{whether or not the bootstrapping was stratified.}
  \item{aupr, auprg}{the area, an object of class \dQuote{\link{aupr}}
    or \dQuote{\link{auprg}}, stored in the attribute of its class.}
}

\seealso{
  \code{\link{aupr}}, \code{\link{auprg}}, \code{\link{ci}},
  \code{\link[=var.roc]{var}}
}

\examples{
data(aSAH)
roc1 <- roc(aSAH$outcome, aSAH$s100b)

\dontrun{
ci(aupr(roc1))
ci.auprg(roc1)

# One-sided, with more replicates
ci(aupr(roc1), sides = "lower", boot.n = 10000)
}
\dontshow{
ci(aupr(roc1), boot.n = 10)
}
}

\keyword{univar}
\keyword{nonparametric}
\keyword{utilities}
\keyword{roc}
