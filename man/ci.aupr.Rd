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
  \item{conf.level}{the width of the confidence interval as [0,1], never
    in percent. Default: 0.95, resulting in a 95\% CI.
  }
  \item{method}{the method to use: only \dQuote{bootstrap} is available.}
  \item{boot.n}{the number of bootstrap replicates. Default: 2000.}
  \item{boot.stratified}{should the bootstrap be stratified (default, same
    number of cases/controls in each replicate than in the original
    sample) or not. See details.
  }
  \item{progress, cl}{the progress bar and the parallel execution of the
    bootstrap, as in \code{\link{ci.auc}}.
  }
  \item{sides}{the sides of the confidence interval: \dQuote{two.sided}
    (default), \dQuote{lower} for a lower confidence bound only, or
    \dQuote{upper} for an upper confidence bound only. The other bound
    is the limit of the values the area can take: 0 or 1 (100 in
    percent) for the area under the precision-recall curve, and
    \code{-Inf} or 1 (100) for the area under the precision-recall-gain
    curve.
  }
  \item{\dots}{arguments for \code{ci.aupr.aupr} or
    \code{ci.auprg.auprg} when calling the \code{roc} methods. Not used
    otherwise.
  }
}

\details{
  The area is computed on \code{boot.n} bootstrap replicates of the
  curve, and the CI is given by the quantiles of these areas. For more
  details about the bootstrap, see the Bootstrap section in
  \link[=pROC-package]{this package's documentation}.

  Both areas depend on the prevalence. The stratified bootstrap keeps
  the numbers of cases and controls, hence without observation weights
  the prevalence, of the original sample in every replicate, as
  recommended by Boyd \emph{et al.} (2013, section 3.2). With
  \code{boot.stratified=FALSE} the prevalence varies between the
  replicates, and a replicate without case or control is ignored with
  a warning.

  Boyd \emph{et al.} (2013, section 4.2) report that the coverage of
  the bootstrap CI of the area under the precision-recall curve can be
  below its nominal level with few cases.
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

\references{
  Kendrick Boyd, Kevin H. Eng and C. David Page (2013) ``Area Under the
  Precision-Recall Curve: Point Estimates and Confidence Intervals''.
  \emph{ECML PKDD 2013}, LNAI 8190, 451--466.
  DOI: \doi{10.1007/978-3-642-40994-3_29}.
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
