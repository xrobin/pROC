\encoding{UTF-8}
\name{coef.smooth.roc}
\alias{coef.smooth.roc}
\alias{vcov.smooth.roc}

\title{
  Parameters of a binormal smoothed ROC curve
}
\description{
  The maximum-likelihood estimates of the parameters \eqn{a} and
  \eqn{b} of a ROC curve smoothed with \code{method="binormal"}, and
  their variance-covariance matrix.
}
\usage{
\S3method{coef}{smooth.roc}(object, ...)
\S3method{vcov}{smooth.roc}(object, ...)
}

\arguments{
  \item{object}{a \dQuote{smooth.roc} object from
    \code{\link[=smooth.roc]{smooth}}. \code{vcov} needs
    \code{method="binormal"}.
  }
  \item{\dots}{ignored.}
}

\details{
  The binormal model is
  \eqn{\Phi^{-1}(TPF) = a + b \Phi^{-1}(FPF)}{qnorm(TPF) = a + b * qnorm(FPF)}
  (see \code{\link[=smooth.roc]{smooth}}). The variance-covariance
  matrix is the \eqn{(a, b)} block of the inverse of the expected
  information at the maximum of the likelihood over \eqn{a}, \eqn{b} and
  the category boundaries (Dorfman and Alf, 1969, p. 490). The category
  boundaries are not included. \code{ci(smooth.roc, of = "parameters")}
  gives the confidence intervals of \eqn{a} and \eqn{b} (see
  \code{\link{ci}}).
}

\value{
  \code{coef}: a named vector with \code{a} and \code{b}, or
  \code{NULL} for curves smoothed with other methods.

  \code{vcov}: a 2x2 matrix with rows and columns \code{a} and \code{b}.
}

\references{
  Donald D. Dorfman, Edward Alf, Jr. (1969) ``Maximum-likelihood
  estimation of parameters of signal-detection theory and determination
  of confidence intervals---rating-method data''. \emph{Journal of
  Mathematical Psychology} \bold{6}, 487--496.
  DOI: \doi{10.1016/0022-2496(69)90019-4}.
}

\seealso{
  \code{\link[=smooth.roc]{smooth}}, \code{\link{ci}}, \code{\link{var}}
}

\examples{
data(aSAH)
smooth1 <- smooth(roc(aSAH$outcome, aSAH$s100b))
coef(smooth1)
vcov(smooth1)
# Standard errors
sqrt(diag(vcov(smooth1)))
# Confidence intervals
ci(smooth1, of = "parameters")
}

\keyword{univar}
\keyword{nonparametric}
\keyword{utilities}
\keyword{roc}
