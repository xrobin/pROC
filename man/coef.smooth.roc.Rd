\encoding{UTF-8}
\name{coef.smooth.roc}
\alias{coef}
\alias{vcov}
\alias{coef.smooth.roc}
\alias{vcov.smooth.roc}

\title{
  Parameters of a binormal or proper smoothed ROC curve
}
\description{
  The maximum-likelihood estimates of the parameters of a ROC curve
  smoothed with \code{method="binormal"} (\eqn{a} and \eqn{b}) or
  \code{method="proper"} (\eqn{d_a}{d_a} and \eqn{c}), and their
  variance-covariance matrix.
}
\usage{
\S3method{coef}{smooth.roc}(object, ...)
\S3method{vcov}{smooth.roc}(object, ...)
}

\arguments{
  \item{object}{a \dQuote{smooth.roc} object from
    \code{\link[=smooth.roc]{smooth}}. \code{vcov} needs
    \code{method="binormal"} or \code{"proper"}.
  }
  \item{\dots}{ignored.}
}

\details{
  The binormal model is
  \eqn{\Phi^{-1}(TPF) = a + b \Phi^{-1}(FPF)}{qnorm(TPF) = a + b * qnorm(FPF)}
  (see \code{\link[=smooth.roc]{smooth}}). The variance-covariance
  matrix is the \eqn{(a, b)} block of the inverse of the expected
  information at the maximum of the likelihood over \eqn{a}, \eqn{b} and
  the category boundaries (Dorfman and Alf, 1969, p. 490). When the
  log-likelihood is nearly flat in one direction (the smallest eigenvalue
  of the inverse of this matrix is not more than
  \eqn{10^{-6}}{1e-6} times the other one), the variance of the
  parameters is undefined: \code{vcov} returns \code{NA} with a warning.
  Up to \eqn{10^{-4}}{1e-4} times, it is unreliable: \code{vcov} warns.

  For the proper binormal model of Metz and Pan (1999), it is the
  \eqn{(d_a, c)}{(d_a, c)} block of the inverse of the expected
  information over \eqn{d_a}{d_a}, \eqn{c} and the category boundaries
  (Pesce and Metz, 2007, pp. 819--820). When the log-likelihood is nearly
  flat in one direction (the smallest eigenvalue of the information is
  less than \eqn{10^{-6}}{1e-6} times the next one, as when \eqn{d_a}{d_a}
  is close to 0), the variance of the parameters is undefined (Pesce and
  Metz, 2007, p. 821): \code{vcov} returns \code{NA} with a warning.
  The limit of perfect performance has no variance either.
  When that eigenvalue is less than \eqn{10^{-4}}{1e-4} times the next
  one, the variance is unreliable: \code{vcov} warns. At the chance
  line (\eqn{d_a = c = 0}{d_a = c = 0}), the variance is unstable (Pesce
  and Metz, 2007, p. 828) and \code{vcov} warns. Pesce and Metz
  (2007, p. 821) found the estimated variances of the parameters less
  reliable than that of the AUC.
  In small samples the estimates of \eqn{d_a}{d_a} and \eqn{c} can be
  biased while the curve stays close to the true one (Metz and Pan,
  1999, p. 30): interpret the curve and its AUC rather than the
  parameters.

  The category boundaries are not included.
  \code{confint(smooth.roc, "parameters")} gives the confidence intervals
  of the parameters (see \code{\link[=confint.roc]{confint}}).
}

\value{
  \code{coef}: a named vector with \code{a} and \code{b}, or
  \code{da} and \code{c}, or \code{NULL} for curves smoothed with
  other methods.

  \code{vcov}: a 2x2 matrix with rows and columns named as \code{coef}.
}

\references{
  Donald D. Dorfman and Edward Alf, Jr. (1969) ``Maximum-likelihood
  estimation of parameters of signal-detection theory and determination of
  confidence intervals---rating-method data''. \emph{Journal of
  Mathematical Psychology} \bold{6}, 487--496. DOI:
  \doi{10.1016/0022-2496(69)90019-4}.

  Charles E. Metz and Xiaochuan Pan (1999) ``"Proper" binormal ROC curves:
  theory and maximum-likelihood estimation''. \emph{Journal of
  Mathematical Psychology} \bold{43}, 1--33. DOI:
  \doi{10.1006/jmps.1998.1218}.

  Lorenzo L. Pesce and Charles E. Metz (2007) ``Reliable and
  computationally efficient maximum-likelihood estimation of "proper"
  binormal ROC curves''. \emph{Academic Radiology} \bold{14}, 814--829.
  DOI: \doi{10.1016/j.acra.2007.03.012}.
}

\seealso{
  \code{\link[=smooth.roc]{smooth}}, \code{\link[=confint.roc]{confint}}, \code{\link{var}}
}

\examples{
data(aSAH)
smooth1 <- smooth(roc(aSAH$outcome, aSAH$s100b))
coef(smooth1)
vcov(smooth1)
# Standard errors
sqrt(diag(vcov(smooth1)))
# Confidence intervals
confint(smooth1, "parameters")

# Proper binormal curve (needs the mvtnorm package)
if (requireNamespace("mvtnorm", quietly = TRUE)) {
  smooth2 <- smooth(roc(aSAH$outcome, aSAH$wfns), method = "proper")
  print(coef(smooth2))
  print(vcov(smooth2))
  print(confint(smooth2, "parameters"))
}
}

\keyword{univar}
\keyword{nonparametric}
\keyword{utilities}
\keyword{roc}
