\encoding{UTF-8}
\name{ci.auc.multiclass.roc}
\alias{ci.multiclass.roc}
\alias{ci.multiclass.auc}
\alias{ci.mv.multiclass.roc}
\alias{ci.mv.multiclass.auc}
\alias{ci.auc.multiclass.roc}
\alias{ci.auc.multiclass.auc}
\alias{ci.auc.mv.multiclass.roc}
\alias{ci.auc.mv.multiclass.auc}
\alias{var.multiclass.roc}
\alias{var.multiclass.auc}
\alias{var.mv.multiclass.roc}
\alias{var.mv.multiclass.auc}
\alias{cov.multiclass.roc}
\alias{cov.multiclass.auc}
\alias{cov.mv.multiclass.roc}
\alias{cov.mv.multiclass.auc}
\alias{roc.test.multiclass.roc}
\alias{roc.test.multiclass.auc}
\alias{roc.test.mv.multiclass.roc}
\alias{roc.test.mv.multiclass.auc}
\alias{are.paired.multiclass.roc}
\alias{are.paired.multiclass.auc}
\alias{are.paired.mv.multiclass.roc}
\alias{are.paired.mv.multiclass.auc}

\title{
  Confidence interval, variance and comparison of multiclass AUCs
}
\description{
  These functions compute the confidence interval and the variance of
  the AUC of a \code{\link{multiclass.roc}} curve, and the covariance
  and the test of the difference between the AUCs of two of them, with
  the bootstrap.
}
\usage{
\S3method{ci}{multiclass.roc}(multiclass.roc, of = c("auc", "thresholds", "sp", "se",
  "coords"), ...)
\S3method{ci.auc}{multiclass.roc}(multiclass.roc, conf.level = 0.95,
  method = "bootstrap", boot.n = 2000, boot.stratified = TRUE,
  progress = getOption("pROCProgress", interactive()), cl = NULL,
  sides = c("two.sided", "lower", "upper"), ...)
\S3method{var}{multiclass.roc}(multiclass.roc, method = "bootstrap", boot.n = 2000,
  boot.stratified = TRUE,
  progress = getOption("pROCProgress", interactive()), cl = NULL, ...)
\S3method{cov}{multiclass.roc}(roc1, roc2, method = "bootstrap", boot.n = 2000,
  boot.stratified = TRUE, boot.return = FALSE,
  progress = getOption("pROCProgress", interactive()), paired = NULL,
  cl = NULL, ...)
\S3method{roc.test}{multiclass.roc}(roc1, roc2, method = "bootstrap",
  alternative = c("two.sided", "less", "greater"), paired = NULL,
  boot.n = 2000, boot.stratified = TRUE,
  progress = getOption("pROCProgress", interactive()), conf.level = 0.95,
  cl = NULL, ...)
\S3method{are.paired}{multiclass.roc}(roc1, roc2, ...)
}

\arguments{
  \item{multiclass.roc, roc1, roc2}{\dQuote{multiclass.roc} or
    \dQuote{mv.multiclass.roc} objects from the
    \code{\link{multiclass.roc}} function, or their AUC from the
    \code{\link{auc}} function. The AUC is the one of the object:
    to choose its \code{average} or a partial AUC, pass the result of
    \code{\link{auc}}.
  }
  \item{of}{only \dQuote{auc} is available for multiclass curves.}
  \item{conf.level, sides}{the width and the sides of the confidence
    interval, as in \code{\link{ci.auc}}.
  }
  \item{method}{the method to use: only \dQuote{bootstrap}.}
  \item{boot.n}{the number of bootstrap replicates.}
  \item{boot.stratified}{if \code{TRUE} (default), each replicate
    contains the same number of observations of each class as the
    original sample. Otherwise the observations are resampled
    regardless of their class.
  }
  \item{boot.return}{if \code{TRUE}, the bootstrap replicates of the two
    AUCs are returned in the \dQuote{resampled.values} attribute of the
    covariance.
  }
  \item{alternative}{the alternative hypothesis, as in
    \code{\link{roc.test}}.
  }
  \item{paired}{whether the two curves are paired (see
    \sQuote{Details}). With \code{NULL} (default) it is detected with
    \code{are.paired}.
  }
  \item{progress, cl}{the progress bar and the cluster of the
    bootstrap, as in \code{\link{ci.auc}}.
  }
  \item{\dots}{for \code{ci}, further arguments for \code{ci.auc}.
    Must be empty for the other functions.}
}

\details{
  Hand and Till (2001) recommend the bootstrap for the multiclass AUC.
  In each bootstrap replicate the observations are resampled once and
  all the curves of the multiclass curve are built again on them. The
  curves of a replicate
  keep the \code{direction} they have in the original curve:
  \code{direction="auto"} is not applied again.

  \code{ci.auc} returns the percentiles of the AUCs of the replicates,
  and \code{var} and \code{cov} their variance and covariance.
  \code{roc.test} computes
  \deqn{D=\frac{AUC1-AUC2}{s}}{D=(AUC1-AUC2)/s}
  where s is the standard deviation of the differences between the AUCs
  of the replicates, and compares it to the normal distribution, as the
  bootstrap test of two ROC curves (see \code{\link{roc.test}}).

  Observations are resampled with their weight (see the
  \sQuote{Observation weights} section of \code{\link{roc}}).

  Two multiclass curves are paired if they were built on the same
  response with the same levels and the same weights. As for two ROC
  curves, they are then
  compared on the observations they share: if one has observations
  that are missing in the other, both are built again without them,
  with the same directions. Curves without a shared observation in one
  of the classes are not paired.
  Paired curves are resampled together. The covariance of unpaired
  curves is 0. A multiclass curve is never paired with a ROC curve.

  A replicate in which a curve has no observation left in one of its
  classes is ignored with a warning: this can happen with
  \code{boot.stratified=FALSE}, or with missing values in some columns
  of the predictor.
}

\value{
  \code{ci} and \code{ci.auc} return an object of class \dQuote{ci.auc}
  (see \code{\link{ci.auc}}), \code{var} and \code{cov} a number,
  \code{roc.test} an object of class \dQuote{htest} with the elements
  described in \code{\link{roc.test}}, and \code{are.paired}
  \code{TRUE} or \code{FALSE}.
}

\references{
  David J. Hand and Robert J. Till (2001). A Simple Generalisation of
  the Area Under the ROC Curve for Multiple Class Classification
  Problems. \emph{Machine Learning} \bold{45}(2), p. 171--186. DOI:
  \doi{10.1023/A:1010920819831}.
}

\seealso{
\code{\link{multiclass.roc}}, \code{\link{auc}}, \code{\link{ci.auc}},
\code{\link{roc.test}}
}
\examples{
data(aSAH)

# Two markers for the same three classes
mroc1 <- multiclass.roc(aSAH$gos6, aSAH$s100b, levels = c(3, 4, 5))
mroc2 <- multiclass.roc(aSAH$gos6, aSAH$ndka, levels = c(3, 4, 5))

\dontrun{
ci(mroc1)
var(mroc1)
# The AUC is chosen with auc()
ci(auc(mroc1, average = "weighted"))
ci(auc(mroc1, partial.auc = c(1, 0.9)), boot.stratified = FALSE)

# Compare the two markers
are.paired(mroc1, mroc2)
roc.test(mroc1, mroc2)
cov(mroc1, mroc2)
}
\dontshow{
ci(mroc1, boot.n = 10)
roc.test(mroc1, mroc2, boot.n = 10)
}
}

\keyword{univar}
\keyword{nonparametric}
\keyword{utilities}
\keyword{htest}
\keyword{roc}
