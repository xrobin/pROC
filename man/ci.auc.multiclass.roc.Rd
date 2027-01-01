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
  the bootstrap or a generalisation of the method of DeLong.

  The confidence interval is superseded by
  \code{\link[=confint.roc]{confint}(x)} (see \link{ci_to_confint}).
}
\usage{
\S3method{ci}{multiclass.roc}(multiclass.roc, of = c("auc", "thresholds", "sp", "se",
  "coords"), ...)
\S3method{ci.auc}{multiclass.roc}(multiclass.roc, conf.level = 0.95,
  method = c("delong", "bootstrap"), boot.n = 2000,
  boot.stratified = TRUE, progress = getOption("pROCProgress", interactive()), cl = NULL,
  sides = c("two.sided", "lower", "upper"), ..., scale = c("auc", "logit"))
\S3method{var}{multiclass.roc}(multiclass.roc, method = c("delong", "bootstrap"),
  boot.n = 2000, boot.stratified = TRUE,
  progress = getOption("pROCProgress", interactive()), cl = NULL, ...)
\S3method{cov}{multiclass.roc}(roc1, roc2, method = c("delong", "bootstrap"),
  boot.n = 2000, boot.stratified = TRUE, boot.return = FALSE,
  progress = getOption("pROCProgress", interactive()), paired = NULL,
  cl = NULL, paired.na.action = NULL, ...)
\S3method{roc.test}{multiclass.roc}(roc1, roc2, method = c("delong", "bootstrap"),
  alternative = c("two.sided", "less", "greater", "equivalence"), mu = NULL,
  paired = NULL,
  boot.n = 2000, boot.stratified = TRUE,
  progress = getOption("pROCProgress", interactive()), conf.level = 0.95,
  cl = NULL, paired.na.action = NULL, ...)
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
  \item{conf.level, sides, scale}{the width, the sides and the scale of
    the confidence interval, as in \code{\link[=confint.roc]{confint}}.
  }
  \item{method}{the method to use: \dQuote{delong} or
    \dQuote{bootstrap}. By default \dQuote{delong} where it is available
    (see \sQuote{Details}), \dQuote{bootstrap} otherwise.
  }
  \item{boot.n}{the number of bootstrap replicates, with
    \code{method="bootstrap"}.}
  \item{boot.stratified}{if \code{TRUE} (default), each replicate
    contains the same number of observations of each class as the
    original sample. Otherwise the observations are resampled
    regardless of their class.
  }
  \item{boot.return}{if \code{TRUE}, the bootstrap replicates of the two
    AUCs are returned in the \dQuote{resampled.values} attribute of the
    covariance.
  }
  \item{alternative, mu}{the alternative hypothesis and the null value
    of the difference between the AUCs, as in
    \code{\link{roc.test}}.
  }
  \item{paired}{whether the two curves are paired (see
    \sQuote{Details}). With \code{NULL} (default) it is detected with
    \code{are.paired}.
  }
  \item{paired.na.action}{for paired curves, the patients compared:
    those of either curve with \code{\link{na.pass}} (default, also with
    \code{NULL}), those of
    both curves with \code{\link{na.omit}}, as in \code{\link{roc.test}}
    (see \sQuote{Paired curves}).
  }
  \item{progress, cl}{the progress bar and the cluster of the
    bootstrap, as in \code{\link[=confint.roc]{confint}}.
  }
  \item{\dots}{for \code{ci}, further arguments for \code{ci.auc}.
    Must be empty for the other functions.}
}

\details{
  \subsection{DeLong}{
  Xu (2024) generalises the variance of DeLong \emph{et al.} (1988) to
  the measure \eqn{M} of Hand and Till (2001): the macro-average of the
  full AUCs of one-vs-one curves with one column of predictions per
  class (see \code{\link{multiclass.roc}}). The variance of \eqn{M},
  and the covariance of the \eqn{M} of two paired curves, are computed
  from the placements of the observations in the pairwise curves (Xu's
  equations 29 and 30). It is an approximation that neglects terms in
  \eqn{1/(n_i n_j)}{1/(n_i n_j)}, with \eqn{n_i} the number of
  observations of a class. With two classes and complementary columns,
  such as probabilities, it is the variance of DeLong.
  With patients missing in one of two paired curves, the covariance of
  each class is computed from the placements of the observations in both
  curves, as Zhou and Gatsonis (1996, p. 1690) do for two ROC curves:
  \eqn{n_{12}/(n_1 n_2)}{n12 / (n1 n2)} times the sum of the products of
  their centred placements divided by \eqn{n_{12}-1}{n12 - 1}, with
  \eqn{n_{12}}{n12} the observations of the class in both curves and
  \eqn{n_1}{n1}, \eqn{n_2}{n2} those in each curve.

  \code{confint} returns the normal confidence interval of \eqn{M} with
  this variance, on the \code{scale} described in
  \code{\link{confint.roc}}, and \code{roc.test} compares
  \deqn{Z=\frac{M1-M2}{\sqrt{var(M1)+var(M2)-2cov(M1,M2)}}}{Z=(M1-M2)/sqrt(var(M1)+var(M2)-2cov(M1,M2))}
  to the normal distribution, without the covariance for unpaired
  curves.

  This method is not available for one-vs-rest curves, for a single
  predictor, for the other averages, for partial AUCs, with observation
  weights or with missing values in some columns of the predictor: the
  bootstrap is used instead.
  }

  \subsection{Bootstrap}{
  Hand and Till (2001) recommend the bootstrap for the multiclass AUC.
  In each bootstrap replicate the observations are resampled once and
  all the curves of the multiclass curve are built again on them. The
  curves of a replicate
  keep the \code{direction} they have in the original curve:
  \code{direction="auto"} is not applied again.

  \code{confint} returns the percentiles of the AUCs of the replicates,
  and \code{var} and \code{cov} their variance and covariance.
  \code{roc.test} computes
  \deqn{D=\frac{AUC1-AUC2}{s}}{D=(AUC1-AUC2)/s}
  where s is the standard deviation of the differences between the AUCs
  of the replicates, and compares it to the normal distribution, as the
  bootstrap test of two ROC curves (see \code{\link{roc.test}}).

  Observations are resampled with their weight (see the
  \sQuote{Observation weights} section of \code{\link{roc}}).
  A replicate in which a curve has no observation left in one of its
  classes is ignored with a warning: this can happen with
  \code{boot.stratified=FALSE}, or with missing values in some columns
  of the predictor.
  }

  \subsection{Paired curves}{
  Two multiclass curves are paired if they were built on the same
  response with the same levels and the same weights, and share
  observations of every class. As for two ROC curves, they are then
  compared on all their observations, with the same assumption on the
  missing values (see \code{\link{roc.test}}): paired curves are resampled
  together, on the patients of either curve, each curve with those it
  holds. With \code{paired.na.action = na.omit}, they are compared on
  the observations they share: if one has observations that are missing
  in the other, both are built again without them, with the same
  directions. The covariance of unpaired
  curves is 0. A multiclass curve is never paired with a ROC curve.
  }
}

\value{
  \code{\link[=confint.roc]{confint}} returns a data frame of class
  \dQuote{confint.roc}, the superseded \code{ci} and \code{ci.auc} an
  object of class \dQuote{ci.auc} (see \code{\link{ci.auc}}), \code{var} and \code{cov} a number,
  \code{roc.test} an object of class \dQuote{htest} with the elements
  described in \code{\link{roc.test}}, and \code{are.paired}
  \code{TRUE} or \code{FALSE}.
}

\references{
  David J. Hand and Robert J. Till (2001) ``A Simple Generalisation of the
  Area Under the ROC Curve for Multiple Class Classification Problems''.
  \emph{Machine Learning} \bold{45}, 171--186. DOI:
  \doi{10.1023/A:1010920819831}.

  Elizabeth R. DeLong, David M. DeLong and Daniel L. Clarke-Pearson (1988)
  ``Comparing the areas under two or more correlated receiver operating
  characteristic curves: a nonparametric approach''. \emph{Biometrics}
  \bold{44}, 837--845. DOI: \doi{10.2307/2531595}.

  Jingyan Xu (2024) ``Comparing multi-class classifier performance by
  multi-class ROC analysis: A nonparametric approach''.
  \emph{Neurocomputing} \bold{583}, 127520. DOI:
  \doi{10.1016/j.neucom.2024.127520}.

  Xiao H. Zhou and Constantine A. Gatsonis (1996) ``A simple method for
  comparing correlated ROC curves using incomplete data''.
  \emph{Statistics in Medicine} \bold{15}, 1687--1693. DOI:
  \doi{10.1002/(SICI)1097-0258(19960815)15:15<1687::AID-SIM324>3.0.CO;2-S}.
}

\seealso{
\code{\link{multiclass.roc}}, \code{\link{auc}},
\code{\link[=confint.roc]{confint}}, \code{\link{roc.test}}
}
\examples{
data(aSAH)

# Two markers for the same three classes
mroc1 <- multiclass.roc(aSAH$gos6, aSAH$s100b, levels = c(3, 4, 5))
mroc2 <- multiclass.roc(aSAH$gos6, aSAH$ndka, levels = c(3, 4, 5))

\dontrun{
confint(mroc1)
var(mroc1)
# The AUC is chosen with auc()
confint(auc(mroc1, average = "weighted"))
confint(auc(mroc1, partial.auc = c(1, 0.9)), boot.stratified = FALSE)

# Compare the two markers
are.paired(mroc1, mroc2)
roc.test(mroc1, mroc2)
cov(mroc1, mroc2)
}
\dontshow{
confint(mroc1, boot.n = 10)
roc.test(mroc1, mroc2, boot.n = 10)
}

# With one column of predictions per class, the DeLong method is the default
n <- c(100, 80, 150)
responses <- factor(c(rep("X1", n[1]), rep("X2", n[2]), rep("X3", n[3])))
preds <- lapply(n, function(x) runif(x, 0.4, 0.6))
predictor <- as.matrix(data.frame(
                "X1" = c(preds[[1]], runif(n[2] + n[3], 0, 0.7)),
                "X2" = c(runif(n[1], 0.1, 0.4), preds[[2]], runif(n[3], 0.2, 0.8)),
                "X3" = c(runif(n[1] + n[2], 0.3, 0.7), preds[[3]])
             ))
mroc <- multiclass.roc(responses, predictor)
confint(mroc)
var(mroc)
# Compare with noisier predictions
mroc.noisy <- multiclass.roc(responses, predictor + runif(length(predictor), 0, 0.3))
roc.test(mroc, mroc.noisy)
}

\keyword{univar}
\keyword{nonparametric}
\keyword{utilities}
\keyword{htest}
\keyword{roc}
