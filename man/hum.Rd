\encoding{UTF-8}
\name{hum}
\alias{hum}
\alias{hum.mv.multiclass.roc}
\alias{hum.multiclass.roc}
\alias{print.hum}
\alias{confint.hum}
\alias{var.hum}
\alias{cov.hum}
\alias{roc.test.hum}
\alias{are.paired.hum}
\alias{Ops.hum}
\alias{Math.hum}

\title{
  Hypervolume under the ROC manifold of multiple classes
}
\description{
  This function computes the hypervolume under the manifold (HUM) of
  Li and Fine (2008) for predictions with one column per class, such as
  class probabilities: the probability that observations, one from each
  class, are all assigned to their own class. Its confidence interval,
  variance and comparison test are computed with the bootstrap.
}
\usage{
hum(roc)
\S3method{hum}{mv.multiclass.roc}(roc)
\S3method{confint}{hum}(object, parm = "hum", level = 0.95, ...,
  method = "bootstrap", boot.n = 2000, boot.stratified = TRUE,
  sides = c("two.sided", "lower", "upper"),
  progress = getOption("pROCProgress", interactive()), cl = NULL)
\S3method{var}{hum}(hum, method = "bootstrap", boot.n = 2000,
  boot.stratified = TRUE,
  progress = getOption("pROCProgress", interactive()), cl = NULL, ...)
\S3method{cov}{hum}(roc1, roc2, method = "bootstrap",
  boot.n = 2000, boot.stratified = TRUE, boot.return = FALSE,
  progress = getOption("pROCProgress", interactive()), paired = NULL,
  cl = NULL, ...)
\S3method{roc.test}{hum}(roc1, roc2, method = "bootstrap",
  alternative = c("two.sided", "less", "greater"), paired = NULL,
  boot.n = 2000, boot.stratified = TRUE,
  progress = getOption("pROCProgress", interactive()), conf.level = 0.95,
  cl = NULL, ...)
\S3method{are.paired}{hum}(roc1, roc2, ...)
}

\arguments{
  \item{roc}{a \dQuote{mv.multiclass.roc} object from the
    \code{\link{multiclass.roc}} function, with one column of
    predictions per class, without observation weights. Only its
    predictions, its \code{levels} and its \code{direction} are used:
    not its curves.
  }
  \item{object, hum, roc1, roc2}{\dQuote{hum} objects from the
    \code{hum} function. \code{roc2} can be missing in \code{roc.test}
    (see \sQuote{Details}).
  }
  \item{parm}{only \dQuote{hum} is available.}
  \item{level, conf.level, sides}{the width and the sides of the
    confidence interval, as in \code{\link[=confint.roc]{confint}}.
  }
  \item{method}{only \dQuote{bootstrap} is available.}
  \item{boot.n}{the number of bootstrap replicates.}
  \item{boot.stratified}{if \code{TRUE} (default), each replicate
    contains the same number of observations of each class as the
    original sample. Otherwise the observations are resampled
    regardless of their class.
  }
  \item{boot.return}{if \code{TRUE}, the bootstrap replicates of the two
    hypervolumes are returned in the \dQuote{resampled.values}
    attribute of the covariance.
  }
  \item{alternative}{the alternative hypothesis, as in
    \code{\link{roc.test}}.
  }
  \item{paired}{whether the two hypervolumes are paired: computed on
    the same observations, as multiclass curves are (see
    \code{\link{var.multiclass.roc}}). With \code{NULL} (default) it is
    detected with \code{are.paired}.
  }
  \item{progress, cl}{the progress bar and the cluster of the
    bootstrap, as in \code{\link[=confint.roc]{confint}}.
  }
  \item{\dots}{must be empty.}
}

\details{
  Take \eqn{M} observations, one from each of the \eqn{M} classes, and
  assign each of them to a different class, so that the sum of the
  squared Euclidean distances between the predictions of each
  observation and the vertex of the class it is assigned to (1 in the
  column of the class and 0 elsewhere) is the smallest among all the
  assignments (Li and Fine, 2008, rule \eqn{R_{III}}{R_III}, p. 569).
  The HUM is the probability that all of them are assigned to their own
  class. It is estimated by the proportion of such tuples of
  observations that are correctly assigned (equation 2.2). It is 1 when
  every tuple is, and \eqn{1/M!} (1/6 with three classes) for
  uninformative predictions, the chance level that \code{print} shows.

  The assignment with the smallest sum of squared distances is the one
  with the highest sum of the predictions of the observations in the
  column of their assigned class, so that the predictions need not sum
  to 1. With \code{direction="<"} in \code{\link{multiclass.roc}},
  lower values indicate the class of the column and it is the lowest
  sum. When several assignments have the same sum as the correct one
  and none has a better one, the tuple counts as the inverse of their
  number. With two classes, this is the AUC of the difference between
  the two columns (see \code{score="difference"} in
  \code{\link{multiclass.roc}}), where two tied observations count 1/2.
  These sums are compared in floating point: predictions that are equal
  on paper, such as 0.3 - 0.1 and 0.4 - 0.2, may not tie.

  Observations with a missing prediction in the column of one of the
  classes are ignored. The whole array of tuples is computed: its size
  is the product of the numbers of observations of the classes.

  For a single predictor on ordered classes, see \code{\link{vus}}.

  \subsection{Inference}{
  Li and Fine (2008, p. 570--571) recommend the bootstrap. The
  observations are resampled within each class, or regardless of their
  class with \code{boot.stratified=FALSE}, with their predictions: the
  model that made the predictions is not fitted again, so that its
  variability is not accounted for. \code{confint} returns the
  percentiles of the hypervolumes of the replicates, and \code{var} and
  \code{cov} their variance and covariance.

  \code{roc.test} compares the difference between two hypervolumes,
  divided by the standard deviation of the differences of the
  replicates, to the normal distribution. Without \code{roc2}, the
  hypervolume is tested against the chance level.
  }
}

\value{
  \code{hum} returns the hypervolume as a numeric of class
  \dQuote{hum}, in fraction or in percent if the curve was built with
  \code{percent=TRUE}, with the following attributes:
  \item{percent}{if the hypervolume is given in percent.}
  \item{roc}{the multiclass curve, without its \code{auc}.}

  \code{confint} returns a \dQuote{confint.roc} data frame (see
  \code{\link[=confint.roc]{confint}}), \code{var} and \code{cov} a
  number, \code{roc.test} an \dQuote{htest} object as
  \code{\link{roc.test}}, and \code{are.paired} \code{TRUE} or
  \code{FALSE}.
}

\references{
  Jialiang Li and Jason P. Fine (2008) ``ROC analysis with multiple
  classes and multiple tests: methodology and its application in
  microarray studies''. \emph{Biostatistics} \bold{9}, 566--576. DOI:
  \doi{10.1093/biostatistics/kxm050}.
}

\seealso{
  \code{\link{multiclass.roc}}, \code{\link{vus}},
  \code{\link[=confint.roc]{confint}}, \code{\link{roc.test}}
}

\examples{
# Three classes with one column of predictions per class
n <- c(30, 25, 40)
responses <- factor(rep(c("X1", "X2", "X3"), n))
set.seed(42)
predictor <- matrix(runif(sum(n) * 3), ncol = 3,
                    dimnames = list(NULL, c("X1", "X2", "X3")))
predictor <- predictor + 0.5 * outer(as.integer(responses), 1:3, "==")
mc <- multiclass.roc(responses, predictor)

h <- hum(mc)
h

\dontrun{
confint(h)
var(h)
# Against the chance level
roc.test(h)
}
}

\keyword{multivariate}
\keyword{nonparametric}
\keyword{utilities}
\keyword{roc}
