\encoding{UTF-8}
\name{vus}
\alias{vus}
\alias{vus.ordered.multiclass.roc}
\alias{vus.multiclass.roc}
\alias{vus.mv.multiclass.roc}
\alias{coords.ordered.multiclass.roc}
\alias{plot.ordered.multiclass.roc}
\alias{confint.vus}
\alias{var.vus}
\alias{cov.vus}
\alias{roc.test.vus}
\alias{are.paired.vus}

\title{
  Volume under the ROC surface of ordered classes
}
\description{
  This function computes the volume under the ROC surface (VUS) of a
  single predictor on three or more ordered classes: the probability
  that observations, one from each class, are in the order of the
  classes. Its confidence interval, variance and comparison test are
  computed with the bootstrap or a generalisation of the method of
  DeLong. With three classes, \code{coords} of the curve returns the
  points of the ROC surface and \code{plot} draws it.
}
\usage{
vus(roc)
\S3method{vus}{ordered.multiclass.roc}(roc)
\S3method{confint}{vus}(object, parm = "vus", level = 0.95, ...,
  method = c("delong", "bootstrap"), boot.n = 2000,
  boot.stratified = TRUE, sides = c("two.sided", "lower", "upper"),
  progress = getOption("pROCProgress", interactive()), cl = NULL)
\S3method{var}{vus}(vus, method = c("delong", "bootstrap"), boot.n = 2000,
  boot.stratified = TRUE,
  progress = getOption("pROCProgress", interactive()), cl = NULL, ...)
\S3method{cov}{vus}(roc1, roc2, method = c("delong", "bootstrap"),
  boot.n = 2000, boot.stratified = TRUE, boot.return = FALSE,
  progress = getOption("pROCProgress", interactive()), paired = NULL,
  cl = NULL, ...)
\S3method{roc.test}{vus}(roc1, roc2, method = c("delong", "bootstrap"),
  alternative = c("two.sided", "less", "greater"), paired = NULL,
  boot.n = 2000, boot.stratified = TRUE,
  progress = getOption("pROCProgress", interactive()), conf.level = 0.95,
  cl = NULL, ...)
\S3method{are.paired}{vus}(roc1, roc2, ...)
\S3method{coords}{ordered.multiclass.roc}(roc, ...)
\S3method{plot}{ordered.multiclass.roc}(x, ..., xlab = labels[1], ylab = labels[3], zlab = labels[2],
  xlim = limits, ylim = limits, zlim = limits,
  theta = 135, phi = 25, ticktype = "detailed")
}

\arguments{
  \item{roc, x}{a multiclass curve of ordered classes, from the
    \code{\link{multiclass.roc}} function with \code{ordered=TRUE}.
    Its \code{levels} give the order of the classes and its
    \code{direction} that of the predictor (see \sQuote{Details}).
  }
  \item{object, vus, roc1, roc2}{\dQuote{vus} objects from the
    \code{vus} function. \code{roc2} can be missing in \code{roc.test}
    (see \sQuote{Details}).
  }
  \item{parm}{only \dQuote{vus} is available.}
  \item{level, conf.level, sides}{the width and the sides of the
    confidence interval, as in \code{\link[=confint.roc]{confint}}.
  }
  \item{method}{the method to use: \dQuote{delong} (default) or
    \dQuote{bootstrap}.
  }
  \item{boot.n}{the number of bootstrap replicates, with
    \code{method="bootstrap"}.}
  \item{boot.stratified}{if \code{TRUE} (default), each replicate
    contains the same number of observations of each class as the
    original sample. Otherwise the observations are resampled
    regardless of their class.
  }
  \item{boot.return}{if \code{TRUE}, the bootstrap replicates of the two
    volumes are returned in the \dQuote{resampled.values} attribute of
    the covariance.
  }
  \item{alternative}{the alternative hypothesis, as in
    \code{\link{roc.test}}.
  }
  \item{paired}{whether the two volumes are paired: computed on the
    same observations, as multiclass curves are (see
    \code{\link{var.multiclass.roc}}). With \code{NULL} (default) it is
    detected with \code{are.paired}.
  }
  \item{progress, cl}{the progress bar and the cluster of the
    bootstrap, as in \code{\link[=confint.roc]{confint}}.
  }
  \item{xlab, ylab, zlab, xlim, ylim, zlim, theta, phi, ticktype}{the
    labels and the limits of the axes, the viewing direction and the
    type of ticks, as in \code{\link{persp}}. By default the \code{labels}
    name the levels of the curve and the \code{limits} are the range of
    a true class fraction.
  }
  \item{\dots}{for \code{plot}, further arguments for
    \code{\link{persp}}, such as \code{col} or \code{shade}. Must be
    empty for the other functions.}
}

\details{
  With \eqn{k} ordered classes, \eqn{k - 1} ordered thresholds assign
  an observation to a class, and give \eqn{k} true class fractions.
  Varying the thresholds traces the ROC surface (\eqn{k = 3}) or
  hypersurface in the unit hypercube. The volume under it is
  \eqn{P(X_1 < X_2 < \dots < X_k)}{P(X1 < X2 < ... < Xk)}, where
  \eqn{X_i}{Xi} is the predictor of an observation of class \eqn{i}
  (Nakas and Yiannoutsos, 2004). It is 1 when the classes are perfectly
  separated in their order, and \eqn{1/k!} (1/6 with three classes) for
  an uninformative predictor, the chance level that \code{print} shows.
  With two classes it is the AUC.

  The classes are ordered as the \code{levels} of the multiclass curve,
  and the predictor increases from the first level to the last one with
  \code{direction="<"}, or decreases with \code{direction=">"} (see
  \code{ordered} in \code{\link{multiclass.roc}}).

  The volume is estimated by the proportion of the tuples of
  observations, one from each class, that are in the order of the
  classes (Nakas and Yiannoutsos, 2004, equations 3 and 4). A tuple in
  order but for ties counts as the inverse of the number of orders of
  its tied observations: 1/2 for two tied observations, 1/6 for three
  (p. 3440). Missing values of the predictor are ignored.

  \subsection{DeLong}{
  The placement of an observation is the proportion of the tuples it
  belongs to that are in order, as the placements of DeLong \emph{et
  al.} (1988) in the AUC. The variance of the volume is the sum over the
  classes of the variance of the placements of the class, divided by
  its number of observations, and the covariance of two paired volumes
  is the same sum of the covariances of their placements. Its leading
  terms, in \eqn{1/n_i}{1/n_i} with \eqn{n_i} the number of
  observations of a class, are those of the variance of the U-statistic
  (Dreiseitl \emph{et al.}, 2000, equations 1 and 4; Nakas and
  Yiannoutsos, 2004, p. 3448--3449). With two classes it is the
  variance of DeLong.

  \code{confint} returns the normal confidence interval of the volume
  with this variance.
  }

  \subsection{Bootstrap}{
  The observations are resampled within each class (Nakas and
  Yiannoutsos, 2004, p. 3442), or regardless of their class with
  \code{boot.stratified=FALSE}. \code{confint} returns the percentiles
  of the volumes of the replicates, and \code{var} and \code{cov}
  their variance and covariance.
  }

  \subsection{Tests}{
  \code{roc.test} compares
  \deqn{Z=\frac{V1-V2}{\sqrt{var(V1)+var(V2)-2cov(V1,V2)}}}{Z=(V1-V2)/sqrt(var(V1)+var(V2)-2cov(V1,V2))}
  to the normal distribution (Nakas and Yiannoutsos, 2004, equation 6),
  without the covariance for unpaired volumes. With the bootstrap, the
  denominator is the standard deviation of the differences of the
  replicates. Without \code{roc2}, the volume is tested against the
  chance level (equation 5).
  }

  \subsection{ROC surface}{
  With three classes and \code{direction="<"}, two thresholds
  \eqn{c_1 \le c_2}{c1 <= c2} assign an observation to the first class
  below \eqn{c_1}{c1}, to the second one between \eqn{c_1}{c1} and
  \eqn{c_2}{c2}, and to the third one above \eqn{c_2}{c2} (Nakas and
  Yiannoutsos, 2004, p. 3439). With \code{direction=">"} the first
  class is above \eqn{c_1 \ge c_2}{c1 >= c2} and the third one below
  \eqn{c_2}{c2}. \code{coords} returns the true class fraction of
  each class, the proportion of its observations that are assigned to
  it, for every pair of thresholds. The thresholds are those of a ROC
  curve of the values of the predictor in the classes (see
  \code{\link{roc}}). The
  pairs with equal thresholds, which leave out the second class, are
  the ROC curve of the first and the third classes.

  \code{plot} draws the true class fraction of the second class over
  those of the first and of the third one with \code{\link{persp}}:
  the highest one that a pair of thresholds reaches, and 0 where none
  does. \code{persp} joins these points with flat facets, without
  the steps of the empirical surface.
  }
}

\value{
  \code{vus} returns the volume as a numeric of class \dQuote{vus}, in
  fraction or in percent if the curve was built with
  \code{percent=TRUE}, with the following attributes:
  \item{percent}{if the volume is given in percent.}
  \item{roc}{the multiclass curve, without its \code{auc}.}

  \code{coords} returns a data frame with one row per pair of
  thresholds and the columns \code{threshold1}, \code{threshold2},
  \code{tcf1}, \code{tcf2} and \code{tcf3}, the true class fractions
  of the three classes in the order of the levels, in fraction or in
  percent. \code{plot} returns invisibly the viewing transformation
  matrix of \code{\link{persp}}. With another number of classes,
  \code{plot} draws the pairwise curves (see
  \code{\link{plot.multiclass.roc}}).

  \code{confint} returns a \dQuote{confint.roc} data frame (see
  \code{\link[=confint.roc]{confint}}), \code{var} and \code{cov} a
  number, \code{roc.test} an \dQuote{htest} object as
  \code{\link{roc.test}}, and \code{are.paired} \code{TRUE} or
  \code{FALSE}.
}

\references{
  Elisabeth R. DeLong, David M. DeLong and Daniel L. Clarke-Pearson
  (1988) ``Comparing the areas under two or more correlated receiver
  operating characteristic curves: a nonparametric approach''.
  \emph{Biometrics} \bold{44}, 837--845.

  Stephan Dreiseitl, Lucila Ohno-Machado and Michael Binder (2000)
  ``Comparing three-class diagnostic tests by three-way ROC analysis''.
  \emph{Medical Decision Making} \bold{20}, 323--331.

  Christos T. Nakas and Constantin T. Yiannoutsos (2004) ``Ordered
  multiple-class ROC analysis with continuous measurements''.
  \emph{Statistics in Medicine} \bold{23}, 3437--3449. DOI:
  \doi{10.1002/sim.1917}.
}

\seealso{
  \code{\link{multiclass.roc}}, \code{\link{hum}},
  \code{\link[=confint.roc]{confint}}, \code{\link{roc.test}}, \code{\link{coords}}
}

\examples{
data(aSAH)

# The Glasgow outcome score from 5 (good recovery) to 3 (severe
# disability): S100B increases as the outcome worsens
mc <- multiclass.roc(aSAH$gos6, aSAH$s100b, levels = c(5, 4, 3), ordered = TRUE)
v <- vus(mc)
v

confint(v)
var(v)
# Against the chance level
roc.test(v)

# Compare with NDKA on the same patients
mc.ndka <- multiclass.roc(aSAH$gos6, aSAH$ndka, levels = c(5, 4, 3),
  direction = "<", ordered = TRUE)
roc.test(v, vus(mc.ndka))

# The ROC surface
head(coords(mc))
plot(mc, col = "lightblue")

\dontrun{
# With the bootstrap
confint(v, method = "bootstrap")
roc.test(v, vus(mc.ndka), method = "bootstrap")
}
}

\keyword{univar}
\keyword{nonparametric}
\keyword{utilities}
\keyword{roc}
