\encoding{UTF-8}
\name{vus}
\alias{vus}
\alias{vus.multiclass.roc}
\alias{vus.mv.multiclass.roc}
\alias{print.vus}
\alias{confint.vus}
\alias{var.vus}
\alias{cov.vus}
\alias{roc.test.vus}
\alias{are.paired.vus}
\alias{plot.vus}

\title{
  Volume under the ROC surface of ordered classes
}
\description{
  \code{vus} computes the volume under the ROC surface (VUS) of a single
  predictor on ordered classes. The other functions compute its
  confidence interval and variance, and the covariance and the test of
  the difference between two of them, with a DeLong-type variance or the
  bootstrap. \code{plot} draws the ROC surface of three classes.
}
\usage{
vus(roc)
\S3method{vus}{multiclass.roc}(roc)
\S3method{print}{vus}(x, digits = max(3, getOption("digits") - 3), ...)
\S3method{confint}{vus}(object, parm = "vus", level = 0.95, ...,
  method = NULL, boot.n = 2000, boot.stratified = TRUE,
  sides = c("two.sided", "lower", "upper"),
  progress = getOption("pROCProgress", interactive()), cl = NULL)
\S3method{var}{vus}(vus, method = c("delong", "bootstrap"),
  boot.n = 2000, boot.stratified = TRUE,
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
\S3method{plot}{vus}(x, ..., theta = 135, phi = 25, col = NULL,
  border = NA, xlab = NULL, ylab = NULL, zlab = NULL,
  zlim = NULL, ticktype = "detailed", identity = TRUE,
  identity.col = "darkgrey", identity.lty = 1, identity.lwd = 1)
}

\arguments{
  \item{roc}{a \dQuote{multiclass.roc} object from the
    \code{\link{multiclass.roc}} function, with a single predictor and
    one-vs-one curves (\code{versus = "one"}). Its \code{levels} are the
    classes in their order.
  }
  \item{x, object, vus, roc1, roc2}{\dQuote{vus} objects from the
    \code{vus} function.}
  \item{digits}{the number of significant digits to print.}
  \item{theta, phi, border, ticktype}{the viewing angles, the borders
    of the facets and the ticks of \code{\link{persp}}. The default view
    looks down on the surface towards the corner of the second class.}
  \item{col}{the colour of the facets, as in \code{\link{persp}}. By
    default each facet has the \dQuote{Viridis} colour of
    \code{\link{hcl.colors}} of its height.}
  \item{xlab, ylab, zlab}{the labels of the axes. By default the true
    class fraction of the first, third and second class.}
  \item{zlim}{the limits of the height. By default from 0 to 1, or 100
    in percent.}
  \item{identity}{if \code{TRUE}, the chance plane is drawn, as the
    triangle of its edges.}
  \item{identity.col, identity.lty, identity.lwd}{the colour, line type
    and line width of the chance plane.}
  \item{parm}{only \dQuote{vus} is available.}
  \item{level, sides}{the width and the sides of the confidence
    interval, as in \code{\link[=confint.roc]{confint}}.
  }
  \item{method}{the method to use: \dQuote{delong} or
    \dQuote{bootstrap}. By default \dQuote{delong}, or
    \dQuote{bootstrap} with observation weights.
  }
  \item{boot.n}{the number of bootstrap replicates, with
    \code{method="bootstrap"}.}
  \item{boot.stratified}{if \code{TRUE} (default), each replicate
    contains the same number of observations of each class as the
    original sample. Otherwise the observations are resampled
    regardless of their class.
  }
  \item{boot.return}{if \code{TRUE}, the bootstrap replicates of the two
    VUS are returned in the \dQuote{resampled.values} attribute of the
    covariance.
  }
  \item{alternative}{the alternative hypothesis, as in
    \code{\link{roc.test}}.
  }
  \item{paired}{whether the two curves are paired, as for the
    multiclass curves (see \code{\link{ci.auc.multiclass.roc}}). With
    \code{NULL} (default) it is detected with \code{are.paired}.
  }
  \item{conf.level}{the width of the confidence interval of the
    difference, as in \code{\link{roc.test}}.}
  \item{progress, cl}{the progress bar and the cluster of the
    bootstrap, as in \code{\link[=confint.roc]{confint}}.
  }
  \item{\dots}{for \code{plot}, further arguments for
    \code{\link{persp}}, such as \code{shade} or \code{main}; for \code{print}, ignored;
    for \code{confint}, unused:
    other arguments give a warning (\code{\link{chkDots}}). Must be
    empty for the other functions.}
}

\details{
  With \eqn{k} ordered classes and a single predictor, \eqn{k-1}
  ordered thresholds give the share of the observations of each class
  that fall between the thresholds of their class. Varying the
  thresholds traces a surface for three classes, and a hypersurface for
  more. The volume under it is the probability that \eqn{k}
  observations, one of each class, are in the order of the classes
  (Scurfield, 1996; Nakas and Yiannoutsos, 2004):
  \deqn{VUS = P(X_1 < X_2 < \dots < X_k).}{VUS = P(X1 < X2 < ... < Xk).}
  With two classes it is the AUC. Without discrimination it is
  \eqn{1/k!}, the \dQuote{chance level} that \code{print} shows.

  The order of the classes is that of the \code{levels} of the
  multiclass curve, increasing with \code{direction="<"} and decreasing
  with \code{direction=">"}. With \code{direction="auto"}, each pair of
  classes chooses its own direction: \code{vus} stops if they differ.

  The VUS is the share of the tuples of one observation of each class
  that are in the order of the classes. Tied values count as the
  probability that breaking the ties at random puts the tuple in order:
  \eqn{1/m!} for each group of \eqn{m} tied values in increasing order.
  With three classes this is \eqn{1/2} for two tied values and
  \eqn{1/6} for three (Nakas and Yiannoutsos, 2004, p. 3440). With
  \code{weights}, each tuple weighs the product of the weights of its
  observations.

  \subsection{DeLong}{
  The VUS is a \eqn{k}-sample U-statistic. Its variance is computed
  from the placement of each observation: the mean of the kernel over
  the tuples of the other classes, as DeLong \emph{et al.} (1988) do for
  the AUC with the structural components of Sen (1960). The variance is
  the sum over the classes of the variance of the placements divided by
  the number of observations of the class, and the covariance of two
  paired VUS is computed in the same way. With two classes it is the
  DeLong variance of the AUC.

  \code{confint} returns the normal confidence interval with this
  variance, and \code{roc.test} compares
  \deqn{Z=\frac{VUS1-VUS2}{\sqrt{var(VUS1)+var(VUS2)-2cov(VUS1,VUS2)}}}{Z=(VUS1-VUS2)/sqrt(var(VUS1)+var(VUS2)-2cov(VUS1,VUS2))}
  to the normal distribution (Nakas and Yiannoutsos, 2004, eq. 6),
  without the covariance for unpaired curves.
  This method is not available with observation weights.
  }

  \subsection{ROC surface}{
  With three classes, two ordered thresholds \eqn{c_1 \le c_2}{c1 <= c2}
  give the true class fractions \eqn{F_1(c_1)}{F1(c1)},
  \eqn{F_2(c_2) - F_2(c_1)}{F2(c2) - F2(c1)} and
  \eqn{1 - F_3(c_2)}{1 - F3(c2)}, with \eqn{F_i}{Fi} the (weighted)
  empirical distribution of class \eqn{i} in the order of the classes
  (Nakas and Yiannoutsos, 2004, p. 3440). \code{plot} draws them with
  \code{\link{persp}}: the fraction of the second class as the height
  over those of the first and third classes, the highest where several
  pairs of thresholds give the same fractions of these classes. The
  chance plane joins the corners of the surface, where all the
  observations are assigned to one class. The surface has a facet for
  each pair of distinct fractions of the first and third classes: its
  size grows with the product of the sizes of these classes.
  }

  \subsection{Bootstrap}{
  The observations are resampled as for the multiclass AUC (see
  \code{\link{ci.auc.multiclass.roc}}), within each class by default
  (Nakas and Yiannoutsos, 2004, p. 3442), and the VUS is computed again
  with the order of the classes of the original curve.
  \code{confint} returns the percentiles of the replicates, \code{var}
  and \code{cov} their variance and covariance, and \code{roc.test}
  divides the difference of the VUS by the standard deviation of the
  differences of the replicates.
  }
}

\value{
  \code{vus} returns the VUS as a numeric of class \dQuote{vus}, in
  fraction or in percent if the curve was built with
  \code{percent=TRUE}, with the following attributes:
  \item{percent}{if the VUS is given in percent.}
  \item{roc}{the multiclass curve.}

  \code{plot} returns the viewing transformation matrix of
  \code{\link{persp}} invisibly, to add to the plot with
  \code{\link{trans3d}}.

  \code{confint} returns a data frame of class \dQuote{confint.roc} (see
  \code{\link{confint.roc}}), \code{var} and \code{cov} a number,
  \code{roc.test} an object of class \dQuote{htest} with the elements
  described in \code{\link{roc.test}}, and \code{are.paired}
  \code{TRUE} or \code{FALSE}.
}

\references{
  Elizabeth R. DeLong, David M. DeLong and Daniel L. Clarke-Pearson
  (1988) ``Comparing the areas under two or more correlated receiver
  operating characteristic curves: a nonparametric
  approach''. \emph{Biometrics} \bold{44}, 837--845.

  Christos T. Nakas and Constantin T. Yiannoutsos (2004) ``Ordered
  multiple-class ROC analysis with continuous measurements''.
  \emph{Statistics in Medicine} \bold{23}(22), 3437--3449. DOI:
  \doi{10.1002/sim.1917}.

  Brian K. Scurfield (1996) ``Multiple-event forced-choice tasks in the
  theory of signal detectability''. \emph{Journal of Mathematical
  Psychology} \bold{40}(3), 253--269. DOI:
  \doi{10.1006/jmps.1996.0024}.

  Pranab Kumar Sen (1960) ``On some convergence properties of
  U-statistics''. \emph{Calcutta Statistical Association Bulletin}
  \bold{10}, 1--18.
}

\seealso{
\code{\link{multiclass.roc}}, \code{\link[=confint.roc]{confint}},
\code{\link{roc.test}}
}
\examples{
data(aSAH)

# The Glasgow outcome scale: from 5 (good recovery) to 3 (severe
# disability), with S100B increasing
mroc1 <- multiclass.roc(aSAH$gos6, aSAH$s100b, levels = c(5, 4, 3), direction = "<")
mroc2 <- multiclass.roc(aSAH$gos6, aSAH$wfns, levels = c(5, 4, 3), direction = "<")
vus1 <- vus(mroc1)
vus1
confint(vus1)
var(vus1)

# The ROC surface
plot(vus1)

# Compare the two markers
vus2 <- vus(mroc2)
roc.test(vus1, vus2)

\dontrun{
confint(vus1, method = "bootstrap")
roc.test(vus1, vus2, method = "bootstrap")
}
}

\keyword{univar}
\keyword{nonparametric}
\keyword{utilities}
\keyword{htest}
\keyword{roc}
