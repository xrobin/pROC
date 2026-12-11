\encoding{UTF-8}
\name{roc_convex_hull}
\alias{roc_convex_hull}
\alias{roc_convex_hull.roc}
\alias{roc_convex_hull.auc}
\alias{roc_convex_hull.list}
\alias{roc_convex_hull.smooth.roc}
\alias{roc_convex_hull.multiclass.roc}
\alias{roc_convex_hull.mv.multiclass.roc}
\alias{roc_convex_hull.multiclass.auc}
\alias{roc_convex_hull.mv.multiclass.auc}

\title{
  ROC convex hull of one or several curves
}
\description{
  This function returns the thresholds whose points are the vertices of
  the ROC convex hull (Provost and Fawcett, 2001; Fawcett, 2006) of one
  curve, or of several curves together: the thresholds that are optimal
  for some cost and prevalence, and with several curves, which curve
  they come from.
}
\usage{
roc_convex_hull(x, ...)
\S3method{roc_convex_hull}{roc}(x, ret = c("threshold", "specificity", "sensitivity"), ...)
\S3method{roc_convex_hull}{auc}(x, ret = c("threshold", "specificity", "sensitivity"), ...)
\S3method{roc_convex_hull}{list}(x, ret = c("threshold", "specificity", "sensitivity"), ...)
}

\arguments{
  \item{x}{a \dQuote{roc} object from the \code{\link{roc}} function,
    an \dQuote{auc} object from the \code{\link{auc}} function, or a
    list of these, with the same \code{percent}.
  }
  \item{ret}{the coordinates to return, as in \code{\link{coords}}.}
  \item{\dots}{ignored, with a warning.}
}

\details{
  With one curve, \code{roc_convex_hull} returns the same as
  \code{\link{coords}(x, "convex hull", ret = ret)}: see there for the
  definition of the vertices. With an \dQuote{auc} object, or a curve
  with a partial AUC, only the thresholds within the partial AUC are
  considered.

  With a list, the vertices are those of the convex hull of the points
  of all the curves considered. Each vertex is a vertex of the hull of
  its own curve. Every threshold at a vertex is reported, also when
  several curves have that point. When the curves have the same class
  sizes and whole-number (or no) observation weights, the vertices are
  decided exactly, like those of one curve. Otherwise they are decided
  on the sensitivities and specificities, in floating point.

  Smoothed curves have no thresholds and are not supported.
}

\value{
  A \code{data.frame} of the vertices, by increasing specificity, with
  \code{ret} as columns. With a list, it has a first column
  \dQuote{curve} with the names of the list, or the indices of the
  curves without names. The \dQuote{threshold} column holds the
  thresholds as numbers if all the curves are numeric, as an ordered
  factor if they are all ordered with the same levels, and as a list
  otherwise.

  \code{NULL}, with a warning, if no threshold is within the partial
  AUC.
}

\references{
  Tom Fawcett (2006) ``An introduction to ROC analysis''.
  \emph{Pattern Recognition Letters} \bold{27}(8), 861--874. DOI:
  \doi{10.1016/j.patrec.2005.10.010}.

  Foster Provost and Tom Fawcett (2001) ``Robust Classification for
  Imprecise Environments''. \emph{Machine Learning} \bold{42}(3),
  203--231. DOI: \doi{10.1023/A:1007601015854}.
}

\seealso{
  \code{\link{coords}}, \code{\link{roc}}
}

\examples{
data(aSAH)
roc.s100b <- roc(aSAH$outcome, aSAH$s100b)
roc.wfns <- roc(aSAH$outcome, aSAH$wfns)
roc.ndka <- roc(aSAH$outcome, aSAH$ndka)

# One curve
roc_convex_hull(roc.s100b)

# Several curves: which curve and threshold are optimal for some cost
hull <- roc_convex_hull(list(s100b = roc.s100b, wfns = roc.wfns, ndka = roc.ndka))
hull

# Draw the hull, closed at the corner of specificity 1
plot(roc.s100b)
lines(roc.wfns, col = "grey")
lines(roc.ndka, col = "grey")
lines(c(hull$specificity, 1), c(hull$sensitivity, 0), col = "red", lty = 2)
}

\keyword{univar}
\keyword{nonparametric}
\keyword{utilities}
\keyword{roc}
