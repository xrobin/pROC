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
  curve, or of several curves together, and with several curves, which
  curve they come from.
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

  Curves without thresholds are not supported: smoothed curves, and
  curves without observations such as those of \code{\link{average_roc}}
  and \code{\link{density_roc}}.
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
roc1 <- roc(aSAH$outcome, aSAH$s100b)
roc2 <- roc(aSAH$outcome, aSAH$wfns)
roc3 <- roc(aSAH$outcome, aSAH$ndka)

# One curve
roc_convex_hull(roc1)

# Several curves
rocs <- list(s100b = roc1, wfns = roc2, ndka = roc3)
hull <- roc_convex_hull(rocs)
hull

# Draw the curves and their hull, and label its vertices
colors <- c(s100b = "red", wfns = "darkgreen", ndka = "blue")
plot(roc1, col = colors["s100b"])
lines(roc2, col = colors["wfns"])
lines(roc3, col = colors["ndka"])
lines(hull$specificity, hull$sensitivity, lty = 2)
for (i in seq_len(nrow(hull))) {
  points(rocs[[hull$curve[i]]], hull$threshold[[i]], col = colors[hull$curve[i]])
}
}

\keyword{univar}
\keyword{nonparametric}
\keyword{utilities}
\keyword{roc}
