\encoding{UTF-8}
\name{aupr}
\alias{aupr}
\alias{aupr.roc}
\alias{aupr.clustered.roc}
\alias{auprg}
\alias{auprg.roc}
\alias{auprg.clustered.roc}

\title{
  Compute the area under the precision-recall and precision-recall-gain curves
}
\description{
  These functions compute the area under the precision-recall curve
  (AUPR) and the area under the precision-recall-gain curve (AUPRG) of a
  \dQuote{\link{roc}} object.
}
\usage{
aupr(roc)
auprg(roc)
\S3method{aupr}{roc}(roc)
\S3method{auprg}{roc}(roc)
}

\arguments{
  \item{roc}{a \dQuote{roc} object from the \code{\link{roc}} function
    (or \code{\link{clustered_roc}}). Smoothed and multiclass curves are not supported.
  }
}

\details{
  The precision is that of the cases, the second of the \code{levels} of
  the \code{\link{roc}} curve. Both areas change if the two classes are
  swapped, and depend on the prevalence, the proportion of cases.
  \code{print} shows the level of the cases, if the curve has one, and
  the prevalence.

  The whole area is computed: there is no partial area, and the
  partial AUC specification of the curve, if any, is ignored.

  With \code{weights} in \code{\link{roc}}, the numbers of true and false
  positives and negatives are sums of observation weights, and the
  prevalence is the weighted proportion of cases.
}

\section{Area under the precision-recall curve}{
  Between two adjacent points of the ROC curve, the number of false
  positives varies linearly with the number of true positives, and the
  precision is not linear in the recall (Davis and Goadrich, 2006).
  \code{aupr} integrates this curve exactly, with the continuous
  interpolation of Keilwagen \emph{et al.} (2014, eq. 6). It is the curve that
  \code{\link{coords}} interpolates with \code{input = "recall"}. The
  trapezoidal rule on the points of
  \code{coords(x = "precision-recall")}, one for each true positive,
  approximates it.

  The area is 1 for a perfect classifier, and approximately the
  prevalence without discrimination.
}

\section{Area under the precision-recall-gain curve}{
  \code{auprg} computes the area under the curve of the precision gain
  against the recall gain (Flach and Kull, 2015, see
  \code{\link{coords}}) with the trapezoidal rule, between a recall
  gain of 0, a point which is interpolated, and 1. A negative precision gain counts as a negative
  area, so that the area can be negative. It is 1 for a perfect
  classifier and 0 where the precision equals the prevalence at every
  recall.
}

\value{
  The area as a numeric of class \dQuote{aupr} or \dQuote{auprg}, in fraction of the area or in percent if
  the curve was built with \code{percent=TRUE}, with the following
  attributes:
  \item{percent}{if the area is given in percent.}
  \item{roc}{the original ROC curve, as a \dQuote{\link{roc}} object,
    without its \code{auc} and \code{ci}.}
}

\references{
  Jesse Davis and Mark Goadrich (2006) ``The relationship between
  Precision-Recall and ROC curves''. \emph{Proceedings of the 23rd
  International Conference on Machine Learning}, 233--240.
  DOI: \doi{10.1145/1143844.1143874}.

  Peter A. Flach and Meelis Kull (2015) ``Precision-Recall-Gain Curves: PR
  Analysis Done Right''. \emph{Advances in Neural Information Processing
  Systems} \bold{28}.
  \url{https://proceedings.neurips.cc/paper/2015/hash/33e8075e9970de0cfea955afd4644bb2-Abstract.html}.

  Jens Keilwagen, Ivo Grosse and Jan Grau (2014) ``Area under
  Precision-Recall Curves for Weighted and Unweighted Data''.
  \emph{PLoS ONE} \bold{9}, e92209.
  DOI: \doi{10.1371/journal.pone.0092209}.
}

\seealso{
  \code{\link{roc}}, \code{\link{coords}}, \code{\link{auc}}, \code{\link[=confint.roc]{confint}},
  \code{\link[=var.roc]{var}}, \code{\link{roc.test}},
  \code{\link[=plot.aupr]{plot}}
}
\examples{
data(aSAH)
roc1 <- roc(aSAH$outcome, aSAH$s100b)

# Area under the precision-recall curve
aupr(roc1)

# Area under the precision-recall-gain curve
auprg(roc1)

# The precision of the other class
aupr(roc(aSAH$outcome, aSAH$s100b, levels = c("Poor", "Good")))
}

\keyword{univar}
\keyword{nonparametric}
\keyword{utilities}
\keyword{roc}
