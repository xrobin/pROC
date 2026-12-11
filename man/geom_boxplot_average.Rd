\encoding{UTF-8}
\name{geom_boxplot_average}
\alias{geom_boxplot_average}
\alias{geom_boxplot_average.average.roc}

\title{
  Add the boxplots of averaged curves to a ggroc plot
}
\description{
  Plot the boxplots of the curves that were averaged by
  \code{\link{average_roc}}, at points of the average curve: the
  \pkg{ggplot2} counterpart of
  \code{\link[=boxplot.average.roc]{boxplot}}.
}
\usage{
geom_boxplot_average(data, ...)
\S3method{geom_boxplot_average}{average.roc}(data, specificities,
  sensitivities, thresholds, mapping = NULL, ..., coef = 1.5)
}

\arguments{
  \item{data}{an average curve from \code{\link{average_roc}}.}
  \item{specificities, sensitivities, thresholds}{where to draw the
    boxplots, as in \code{\link[=boxplot.average.roc]{boxplot}}: only the
    argument of the averaging method can be given.
  }
  \item{mapping}{additional aesthetic mappings, created with
    \code{\link[ggplot2:aes]{aes}()}.
  }
  \item{\dots}{additional arguments for
    \code{\link[ggplot2:geom_boxplot]{geom_boxplot}}, such as
    \code{fill}. The \code{width} of the boxes is 0.04 (or 4 with
    \code{percent}) by default, and their \code{position} is
    \code{"identity"}.
  }
  \item{coef}{the length of the whiskers as a multiple of the
    interquartile range, as \code{range} in
    \code{\link[=boxplot.average.roc]{boxplot}}.
  }
}

\details{
  Drawn in front of the ROC curve, as
  \code{\link[=boxplot.average.roc]{boxplot}} draws them: vertical boxes
  of the sensitivities at their specificity, and horizontal boxes of the
  specificities at their sensitivity (both with
  \code{method = "threshold"}). The statistics of the boxes are those of
  \code{\link[=boxplot.average.roc]{boxplot}}
  (\code{\link{boxplot.stats}}), computed on the scale of the plot when
  it is drawn, as \code{\link[ggplot2:geom_boxplot]{stat_boxplot}} does.
  The positions of the boxes are set by the points and their values by
  the curves: the aesthetics \code{x}, \code{y}, \code{group},
  \code{xmin}, \code{xlower}, \code{xmiddle}, \code{xupper},
  \code{xmax}, \code{ymin}, \code{lower}, \code{middle},
  \code{upper}, \code{ymax} and \code{weight}, and the arguments
  \code{orientation} and \code{stat}, cannot be set. It follows the parent
  \code{\link{ggroc}} plot's axes; there is no \code{legacy.axes}
  argument.
}

\seealso{
  \code{\link{average_roc}}, \code{\link{ggroc}},
  \code{\link[=boxplot.average.roc]{boxplot}},
  \code{\link{geom_errorbar_confint}}
}

\examples{
data(aSAH)
fold <- rep(1:5, length.out = nrow(aSAH))
rocs <- lapply(1:5, function(k) {
  roc(outcome ~ s100b, aSAH[fold == k, ], levels = c("Good", "Poor"),
      direction = "<")
})
if (requireNamespace("ggplot2", quietly = TRUE)) {
  average <- average_roc(rocs)
  ggroc(average) + geom_boxplot_average(average)
  threshold <- average_roc(rocs, method = "threshold")
  ggroc(threshold, legacy.axes = TRUE) +
    geom_boxplot_average(threshold, thresholds = c(0.1, 0.2, 0.3, 0.5),
                         fill = "lightgrey")
}
}

\keyword{hplot}
