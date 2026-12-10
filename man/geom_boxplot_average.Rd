\encoding{UTF-8}
\name{geom_boxplot_average}
\alias{geom_boxplot_average}
\alias{geom_boxplot_average.average.roc}

\title{
  Add the boxplots of averaged curves to a ggroc plot
}
\description{
  Plot the boxplots of the curves that were averaged by
  \code{\link{average.roc}}, at points of the average curve: the
  \pkg{ggplot2} counterpart of
  \code{\link[=boxplot.average.roc]{boxplot}}.
}
\usage{
geom_boxplot_average(data, ...)
\S3method{geom_boxplot_average}{average.roc}(data, specificities,
  sensitivities, thresholds, mapping = NULL, ...)
}

\arguments{
  \item{data}{an average curve from \code{\link{average.roc}}.}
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
}

\details{
  Drawn in front of the ROC curve, as
  \code{\link[=boxplot.average.roc]{boxplot}} draws them: vertical boxes
  of the sensitivities at their specificity, and horizontal boxes of the
  specificities at their sensitivity (both with
  \code{method = "threshold"}). Their positions (\code{x}, \code{y},
  \code{group}) and directions (\code{orientation}) are set by the
  points and the averaging method. It follows the parent
  \code{\link{ggroc}} plot's axes; there is no \code{legacy.axes}
  argument.
}

\seealso{
  \code{\link{average.roc}}, \code{\link{ggroc}},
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
  average <- average.roc(rocs)
  ggroc(average) + geom_boxplot_average(average)
  threshold <- average.roc(rocs, method = "threshold")
  ggroc(threshold, legacy.axes = TRUE) +
    geom_boxplot_average(threshold, thresholds = c(0.1, 0.2, 0.3, 0.5),
                         fill = "lightgrey")
}
}

\keyword{hplot}
