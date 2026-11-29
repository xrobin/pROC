\encoding{UTF-8}
\name{plot.multiclass.roc}
\alias{plot.multiclass.roc}
\alias{plot.mv.multiclass.roc}
\alias{plot.roc.multiclass.roc}
\alias{plot.roc.mv.multiclass.roc}
\alias{lines.multiclass.roc}
\alias{lines.mv.multiclass.roc}
\alias{lines.roc.multiclass.roc}
\alias{lines.roc.mv.multiclass.roc}
\alias{ggroc.multiclass.roc}
\alias{ggroc.mv.multiclass.roc}

\title{
  Plot the curves of a multiclass ROC curve
}
\description{
  These functions plot the ROC curves of a \code{\link{multiclass.roc}}
  object together: the curves of each class (one-vs-rest) or of each
  pair of classes (one-vs-one), or its micro-average curve.
}
\usage{
\S3method{plot}{multiclass.roc}(x, ..., col = NULL, lty = 1:2, lwd = 2,
  micro = FALSE, legend = TRUE, add = FALSE)
\S3method{lines}{multiclass.roc}(x, ..., legend = FALSE)
\S3method{ggroc}{multiclass.roc}(data, aes = "colour", legacy.axes = FALSE, ...,
  micro = FALSE)
}

\arguments{
  \item{x, data}{a \dQuote{multiclass.roc} or \dQuote{mv.multiclass.roc}
    object from the \code{\link{multiclass.roc}} function.
  }
  \item{col}{the colours of the classes or of the pairs of classes,
    recycled if necessary. By default the \dQuote{Dark 3} colours of
    \code{\link{hcl.colors}}.
  }
  \item{lty}{the line type of the curves. A second value is used for the
    second curve of each pair (see \sQuote{Details}).
  }
  \item{lwd}{the line width of the curves.}
  \item{aes, legacy.axes}{arguments for the list method of
    \code{\link{ggroc}}. \code{aes} is not available for the pairs of
    curves described in \sQuote{Details}.
  }
  \item{micro}{if \code{TRUE}, the micro-average curve is plotted
    instead of the curves of the classes (see \code{\link{auc}}). Only
    for one-vs-rest curves with one column per class.
  }
  \item{legend}{if \code{TRUE} (default for \code{plot}), a
    \code{\link{legend}} of the classes or pairs of classes is added to
    the bottom right corner of the plot.
  }
  \item{add}{if \code{TRUE}, the curves are added to an existing plot.}
  \item{\dots}{further arguments for \code{\link{plot.roc}} (\code{plot}),
    \code{plot} (\code{lines}, always with \code{add=TRUE}) or the list
    method of \code{\link{ggroc}} (\code{ggroc}), applied to all the
    curves.
  }
}

\details{
  A one-vs-one curve with one column of predictions per class has two
  curves for each pair of classes: one built on the column of each
  class. They are drawn in the same colour. The curve built on the
  column of the second class of the pair has the second line type
  (\code{plot} and \code{lines}, dashed by default) or the line type
  \dQuote{second class} (\code{ggroc}).

  The curves are plotted without the partial AUC of the multiclass
  curve: the AUC arguments of \code{\link{plot.roc}}, such as
  \code{print.auc}, show the full AUC of each curve.

  The \code{plot.roc} and \code{lines.roc} functions have the same
  methods.
}

\value{
  \code{plot} and \code{lines} return the multiclass ROC curve
  invisibly, and \code{ggroc} a ggplot object.
}

\seealso{
\code{\link{multiclass.roc}}, \code{\link{plot.roc}}, \code{\link{ggroc}}
}
\examples{
data(aSAH)

# One curve per pair of classes
mroc <- multiclass.roc(aSAH$gos6, aSAH$s100b, levels = c(3, 4, 5))
plot(mroc)

# One curve per class against the others, on one column per class
n <- c(100, 80, 150)
responses <- factor(c(rep("X1", n[1]), rep("X2", n[2]), rep("X3", n[3])))
preds <- lapply(n, function(x) runif(x, 0.4, 0.6))
predictor <- as.matrix(data.frame(
                "X1" = c(preds[[1]], runif(n[2] + n[3], 0, 0.7)),
                "X2" = c(runif(n[1], 0.1, 0.4), preds[[2]], runif(n[3], 0.2, 0.8)),
                "X3" = c(runif(n[1] + n[2], 0.3, 0.7), preds[[3]])
             ))
mroc.rest <- multiclass.roc(responses, predictor, versus = "rest")
plot(mroc.rest, col = c("red", "blue", "darkgreen"))
# Its micro-average curve
plot(mroc.rest, micro = TRUE)

# Two curves per pair of classes
plot(multiclass.roc(responses, predictor))

if (requireNamespace("ggplot2", quietly = TRUE)) {
  ggroc(mroc.rest)
}
}

\keyword{univar}
\keyword{nonparametric}
\keyword{utilities}
\keyword{aplot}
\keyword{hplot}
\keyword{roc}
