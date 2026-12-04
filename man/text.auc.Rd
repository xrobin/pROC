\encoding{UTF-8}
\name{text.auc}
\alias{text.auc}
\alias{text.basic.auc}
\alias{text.confint.roc}
\alias{text.roc}
\alias{text.basic.roc}
\alias{text.smooth.roc}

\title{
  Print the AUC on a ROC plot
}
\description{
  Add an AUC (or partial AUC), optionally with a confidence interval,
  label to an existing base graphics ROC plot, matching
  \code{\link{plot.roc}(print.auc = TRUE)}. These are \code{\link{text}}
  methods, so simply call \code{text()} on an \code{\link{auc}},
  \code{\link{roc}} or \code{\link{smooth.roc}} object, or on the
  confidence interval of an area from
  \code{\link[=confint.roc]{confint}}.
}
\usage{
\S3method{text}{basic.auc}(x, pattern = NULL, xy = NULL, adj = c(0, 1),
     col = par("col"), cex = par("cex"), ...)
\S3method{text}{confint.roc}(x, pattern = NULL, ...)
\S3method{text}{basic.roc}(x, ...)
}

\arguments{
  \item{x}{an \code{\link{auc}}, \code{\link{roc}} or
    \code{\link{smooth.roc}} object, or the confidence interval of
    an area from \code{\link[=confint.roc]{confint}}. The
    \code{confint.roc} method draws the area that \code{x} is the
    confidence interval of, kept in its attributes
    (\code{attr(x, "auc")}, or \code{"aupr"} or \code{"auprg"} for
    these areas). The
    \code{roc}/\code{smooth.roc} methods use \code{x$auc} (compute an AUC
    first, with \code{\link{auc}} or \code{roc(..., auc = TRUE)}, if
    missing).
  }
  \item{pattern}{\link{sprintf} pattern for the label. \code{NULL}
    selects the same default as \code{plot.roc(print.auc.pattern =
    NULL)}: \code{"AUC: "} or \code{"Partial AUC: "}, the value, and the
    confidence interval if \code{x} is one (the bound only if it is
    one-sided).
  }
  \item{xy}{label position, as \code{c(x, y)}. Defaults to the centre of
    the ROC space (\code{c(50, 50)} if \code{percent}, \code{c(.5, .5)}
    otherwise), matching \code{plot.roc(print.auc.x, print.auc.y)}'s
    default.
  }
  \item{adj, col, cex}{text justification (adj), color (col) and
    character expansion factor (cex). See \code{\link{par}} and
    \code{\link{text}} for more details.
  }
  \item{\dots}{additional arguments passed to \code{\link{text}}.
  }
}

\details{
  Unlike \code{\link[=polygon.auc]{polygon}}, this needs no \code{panel.first}
  hook: the label is drawn on top, so calling it any time after
  \code{\link{plot}}/\code{\link{plot.roc}} is enough.

  These functions must be called on an existing plot
  (\code{\link{dev.cur}() == 1} is an error).

  The color is always taken from \code{col} (default \code{par("col")})
  and never inherited from a curve's own \code{col}; repeat it
  explicitly if you want the label to match a custom curve color.
}

\value{
  Returns the label (a character string) invisibly.
}

\seealso{
  \code{\link{plot.roc}}, \code{\link{auc}},
  \code{\link[=confint.roc]{confint}},
  \code{\link[=polygon.auc]{polygon}}, \code{\link{geom_text_auc}},
  \code{\link{geom_text_confint}}
}
\examples{
data(aSAH)
roc1 <- roc(aSAH$outcome, aSAH$s100b)
plot(roc1)
text(roc1)               # "AUC: 0.XXX"

# With its confidence interval
plot(roc1)
text(confint(roc1))      # "AUC: 0.XXX (0.XXX-0.XXX)"

auc1 <- auc(roc1)
plot(roc1)
text(auc1, xy = c(.4, .4), pattern = "Area under the curve: \%.2f")
}
\keyword{aplot}
\keyword{hplot}
\keyword{roc}
