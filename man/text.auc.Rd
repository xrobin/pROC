\encoding{UTF-8}
\name{text.auc}
\alias{text.auc}
\alias{text.ci.auc}
\alias{text.confint.roc}
\alias{text.roc}
\alias{text.smooth.roc}

\title{
  Print the AUC on a ROC plot
}
\description{
  Add an AUC (or partial AUC), optionally with a confidence interval,
  label to an existing base graphics ROC plot, matching
  \code{\link{plot.roc}(print.auc = TRUE)}. These are \code{\link{text}}
  methods, so simply call \code{text()} on an \code{\link{auc}},
  \code{\link{ci.auc}}, \code{\link{roc}} or \code{\link{smooth.roc}}
  object.
}
\usage{
\S3method{text}{auc}(x, ci = NULL, pattern = NULL, xy = NULL, adj = c(0, 1),
     col = par("col"), cex = par("cex"), ...)
\S3method{text}{ci.auc}(x, ...)
\S3method{text}{confint.roc}(x, ...)
\S3method{text}{roc}(x, ci = NULL, ...)
\S3method{text}{smooth.roc}(x, ci = NULL, ...)
}

\arguments{
  \item{x}{an \code{\link{auc}}, \code{\link{ci.auc}}, \code{\link{roc}}
    or \code{\link{smooth.roc}} object, or the confidence interval of
    an area from \code{\link[=confint.roc]{confint}}. The \code{ci.auc}
    and \code{confint.roc} methods draw the area that \code{x} is the
    confidence interval of, kept in its attributes
    (\code{attr(x, "auc")}, or \code{"aupr"} or \code{"auprg"} for
    these areas). The
    \code{roc}/\code{smooth.roc} methods use \code{x$auc} (compute an AUC
    first, with \code{\link{auc}} or \code{roc(..., auc = TRUE)}, if
    missing).
  }
  \item{ci}{optional \code{\link{ci.auc}} object, or confidence
    interval of the AUC from \code{\link[=confint.roc]{confint}}, to
    include in the label. It must be the confidence interval of the same
    kind of area: another object of \code{\link{ci}}, for example a
    \code{\link{ci.se}}, is ignored (no interval shown), and another
    result of \code{confint} is an error.
  }
  \item{pattern}{\link{sprintf} pattern for the label. \code{NULL}
    selects the same default as \code{plot.roc(print.auc.pattern =
    NULL)}: \code{"AUC: "} or \code{"Partial AUC: "}, the value, and the
    confidence interval if \code{ci} is given (the bound only if it is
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
  \code{\link{plot.roc}}, \code{\link{auc}}, \code{\link{ci.auc}},
  \code{\link[=polygon.auc]{polygon}}, \code{\link{geom_text_auc}}
}
\examples{
data(aSAH)
roc1 <- roc(aSAH$outcome, aSAH$s100b)
ci1 <- ci(roc1)
plot(roc1)
text(roc1, ci = ci1)     # "AUC: 0.XXX (0.XXX-0.XXX)"

# The same from confint
plot(roc1)
text(confint(roc1))

auc1 <- auc(roc1)
plot(roc1)
text(auc1, xy = c(.4, .4), pattern = "Area under the curve: \%.2f")
}
\keyword{aplot}
\keyword{hplot}
\keyword{roc}
