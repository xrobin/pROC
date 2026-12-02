\encoding{UTF-8}
\name{polygon_ci}
\alias{polygon_ci}
\alias{polygon_ci.ci.se}
\alias{polygon_ci.ci.sp}
\alias{polygon_ci.ci.coords}
\alias{polygon_ci.confint.roc}

\title{
  Add a CI band to a ROC plot
}
\description{
  Plot a \code{\link{ci.se}}, \code{\link{ci.sp}} or
  \code{\link{ci.coords}} object as a filled
  band, matching \code{\link{plot.ci}(type = "shape")}. The
  \code{panel.first}-safe counterpart to \code{\link{polygon_auc}}: it
  always draws with \code{no.roc = TRUE}, so it never redraws the curve
  and never loses a custom \code{col}/\code{lwd}.
}
\usage{
polygon_ci(x, ...)
\S3method{polygon_ci}{ci.se}(x, col = "gainsboro", ...)
\S3method{polygon_ci}{ci.sp}(x, col = "gainsboro", ...)
\S3method{polygon_ci}{ci.coords}(x, col = "gainsboro", ...)
\S3method{polygon_ci}{confint.roc}(x, ...)
}

\arguments{
  \item{x}{a \code{\link{ci.se}}, \code{\link{ci.sp}} or
    \code{\link{ci.coords}} object, or the same confidence intervals
    from \code{\link[=confint.roc]{confint}} (see \code{\link{plot.ci}}).
  }
  \item{col}{fill for the band. See \code{\link{polygon}} and
    \code{\link{par}} for more details.
  }
  \item{\dots}{additional arguments passed to \code{\link{plot.ci}}
    (and from there to \code{\link{polygon}}).
  }
}

\details{
  Like \code{\link{polygon_auc}}, this must be called on an existing
  plot (\code{\link{dev.cur}() == 1} is an error), and is meant to be
  used from a \code{\link{plot.roc}(panel.first = ...)} hook so the band
  lands underneath the curve. Calling it after \code{plot()} instead
  draws it on top.

  \code{plot.ci(type = "shape")} on its own (\code{no.roc = FALSE}, the
  default there) draws the band and then redraws the curve on top of it
  with default styling, to avoid hiding it; that redraw does not
  preserve a customized \code{col}/\code{lwd} on the original curve.
  \code{polygon_ci} sidesteps this entirely by drawing only the band,
  under \code{panel.first}, so the curve is drawn once, with whatever
  styling you gave it.

  A \code{\link{ci.coords}} object is drawn as
  \code{\link{plot.ci}(type = "shape")} draws it: its \code{x} on the
  horizontal axis and its first coordinate on the vertical axis,
  whatever the axes of the plot. It is meant for the band of the
  precision at given recalls on a precision-recall curve (see
  \code{\link{plot.aupr}}).

  There is no \code{polygon_ci} for \code{\link{ci.thresholds}}: a
  filled band is not defined for it, same as \code{\link{plot.ci}} and
  \code{\link{geom_polygon_ci}}. Its error bars (\code{type = "bars"})
  are drawn in front of the curve by design (narrow marks, not a
  full-coverage shape) and need no \code{panel.first} equivalent; call
  \code{\link{plot.ci}} after \code{\link{plot}} as usual.
}

\value{
  Returns \code{x} invisibly.
}

\seealso{
  \code{\link{plot.roc}}, \code{\link{plot.ci}}, \code{\link{ci.se}},
  \code{\link{ci.sp}}, \code{\link{polygon_auc}},
  \code{\link{geom_polygon_ci}}, \code{\link{plot.aupr}}
}
\examples{
data(aSAH)
roc1 <- roc(aSAH$outcome, aSAH$s100b)
\dontrun{
ci_se <- ci.se(roc1, specificities = seq(0, 1, .05))}\dontshow{
ci_se <- ci.se(roc1, specificities = seq(0, 1, .05), boot.n = 10)}

# Custom curve styling is preserved: polygon_ci() never redraws the curve
plot(roc1, col = "red", lwd = 3,
     panel.first = polygon_ci(ci_se, col = "lightblue"))

# The same from confint
\dontrun{
ci_se <- confint(roc1, "se", specificities = seq(0, 1, .05))}\dontshow{
ci_se <- confint(roc1, "se", specificities = seq(0, 1, .05), boot.n = 10)}
plot(roc1, panel.first = polygon_ci(ci_se, col = "lightblue"))
}
\keyword{aplot}
\keyword{hplot}
\keyword{roc}
