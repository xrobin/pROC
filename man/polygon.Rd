\encoding{UTF-8}
\name{polygon}
\alias{polygon}
\alias{polygon.default}
\alias{polygon.auc}
\alias{polygon.basic.auc}
\alias{polygon.roc}
\alias{polygon.basic.roc}
\alias{polygon.smooth.roc}
\alias{polygon.confint.roc}
\alias{max_polygon}
\alias{max_polygon.auc}
\alias{max_polygon.basic.auc}
\alias{max_polygon.roc}
\alias{max_polygon.basic.roc}
\alias{max_polygon.smooth.roc}

\title{
  Add an AUC polygon or a confidence band to a ROC plot
}
\description{
  Add the AUC (or partial AUC) area, the 100\% (or partial) maximal
  area rectangle, or the band of confidence intervals computed with
  \code{\link[=confint.roc]{confint}}, to an existing base graphics ROC
  plot. They supersede the \code{auc.polygon}, \code{max.auc.polygon}
  and \code{ci} arguments of \code{\link{plot.roc}} (see
  \link{all_in_one_calls}).
}
\usage{
polygon(x, ...)
\S3method{polygon}{basic.auc}(x, col = "gainsboro", lty = par("lty"), density = NULL,
        angle = 45, border = NULL, ...)
\S3method{polygon}{basic.roc}(x, ...)
\S3method{polygon}{confint.roc}(x, col = "gainsboro", ...)
\S3method{polygon}{default}(x, ...)

max_polygon(x, ...)
\S3method{max_polygon}{basic.auc}(x, col = "#EEEEEE", ...)
\S3method{max_polygon}{basic.roc}(x, ...)
}

\arguments{
  \item{x}{a \code{\link{roc}}, \code{\link{smooth.roc}} or \code{\link{auc}}
    object. The \code{roc}/\code{smooth.roc} methods draw the AUC of the
    curve; for a partial AUC, pass an \code{auc} object from
    \code{\link{auc}}. The \code{auc} method draws the polygon
    on the curve in \code{attr(x, "roc")}, which may itself be a
    \code{smooth.roc}. Partial AUC bounds, for both
    functions, are taken from the \code{auc} object's own attributes.

    For \code{polygon}, also the confidence intervals at points of a
    curve from \code{\link[=confint.roc]{confint}}: see
    \sQuote{Confidence bands}.
  }
  \item{col, lty, density, angle, border}{color (col), line type (lty),
    density, angle and border for the polygon. See
    \code{\link[graphics]{polygon}} and \code{\link{par}} for more
    details. \code{max_polygon} and the \code{confint.roc} method take
    only \code{col} directly; pass the others through \code{\dots}.
  }
  \item{\dots}{additional arguments passed to
    \code{\link[graphics]{polygon}}. For the default method, all its
    arguments.
  }
}

\details{
  \code{polygon} is a generic over the \code{\link[graphics]{polygon}}
  function of the \pkg{graphics} package, which is its default method:
  anything that is not one of the objects above is drawn by it, with
  the same arguments.

  These functions must be called on an existing plot
  (\code{\link{dev.cur}() == 1} is an error): either after
  \code{\link{plot}}/\code{\link{plot.roc}}, in which case the polygon
  is drawn \emph{on top} of whatever is already there (it will cover
  the curve, the identity line and any threshold points if they overlap
  the polygon's area), or from a \code{\link{plot.roc}(panel.first =
  ...)} hook, in which case it is drawn \emph{underneath} them. The
  latter is almost always what you want; see \code{\link{plot.roc}} and
  the examples below.

  When overlaying several AUC regions on one curve (for example a
  specificity-focused and a sensitivity-focused partial AUC), add
  \code{max_polygon} before \code{polygon} for each region so
  the maximal rectangles stay behind the actual AUC fills.

  \code{multiclass.auc} and \code{mv.multiclass.auc} objects (from
  \code{\link{auc}} applied to a \code{\link{multiclass.roc}}) are not
  supported and raise an error.
}

\section{Confidence bands}{
  The band is pointwise: it joins the intervals of each point. The
  confidence level is that of each point, and so of the part of the true
  curve that the band contains on average, not the probability that it
  contains the whole curve.

  The band of a result of \code{\link[=confint.roc]{confint}} is drawn
  from its rows, according to what its columns hold:
  \itemize{
    \item the sensitivity at given specificities (\code{confint(x,
      "se")}) and the specificity at given sensitivities
      (\code{confint(x, "sp")}), on the axes of a ROC plot. The band is
      closed through the two ends of the ROC curve. With a partial AUC whose
      range is given in the coordinate of the points, it is closed
      through an end of the curve only if the range reaches it, and
      otherwise ends at its last point;
    \item another coordinate at a numeric \code{x} (\code{confint(x,
      "coords")}): its \code{x} on the horizontal axis and the interval
      of the first coordinate on the vertical axis (with a warning if
      there are several), whatever the axes of the plot. It is meant for
      the band of the precision at given recalls on a precision-recall
      curve (see \code{\link{plot.aupr}}).
  }
  The rows are drawn in increasing order of the points. The band never
  draws the curve again: from \code{panel.first}, the curve is drawn
  once, over the band, with its own \code{col} and \code{lwd}.

  The intervals of thresholds have no band: see
  \code{\link[=arrows.confint.roc]{arrows}}. The objects of the
  superseded \code{\link{ci}} are not drawn by \code{polygon} (see
  \link{ci_to_confint}).

  The warning \dQuote{Low definition shape} is issued when the band is
  defined by less than 15 confidence intervals.
}

\value{
  Returns \code{x} invisibly. The default method returns what
  \code{\link[graphics]{polygon}} returns.
}

\seealso{
  \code{\link{plot.roc}}, \code{\link{auc}},
  \code{\link[=confint.roc]{confint}}, \code{\link[=text.auc]{text}},
  \code{\link[=arrows.confint.roc]{arrows}},
  \code{\link{geom_polygon_auc}}, \code{\link{geom_polygon_max_auc}},
  \code{\link{geom_ribbon_confint}}, \code{\link{plot.aupr}} for
  precision-recall curves
}
\examples{
data(aSAH)
roc1 <- roc(aSAH$outcome, aSAH$s100b)
auc1 <- auc(roc1)

# Preferred: panel.first draws the polygon underneath the curve
plot(roc1, panel.first = {
  max_polygon(auc1)
  polygon(auc1)
})

# Two partial AUC regions on the same curve
auc_sp <- auc(roc1, partial.auc = c(1, 0.9), partial.auc.correct = TRUE)
auc_se <- auc(roc1, partial.auc = c(1, 0.9), partial.auc.correct = TRUE,
              partial.auc.focus = "se")
plot(roc1, panel.first = {
  max_polygon(auc_se, col = "#00860022")
  max_polygon(auc_sp, col = "#1c61b622")
  polygon(auc_se, col = "#008600")
  polygon(auc_sp, col = "#1c61b6")
})

# A confidence band. The curve keeps its styling: it is drawn once
\dontrun{
ci_se <- confint(roc1, "se", specificities = seq(0, 1, .05))}\dontshow{
ci_se <- confint(roc1, "se", specificities = seq(0, 1, .05), boot.n = 10)}
plot(roc1, col = "red", lwd = 3,
     panel.first = polygon(ci_se, col = "lightblue"))
}
\keyword{aplot}
\keyword{hplot}
\keyword{roc}
