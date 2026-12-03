\encoding{UTF-8}
\name{plot.aupr}
\alias{plot.aupr}
\alias{plot.auprg}
\alias{lines.aupr}
\alias{lines.auprg}
\alias{polygon.aupr}
\alias{polygon.auprg}
\alias{max_polygon.aupr}
\alias{max_polygon.auprg}
\alias{text.aupr}
\alias{text.auprg}
\alias{text.ci.aupr}
\alias{text.ci.auprg}
\alias{ggroc.aupr}
\alias{ggroc.auprg}
\alias{geom_polygon_auc.aupr}
\alias{geom_polygon_auc.auprg}
\alias{geom_polygon_max_auc.aupr}
\alias{geom_polygon_max_auc.auprg}
\alias{geom_text_auc.aupr}
\alias{geom_text_auc.auprg}
\alias{geom_text_auc.ci.aupr}
\alias{geom_text_auc.ci.auprg}
\alias{geom_pr_identity}
\alias{geom_pr_identity.aupr}
\alias{geom_pr_identity.auprg}

\title{
  Plot a precision-recall or precision-recall-gain curve
}
\description{
  These methods plot the precision-recall curve of an
  \code{\link{aupr}} object, or the precision-recall-gain curve of an
  \code{\link{auprg}} object, with base graphics or \pkg{ggplot2}, and
  add its area, its baseline and its label to the plot.
}
\usage{
\S3method{plot}{aupr}(x, add = FALSE,
  xlim = c(0, ifelse(attr(x, "percent"), 100, 1)),
  ylim = c(0, ifelse(attr(x, "percent"), 100, 1)),
  xlab = NULL, ylab = NULL, col = par("col"), lty = par("lty"), lwd = 2,
  type = "l", identity = !add, identity.col = "darkgrey",
  identity.lty = 1, identity.lwd = 1, panel.first = NULL, ...)
\S3method{plot}{auprg}(x, add = FALSE,
  xlim = c(0, ifelse(attr(x, "percent"), 100, 1)),
  ylim = c(0, ifelse(attr(x, "percent"), 100, 1)),
  xlab = NULL, ylab = NULL, col = par("col"), lty = par("lty"), lwd = 2,
  type = "l", identity = !add, identity.col = "darkgrey",
  identity.lty = 1, identity.lwd = 1, panel.first = NULL, ...)
\S3method{lines}{aupr}(x, lwd = 2, ...)
\S3method{lines}{auprg}(x, lwd = 2, ...)
\S3method{polygon}{aupr}(x, col = "gainsboro", lty = par("lty"), density = NULL,
        angle = 45, border = NULL, ...)
\S3method{polygon}{auprg}(x, col = "gainsboro", lty = par("lty"), density = NULL,
        angle = 45, border = NULL, ...)
\S3method{max_polygon}{aupr}(x, col = "#EEEEEE", ...)
\S3method{max_polygon}{auprg}(x, col = "#EEEEEE", ...)
\S3method{text}{aupr}(x, ci = NULL, pattern = NULL, xy = NULL, adj = c(1, 1),
  col = par("col"), cex = par("cex"), ...)
\S3method{text}{auprg}(x, ci = NULL, pattern = NULL, xy = NULL, adj = c(1, 1),
  col = par("col"), cex = par("cex"), ...)
\S3method{text}{ci.aupr}(x, ...)
\S3method{text}{ci.auprg}(x, ...)

\S3method{ggroc}{aupr}(data, ...)
\S3method{ggroc}{auprg}(data, ...)
\S3method{geom_polygon_auc}{aupr}(data, fill = NULL, colour = NA, mapping = NULL, ...)
\S3method{geom_polygon_auc}{auprg}(data, fill = NULL, colour = NA, mapping = NULL, ...)
\S3method{geom_polygon_max_auc}{aupr}(data, fill = NULL, colour = NA, mapping = NULL, ...)
\S3method{geom_polygon_max_auc}{auprg}(data, fill = NULL, colour = NA, mapping = NULL, ...)
\S3method{geom_text_auc}{aupr}(data, ci = NULL, x = NULL, y = NULL, pattern = NULL,
  hjust = 1, vjust = 1, mapping = NULL, ...)
\S3method{geom_text_auc}{auprg}(data, ci = NULL, x = NULL, y = NULL, pattern = NULL,
  hjust = 1, vjust = 1, mapping = NULL, ...)
\S3method{geom_text_auc}{ci.aupr}(data, ...)
\S3method{geom_text_auc}{ci.auprg}(data, ...)
geom_pr_identity(data, ...)
\S3method{geom_pr_identity}{aupr}(data, colour = NULL, mapping = NULL, ...)
\S3method{geom_pr_identity}{auprg}(data, colour = NULL, mapping = NULL, ...)
}

\arguments{
  \item{x, data}{an \dQuote{aupr} object from the \code{\link{aupr}}
    function or an \dQuote{auprg} object from the \code{\link{auprg}}
    function. For the \code{text} and \code{geom_text_auc} methods, it
    can also be its confidence interval from \code{\link{ci.aupr}}. In
    \code{geom_text_auc}, \code{x} is the horizontal position of the
    label.
  }
  \item{add}{if \code{TRUE}, the curve is added to the existing plot.
    If \code{FALSE} (default), a new plot is created.
  }
  \item{xlim, ylim, xlab, ylab}{the limits and labels of the axes. By
    default the unit square (negative precision gains are not shown),
    and the names of the coordinates.
  }
  \item{col, lty, lwd, type}{the colour, type and width of the line of
    the curve, and the type of plot, as in \code{\link{plot.roc}}; the
    colour, line type, \code{density}, \code{angle} and \code{border}
    of the polygons, as in \code{\link[=polygon.auc]{polygon}}; the colour of the
    text.
  }
  \item{identity}{if \code{TRUE}, the baseline is drawn: see details.
    Default: only on a new plot.
  }
  \item{identity.col, identity.lty, identity.lwd}{the colour, type and
    width of the baseline.
  }
  \item{panel.first}{an expression evaluated after the axes are set up
    and before the baseline and the curve are drawn, typically to add
    polygons behind them. Ignored with \code{add = TRUE}.
  }
  \item{density, angle, border}{see \code{\link[=polygon.auc]{polygon}}.}
  \item{ci, pattern, xy, adj, cex}{the label and its position, as in
    \code{\link[=text.auc]{text}}. By default the label ends in the
    middle of the plot (\code{adj} and \code{hjust} of 1), in the area
    under the curve, where the label of an AUC starts.
  }
  \item{fill, colour, mapping}{see \code{\link{geom_polygon_auc}},
    \code{\link{geom_polygon_max_auc}} and
    \code{\link{geom_roc_identity}}.
  }
  \item{y, hjust, vjust}{the vertical position and the justification
    of the label, as in \code{\link{geom_text_auc}}.
  }
  \item{\dots}{further arguments for \code{\link{plot.default}},
    \code{\link{lines}}, \code{\link[graphics]{polygon}} and \code{\link{text}},
    or further aesthetics for the \pkg{ggplot2} layers:
    \code{\link[ggplot2:geom_line]{geom_line}} in \code{ggroc}, and
    those of the corresponding methods for ROC curves.
  }
}

\details{
  The curve is the one that \code{\link{aupr}} or \code{\link{auprg}}
  integrates. A precision-recall curve is not a straight line between
  its points: it is drawn through the precision that
  \code{\link{coords}} interpolates at 201 recalls, in addition to its
  points. A precision-recall-gain curve starts at a recall gain of 0
  and is a straight line between its points.

  The baseline of a precision-recall curve is the horizontal line at
  the prevalence, the precision without discrimination. The baseline of
  a precision-recall-gain curve is the minor diagonal, where the F1
  score is that of the classifier that predicts every observation
  positive (Flach and Kull, 2015).

  \code{polygon} and \code{geom_polygon_auc} shade the area under
  the curve, down to a precision or precision gain of 0, and
  \code{max_polygon} and \code{geom_polygon_max_auc} the unit
  square, the maximal area. Like their ROC counterparts, the base
  graphics functions draw on top of an existing plot: call them in
  \code{panel.first} to draw them behind the curve.

  The confidence band of the precision is computed with
  \code{\link[=confint.roc]{confint}(roc, "coords")} and added with
  \code{\link[=polygon.confint.roc]{polygon}} or
  \code{\link{geom_ribbon_confint}}: at every recall of the curve with
  \code{x = "precision-recall"}, or at given recalls with
  \code{input = "recall"}, which is required with observation weights.
  The band of the precision gain is computed at given recall gains with
  \code{input = "recall.gain"}.

  The axes are not those of a ROC plot: nothing prevents adding these
  layers to a ROC plot, or ROC layers to these plots, where they make
  no sense.
}

\value{
  The base graphics functions return their first argument invisibly,
  except \code{text} which returns the label invisibly.
  \code{ggroc} returns a \pkg{ggplot2} plot, and the \code{geom_}
  functions layers to add to it.
}

\references{
  Peter A. Flach and Meelis Kull (2015) ``Precision-Recall-Gain Curves:
  PR Analysis Done Right''. \emph{Advances in Neural Information
  Processing Systems} \bold{28}.
  \url{https://proceedings.neurips.cc/paper/2015/hash/33e8075e9970de0cfea955afd4644bb2-Abstract.html}
}

\seealso{
  \code{\link{aupr}}, \code{\link{auprg}}, \code{\link{ci.aupr}},
  \code{\link{plot.roc}}, \code{\link{ggroc}}
}
\examples{
data(aSAH)
roc1 <- roc(aSAH$outcome, aSAH$wfns)
pr <- aupr(roc1)
prg <- auprg(roc1)

# Precision-recall curve, with its area behind it
plot(pr, panel.first = {
  max_polygon(pr)
  polygon(pr)
})
text(pr)

# Add a second curve
lines(aupr(roc(aSAH$outcome, aSAH$s100b)), col = "blue")

# Precision-recall-gain curve
plot(prg)

\dontrun{
# With the confidence band of the precision
ci.pr <- confint(roc1, "coords", x = "precision-recall")
plot(pr, panel.first = polygon(ci.pr))
}

if (requireNamespace("ggplot2", quietly = TRUE)) {
  ggroc(pr) + geom_polygon_auc(pr) + geom_pr_identity(pr) + geom_text_auc(pr)
  ggroc(prg, colour = "blue") + geom_pr_identity(prg)
}
}

\keyword{univar}
\keyword{nonparametric}
\keyword{utilities}
\keyword{aplot}
\keyword{hplot}
\keyword{roc}
