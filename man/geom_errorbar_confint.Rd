\encoding{UTF-8}
\name{geom_errorbar_confint}
\alias{geom_errorbar_confint}
\alias{geom_errorbar_ci}
\alias{geom_errorbar_confint.confint.roc}
\alias{geom_errorbar_confint.list}

\title{
  Add confidence interval error bars to a ggroc plot
}
\description{
  Plot the confidence intervals computed with
  \code{\link[=confint.roc]{confint}} at points of a curve as error
  bars, or those of thresholds or of the best point as crosses.
  \code{geom_errorbar_ci} is the same function.
}
\usage{
geom_errorbar_confint(data, ...)
geom_errorbar_ci(data, ...)
\S3method{geom_errorbar_confint}{confint.roc}(data, mapping = NULL, ...)
\S3method{geom_errorbar_confint}{list}(data, ...)
}

\arguments{
  \item{data}{the confidence intervals at points of a curve, from
    \code{\link[=confint.roc]{confint}}: the sensitivity at given
    specificities (\code{"se"}), the specificity at given sensitivities
    (\code{"sp"}), or the specificity and sensitivity of thresholds
    (\code{"thresholds"}) or of the best point (\code{"coords"} with
    \code{x = "best"}; both are needed for each point).
    Or a list of these, named as in \code{\link{ggroc}}, to draw one layer
    per curve (see \sQuote{Lists and facets} in \code{\link{ggroc}}).
  }
  \item{mapping}{additional aesthetic mappings, created with
    \code{\link[ggplot2:aes]{aes}()}: see \sQuote{Lists and facets} in
    \code{\link{ggroc}}.
  }
  \item{\dots}{additional aesthetics for \code{\link[ggplot2:geom_errorbar]{geom_errorbar}}.
    The default \code{colour} is that of the curve: see
    \sQuote{Colours of the layers} in \code{\link{ggroc}}.
  }
}

\details{
  Drawn in front of the ROC curve, from the rows of \code{data}: the
  bars of the sensitivity are vertical, those of the specificity are
  horizontal, and the intervals of a threshold or of the best point are
  a cross centred on that point of the curve (see
  \code{\link[=arrows.confint.roc]{arrows}} for what is drawn of a
  cross). It follows the parent
  \code{\link{ggroc}} plot's axes; there is no \code{legacy.axes}
  argument. The objects of \code{\link{ci}} are not drawn.
}

\seealso{
  \code{\link{ggroc}}, \code{\link{geom_ribbon_confint}},
  \code{\link{geom_roc_threshold}},
  \code{\link[=confint.roc]{confint}},
  \code{\link[=arrows.confint.roc]{arrows}}
}
\examples{
data(aSAH)
roc1 <- roc(aSAH$outcome, aSAH$s100b, percent = TRUE)
\dontrun{
ci_sp <- confint(roc1, "sp", sensitivities = seq(0, 100, 5))
ci_th <- confint(roc1, "thresholds", thresholds = "best")
best_th <- confint(roc1, "coords", x = "best")}\dontshow{
ci_sp <- confint(roc1, "sp", sensitivities = seq(0, 100, 5), boot.n = 10)
ci_th <- confint(roc1, "thresholds", thresholds = "best", boot.n = 10)
best_th <- confint(roc1, "coords", x = "best", boot.n = 10)}
if (requireNamespace("ggplot2", quietly = TRUE)) {
  ggroc(roc1) + geom_errorbar_confint(ci_sp)
  ggroc(roc1) +
    geom_errorbar_confint(ci_th) +
    geom_roc_threshold(roc1, thresholds = "best")
  # The intervals of the coordinates of the best point, as a cross too
  ggroc(roc1) + geom_errorbar_confint(best_th)
}
}
