\encoding{UTF-8}
\name{geom_ribbon_confint}
\alias{geom_ribbon_confint}
\alias{geom_ribbon_ci}
\alias{geom_ribbon_confint.confint.roc}
\alias{geom_ribbon_confint.list}

\title{
  Add a confidence band to a ggroc plot
}
\description{
  Plot the confidence intervals computed with
  \code{\link[=confint.roc]{confint}} at points of a curve as a filled
  band. \code{geom_ribbon_ci} is the same function.
}
\usage{
geom_ribbon_confint(data, ...)
geom_ribbon_ci(data, ...)
\S3method{geom_ribbon_confint}{confint.roc}(data, fill = NULL, colour = NA, mapping = NULL, ...)
\S3method{geom_ribbon_confint}{list}(data, ...)
}

\arguments{
  \item{data}{the confidence intervals at points of a curve, from
    \code{\link[=confint.roc]{confint}}: the sensitivity at given
    specificities (\code{"se"}), the specificity at given sensitivities
    (\code{"sp"}), or another coordinate at a numeric \code{x}
    (\code{"coords"}).
    Or a list of these, named as in \code{\link{ggroc}}, to draw one layer
    per curve (see \sQuote{Lists and facets} in \code{\link{ggroc}}).
  }
  \item{fill, colour}{fill and border for the band. If \code{fill} is
    \code{NULL}, the colour of the curve: see \sQuote{Colours of the
    layers} in \code{\link{ggroc}}.
  }
  \item{mapping}{additional aesthetic mappings, created with
    \code{\link[ggplot2:aes]{aes}()}: see \sQuote{Lists and facets} in
    \code{\link{ggroc}}.
  }
  \item{\dots}{additional aesthetics for \code{\link[ggplot2:geom_polygon]{geom_polygon}}.
  }
}

\details{
  Inserted behind the ROC curve. It follows the parent \code{\link{ggroc}}
  plot's axes; there is no \code{legacy.axes} argument.

  The band is drawn from the rows of \code{data} as by
  \code{\link[=polygon.confint.roc]{polygon}}: see \sQuote{Confidence
  bands} there. The intervals of thresholds have no band (see
  \code{\link{geom_errorbar_confint}}), and the objects of
  \code{\link{ci}} are not drawn.
}

\seealso{
  \code{\link{ggroc}}, \code{\link{geom_errorbar_confint}},
  \code{\link[=confint.roc]{confint}},
  \code{\link[=polygon.confint.roc]{polygon}}
}
\examples{
data(aSAH)
roc1 <- roc(aSAH$outcome, aSAH$s100b, percent = TRUE)
\dontrun{
ci_se <- confint(roc1, "se", specificities = seq(0, 100, 5))}\dontshow{
ci_se <- confint(roc1, "se", specificities = seq(0, 100, 5), boot.n = 10)}
if (requireNamespace("ggplot2", quietly = TRUE)) {
  ggroc(roc1) + geom_ribbon_confint(ci_se, fill = "#1c61b6", alpha = 0.5)
}
}
