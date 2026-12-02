\encoding{UTF-8}
\name{geom_polygon_ci}
\alias{geom_polygon_ci}
\alias{geom_polygon_ci.ci.se}
\alias{geom_polygon_ci.ci.sp}
\alias{geom_polygon_ci.ci.coords}
\alias{geom_polygon_ci.confint.roc}
\alias{geom_polygon_ci.list}

\title{
  Add a CI band to a ggroc plot
}
\description{
  Plot a \code{\link{ci.se}}, \code{\link{ci.sp}} or
  \code{\link{ci.coords}} object as a filled
  band, matching \code{\link{plot.ci}(type = "shape")}.
}
\usage{
geom_polygon_ci(data, ...)
\S3method{geom_polygon_ci}{ci.se}(data, fill = NULL, colour = NA, mapping = NULL, ...)
\S3method{geom_polygon_ci}{ci.sp}(data, fill = NULL, colour = NA, mapping = NULL, ...)
\S3method{geom_polygon_ci}{ci.coords}(data, fill = NULL, colour = NA, mapping = NULL, ...)
\S3method{geom_polygon_ci}{confint.roc}(data, ...)
\S3method{geom_polygon_ci}{list}(data, ...)
}

\arguments{
  \item{data}{a \code{\link{ci.se}}, \code{\link{ci.sp}} or
    \code{\link{ci.coords}} object, or the same confidence intervals
    from \code{\link[=confint.roc]{confint}} (see \code{\link{plot.ci}}).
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
  plot's axes; there is no \code{legacy.axes} argument. Like
  \code{\link{plot.ci}}, a filled band is not available for
  \code{\link{ci.thresholds}}.

  A \code{\link{ci.coords}} object is drawn as by
  \code{\link{polygon_ci}}.
}

\seealso{
  \code{\link{ggroc}}, \code{\link{geom_errorbar_ci}},
  \code{\link{ci.se}}, \code{\link{ci.sp}}, \code{\link{plot.ci}}
}
\examples{
data(aSAH)
roc1 <- roc(aSAH$outcome, aSAH$s100b, percent = TRUE)
\dontrun{
ci_se <- ci.se(roc1, specificities = seq(0, 100, 5))}\dontshow{
ci_se <- ci.se(roc1, specificities = seq(0, 100, 5), boot.n = 10)}
if (requireNamespace("ggplot2", quietly = TRUE)) {
  ggroc(roc1) + geom_polygon_ci(ci_se, fill = "#1c61b6", alpha = 0.5)
}

# The same from confint
\dontrun{
ci_se <- confint(roc1, "se", specificities = seq(0, 100, 5))}\dontshow{
ci_se <- confint(roc1, "se", specificities = seq(0, 100, 5), boot.n = 10)}
if (requireNamespace("ggplot2", quietly = TRUE)) {
  ggroc(roc1) + geom_polygon_ci(ci_se, fill = "#1c61b6", alpha = 0.5)
}
}
