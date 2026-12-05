\encoding{UTF-8}
\name{geom_polygon_auc}
\alias{geom_polygon_auc.auc}
\alias{geom_polygon_auc.basic.auc}
\alias{geom_polygon_auc.roc}
\alias{geom_polygon_auc.basic.roc}
\alias{geom_polygon_auc.smooth.roc}
\alias{geom_polygon_auc.list}
\alias{geom_polygon_auc}
\alias{ggplot_add.ggroc_layer}

\title{
  Add an AUC polygon to a ggroc plot
}
\description{
  EXPERIMENTAL - Add an AUC polygon to a ggroc plot.
}
\usage{
geom_polygon_auc(data, ...)
\S3method{geom_polygon_auc}{basic.auc}(data, fill = NULL, colour = NA, mapping = NULL, ...)
\S3method{geom_polygon_auc}{basic.roc}(data, ...)
\S3method{geom_polygon_auc}{list}(data, ...)
}

\arguments{
  \item{data}{a roc object from the \link{roc} function, or its
    \code{auc}, same as the one used to build the ggroc initially.
    Or a list of these, named as in \code{\link{ggroc}}, to draw one layer
    per curve (see \sQuote{Lists and facets} in \code{\link{ggroc}}).
  }
  \item{fill, colour}{fill and border of the polygon. If \code{fill} is
    \code{NULL}, the colour of the curve: see \sQuote{Colours of the
    layers} in \code{\link{ggroc}}.
  }
  \item{mapping}{additional aesthetic mappings, created with
    \code{\link[ggplot2:aes]{aes}()}: see \sQuote{Lists and facets} in
    \code{\link{ggroc}}.
  }
  \item{...}{additional aesthetics for \code{\link[ggplot2:geom_polygon]{geom_polygon}}
    to set: \code{alpha}, \code{linetype} and \code{linewidth}.
  }
}

\details{
  This is highly experimental and may change in the future.

  The polygon is inserted immediately before the ROC curve, as
  \code{\link[=polygon.auc]{polygon}} in \code{panel.first} of
  \code{\link{plot.roc}}. It follows the parent
  \code{\link{ggroc}} plot's axes; there is no \code{legacy.axes} argument.
}


\seealso{
\code{\link{ggroc}}, \code{\link{plot.roc}}
}
\examples{
data(aSAH)
roc1 <- roc(aSAH$outcome, aSAH$s100b)
roc2 <- roc(aSAH$outcome, aSAH$s100b, percent = TRUE)

if (requireNamespace("ggplot2", quietly = TRUE)) {
ggroc(roc1) + geom_polygon_auc(auc(roc1))

ggroc(roc2, legacy.axes = TRUE) + geom_polygon_auc(roc2)

# Partial AUCs
auc_sp <- auc(roc1, partial.auc = c(0.9, 1))
auc_se <- auc(roc1, partial.auc = c(0.8, 0.9), partial.auc.focus = "se")

ggroc(roc1) + geom_polygon_auc(auc_sp)
ggroc(roc1) + geom_polygon_auc(auc_se)

# Multiple curves in facets, with partial AUCs
rocs <- roc(outcome ~ s100b + ndka + wfns, data = aSAH)
paucs <- lapply(rocs, auc, partial.auc = c(1, 0.8))
ggroc(rocs) + geom_polygon_auc(paucs) + ggplot2::facet_grid(. ~ name)
}
}
