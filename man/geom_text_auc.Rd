\encoding{UTF-8}
\name{geom_text_auc}
\alias{geom_text_auc}
\alias{geom_text_auc.auc}
\alias{geom_text_auc.basic.auc}
\alias{geom_text_auc.roc}
\alias{geom_text_auc.basic.roc}
\alias{geom_text_auc.smooth.roc}
\alias{geom_text_auc.list}
\alias{geom_text_confint}
\alias{geom_text_ci}
\alias{geom_text_confint.confint.roc}
\alias{geom_text_confint.list}

\title{
  Print the AUC on a ggroc plot
}
\description{
  Add an AUC (or partial AUC) label, the \pkg{ggplot2} twin of
  \code{\link[=text.auc]{text}}: \code{geom_text_auc} from the
  area, and \code{geom_text_confint} with its confidence interval, from
  a result of \code{\link[=confint.roc]{confint}}. \code{geom_text_ci} is
  the same function as \code{geom_text_confint}.
}
\usage{
geom_text_auc(data, ...)
\S3method{geom_text_auc}{basic.auc}(data, x = NULL, y = NULL, pattern = NULL,
      hjust = 0, vjust = 1, mapping = NULL, ...)
\S3method{geom_text_auc}{basic.roc}(data, ...)
\S3method{geom_text_auc}{list}(data, pattern = NULL, name = FALSE, ...)
geom_text_confint(data, ...)
geom_text_ci(data, ...)
\S3method{geom_text_confint}{confint.roc}(data, x = NULL, ...)
\S3method{geom_text_confint}{list}(data, pattern = NULL, name = FALSE, ...)
}

\arguments{
  \item{data}{for \code{geom_text_auc}, a \code{\link{roc}} or
    \code{\link{auc}} object. For \code{geom_text_confint}, the
    confidence interval of an area from
    \code{\link[=confint.roc]{confint}}: the label is that of the area
    it keeps in its attributes, with the interval.
    Or a list of these, named as in \code{\link{ggroc}}, to label each
    curve (see \sQuote{Lists and facets} in \code{\link{ggroc}}).
  }
  \item{x, y}{position in plot coordinates. Defaults to the centre of
    the ROC space (0.5 or 50).
  }
  \item{pattern}{sprintf pattern, as \code{pattern} of
    \code{\link[=text.auc]{text}}, with the same default.
  }
  \item{name}{with a list, whether to start each label with the name
    of its curve.
  }
  \item{hjust, vjust}{text justification (ggplot2), corresponding to
    \code{adj = c(0, 1)} of \code{\link[=text.auc]{text}} by default.
  }
  \item{mapping}{additional aesthetic mappings, created with
    \code{\link[ggplot2:aes]{aes}()}: see \sQuote{Lists and facets} in
    \code{\link{ggroc}}.
  }
  \item{\dots}{additional arguments to \code{\link[ggplot2:geom_text]{geom_text}}.
  }
}

\details{
  With a list, the labels that share a panel are stacked from
  (\code{x}, \code{y}) down, 1.5 lines apart, which needs a numeric
  \code{vjust}: in facets by \code{name}, each panel shows the label
  of its curve at (\code{x}, \code{y}).

  The default \code{colour} is the theme's ink: see
  \sQuote{Colours of the layers} in \code{\link{ggroc}}.
}

\seealso{
  \code{\link{ggroc}}, \code{\link{plot.roc}},
  \code{\link[=text.auc]{text}}, \code{\link[=confint.roc]{confint}}
}
\examples{
data(aSAH)
roc1 <- roc(aSAH$outcome, aSAH$s100b)
if (requireNamespace("ggplot2", quietly = TRUE)) {
  ggroc(roc1) + geom_text_auc(roc1)
  # With its confidence interval
  ggroc(roc1) + geom_text_confint(confint(roc1))

  # Multiple curves, with or without facets
  rocs <- roc(outcome ~ s100b + ndka + wfns, data = aSAH)
  cis <- lapply(rocs, confint)
  ggroc(rocs) + geom_text_confint(cis)
  ggroc(rocs) + geom_text_confint(cis) + ggplot2::facet_grid(. ~ name)
  # Curves that differ by linetype only: name the labels
  ggroc(rocs, aes = "linetype") + geom_text_confint(cis, name = TRUE)
}
}
