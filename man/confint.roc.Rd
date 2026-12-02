\encoding{UTF-8}
\name{confint.roc}
\alias{confint}
\alias{confint.roc}
\alias{confint.smooth.roc}
\alias{confint.auc}

\title{
  Confidence intervals of a ROC curve as a data frame
}
\description{
  The bounds of the confidence intervals computed by \code{\link{ci}},
  as a data frame with one row per interval.
}
\usage{
\S3method{confint}{roc}(object, parm, level = 0.95, ...)
\S3method{confint}{smooth.roc}(object, parm, level = 0.95, ...)
\S3method{confint}{auc}(object, parm = "auc", level = 0.95, ...)
}

\arguments{
  \item{object}{a \dQuote{roc} object from \code{\link{roc}}, a
    \dQuote{smooth.roc} object from \code{\link[=smooth.roc]{smooth}},
    or an \dQuote{auc} object from \code{\link{auc}}.
  }
  \item{parm}{what to compute the confidence interval of, partially
    matched: an \code{of} of \code{\link{ci}} for the curve
    (\dQuote{auc}, \dQuote{se}, \dQuote{sp}, \dQuote{coords},
    \dQuote{thresholds} or \dQuote{parameters}), or a single parameter of
    a curve smoothed by maximum likelihood (\dQuote{a} or \dQuote{b} with
    \code{method="binormal"}, \dQuote{da} or \dQuote{c} with
    \code{method="proper"}, see \code{\link{coef.smooth.roc}}).
    \dQuote{auc}, \dQuote{parameters} and the single parameters can be
    combined; the others must be alone. By default, \dQuote{auc} and
    the parameters of the curve. For an \dQuote{auc} object, only
    \dQuote{auc}.
  }
  \item{level}{the confidence level: the \code{conf.level} of
    \code{\link{ci}}.
  }
  \item{\dots}{further arguments passed to \code{\link{ci}}, such as
    \code{method}, \code{boot.n}, \code{sides}, \code{specificities} or
    \code{x}.
  }
}

\details{
  The interval of \dQuote{auc} is computed with \code{ci(of = "auc")},
  and those of the parameters with \code{ci(of = "parameters")}, both
  with the same arguments in \code{\dots}. The intervals of the
  parameters only have \code{method="ml"}: to use another \code{method},
  \code{parm} must not include them.
}

\value{
  A data frame with one row per confidence interval, and its bounds in
  the columns \code{lower} and \code{upper}, with the values of
  \code{\link{ci}}.

  For \dQuote{auc} and the parameters, the column \code{parm} names the
  interval, in the order of the \code{parm} argument.

  For \dQuote{se}, \dQuote{sp}, \dQuote{coords} and
  \dQuote{thresholds}, there is one row per point and coordinate, with
  the columns:
  \describe{
    \item{\code{input}}{what the points are given as:
      \dQuote{specificity} for \dQuote{se}, \dQuote{sensitivity} for
      \dQuote{sp}, \dQuote{threshold} for \dQuote{thresholds}, and the
      \code{input} of \code{\link{ci.coords}} for \dQuote{coords};}
    \item{\code{x}}{the points: the \code{specificities},
      \code{sensitivities}, \code{thresholds} or \code{x} of the
      \code{\link{ci}} function;}
    \item{\code{parm}}{the coordinate the interval is of;}
    \item{\code{lower}, \code{upper}}{the bounds.}
  }
}

\seealso{
  \code{\link{ci}}, \code{\link[stats]{confint}},
  \code{\link{coef.smooth.roc}}
}

\examples{
data(aSAH)
roc1 <- roc(aSAH$outcome, aSAH$s100b)

confint(roc1)
confint(roc1, "auc", level = 0.9, method = "delong")

# The AUC and the parameters of a binormal smoothed curve
confint(smooth(roc1))
confint(smooth(roc1), c("a", "b"), level = 0.9)

\dontrun{
confint(roc1, "se", specificities = c(0.9, 0.95))
confint(roc1, "coords", x = "best")}
}

\keyword{univar}
\keyword{nonparametric}
\keyword{utilities}
\keyword{roc}
