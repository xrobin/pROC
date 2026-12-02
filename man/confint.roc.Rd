\encoding{UTF-8}
\name{confint.roc}
\alias{confint}
\alias{confint.roc}
\alias{confint.smooth.roc}

\title{
  Confidence intervals of a ROC curve as a matrix
}
\description{
  The confidence intervals computed by \code{\link{ci}}, as the matrix
  of \code{\link[stats]{confint}}.
}
\usage{
\S3method{confint}{roc}(object, parm, level = 0.95, ...)
\S3method{confint}{smooth.roc}(object, parm, level = 0.95, ...)
}

\arguments{
  \item{object}{a \dQuote{roc} object from \code{\link{roc}}, or a
    \dQuote{smooth.roc} object from \code{\link[=smooth.roc]{smooth}}.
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
    the parameters of the curve.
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
  A matrix with the lower and upper bounds of the confidence intervals
  in columns, named after their probabilities as by
  \code{\link[stats]{confint}} (\dQuote{2.5 \%} and \dQuote{97.5 \%}
  for a 95\% two-sided interval), and one row per interval:
  \itemize{
    \item \dQuote{auc} and the parameters: one row each, in the order
      of \code{parm};
    \item \dQuote{se} and \dQuote{sp}: one row per specificity or
      sensitivity, named as by \code{\link{ci.se}} and \code{\link{ci.sp}};
    \item \dQuote{coords} and \dQuote{thresholds}: one row per coordinate
      and point, named after both (\dQuote{sensitivity.0.9}).
  }
  The values are those of \code{\link{ci}}, without its estimate or
  median.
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
