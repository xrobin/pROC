\encoding{UTF-8}
\name{confint.roc}
\alias{confint}
\alias{confint.roc}
\alias{confint.smooth.roc}
\alias{confint.auc}
\alias{confint.aupr}
\alias{confint.auprg}
\alias{confint.multiclass.roc}
\alias{confint.multiclass.auc}
\alias{confint.mv.multiclass.roc}
\alias{confint.mv.multiclass.auc}

\title{
  Confidence intervals of a ROC curve as a data frame
}
\description{
  Confidence intervals of a ROC curve, of its area or of its points,
  as a data frame with one row per interval. \code{confint} supersedes
  \code{\link{ci}} and the specific \code{ci} functions.
}
\usage{
\S3method{confint}{roc}(object, parm, level = 0.95, ...)
\S3method{confint}{smooth.roc}(object, parm, level = 0.95, ...)
\S3method{confint}{auc}(object, parm = "auc", level = 0.95, ...)
\S3method{confint}{aupr}(object, parm = "aupr", level = 0.95, ...)
\S3method{confint}{auprg}(object, parm = "auprg", level = 0.95, ...)
\S3method{confint}{multiclass.roc}(object, parm = "auc", level = 0.95, ...)
\S3method{confint}{multiclass.auc}(object, parm = "auc", level = 0.95, ...)
\S3method{confint}{mv.multiclass.roc}(object, parm = "auc", level = 0.95, ...)
\S3method{confint}{mv.multiclass.auc}(object, parm = "auc", level = 0.95, ...)
}

\arguments{
  \item{object}{a \dQuote{roc} object from \code{\link{roc}}, a
    \dQuote{smooth.roc} object from \code{\link[=smooth.roc]{smooth}},
    an \dQuote{auc} object from \code{\link{auc}}, an \dQuote{aupr}
    or \dQuote{auprg} object from \code{\link{aupr}} or
    \code{\link{auprg}}, or a multiclass curve or AUC from
    \code{\link{multiclass.roc}}.
  }
  \item{parm}{what to compute the confidence interval of, partially
    matched: \dQuote{auc}, \dQuote{se}, \dQuote{sp},
    \dQuote{coords}, \dQuote{thresholds} (empirical curves) or
    \dQuote{parameters} (smoothed curves), or a single parameter of
    a curve smoothed by maximum likelihood (\dQuote{a} or \dQuote{b} with
    \code{method="binormal"}, \dQuote{da} or \dQuote{c} with
    \code{method="proper"}, see \code{\link{coef.smooth.roc}}).
    \dQuote{auc}, \dQuote{parameters} and the single parameters can be
    combined; the others must be alone. By default, \dQuote{auc} and
    the parameters of the curve. An \dQuote{auc} object takes the
    \code{parm} of its curve, and \dQuote{auc} only by default. An
    \dQuote{aupr} or \dQuote{auprg} object only has the interval of
    that area. For multiclass curves and AUCs, the \code{of} of
    \code{\link{ci.auc.multiclass.roc}}.
  }
  \item{level}{the confidence level.
  }
  \item{\dots}{further arguments of the confidence intervals of
    \code{parm}, such as \code{method}, \code{boot.n}, \code{sides},
    \code{specificities} or \code{x}, as described in
    \code{\link{ci.auc}}, \code{\link{ci.se}}, \code{\link{ci.sp}},
    \code{\link{ci.coords}}, \code{\link{ci.thresholds}},
    \code{\link{ci.aupr}} and \code{\link{ci.auc.multiclass.roc}}.
  }
}

\details{
  The intervals of \dQuote{auc} and of the parameters are computed
  with the same arguments in \code{\dots}. The intervals of the
  parameters only have \code{method="ml"}: to use another \code{method},
  \code{parm} must not include them. An argument in \code{\dots} only
  applies to the confidence intervals that have it (\code{scale} does
  not apply to the parameters). The header of the result is that of
  the confidence interval of the area, and so are its attributes, with
  those that only the interval of the parameters has (the curve,
  \code{roc}).

  For an \dQuote{auc} object, \dQuote{auc} is the interval of that
  (partial) AUC, and \dQuote{coords} and \dQuote{thresholds} are
  computed on it: the \dQuote{best} point is searched within the
  partial AUC.
  The other intervals are those of its curve. By default, \dQuote{se}
  is computed at 11 specificities across the range of an AUC that is
  partial in specificity, and \dQuote{sp} at 11 sensitivities across
  the range of one that is partial in sensitivity.
}

\value{
  A data frame of class \dQuote{confint.roc} with one row per confidence
  interval, and its bounds in the columns \code{lower} and \code{upper},
  with the values of \code{\link{ci}}.

  For the areas (\dQuote{auc}, \dQuote{aupr}, \dQuote{auprg}) and the
  parameters, the column \code{parm} names the interval, in the order of
  the \code{parm} argument.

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

  How the intervals were computed is kept in the attributes of the data
  frame, under the names and with the values of the attributes of the
  object returned by \code{\link{ci}}: \code{conf.level}, \code{sides},
  \code{method}, \code{boot.n}, \code{boot.stratified} and
  \code{scale} where they apply, and the curve (\code{roc}) or the area
  (\code{auc}, \code{aupr} or \code{auprg}) the intervals are of. They
  are printed above the data frame. The intervals at points of a curve
  also keep the partial AUC (\code{auc}) that their \dQuote{best} point
  is searched in, if there is one. Subsetting or stacking a result
  (\code{[}, \code{\link{subset}}, \code{\link{head}},
  \code{\link{rbind}}, ...) returns a bare data frame.
}

\seealso{
  \code{\link{ci}}, \code{\link[stats]{confint}},
  \code{\link{coef.smooth.roc}}

  \code{\link[=polygon.confint.roc]{polygon}},
  \code{\link[=arrows.confint.roc]{arrows}},
  \code{\link{geom_ribbon_confint}} and
  \code{\link{geom_errorbar_confint}} to draw the intervals at points
  of a curve, \code{\link{text.auc}} and \code{\link{geom_text_confint}}
  for that of an area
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
