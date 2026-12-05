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
  Confidence intervals of the AUC of a ROC curve, of the parameters of a
  fitted curve, and of points of the curve, as a data frame with one row
  per interval. \code{confint} supersedes \code{\link{ci}} and the
  specific \code{ci} functions.
}
\usage{
\S3method{confint}{roc}(object, parm, level = 0.95, ...,
  method = NULL, boot.n = 2000, boot.stratified = TRUE,
  sides = c("two.sided", "lower", "upper"), scale = c("auc", "logit"),
  progress = getOption("pROCProgress", interactive()), cl = NULL,
  specificities = NULL, sensitivities = NULL,
  thresholds = "local maximas", x, input, ret,
  best.method = c("youden", "closest.topleft"), best.weights = c(1, 0.5),
  best.policy = c("unique.stop", "stop", "omit", "random"),
  interpolate = c("linear", "conservative", "nearest"))
\S3method{confint}{smooth.roc}(object, parm, level = 0.95, ...,
  method = NULL, boot.n = 2000, boot.stratified = TRUE,
  sides = c("two.sided", "lower", "upper"), scale = c("auc", "logit"),
  progress = getOption("pROCProgress", interactive()), cl = NULL,
  specificities = NULL, sensitivities = NULL,
  thresholds = "local maximas", x, input, ret,
  best.method = c("youden", "closest.topleft"), best.weights = c(1, 0.5),
  best.policy = c("unique.stop", "stop", "omit", "random"),
  interpolate = c("linear", "conservative", "nearest"))
\S3method{confint}{auc}(object, parm, level = 0.95, ...,
  method = NULL, boot.n = 2000, boot.stratified = TRUE,
  sides = c("two.sided", "lower", "upper"), scale = c("auc", "logit"),
  progress = getOption("pROCProgress", interactive()), cl = NULL,
  specificities = NULL, sensitivities = NULL,
  thresholds = "local maximas", x, input, ret,
  best.method = c("youden", "closest.topleft"), best.weights = c(1, 0.5),
  best.policy = c("unique.stop", "stop", "omit", "random"),
  interpolate = c("linear", "conservative", "nearest"))
\S3method{confint}{aupr}(object, parm = "aupr", level = 0.95, ...,
  method = "bootstrap", boot.n = 2000, boot.stratified = TRUE,
  sides = c("two.sided", "lower", "upper"),
  progress = getOption("pROCProgress", interactive()), cl = NULL)
\S3method{confint}{auprg}(object, parm = "auprg", level = 0.95, ...,
  method = "bootstrap", boot.n = 2000, boot.stratified = TRUE,
  sides = c("two.sided", "lower", "upper"),
  progress = getOption("pROCProgress", interactive()), cl = NULL)
\S3method{confint}{multiclass.roc}(object, parm = "auc", level = 0.95, ...,
  method = NULL, boot.n = 2000, boot.stratified = TRUE,
  sides = c("two.sided", "lower", "upper"), scale = c("auc", "logit"),
  progress = getOption("pROCProgress", interactive()), cl = NULL)
\S3method{confint}{multiclass.auc}(object, parm = "auc", level = 0.95, ...,
  method = NULL, boot.n = 2000, boot.stratified = TRUE,
  sides = c("two.sided", "lower", "upper"), scale = c("auc", "logit"),
  progress = getOption("pROCProgress", interactive()), cl = NULL)
\S3method{confint}{mv.multiclass.roc}(object, parm = "auc", level = 0.95, ...,
  method = NULL, boot.n = 2000, boot.stratified = TRUE,
  sides = c("two.sided", "lower", "upper"), scale = c("auc", "logit"),
  progress = getOption("pROCProgress", interactive()), cl = NULL)
\S3method{confint}{mv.multiclass.auc}(object, parm = "auc", level = 0.95, ...,
  method = NULL, boot.n = 2000, boot.stratified = TRUE,
  sides = c("two.sided", "lower", "upper"), scale = c("auc", "logit"),
  progress = getOption("pROCProgress", interactive()), cl = NULL)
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
    matched: \dQuote{auc}, the sensitivities at given specificities
    (\dQuote{se}), the specificities at given sensitivities
    (\dQuote{sp}), coordinates of the curve (\dQuote{coords}), the
    specificities and sensitivities at thresholds (\dQuote{thresholds},
    not for smoothed curves), the parameters of a curve smoothed by
    maximum likelihood (\dQuote{parameters}), or a single one of them
    (\dQuote{a} or \dQuote{b} with \code{method="binormal"}, \dQuote{da}
    or \dQuote{c} with \code{method="proper"}, see
    \code{\link{coef.smooth.roc}}). \dQuote{auc}, \dQuote{parameters}
    and the single parameters can be combined; the others must be alone.
    By default, \dQuote{auc} and the parameters of the curve, and
    \dQuote{auc} only for an \dQuote{auc} object. An \dQuote{aupr} or
    \dQuote{auprg} object only has the interval of that area, and
    multiclass curves and AUCs only that of the AUC.
  }
  \item{level}{the confidence level.}
  \item{\dots}{unused: other arguments give a warning
    (\code{\link{chkDots}}).
  }
  \item{method}{the method of the interval of the AUC: \dQuote{delong},
    \dQuote{bootstrap} or \dQuote{ml}, chosen as in
    \code{\link{ci.auc}} and \code{\link{ci.auc.multiclass.roc}} by
    default. The parameters only have \dQuote{ml}, and the intervals at
    points of the curve and of the areas under the PR and PRG curves
    only \dQuote{bootstrap}.
  }
  \item{boot.n, boot.stratified, progress, cl}{the bootstrap, as in
    \code{\link{ci.auc}}.
  }
  \item{sides}{the sides of the intervals, as in \code{\link{ci.auc}}
    and \code{\link{ci.coords}}.
  }
  \item{scale}{the scale of the interval of the AUC with
    \code{method="delong"} and \code{"ml"}, as in \code{\link{ci.auc}}.
  }
  \item{specificities, sensitivities}{the specificities where the
    sensitivities are computed (\dQuote{se}) and the sensitivities where
    the specificities are computed (\dQuote{sp}), as in
    \code{\link{ci.se}} and \code{\link{ci.sp}}. See details for the
    default.
  }
  \item{thresholds}{the thresholds of \dQuote{thresholds}, as in
    \code{\link{ci.thresholds}}.
  }
  \item{x, input, ret, best.method, best.weights, best.policy, interpolate}{the
    points and coordinates of \dQuote{coords}, as in
    \code{\link{ci.coords}}. \code{best.method} and \code{best.weights}
    also select the \dQuote{best} threshold of \dQuote{thresholds}.
  }
}

\details{
  The intervals of a curve, multiclass curves included, are those of its
  full AUC, as computed by \code{\link{auc}(object)}, whatever AUC the
  curve holds. The intervals
  of an \dQuote{auc} object are those of that (partial) AUC and of its
  curve: the CI of a partial AUC is
  \code{confint(auc(object, partial.auc = ...))}.

  With a partial AUC, the \dQuote{best} point of \dQuote{coords}, and
  the \code{thresholds} \dQuote{best}, \dQuote{local maximas} and
  \dQuote{all}, are searched within the partial AUC. The default
  \code{specificities} of \dQuote{se} are 11 specificities across the
  range of an AUC that is partial in specificity, and from 0 to 1 (or
  100 if \code{percent}) otherwise; and likewise for the
  \code{sensitivities} of \dQuote{sp}.

  The arguments only apply to the intervals that have them (\code{scale}
  does not apply to the parameters). The intervals of the parameters only
  have \code{method="ml"}: to use another \code{method} for the AUC,
  \code{parm} must not include them. The header of the result is that of
  the interval of the area.
}

\value{
  A data frame of class \dQuote{confint.roc} with one row per confidence
  interval, and its bounds in the columns \code{lower} and \code{upper}.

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
      \code{input} for \dQuote{coords};}
    \item{\code{x}}{the points: the \code{specificities},
      \code{sensitivities}, \code{thresholds} or \code{x};}
    \item{\code{parm}}{the coordinate the interval is of;}
    \item{\code{lower}, \code{upper}}{the bounds.}
  }

  How the intervals were computed is kept in the attributes of the data
  frame: \code{conf.level}, \code{sides}, \code{method},
  \code{boot.n}, \code{boot.stratified}, \code{scale},
  \code{best.method}, \code{best.weights}, \code{best.policy} and
  \code{interpolate} where they apply, and the curve (\code{roc}) or
  the area (\code{auc}, \code{aupr} or \code{auprg}) the intervals are
  of. They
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

# A partial AUC
confint(auc(roc1, partial.auc = c(1, 0.8)), boot.n = 100)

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
