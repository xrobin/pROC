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
\alias{confint.average.roc}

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
\S3method{confint}{average.roc}(object, parm, level = 0.95, specificities,
  sensitivities, thresholds, ..., k = length(object$rocs))
}

\arguments{
  \item{object}{a \dQuote{roc} object from \code{\link{roc}}, a
    \dQuote{smooth.roc} object from \code{\link[=smooth.roc]{smooth}},
    an \dQuote{auc} object from \code{\link{auc}}, an \dQuote{aupr}
    or \dQuote{auprg} object from \code{\link{aupr}} or
    \code{\link{auprg}}, a multiclass curve or AUC from
    \code{\link{multiclass.roc}}, or an average curve from
    \code{\link{average_roc}}.
  }
  \item{parm}{what to compute the confidence intervals of, partially
    matched:
    \describe{
      \item{\dQuote{auc}}{the AUC of a curve, of an \dQuote{auc} object,
        or of a multiclass curve or AUC.}
      \item{\dQuote{aupr} and \dQuote{auprg}}{the area of an
        \dQuote{aupr} or \dQuote{auprg} object.}
      \item{\dQuote{parameters}}{the parameters of a curve smoothed by
        maximum likelihood, or a single one of them: \dQuote{a} or
        \dQuote{b} with \code{method="binormal"}, \dQuote{da} or
        \dQuote{c} with \code{method="proper"} (see
        \code{\link{coef.smooth.roc}}).}
      \item{\dQuote{se}}{the sensitivities at given specificities.}
      \item{\dQuote{sp}}{the specificities at given sensitivities.}
      \item{\dQuote{thresholds}}{the specificities and sensitivities at
        thresholds (not for smoothed curves).}
      \item{\dQuote{coords}}{coordinates of the curve.}
    }
    \dQuote{auc}, \dQuote{parameters} and the single parameters can be
    combined; the others must be alone. By default, \dQuote{auc} and the
    parameters of the curve, \dQuote{auc} only for an \dQuote{auc}
    object or a multiclass curve or AUC, and the area of an
    \dQuote{aupr} or \dQuote{auprg} object. Multiclass curves and AUCs
    and \dQuote{aupr} and \dQuote{auprg} objects have no other interval,
    and average curves only those of what was averaged (see
    \sQuote{Average curves}).
  }
  \item{level}{the confidence level, as a fraction (never in percent).}
  \item{\dots}{unused: other arguments give a warning
    (\code{\link{chkDots}}).
  }
  \item{method}{the method of the intervals, partially matched. The
    methods depend on the interval:
    \describe{
      \item{\dQuote{auc}}{\dQuote{delong} or \dQuote{bootstrap}, and
        \dQuote{ml}, \dQuote{unbiased}, \dQuote{hanley.mcneil} and \dQuote{hanley.mcneil.exp}
        except for multiclass curves and AUCs. By default, as
        described in \sQuote{Areas under the ROC curve}.}
      \item{\dQuote{aupr} and \dQuote{auprg}}{\dQuote{bootstrap} only.}
      \item{\dQuote{parameters}}{\dQuote{ml} only.}
      \item{\dQuote{se} and \dQuote{sp}}{\dQuote{bootstrap};
        \dQuote{ml}, only for curves smoothed with
        \code{method="binormal"} or \code{"proper"} and their default; or
        \dQuote{asymptotic}, not for smoothed curves (see \sQuote{Points
        of the curve}).}
      \item{\dQuote{thresholds} and \dQuote{coords}}{\dQuote{bootstrap},
        the default, or the binomial \dQuote{clopper.pearson} and
        \dQuote{wilson}, not for smoothed curves (see \sQuote{Points of
        the curve}).}
    }
    Average curves have no \code{method}: their intervals are binomial
    (see \sQuote{Average curves}).
  }
  \item{boot.n}{the number of bootstrap replicates.}
  \item{boot.stratified}{should the bootstrap be stratified (same number
    of cases and controls in each replicate as in the original sample)?
  }
  \item{progress}{whether to display a text progress bar during the
    bootstrap. Defaults to \code{getOption("pROCProgress", interactive())},
    that is on in an interactive session and off otherwise. The names of the
    progress bars of the pre-1.19 \pkg{plyr} interface (\code{"none"},
    \code{"text"}, \code{"win"}, \code{"tk"}) are still accepted, but only a
    text bar is drawn.}
  \item{cl}{how to run the bootstrap in parallel. \code{NULL} (the default)
    or \code{FALSE} runs it sequentially; a cluster object from
    \code{\link[parallel]{makeCluster}} runs it on that cluster, which
    \pkg{pROC} neither creates nor stops; \code{TRUE} uses the cluster
    registered with \code{\link[parallel]{setDefaultCluster}}; and a number
    creates a cluster of that many workers for the duration of the call.
    Any cluster type works, including \code{"FORK"}, \code{"PSOCK"},
    \code{"MPI"} and \code{"MIRAI"}. Results are reproducible from
    \code{\link{set.seed}} whatever the number of workers, but differ from a
    sequential run with the same seed. See the \dQuote{Parallel processing}
    section of \link{pROC-package}.}
  \item{sides}{the sides of the intervals: \dQuote{two.sided},
    \dQuote{lower} for a lower confidence bound only, or \dQuote{upper}
    for an upper confidence bound only. See \sQuote{One-sided intervals}.
  }
  \item{scale}{the scale on which the normal interval of the AUC with
    \code{method="delong"}, \code{"unbiased"}, \code{"ml"}, \code{"hanley.mcneil"} and
    \code{"hanley.mcneil.exp"}, and of \dQuote{se} and \dQuote{sp} with
    \code{method="asymptotic"}, is computed: \dQuote{auc},
    the value itself, or \dQuote{logit}, its logit. See
    \sQuote{Areas under the ROC curve}. Ignored with
    \code{method="bootstrap"}, and for \dQuote{se} and \dQuote{sp} with
    \code{method="ml"}, with a warning. The default will change
    to \dQuote{logit} in \pkg{pROC} 1.21.
  }
  \item{specificities, sensitivities}{the specificities where the
    sensitivities are computed (\dQuote{se}) and the sensitivities where
    the specificities are computed (\dQuote{sp}). See \sQuote{Points of
    the curve} for the default, and \sQuote{Average curves}.
  }
  \item{thresholds}{the thresholds of \dQuote{thresholds}: their numeric
    values, level labels as character or ordered (for ordered ROC curves,
    where numeric values are not allowed), a logical vector (as index of
    the thresholds of the curve), or \dQuote{all}, \dQuote{local maximas},
    \dQuote{convex hull} or \dQuote{best}, determined on the curve with \code{\link{coords}}
    (not on the replicates). For average curves, see \sQuote{Average
    curves}.
  }
  \item{k}{the number of observations of the binomial distribution of
    an average curve: by default, the number of curves that were
    averaged. See \sQuote{Average curves}.
  }
  \item{x, input, ret, best.method, best.weights, interpolate}{the
    points and coordinates of \dQuote{coords}, as in \code{\link{coords}},
    except that \code{x} cannot be \dQuote{all}, \dQuote{local
    maximas} or \dQuote{convex hull}. With \code{x="precision-recall"}, the intervals are
    computed at each recall of the precision-recall curve, and
    \code{ret} defaults to \dQuote{precision} (not on smoothed curves
    and with observation weights). \code{input} defaults to
    \dQuote{threshold} for \dQuote{roc} curves; smoothed curves have no
    thresholds and no default: \code{input} is required with a numeric
    \code{x}. \code{best.method} and \code{best.weights} also select the
    \dQuote{best} threshold of \dQuote{thresholds}.
  }
  \item{best.policy}{what to do when a replicate has several
    \dQuote{best} thresholds with \code{x="best"}: \dQuote{unique.stop}
    first merges the thresholds that are identical in all the values
    returned by \code{ret} (as happens with empty levels of an ordered
    predictor, whose thresholds are not part of the confidence interval),
    and stops with an error if more than one distinct threshold remains;
    \dQuote{stop} stops with an error (it counts every threshold,
    including empty levels of an ordered predictor); \dQuote{omit}
    ignores the replicate (as \code{NA}) and \dQuote{random} selects one
    of the thresholds randomly. \dQuote{omit} and \dQuote{random} first
    merge the identical thresholds, like \dQuote{unique.stop}.
  }
}

\details{
  The intervals of a curve, multiclass curves included, are those of its
  full AUC, as computed by \code{\link{auc}(object)}, whatever AUC the
  curve holds. The intervals
  of an \dQuote{auc} object are those of that (partial) AUC and of its
  curve: the CI of a partial AUC is
  \code{confint(auc(object, partial.auc = ...))}.

  The arguments only apply to the intervals that have them (\code{scale}
  does not apply to the parameters). The intervals of the parameters only
  have \code{method="ml"}: to use another \code{method} for the AUC,
  \code{parm} must not include them. The header of the result is that of
  the interval of the area.

  When the curve has an AUC of 1 (or 100\%), the intervals are null:
  none of the methods can assess the variance in this case, which is not
  null. This is misleading, and a warning is issued.
}

\section{Areas under the ROC curve}{
  The default \code{method} is \dQuote{delong}, except for partial AUCs,
  smoothed curves and curves with observation weights. The full and
  partial AUC of curves smoothed with \code{method="binormal"}, and the
  full AUC of those smoothed with \code{method="proper"}, use
  \dQuote{ml}; other partial AUCs, other smoothed curves and curves with
  observation weights use \dQuote{bootstrap}. \dQuote{delong} and
  \dQuote{unbiased} are errors with a partial AUC or observation weights;
  with smoothed curves, \dQuote{delong} bootstraps instead, with a
  warning, and \dQuote{unbiased} is an error. \dQuote{ml} is an error for
  anything else than the AUC of binormal smoothed curves and the full AUC
  of proper smoothed curves.
  \dQuote{hanley.mcneil} and \dQuote{hanley.mcneil.exp} are an error for
  anything else than the full AUC of curves that are not smoothed and have
  no observation weights.

  With \code{method="delong"}, the variance of the AUC is computed as
  defined by DeLong \emph{et al.} (1988) using the algorithm by Sun and
  Xu (2014). With \code{method="unbiased"} (Tcheuko \emph{et al.}, 2016),
  \code{"ml"}, \code{"hanley.mcneil"} and \code{"hanley.mcneil.exp"},
  the variance of the AUC is computed as described in \code{\link{var}}.
  With these methods, the
  interval is a normal interval computed from this variance on the scale
  given by \code{scale}:
  \describe{
    \item{\code{scale="auc"}}{the standard interval
      \eqn{AUC \pm z \sqrt{V}}{AUC +/- z sqrt(V)} (Efron and Tibshirani,
      1993, p. 154, Eq. 12.5; Hanley and McNeil, 1982, p. 34), with \code{\link{qnorm}}. Its bounds can
      go beyond 0 or 1, or beyond the range of a partial AUC, and are then
      truncated.}
    \item{\code{scale="logit"}}{a normal interval on the logit scale,
      back-transformed to the AUC scale (Pepe, 2003, p. 107). It is
      asymmetric and stays within (0, 1). For a partial AUC, corrected or
      not, it is computed on the uncorrected area divided by its maximum
      (Zhou \emph{et al.}, 2011, p. 131, Eqs. 4.67--4.69) and stays within
      the range of the partial AUC.}
  }

  With \code{method="bootstrap"}, the AUC is computed on \code{boot.n}
  bootstrap replicates of the curve, and the interval is given by the
  percentiles of these AUCs (see \sQuote{Bootstrap}).

  For multiclass curves, see \link[=var.multiclass.roc]{Confidence interval, variance and comparison of multiclass AUCs}.
}

\section{Parameters of a smoothed curve}{
  The interval of the parameters of the binormal or proper fit (see
  \code{\link{coef.smooth.roc}}) is the Wald interval
  \eqn{\hat\theta \pm z S_\theta}{theta +- z S_theta} (Dorfman and Alf,
  1969, pp. 493--494, for the binormal model), with the standard errors
  \eqn{S_\theta}{S_theta} from \code{\link[=vcov.smooth.roc]{vcov}} and
  \eqn{z} = \code{qnorm(1 - (1 - level) / 2)}, or \code{qnorm(level)}
  for a one-sided interval. The interval is bounded to the range of the
  parameter: \eqn{b > 0}, \eqn{d_a \ge 0}{d_a >= 0} and
  \eqn{-1 < c < 1}. A one-sided interval extends to the limit of that
  range. Where \code{vcov} is \code{NA}, so are the bounds.
}

\section{Points of the curve}{
  With a partial AUC, the \dQuote{best} point of \dQuote{coords}, and
  the \code{thresholds} \dQuote{best}, \dQuote{local maximas},
  \dQuote{convex hull} and \dQuote{all}, are searched within the partial AUC. The default
  \code{specificities} of \dQuote{se} are 11 specificities across the
  range of an AUC that is partial in specificity, and from 0 to 1 (or
  100 if \code{percent}) otherwise; and likewise for the
  \code{sensitivities} of \dQuote{sp}.

  With \code{method="bootstrap"}, the coordinates are computed on \code{boot.n} bootstrap
  replicates of the curve, and the intervals are given by their
  percentiles (see \sQuote{Bootstrap}). This is the default, except for
  \dQuote{se} and \dQuote{sp} on a binormal or proper smoothed curve, where it is
  \dQuote{ml}.

  With \code{method="ml"}, the intervals of \dQuote{se} and \dQuote{sp}
  on a binormal smoothed curve,
  \eqn{\Phi^{-1}(TPR) = a + b \Phi^{-1}(FPR)}{qnorm(TPR) = a + b * qnorm(FPR)},
  are normal intervals on the \code{\link{qnorm}} scale, computed from
  the variances and covariance of \eqn{a} and \eqn{b}
  (\code{\link[=vcov.smooth.roc]{vcov}}) and back-transformed. At a fixed
  specificity (McNeil and Hanley, 1984, pp. 140--141), with
  \eqn{x = \Phi^{-1}(FPR)}{x = qnorm(FPR)}, the interval of the
  sensitivity is
  \deqn{\Phi\left(a + b x \pm z \sqrt{V(a) + 2 x C(a, b) + x^2 V(b)}\right)}{pnorm(a + b * x +- z * sqrt(V(a) + 2 * x * C(a, b) + x^2 * V(b)))}
  At a fixed sensitivity, that of the specificity is computed in the same
  way from the line
  \eqn{\Phi^{-1}(FPR) = -a/b + \Phi^{-1}(TPR)/b}{qnorm(FPR) = -a/b + qnorm(TPR)/b}
  (Ma and Hall, 1993, p. 194). The confidence level applies to each point
  separately, not to the whole curve.

  On a proper smoothed curve, they are normal intervals on the same scale,
  with the variance of the sensitivity or specificity computed by the delta
  method from those of \eqn{d_a} and \eqn{c} (Pesce and Metz, 2007, pp.
  820--821). They can be too narrow, with a coverage below \code{level}, mostly near the ends of the
  curve, when the log-likelihood is flat in one direction (where
  \code{\link[=vcov.smooth.roc]{vcov}} is \code{NA}): the variance in that
  direction is left out. The bounds are \code{NA} for a curve through a
  single point.

  With \code{method="clopper.pearson"} or \code{"wilson"}, the intervals
  of \dQuote{thresholds}, and of \dQuote{coords} at thresholds
  (\code{input="threshold"}, not \code{x="best"}), are binomial: at a fixed threshold, the
  sensitivity and the specificity, and their complements (\code{ret}
  \dQuote{tpr}, \dQuote{fnr}, \dQuote{tnr}, \dQuote{fpr} and their
  aliases), are proportions of the cases or of the controls.
  \dQuote{clopper.pearson} is the exact interval of Clopper and Pearson
  (1934), whose bounds leave a binomial tail probability of
  \code{(1 - level) / 2} each, as in \code{\link{binom.test}};
  \dQuote{wilson} is the score interval of Wilson (Newcombe, 1998, method
  3), as in \code{\link{prop.test}} with \code{correct=FALSE}. They are
  not available for smoothed curves, curves with observation weights and
  the other coordinates. The interval of a \code{threshold} is the
  threshold itself.

  With \code{method="asymptotic"}, the intervals of \dQuote{se} and
  \dQuote{sp} are normal intervals with the asymptotic variance of the
  empirical ROC curve (Pepe, 2003, pp. 100--102). The variance of the
  sensitivity \eqn{Se} at a fixed specificity \eqn{Sp}, with
  \eqn{n_D} cases and \eqn{n_C} controls, is
  \deqn{\frac{Se (1 - Se)}{n_D} + LR^2 \frac{Sp (1 - Sp)}{n_C}}{Se (1 - Se) / n_D + LR^2 Sp (1 - Sp) / n_C}
  The first term is the binomial variance of the sensitivity at a fixed
  threshold, and the second is due to the threshold of the specificity,
  which is estimated from the controls. \eqn{LR} is the ratio of the
  densities of the predictor in the cases and in the controls at that
  threshold. The variance of the specificity at a fixed sensitivity is
  the same with the cases and the controls exchanged. The interval is
  computed on the scale given by \code{scale}, as that of the AUC; on
  the logit scale, a bound is \code{NaN} where the sensitivity or
  specificity is 0 or 1 with a variance that is not null.

  The variance is a large-sample approximation. With small samples, or
  at sensitivities and specificities close to 0 or 1, the coverage of
  these intervals can be below \code{level}, and that of the bootstrap
  intervals is closer to it. The intervals with \code{scale="auc"} work
  poorly there, and those on the logit scale have better properties
  (Pepe, 2003, p. 102).

  The two densities are estimated on the values of the predictor, with
  the Gaussian kernel and the bandwidth (\code{\link[stats]{bw.nrd0}})
  of \code{\link[stats]{density}}. \strong{These intervals therefore
  depend on the scale of the predictor}, unlike the empirical curve and
  its other intervals, which only depend on the ranks of the
  observations: an increasing transformation of the predictor, such as
  a logarithm, changes them although it leaves the curve unchanged. The
  variance is that of a continuous predictor. \dQuote{asymptotic} is not
  available for smoothed curves, ordered predictors and curves with
  observation weights.

  The \code{thresholds} of \dQuote{thresholds} are determined on the
  curve once, and not in each replicate: the sensitivities and
  specificities of the replicates are taken at these thresholds. With
  \code{x="best"}, \dQuote{coords} determines the best threshold in
  each replicate instead, which assesses the choice of the \dQuote{best}
  threshold itself.

  An interval of the \code{threshold} needs a point of the curve in each
  replicate: \code{x="best"}, \code{input="threshold"}, or a numeric
  \code{x} with \code{interpolate} \dQuote{conservative} or
  \dQuote{nearest}. Otherwise \code{threshold} is not in the default
  \code{ret}, and cannot be requested.

  On an ordered ROC curve, \code{x} with \code{input="threshold"} must
  be a level label (character or ordered), not a number. The interval of
  the threshold itself is not available: \code{threshold} is dropped
  from the default \code{ret}, and a warning is issued if it is
  requested explicitly (the returned interval is \code{NA}). The
  intervals of the other \code{ret} coordinates are still computed.

  With \code{boot.stratified=FALSE}, a count \code{input} (\dQuote{tn},
  \dQuote{tp}, \dQuote{fn}, \dQuote{fp}) is taken in each replicate,
  where the numbers of controls and cases vary, and replicates where it
  is out of range are ignored; use the corresponding rate
  (\dQuote{tnr}, \dQuote{tpr}, \dQuote{fnr}, \dQuote{fpr}) to keep the
  point fixed.
}

\section{Areas under the precision-recall and precision-recall-gain curves}{
  The area is computed on \code{boot.n} bootstrap replicates of the
  curve, and the interval is given by the percentiles of these areas.

  Both areas depend on the prevalence. The stratified bootstrap keeps
  the numbers of cases and controls, hence without observation weights
  the prevalence, of the original sample in every replicate, as
  recommended by Boyd \emph{et al.} (2013, section 3.2). With
  \code{boot.stratified=FALSE} the prevalence varies between the
  replicates.

  Boyd \emph{et al.} (2013, section 4.2) report that the coverage of
  the bootstrap interval of the area under the precision-recall curve
  can be below its nominal level with few cases.
}

\section{Average curves}{
  An average curve from \code{\link{average_roc}} only has the
  intervals of what was averaged: the sensitivities at
  \code{specificities} (\dQuote{se}, \code{method = "vertical"}), the
  specificities at \code{sensitivities} (\dQuote{sp},
  \dQuote{horizontal}), or both at \code{thresholds}
  (\dQuote{thresholds}, \dQuote{threshold}). Only that argument can be
  given, and \code{parm} can be left out. The default \code{specificities} and
  \code{sensitivities} are from 0 to 1 (or 100 with \code{percent}) by
  0.1 (or 10), and the default \code{thresholds} are 11 of those of the
  average curve at regular intervals of their ranks. The
  \code{thresholds} are numbers, or level labels for ordered
  predictors; a number is taken at the point of the average curve that
  splits the values of the predictors as it does.

  Each averaged sensitivity or specificity is taken as a binomial
  proportion \eqn{\mu}{mu} observed on \code{k} trials (Macskassy and
  Provost, 2004, section 3.2): its interval is
  \deqn{\mu \pm z \sqrt{\mu (1 - \mu) / k}}{mu +- z * sqrt(mu * (1 - mu) / k)}
  with \eqn{z} the normal quantile of \code{level}, bounded to the
  interval from 0 to 1 (or 100). With \code{method = "threshold"}, both
  the specificity and the sensitivity of each threshold have an interval.
  The intervals only depend on the average and on \code{k}, not on how
  much the curves differ, which
  \code{\link[=quantile.average.roc]{quantile}} and
  \code{\link[=boxplot.average.roc]{boxplot}} describe. The intervals
  also assume that the curves are independent, which the folds of a
  cross-validation are not: there is no unbiased estimator of the
  variance of K-fold cross-validation valid under all distributions, and
  estimators that do not take into account the correlations of the
  errors due to the overlap between training and test sets can
  \dQuote{grossly underestimate variance} (Bengio and Grandvalet, 2004).
}

\section{One-sided intervals}{
  A one-sided interval (\code{sides="lower"} or \code{"upper"}) has a
  single confidence bound, which leaves out \code{1 - level} on its
  side. The other bound is the limit of the values the quantity can
  take:
  \itemize{
    \item 0 or 1 (100 if \code{percent}) for the full AUC, the rates and
      the area under the precision-recall curve, and the range of the
      AUC for a partial AUC;
    \item \code{-Inf} or 1 (100) for the area under the
      precision-recall-gain curve, \code{precision.gain} and
      \code{recall.gain};
    \item 0 or the size of the class for counts (of the sample if
      \code{boot.stratified=FALSE}; with observation weights, times the
      largest weight of the class, or of the sample);
    \item 0 or \code{Inf} for \code{lr_pos}, \code{lr_neg}, \code{lift}
      and \code{dor}, -1 or 1 for \code{mcc},
      \code{-Inf} or \code{Inf} for \code{threshold};
    \item 0 or the value at a sensitivity and specificity of 1 for
      \code{youden}, or of 0 for \code{closest.topleft};
    \item the range of the parameter for the parameters.
  }
  A lower bound of the AUC matches \code{alternative="greater"} in
  \code{\link{roc.test}} and, like this one-sided test, it is only valid
  with an explicit \code{direction} in \code{\link{roc}}.
}

\section{Bootstrap}{
  The bootstrap is described in the \sQuote{Bootstrap} section of
  \link{pROC-package}. The replicates of a smoothed curve are smoothed
  again with the parameters of the curve; a curve smoothed with numeric
  \code{density.controls} and \code{density.cases} cannot be
  bootstrapped, and is an error.

  A replicate that gives no value is ignored, with a warning: a
  replicate without case or control (with
  \code{boot.stratified=FALSE}, frequent with a large imbalance between
  cases and controls), one that cannot be smoothed, one with several
  \dQuote{best} thresholds with \code{best.policy="omit"}, or one
  without a point in the range of a partial AUC with \code{x="best"}.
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
  of, and \code{k} for an average curve. They
  are printed above the data frame. The intervals at points of a curve
  also keep the partial AUC (\code{auc}) that their \dQuote{best} point
  is searched in, if there is one. Subsetting or stacking a result
  (\code{[}, \code{\link{subset}}, \code{\link{head}},
  \code{\link{rbind}}, ...) returns a bare data frame.
}

\references{
  Yoshua Bengio and Yves Grandvalet (2004) ``No unbiased estimator of the
  variance of K-fold cross-validation''. \emph{Journal of Machine Learning
  Research} \bold{5}, 1089--1105.
  \url{https://www.jmlr.org/papers/v5/grandvalet04a.html}.

  Kendrick Boyd, Kevin H. Eng and C. David Page (2013) ``Area Under the
  Precision-Recall Curve: Point Estimates and Confidence Intervals''.
  \emph{ECML PKDD 2013}, Lecture Notes in Artificial Intelligence
  \bold{8190}, 451--466. DOI: \doi{10.1007/978-3-642-40994-3_29}.

  James Carpenter and John Bithell (2000) ``Bootstrap confidence intervals:
  when, which, what? A practical guide for medical statisticians''.
  \emph{Statistics in Medicine} \bold{19}, 1141--1164.
  DOI: \doi{10.1002/(SICI)1097-0258(20000515)19:9<1141::AID-SIM479>3.0.CO;2-F}.

  C. J. Clopper and E. S. Pearson (1934) ``The use of confidence or
  fiducial limits illustrated in the case of the binomial''.
  \emph{Biometrika} \bold{26}, 404--413. DOI: \doi{10.1093/biomet/26.4.404}.

  Elizabeth R. DeLong, David M. DeLong and Daniel L. Clarke-Pearson (1988)
  ``Comparing the areas under two or more correlated receiver operating
  characteristic curves: a nonparametric approach''. \emph{Biometrics}
  \bold{44}, 837--845. DOI: \doi{10.2307/2531595}.

  Donald D. Dorfman and Edward Alf, Jr. (1969) ``Maximum-likelihood
  estimation of parameters of signal-detection theory and determination of
  confidence intervals---rating-method data''. \emph{Journal of
  Mathematical Psychology} \bold{6}, 487--496. DOI:
  \doi{10.1016/0022-2496(69)90019-4}.

  Bradley Efron and Robert J. Tibshirani (1993) \emph{An Introduction to
  the Bootstrap}. Chapman & Hall, New York.

  Tom Fawcett (2006) ``An introduction to ROC analysis''. \emph{Pattern
    Recognition Letters} \bold{27}, 861--874. DOI:
  \doi{10.1016/j.patrec.2005.10.010}.

  James A. Hanley and Barbara J. McNeil (1982) ``The meaning and use of
  the area under a receiver operating characteristic (ROC) curve''.
  \emph{Radiology} \bold{143}, 29--36. DOI:
  \doi{10.1148/radiology.143.1.7063747}.

  Sofus A. Macskassy and Foster Provost (2004) ``Confidence bands for ROC
  curves: methods and an empirical study''. \emph{Proceedings of the
  First Workshop on ROC Analysis in AI (ROCAI-2004)}.

  Guoqing Ma and W. J. Hall (1993) ``Confidence bands for receiver
  operating characteristic curves''. \emph{Medical Decision Making}
  \bold{13}, 191--197. DOI: \doi{10.1177/0272989X9301300304}.

  Barbara J. McNeil and James A. Hanley (1984) ``Statistical approaches to
  the analysis of receiver operating characteristic (ROC) curves''.
  \emph{Medical Decision Making} \bold{4}, 137--150. DOI:
  \doi{10.1177/0272989X8400400203}.

  Robert G. Newcombe (1998) ``Two-sided confidence intervals for the
  single proportion: comparison of seven methods''. \emph{Statistics in
  Medicine} \bold{17}, 857--872.
  DOI: \doi{10.1002/(SICI)1097-0258(19980430)17:8<857::AID-SIM777>3.0.CO;2-E}.

  Margaret Sullivan Pepe (2003) \emph{The Statistical Evaluation of
  Medical Tests for Classification and Prediction}. Oxford University
  Press, Oxford. DOI: \doi{10.1093/oso/9780198509844.001.0001}.

  Lorenzo L. Pesce and Charles E. Metz (2007) ``Reliable and
  computationally efficient maximum-likelihood estimation of "proper"
  binormal ROC curves''. \emph{Academic Radiology} \bold{14}, 814--829.
  DOI: \doi{10.1016/j.acra.2007.03.012}.

  Xu Sun and Weichao Xu (2014) ``Fast Implementation of DeLong's Algorithm
  for Comparing the Areas Under Correlated Receiver Operating
  Characteristic Curves''. \emph{IEEE Signal Processing Letters}
  \bold{21}, 1389--1393. DOI: \doi{10.1109/LSP.2014.2337313}.

  Lucas Tcheuko, Brandon Gallas and Frank Samuelson (2016) ``Using
  ANOVA/random-effects variance estimates to compute a two-sample
  U-statistic of order (1,1) estimate of variance''. \emph{Journal of
  Statistical Theory and Practice} \bold{10}, 87--99. DOI:
  \doi{10.1080/15598608.2015.1077759}.

  Xavier Robin, Natacha Turck, Alexandre Hainard, \emph{et al.}
  (2011) ``pROC: an open-source package for R and S+ to analyze and
  compare ROC curves''. \emph{BMC Bioinformatics} \bold{12}, 77.
  DOI: \doi{10.1186/1471-2105-12-77}.

  Xiao-Hua Zhou, Nancy A. Obuchowski and Donna K. McClish (2011)
  \emph{Statistical Methods in Diagnostic Medicine}, 2nd edition. Wiley,
  Hoboken. DOI: \doi{10.1002/9780470906514}.
}

\seealso{
  \code{\link[stats]{confint}}, \code{\link{coef.smooth.roc}},
  \code{\link{ci_to_confint}} for the superseded \code{\link{ci}},
  \code{\link{average_roc}}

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
# Its sensitivities at given specificities
confint(smooth(roc1), "se", specificities = c(0.9, 0.95))

# The sensitivity at given specificities: asymptotic interval,
# which depends on the scale of the predictor
confint(roc1, "se", specificities = c(0.9, 0.95), method = "asymptotic", scale = "logit")

\dontrun{
confint(roc1, "se", specificities = c(0.9, 0.95))
confint(roc1, "coords", x = "best")}
}

\keyword{univar}
\keyword{nonparametric}
\keyword{utilities}
\keyword{roc}
