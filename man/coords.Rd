\encoding{UTF-8}
\name{coords}
\alias{coords}
\alias{coords.auc}
\alias{coords.basic.auc}
\alias{coords.roc}
\alias{coords.smooth.roc}
\alias{coords.basic.roc}

\title{
  Coordinates of a ROC curve
}
\description{
  This function returns the coordinates of the ROC curve at one
  or several specified point(s).
}
\usage{
coords(...)
\S3method{coords}{basic.auc}(auc, ...)
\S3method{coords}{roc}(roc, x, input="threshold", ret=c("threshold",
"specificity", "sensitivity"),  ignore.partial.auc=FALSE,
as.list=FALSE, drop=TRUE, best.method=c("youden", "closest.topleft"),
best.weights=c(1, 0.5), transpose = FALSE, as.matrix=FALSE,
interpolate=c("linear", "conservative", "nearest"), ...)
\S3method{coords}{basic.roc}(smooth.roc, x, input, ret=c("specificity",
"sensitivity"), ignore.partial.auc=FALSE, as.list=FALSE, drop=TRUE, 
best.method=c("youden", "closest.topleft"), best.weights=c(1, 0.5), 
transpose = FALSE, as.matrix=FALSE,
interpolate=c("linear", "conservative", "nearest"), ...)
}
		   
\arguments{
  \item{auc, roc, smooth.roc}{a \dQuote{roc} object from the
	\code{\link{roc}} function, or a \dQuote{smooth.roc} object from the
	\code{\link[=smooth.roc]{smooth}} function, or an \dQuote{auc} object
	from the \code{\link{auc}} function.
  }
  \item{x}{
		the coordinates to look for. Numeric (if so, their meaning is
		defined by the \code{input} argument), character or ordered (level
		labels when \code{input="threshold"} on an ordered ROC curve),
		or one of \dQuote{all} (all
		the points of the ROC curve), \dQuote{local maximas} (the local
		maximas of the ROC curve; not available on smoothed curves),
		\dQuote{convex hull} (the vertices of the ROC convex hull; not
		available on smoothed curves), \dQuote{best} (see \code{best.method}
		argument) or \dQuote{precision-recall} (the points of the
		precision-recall curve, see \sQuote{Precision-recall curve}; not
		available on smoothed curves and with observation weights). If missing or \code{NULL}, defaults to \dQuote{all}.
		Numeric \code{x} is not allowed with \code{input="threshold"} on
		an ordered ROC curve; pass the level as character or ordered.
		A missing value (\code{NA}) in \code{x} gives a row of \code{NA},
		whatever the \code{input}.
    }
  \item{input}{
  	If \code{x} is numeric, the kind of input coordinate (x).
  	Typically one of \dQuote{threshold}, \dQuote{specificity} or 
  	\dQuote{sensitivity}, but can be any of the monotone coordinate available,
  	see the \dQuote{Valid input} column under \dQuote{Available coordinates}.
  	Can be shortened like \code{ret}. Defaults to \dQuote{threshold} for
  	\code{roc} curves. Smoothed curves have no thresholds and no default:
  	\code{input} is required with a numeric \code{x}. Note
  	that \dQuote{threshold} is not allowed on smoothed curves and that
  	the argument is ignored when \code{x} is a character.
  }
  \item{ret}{The coordinates to return. See \dQuote{Available coordinates}
  	section below. Alternatively, the single value \dQuote{all} can be used to return
    every coordinate available.
  }
  \item{ignore.partial.auc}{if \code{TRUE}, the partial AUC of an
    \code{auc} object given as first argument (or stored in the curve
    by the superseded partial AUC arguments of \code{\link{roc}}, see
    \link{all_in_one_calls}) is ignored. Superseded: pass the curve
    instead of its \code{auc} object.
  }
  \item{as.list}{DEPRECATED. If the returned object must be a list.
   Will be removed in a future version.
  }
  \item{drop}{DEPRECATED. If \code{TRUE} the result is coerced to the lowest
    possible dimension, as per \link{Extract}. By default only drops
    if \code{transpose = TRUE} and either \code{ret} or \code{x} is
    of length 1.
  }
  \item{best.method}{if \code{x="best"}, the method to determine the
    best threshold. Defaults to "youden". See details in the
    \sQuote{Best thresholds} section.
  }
  \item{best.weights}{if \code{x="best"}, the weights to determine the
    best threshold. See details in the \sQuote{Best thresholds} section.
  }
  \item{transpose}{DEPRECATED. Whether
  	to return the thresholds in columns (\code{TRUE}) or rows (\code{FALSE}).
  	Since pROC 1.16 the default value is \code{FALSE}.
  	See \link{coords_transpose} for more details the change.
  	With an ordered predictor, the transposed result is a character
  	matrix, as the thresholds are level labels.
  }
  \item{as.matrix}{DEPRECATED. If \code{transpose} is \code{FALSE}, whether to return
    a \code{\link{matrix}} (\code{TRUE}) or a \code{\link{data.frame}}
    (\code{FALSE}, the default). A \code{data.frame} is more convenient
    and flexible to use, but incurs a slight speed penalty. Consider
    setting this argument to \code{TRUE} if you are calling the function
    repeatedly. With an ordered predictor, the matrix is a character
    matrix, as the thresholds are level labels.
  }
  \item{interpolate}{how to handle a numeric \code{x} with an
    \code{input} other than \dQuote{threshold}.
    \dQuote{linear} (default): if \code{x} falls between two points of the
    curve, the other coordinates are interpolated linearly between them,
    with \code{NA} as threshold.
    \dQuote{nearest}: if \code{x} falls between two points, the nearest
    one, or the one on the better side of \code{input} if \code{x} is
    exactly between them.
    \dQuote{conservative}: among the points on the better side of
    \code{x}, including \code{x} itself, the one with the highest
    specificity if \code{input} is a coordinate of the cases
    (\dQuote{sensitivity}, \dQuote{fnr}, \dQuote{tp}, \dQuote{fn},
    \dQuote{recall.gain} and their synonyms), or the highest sensitivity if it is a coordinate of the
    controls (\dQuote{specificity}, \dQuote{fpr}, \dQuote{tn},
    \dQuote{fp} and their synonyms) or \dQuote{rpp}.
    The better side is the higher values of \dQuote{sensitivity},
    \dQuote{specificity}, \dQuote{tp}, \dQuote{tn}, \dQuote{recall.gain}
    and their synonyms, and
    the lower values of \dQuote{fpr}, \dQuote{fnr}, \dQuote{fp},
    \dQuote{fn}, \dQuote{rpp} and their synonyms.
    \dQuote{nearest} and \dQuote{conservative} return a point of the
    curve, with its threshold (\code{NA} on smoothed curves).
  }
  \item{\dots}{further arguments passed from other methods. For
    \code{coords.basic.auc}, the arguments of \code{coords.roc} or
    \code{coords.basic.roc}, passed on with the curve of the \code{auc}.
    Ignored otherwise.}
}

\details{
  This function takes a \dQuote{roc} or \dQuote{smooth.roc} object, or
  an \dQuote{auc} object for a partial AUC, as first argument, on which
  the coordinates will be determined. The coordinates are defined by the
  \code{x} and \code{input} arguments. \dQuote{threshold} coordinates
  cannot be determined in a smoothed ROC.

  If \code{input="threshold"}, the coordinates for the threshold
  are reported, even if the exact threshold do not define the ROC
  curve. The following convenience characters are allowed: \dQuote{all},
  \dQuote{local maximas}, \dQuote{convex hull}, \dQuote{best} and
  \dQuote{precision-recall}.
  They will return all the
  thresholds, only the local maximas, only the vertices of the convex
  hull, only the threshold(s)
  corresponding to the best sum of sensitivity + specificity, or the
  points of the precision-recall curve (see \sQuote{Precision-recall
  curve}) respectively. Among the thresholds considered (the whole curve, or only
  those within the partial AUC unless \code{ignore.partial.auc=TRUE}), a
  threshold is a local maximum if, for some weighting of sensitivity
  against specificity, it is strictly better than each of its neighbouring
  thresholds among those considered. A threshold is a vertex of the
  convex hull (Provost and Fawcett, 2001; Fawcett, 2006) if its point of
  the curve is strictly better than all the other points considered, for some
  weighting. Local maximas and vertices of the
  convex hull are not available on smoothed curves,
  which have no thresholds. Note that \dQuote{best} can
  return more than one threshold. If \code{x} is a character, and
  \code{ignore.partial.auc=FALSE} (the default), the coordinates are limited to the
  thresholds within the partial AUC of an \code{auc} object given as
  first argument, and not
  necessarily to the whole curve.

  On an ordered ROC curve a character \code{x} is resolved in this order:
  an exact keyword (\dQuote{all}, \dQuote{local maximas},
  \dQuote{convex hull}, \dQuote{best},
  \dQuote{precision-recall}),
  then an exact threshold level, then a unique keyword prefix. If a
  string is both a keyword and a level, the keyword wins and a warning
  is issued. Pass an ordered value such as
  \code{ordered("best", levels = levels(roc$predictor))} to select the
  level unambiguously. On a numeric ROC curve, a character \code{x} is
  matched with \code{\link{match.arg}}.

  When the ROC was built from an ordered predictor and
  \code{input="threshold"}, the \code{threshold} column is taken from
  \code{roc$thresholds} so it is always ordered on the threshold levels
  (including the Inf sentinel), regardless of whether \code{x} was
  passed as character or ordered.
  
  For a numeric \code{x} with any other \code{input} than
  \dQuote{threshold} (\dQuote{specificity}, \dQuote{sensitivity},
  \dQuote{fpr}, \dQuote{tp}, ...), the function checks if the value is
  one of the points of the ROC curve (except with
  \code{interpolate="conservative"}, which chooses among all the points
  that meet the value: see \code{interpolate}). More than one point may
  match (in \emph{step} curves), then only the upper-left-most point
  coordinates are returned. Otherwise, \code{interpolate} decides how
  the value is handled. The points chosen by \code{interpolate} follow the
  same upper-left-most rule.
  The points are matched exactly (\code{==}), as \code{\link{match}} does.
  An empirical curve stores \eqn{k / n} (\eqn{100 k / n} with
  \code{percent=TRUE}), so a typed decimal such as 0.575 or 57.5 matches
  the point it denotes, while a computed value such as
  \code{seq(0, 1, 0.1)[7]} may not (R FAQ 7.31).

  The coords function in this package is a generic, but it might be
  superseded by functions in other packages such as
  \pkg{colorspace} or \pkg{spatstat} if they are loaded after
  \pkg{pROC}. In this case, call the \code{pROC::coords} explicitly.

\subsection{Best thresholds}{
  If \code{x="best"}, the \code{best.method} argument controls how the
  optimal threshold is determined.
  \describe{
    \item{\dQuote{youden}}{
      Youden's J statistic (Youden, 1950) is employed (default). The optimal 
      cut-off is the threshold that maximizes the distance to the identity
      (diagonal) line. Can be shortened to \dQuote{y}.

      The optimality criterion is:
      \deqn{max(sensitivities + specificities)}{max(sensitivities + specificities)}
    }
    \item{\dQuote{closest.topleft}}{
      The optimal threshold is the point closest to the top-left part of
      the plot with perfect sensitivity or specificity. Can also be
      written \dQuote{topleft}, and shortened to \dQuote{c} or \dQuote{t}.

      The optimality criterion is:
      \deqn{min((1 - sensitivities)^2 + (1- specificities)^2)}{min((1 - sensitivities)^2 + (1- specificities)^2)}
    }
  }

  In addition, weights can be supplied if false positive and false
  negative predictions are not equivalent: a numeric vector of length 2
  to the \code{best.weights} argument. The elements define
  \enumerate{
    \item the relative cost of of a false negative classification (as compared with a false positive classification)
    \item the prevalence, or the proportion of cases in the population (\eqn{\frac{n_{cases}}{n_{controls}+n_{cases}}}{n.cases/(n.controls+n.cases)}). 
  }

  The optimality criteria are weighted as in Equations 5 and 6 of Perkins
  and Schisterman (2006), who advise against the weighted distance to the
  top-left corner:
  \describe{
    \item{\dQuote{youden}}{
      \deqn{max(sensitivities + r * specificities)}{max(sensitivities + r \times specificities)}
    }
    \item{\dQuote{closest.topleft}}{
      \deqn{min((1 - sensitivities)^2 + r * (1- specificities)^2)}{min((1 - sensitivities)^2 + r \times (1- specificities)^2)}
    }
  }

  with

  \deqn{r = \frac{1 - prevalence}{cost * prevalence}}{r = (1 - prevalence) / (cost * prevalence)}

  By default, prevalence is 0.5 and cost is 1 so that no weight is
  applied in effect.

  Note that several thresholds might be equally optimal. With the default
  \code{best.weights}, \dQuote{best} returns every threshold that is
  exactly tied (the criterion is compared on the counts of true and false
  positives). With other weights, ties are decided in floating point.

  The sensitivity, specificity and criterion at the best threshold are
  optimistic, and so are their confidence intervals: they are estimated
  on the data that chose the threshold (see Efron and Tibshirani, 1993,
  p. 239, for prediction error in general). Use a threshold chosen in
  advance or on other data for an unbiased estimate.
}

\subsection{Precision-recall curve}{
  The precision is not linear between two points of the ROC curve, and
  the points of a precision-recall curve must not be joined with straight
  lines (Davis and Goadrich, 2006). This matters where the number of true
  positives changes by more than one between two adjacent points.

  With \code{x="precision-recall"}, which can be shortened to
  \dQuote{pr}, \code{coords} returns the points of
  \dQuote{all} and, between two adjacent points \eqn{A} and \eqn{B} with
  \eqn{TP_A < TP_B}{TP.A < TP.B}, one point at each whole number of true
  positives \eqn{TP_A < TP < TP_B}{TP.A < TP < TP.B}, with

  \deqn{FP = FP_A + (TP - TP_A) \frac{FP_B - FP_A}{TP_B - TP_A}}{FP = FP.A + (TP - TP.A) * (FP.B - FP.A) / (TP.B - TP.A)}

  and \code{NA} as threshold. The other coordinates are computed from
  these counts, and \code{ret} defaults to
  \code{c("recall", "precision")}. At the point without any positive
  prediction, where the precision is not defined (\code{NaN} with
  \dQuote{all}), the precision is its limit, the precision of the next
  point of the curve.
}

\subsection{Precision-recall-gain curve}{
  The precision gain and recall gain of Flach and Kull (2015, eq. 4)
  rescale the precision and the recall harmonically between the
  proportion of cases \eqn{\pi}{pi} and 1:

  \deqn{precision.gain = 1 - \frac{\pi}{1 - \pi} \frac{FP}{TP}}{precision.gain = 1 - pi / (1 - pi) * FP / TP}
  \deqn{recall.gain = 1 - \frac{\pi}{1 - \pi} \frac{FN}{TP}}{recall.gain = 1 - pi / (1 - pi) * FN / TP}

  with \eqn{\pi}{pi} and the counts weighted with observation weights.
  The gains are returned as computed: negative below \eqn{\pi}{pi},
  and \code{-Inf} or \code{NaN} without true positives. A
  precision-recall-gain curve plots \code{precision.gain} against
  \code{recall.gain} in the unit square. A linear interpolation between
  two points of the ROC curve, as \code{coords} does with
  \code{interpolate="linear"} or \code{x="precision-recall"}, is a
  straight line in this space (Flach and Kull, 2015, theorem 1), so the
  points of the curve can be joined with straight lines.
}

\subsection{Available coordinates}{

	The following table lists the coordinates that are available in the \code{ret}
	and \code{input} arguments.

	\tabular{rllll}{
		Value \tab Description \tab Formula \tab Synonyms \tab Valid input \cr
		\code{threshold} \tab The threshold value \tab - \tab - \tab Yes \cr
		\code{tn} \tab True negative count \tab - \tab - \tab Yes \cr
		\code{tp} \tab True positive count \tab - \tab - \tab Yes \cr
		\code{fn} \tab False negative count \tab - \tab - \tab Yes \cr
		\code{fp} \tab False positive count \tab - \tab - \tab Yes \cr
		\code{specificity} \tab Specificity  \tab tn / (tn + fp) \tab tnr \tab Yes \cr
		\code{sensitivity} \tab Sensitivity \tab tp / (tp + fn)  \tab recall, tpr \tab Yes \cr
		\code{accuracy} \tab Accuracy \tab  (tp + tn) / N \tab - \tab No \cr
		\code{npv} \tab Negative Predictive Value \tab tn / (tn + fn) \tab - \tab No \cr
		\code{ppv} \tab Positive Predictive Value \tab tp / (tp + fp) \tab precision \tab No \cr
		\code{precision} \tab Precision \tab tp / (tp + fp) \tab ppv \tab No \cr
		\code{recall} \tab Recall \tab tp / (tp + fn) \tab sensitivity, tpr \tab Yes \cr
		\code{tpr} \tab True Positive Rate \tab tp / (tp + fn) \tab sensitivity, recall \tab Yes \cr
		\code{fpr} \tab False Positive Rate \tab fp / (tn + fp) \tab 1-specificity \tab Yes \cr
		\code{tnr} \tab True Negative Rate \tab tn / (tn + fp) \tab specificity \tab Yes \cr
		\code{fnr} \tab False Negative Rate \tab fn / (tp + fn) \tab 1-sensitivity \tab Yes \cr
		\code{fdr} \tab False Discovery Rate \tab fp / (tp + fp) \tab 1-ppv \tab No \cr
		\code{lr_pos} \tab Positive Likelihood Ratio \tab se / (1 - sp) \tab - \tab No \cr
		\code{lr_neg} \tab Negative Likelihood Ratio \tab (1 - se) / (sp) \tab - \tab No \cr
		\code{youden} \tab Youden Index + 1 \tab 
			se + r * sp
			\tab - \tab No \cr
		\code{closest.topleft} \tab Weighted squared distance to the top left corner of the ROC space \tab 
			(1 - se)^2 + r * (1 - sp)^2
			\tab - \tab No \cr
		\code{precision.gain} \tab Precision gain \tab
			1 - (n_cases / n_controls) * fp / tp
			\tab - \tab No \cr
		\code{recall.gain} \tab Recall gain \tab
			1 - (n_cases / n_controls) * fn / tp
			\tab - \tab Yes \cr
		\code{rpp} \tab Rate of positive predictions \tab (tp + fp) / N \tab - \tab Yes \cr
		\code{lift} \tab Lift \tab ppv / (n_cases / N) \tab - \tab No \cr
		\code{f1} \tab F1 score \tab 2 * tp / (2 * tp + fp + fn) \tab - \tab No \cr
		\code{mcc} \tab Matthews correlation coefficient \tab
			(tp * tn - fp * fn) / sqrt((tp + fp) * (tp + fn) * (tn + fp) * (tn + fn))
			\tab - \tab No \cr
		\code{dor} \tab Diagnostic odds ratio \tab (tp * tn) / (fp * fn) \tab - \tab No \cr
	}
	
	With \code{percent=TRUE}, the coordinates are multiplied by 100,
	except the threshold, the counts, \code{lr_pos}, \code{lr_neg},
	\code{lift}, \code{mcc} and \code{dor}.
	The value \dQuote{threshold} is not allowed on smoothed curves.
	The counts, and the coordinates that depend on the numbers of cases
	and controls, are \code{NA} on a curve without observations (built
	from densities, such as a \code{\link{density_roc}}, or an
	\code{\link[=average_roc]{average}}).
	
	Values can be shortened as long as they are not ambiguous (for example
	to \dQuote{thr}, \dQuote{sens} and \dQuote{spec}, or even to
	\dQuote{se}, \dQuote{sp} or \dQuote{1-np}, but not \dQuote{prec},
	which matches both \dQuote{precision} and \dQuote{precision.gain}). In addition, some values can be prefixed with
	\code{1-} to get their complement:
	\code{1-specificity}, \code{1-sensitivity}, \code{1-accuracy}, \code{1-npv}, \code{1-ppv}.
	
	The values \code{npe} and \code{ppe} are automatically replaced with
	\code{1-npv} and \code{1-ppv}, respectively (and will therefore not appear
	as is in the output, but as \code{1-npv} and \code{1-ppv} instead).
	These must be used verbatim in ROC curves with \code{percent=TRUE} 
	(ie. \dQuote{100-ppv} is never accepted).
	Likewise, \code{precG} and \code{recG} are replaced with
	\code{precision.gain} and \code{recall.gain}.
	
	The \dQuote{youden} and \dQuote{closest.topleft} are weighted with \code{r}, 
	according to the value of the \code{best.weights} argument. See the 
	\dQuote{Best thresholds} section above for more details.
	
	For \code{ret}, the single value \dQuote{all} can be used to return
	every coordinate available.
}
} % details

\value{

  A \code{data.frame} with \code{ret} as columns and as many rows as
  given by \code{x}. When the ROC was built from an ordered predictor,
  the \code{threshold} column is ordered (levels plus the Inf sentinel).
  
  In all cases where \code{input} is not \dQuote{threshold}
  and the value was interpolated linearly, threshold is returned as \code{NA}.

  Note that if giving a character as \code{x} (\dQuote{all},
  \dQuote{local maximas}, \dQuote{convex hull}, \dQuote{best} or
  \dQuote{precision-recall}), you cannot predict the dimension of
  the return value. Even \dQuote{best} may return more than one value (for
  example if the ROC curve is below the identity line, both extreme points). 
}

\references{
  Jesse Davis and Mark Goadrich (2006) ``The relationship between
  Precision-Recall and ROC curves''. \emph{Proceedings of the 23rd
  International Conference on Machine Learning}, 233--240. DOI:
  \doi{10.1145/1143844.1143874}.

  Bradley Efron and Robert J. Tibshirani (1993) \emph{An Introduction to
  the Bootstrap}. Chapman & Hall, New York.

  Tom Fawcett (2006) ``An introduction to ROC analysis''.
  \emph{Pattern Recognition Letters} \bold{27}, 861--874. DOI:
  \doi{10.1016/j.patrec.2005.10.010}.

  Peter A. Flach and Meelis Kull (2015) ``Precision-Recall-Gain Curves:
  PR Analysis Done Right''. \emph{Advances in Neural Information
  Processing Systems} \bold{28}.
  \url{https://proceedings.neurips.cc/paper/2015/hash/33e8075e9970de0cfea955afd4644bb2-Abstract.html}.

  Neil J. Perkins and Enrique F. Schisterman (2006) ``The Inconsistency of
  "Optimal" Cutpoints Obtained using Two Criteria based on the Receiver
  Operating Characteristic Curve''. \emph{American Journal of
  Epidemiology} \bold{163}, 670--675. DOI: \doi{10.1093/aje/kwj063}.

  Foster Provost and Tom Fawcett (2001) ``Robust Classification for
  Imprecise Environments''. \emph{Machine Learning} \bold{42},
  203--231. DOI: \doi{10.1023/A:1007601015854}.

  Xavier Robin, Natacha Turck, Alexandre Hainard, \emph{et al.}
  (2011) ``pROC: an open-source package for R and S+ to analyze and
  compare ROC curves''. \emph{BMC Bioinformatics} \bold{12}, 77.
  DOI: \doi{10.1186/1471-2105-12-77}.

  W. J. Youden (1950) ``Index for rating diagnostic tests''. \emph{Cancer}
  \bold{3}, 32--35. DOI:
  \doi{10.1002/1097-0142(1950)3:1<32::AID-CNCR2820030106>3.0.CO;2-3}.
}

\seealso{
\code{\link{roc}}, \code{\link[=confint.roc]{confint}},
\code{\link{roc_convex_hull}} for the convex hull of several curves
}
\examples{
data(aSAH)
roc1 <- roc(aSAH$outcome, aSAH$ndka)
roc2 <- roc(aSAH$outcome, aSAH$wfns)

# Coordinates at a threshold
coords(roc1, 10)

# At a given sensitivity. 'input' can be abbreviated: "se"
coords(roc1, 0.5, input = "sensitivity")
# A sensitivity between two points of the curve is interpolated, without
# threshold. "conservative" returns the point with the best specificity
# among those with a sensitivity of at least 0.5, and "nearest" the point
# with the closest sensitivity
coords(roc2, 0.5, input = "sensitivity")
coords(roc2, 0.5, input = "sensitivity", interpolate = "conservative")
coords(roc2, 0.5, input = "sensitivity", interpolate = "nearest")

# All the thresholds
head(coords(roc1, "all"))

# Best threshold, Youden by default, or closest to the top-left corner
coords(roc1, "best")
coords(roc1, "best", best.method = "closest.topleft")
# With weights
coords(roc1, "best", best.weights = c(2, 0.2))

# Return other values
coords(roc1, "best", ret = c("threshold", "accuracy", "ppv", "npv"))
coords(roc1, "best", ret = "all")

# Smoothed curves don't have thresholds, so the input must be specified
coords(smooth(roc1), 0.9, "specificity")

# Ordered predictors keep their levels as thresholds, given as characters
coords(roc2, "3")

# Precision-recall curve
plot(precision ~ recall, coords(roc2, "precision-recall"),
     type = "l", ylim = c(0, 1))

# Precision-recall-gain curve, in the unit square
plot(precision.gain ~ recall.gain, coords(roc2, ret = c("recG", "precG")),
     type = "l", xlim = c(0, 1), ylim = c(0, 1))
}

\keyword{univar}
\keyword{nonparametric}
\keyword{utilities}
\keyword{roc}
