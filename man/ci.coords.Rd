\encoding{UTF-8}
\name{ci.coords}
\alias{ci.coords}
\alias{ci.coords.auc}
\alias{ci.coords.default}
\alias{ci.coords.formula}
\alias{ci.coords.roc}
\alias{ci.coords.smooth.roc}

\title{
  Compute the confidence interval of arbitrary coordinates
}

\description{
  This function computes the confidence interval (CI) of the coordinates
  of a ROC curves with the \code{\link{coords}} function.

  Superseded by \code{\link[=confint.roc]{confint}(x, "coords")} (see
  \link{ci_to_confint}).
}

\usage{
# ci.coords(...)
\S3method{ci.coords}{auc}(auc, ...)
\S3method{ci.coords}{roc}(roc, x,
input="threshold",
ret=c("threshold", "specificity", "sensitivity"),
best.method=c("youden", "closest.topleft"), best.weights=c(1, 0.5),
best.policy = c("unique.stop", "stop", "omit", "random"),
conf.level=0.95, boot.n=2000,
boot.stratified=TRUE,
progress = getOption("pROCProgress", interactive()), cl = NULL,
sides = c("two.sided", "lower", "upper"),
interpolate = c("linear", "conservative", "nearest"), ...) 
\S3method{ci.coords}{formula}(formula, data, ..., subset, na.action)
\S3method{ci.coords}{smooth.roc}(smooth.roc, x,
input, ret=c("specificity", "sensitivity"),
best.method=c("youden", "closest.topleft"), best.weights=c(1, 0.5),
best.policy = c("unique.stop", "stop", "omit", "random"),
conf.level=0.95, boot.n=2000,
boot.stratified=TRUE,
progress = getOption("pROCProgress", interactive()), cl = NULL,
sides = c("two.sided", "lower", "upper"),
interpolate = c("linear", "conservative", "nearest"), ...)
\S3method{ci.coords}{default}(response, predictor, ...)
}
		   
\arguments{
  \item{auc, roc, smooth.roc}{a \dQuote{roc} object from the
	\code{\link{roc}} function, a \dQuote{smooth.roc} object from the
	\code{\link[=smooth.roc]{smooth}} function, or an \dQuote{auc} object
	from the \code{\link{auc}} function, whose curve is used with its
	(partial) AUC specification.
  }
  \item{response, predictor}{arguments for the \code{\link{roc}} function.
    Superseded: build the curve with \code{\link{roc}} first (see
    \link{all_in_one_calls}).}
  \item{formula, data}{a formula (and possibly a data object) of type
	response~predictor for the \code{\link{roc}} function.
  }
  \item{subset, na.action}{arguments for \code{\link{model.frame}},
    used with \code{formula} and \code{data} to build the \code{\link{roc}} curve.
  }
  \item{x, ret, best.method, best.weights, interpolate}{Arguments passed to \code{\link{coords}}.
    See there for more details. The only difference is on the \code{x} argument which cannot be
    \dQuote{all} or \dQuote{local maximas}. With
    \dQuote{precision-recall}, the confidence interval is computed at each
    recall of the precision-recall curve, and \code{ret} defaults
    to \dQuote{precision}. Not available on smoothed curves and with
    observation weights.
  }
  \item{input}{Passed to \code{\link{coords}}. Defaults to
    \dQuote{threshold} for \code{roc} curves. Smoothed curves have no
    thresholds and no default: \code{input} is required with a numeric
    \code{x}.
  }
  \item{best.policy}{The policy follow when multiple \dQuote{best} thresholds are returned by \code{\link{coords}}.
  	\dQuote{unique.stop} (default) will first merge the thresholds that
  	are identical in all the values returned by \code{ret} (as happens
  	with empty levels of an ordered predictor, whose thresholds are not
  	part of the confidence interval), and abort the processing with
  	\code{\link{stop}} if more than one distinct threshold remains,
  	\dQuote{stop} will abort the processing with \code{\link{stop}}
  	(it counts every threshold, including empty levels of an ordered
  	predictor), \dQuote{omit} will ignore the sample (as in \code{\link{NA}})
  	and \dQuote{random} will select one of the threshold randomly.
  	\dQuote{omit} and \dQuote{random} first merge the thresholds that are
  	identical in all the values returned by \code{ret}, like
  	\dQuote{unique.stop}.
  }
  \item{conf.level}{the width of the confidence interval as [0,1], never
    in percent. Default: 0.95, resulting in a 95\% CI.
  }
  \item{sides}{the sides of the confidence interval: \dQuote{two.sided}
    (default), \dQuote{lower} for a lower confidence bound only, or
    \dQuote{upper} for an upper confidence bound only. See the details
    of \code{\link{ci.auc}}. The other bound is the limit of the values
    the coordinate can take: 0, and 1 (or 100 if \code{percent}) for
    rates, the size of the class for counts (of the sample if
    \code{boot.stratified=FALSE}; with observation weights, times the largest
    weight of the class, or of the sample), \code{Inf} for \code{lr_pos} and
    \code{lr_neg}, \code{-Inf} and \code{Inf} for \code{threshold},
    \code{-Inf} and 1 (or 100) for \code{precision.gain} and
    \code{recall.gain},
    and the value at a sensitivity and specificity of 1 for
    \code{youden}, or of 0 for \code{closest.topleft}.
  }
  \item{boot.n}{the number of bootstrap replicates. Default: 2000.}
  \item{boot.stratified}{should the bootstrap be stratified (default, same number
	of cases/controls in each replicate than in the original sample) or
	not.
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
  \item{\dots}{further arguments passed to or from other methods,
    especially arguments for \code{\link{roc}} and \code{ci.coords.roc}
    when calling \code{ci.coords.default} or \code{ci.coords.formula}.
    For \code{ci.coords.auc}, the arguments of \code{ci.coords.roc} or
    \code{ci.coords.smooth.roc}.
  }
}

\details{
  \code{ci.coords.formula} and \code{ci.coords.default} are convenience methods
  that build the ROC curve (with the \code{\link{roc}} function) before
  calling \code{ci.coords.roc}. You can pass them arguments for both
  \code{\link{roc}} and \code{ci.coords.roc}. Simply use \code{ci.coords}
  that will dispatch to the correct method.

  This function creates \code{boot.n} bootstrap replicate of the ROC
  curve, and evaluates the coordinates specified by the \code{x}, \code{input},
  \code{ret}, \code{best.method}, \code{best.weights} and \code{interpolate} arguments. Then it computes the
  confidence interval as the percentiles given by \code{conf.level}.

  A confidence interval of the \code{threshold} needs a point of the curve
  in each replicate: \code{x="best"}, \code{input="threshold"}, or a
  numeric \code{x} with \code{interpolate} \dQuote{conservative} or
  \dQuote{nearest}. Otherwise \code{threshold} is not in the default
  \code{ret}, and cannot be requested.
  
  When \code{x="best"}, the best threshold is determined at each bootstrap 
  iteration, effectively assessing the confidence interval of choice of the "best"
  threshold itself.  This differs from the behavior of \code{\link{ci.thresholds}},
  where the "best" threshold is assessed on the given ROC curve before
  resampling.

  On an ordered ROC curve, \code{x} with \code{input="threshold"} must be
  a level label (character or ordered), not a number. A confidence interval
  of the threshold itself is not available: \code{threshold} is dropped from
  the default \code{ret}, and a warning is issued if it is requested
  explicitly (the returned interval is \code{NA}). Intervals of the other
  \code{ret} coordinates are still computed.

  With \code{boot.stratified=FALSE}, a count \code{input} (\dQuote{tn},
  \dQuote{tp}, \dQuote{fn}, \dQuote{fp}) is taken in each resample, where
  the numbers of controls and cases vary, and resamples where it is out of
  range are ignored; use the corresponding rate (\dQuote{tnr},
  \dQuote{tpr}, \dQuote{fnr}, \dQuote{fpr}) to keep the point fixed.

  For more details about the bootstrap, see the Bootstrap section in
  \link[=pROC-package]{this package's documentation}.
}

\section{Warnings}{
  If \code{boot.stratified=FALSE} and the sample has a large imbalance between
  cases and controls, it could happen that one or more of the replicates
  contains no case or control observation, producing a \code{NA} area.
  The warning \dQuote{NA value(s) produced during bootstrap were ignored.}
  will be issued and the observation will be ignored. If you have a large
  imbalance in your sample, it could be safer to keep
  \code{boot.stratified=TRUE}.
  
  This warning will also be displayed if you chose \code{best.policy = "omit"}
  and a ROC curve with multiple \dQuote{best} threshold was generated
  during at least one of the replicates, if a replicate of a smoothed curve
  cannot be smoothed, or with \code{x="best"} if a replicate has no point
  in the partial AUC range.
}

\value{
  \bold{Note:} changed in version 1.16.
  
  A list of the same length as \code{ret} and named as \code{ret}, and of 
  class \dQuote{ci.coords}, \dQuote{ci} and \dQuote{list} (in this order).
  
  Each element of the list is a matrix of the confidence intervals with
  rows given by \code{x} and with 3 columns, the lower bound of the CI, 
  the median, and the upper bound of the CI.
  
  Additionally, the list has the following attributes: 
  
  \item{conf.level}{the width of the CI, in fraction.}
  \item{sides}{the sides of the CI.}
  \item{boot.n}{the number of bootstrap replicates.}
  \item{boot.stratified}{whether or not the bootstrapping was stratified.}
  \item{input}{the input coordinate, as given in argument.}
  \item{x}{the coordinates used to calculate the CI, as given in argument.}
  \item{ret}{the return values, as given in argument or substituted by
  	\code{\link{coords}}.}
  \item{best.method, best.weights, best.policy, interpolate}{the corresponding
    arguments, as given in argument (\code{best.policy} and
    \code{interpolate} matched; \code{interpolate} is \dQuote{linear}
    with \code{x="precision-recall"}).}
  \item{roc}{the object of class \dQuote{\link{roc}} that was used to
	compute the CI, without its \code{auc} and \code{ci}.
  }
}

\references{
  James Carpenter and John Bithell (2000) ``Bootstrap confidence intervals:
  when, which, what? A practical guide for medical statisticians''.
  \emph{Statistics in Medicine} \bold{19}, 1141--1164.
  DOI: \doi{10.1002/(SICI)1097-0258(20000515)19:9<1141::AID-SIM479>3.0.CO;2-F}.

  Tom Fawcett (2006) ``An introduction to ROC analysis''. \emph{Pattern
    Recognition Letters} \bold{27}, 861--874. DOI:
  \doi{10.1016/j.patrec.2005.10.010}.
}

\seealso{
  \code{\link{roc}},
  \code{\link{coords}},
  \code{\link{ci}}
}

\examples{
data(aSAH)
roc1 <- roc(aSAH$outcome, aSAH$s100b)

# Specificity, PPV and true positives at the best threshold
\dontrun{
ci.coords(roc1, x = "best", input = "threshold",
          ret = c("specificity", "ppv", "tp"))}\dontshow{
ci.coords(roc1, x = "best", input = "threshold",
          ret = c("specificity", "ppv", "tp"), boot.n = 10)}

# At given sensitivities
\dontrun{
ci.coords(roc1, x = c(0.1, 0.5, 0.9), input = "sensitivity",
          ret = c("specificity", "ppv"))}\dontshow{
ci.coords(roc1, x = c(0.1, 0.5, 0.9), input = "sensitivity",
          ret = c("specificity", "ppv"), boot.n = 10)}

# Smoothed curves are bootstrapped as well
\dontrun{
ci.coords(smooth(roc1), x = 0.9, input = "sensitivity", ret = "specificity")}\dontshow{
ci.coords(smooth(roc1), x = 0.9, input = "sensitivity", ret = "specificity",
          boot.n = 10)}
}

\keyword{univar}
\keyword{nonparametric}
\keyword{utilities}
\keyword{roc}
