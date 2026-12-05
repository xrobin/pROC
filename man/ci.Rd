\encoding{UTF-8}
\name{ci}
\alias{ci}
\alias{ci.default}
\alias{ci.formula}
\alias{ci.roc}
\alias{ci.smooth.roc}

\title{
  Compute the confidence interval of a ROC curve
}
\description{
  This function computes the confidence interval (CI) of a ROC curve. The
  \code{of} argument controls the type of CI that will be computed.

  \code{ci} and the specific \code{ci} functions (\code{\link{ci.auc}},
  \code{\link{ci.se}}, \code{\link{ci.sp}}, \code{\link{ci.coords}},
  \code{\link{ci.thresholds}}, \code{\link{ci.aupr}} and
  \code{\link{ci.auc.multiclass.roc}}) are superseded by
  \code{\link[=confint.roc]{confint}}, which computes the same intervals
  and returns them as a data frame. See \link{ci_to_confint}.
}
\usage{
ci(...)
\S3method{ci}{roc}(roc, of = c("auc", "thresholds", "sp", "se", "coords"), ...)
\S3method{ci}{smooth.roc}(smooth.roc, of = c("auc", "sp", "se", "coords",
  "parameters"), ...)
\S3method{ci}{formula}(formula, data, ..., subset, na.action)
\S3method{ci}{default}(response, predictor, ...)
}
		   
\arguments{
  \item{roc, smooth.roc}{a \dQuote{roc} object from the
	\code{\link{roc}} function, or a \dQuote{smooth.roc} object from the
	\code{\link[=smooth.roc]{smooth}} function.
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
  \item{of}{The type of confidence interval. One of \dQuote{auc},
	\dQuote{thresholds}, \dQuote{sp}, \dQuote{se}, \dQuote{coords} or
	\dQuote{parameters}. Note that
	confidence interval on \dQuote{thresholds} are not available for
	smoothed ROC curves, and \dQuote{parameters} is available only for
	curves smoothed with \code{method="binormal"} or \code{"proper"}.
  }
  \item{\dots}{further arguments passed to or from other methods,
    especially \code{\link{auc}}, \code{\link{roc}}, and the specific
	\code{ci} functions \code{\link{ci.auc}}, \code{\link{ci.se}},
	\code{\link{ci.sp}} and \code{\link{ci.thresholds}}.
  }
}

\details{
  This function is called on a ROC curve built with \code{\link{roc}}
  (\code{ci.roc}) or smoothed with \code{\link[=smooth.roc]{smooth}}
  (\code{ci.smooth.roc}). \code{roc(\dots, ci=TRUE)} is a shortcut that
  calls it after building the curve, and \code{ci.formula} and
  \code{ci.default} are convenience methods
  that build the ROC curve (with the \code{\link{roc}} function) before
  calling \code{ci.roc}. You can pass them arguments for both
  \code{\link{roc}} and \code{ci.roc}, with the limits described in the
  \dQuote{Shortcuts} section of \code{\link{roc}}. Simply use \code{ci}
  that will dispatch to the correct method.
  
  Depending on the \code{of} argument, the specific
  \code{ci} functions \code{\link{ci.auc}}, \code{\link{ci.thresholds}},
  \code{\link{ci.sp}}, \code{\link{ci.se}} or \code{\link{ci.coords}} are called.
  
  With \code{of = "parameters"}, the CI of the parameters of the
  binormal or proper fit (see \code{\link{coef.smooth.roc}}) is computed
  as by \code{confint(x, "parameters")}. The intervals of all the
  \code{of} are described in \code{\link{confint.roc}}.

  For multiclass ROC curves, only the CI of the AUC is available: see
  \code{\link{ci.auc.multiclass.roc}}.

  With an \dQuote{\link{aupr}} or \dQuote{\link{auprg}} object, see
  \code{\link{ci.aupr}}.
}

\value{
The return value of the specific \code{ci} functions
\code{\link{ci.auc}}, \code{\link{ci.thresholds}}, \code{\link{ci.sp}}, \code{\link{ci.se}} or \code{\link{ci.coords}}, depending on the
\code{of} argument.

With \code{of = "parameters"}, a matrix of class \dQuote{ci.parameters}
and \dQuote{ci} with one row per parameter (as \code{\link[=coef.smooth.roc]{coef}}) and columns the lower
bound, the estimate and the upper bound, named after their probabilities
as by \code{\link{quantile}} (\dQuote{2.5\%}, \dQuote{50\%} and
\dQuote{97.5\%} for a 95\% two-sided CI), and the attributes \code{conf.level},
\code{sides}, \code{method} (\dQuote{ml}) and \code{roc} (the smoothed curve).
}

\seealso{
  \code{\link{roc}}, \code{\link{auc}}, \code{\link{ci.auc}},
  \code{\link{ci.thresholds}}, \code{\link{ci.sp}}, \code{\link{ci.se}}, \code{\link{ci.coords}},
  \code{\link{ci.aupr}}, \code{\link{ci.auprg}}, \code{\link{coef.smooth.roc}},
  \code{\link{confint.roc}}
}

\examples{
data(aSAH)
roc1 <- roc(aSAH$outcome, aSAH$s100b)

## AUC ##
ci(roc1)
# this is equivalent to:
ci(roc1, of = "auc")
# or:
ci.auc(roc1)


## Other CIs, all bootstrapped ##
\dontrun{
ci(roc1, of = "thresholds")  # or ci.thresholds(roc1)
ci(roc1, of = "se")          # or ci.se(roc1)
ci(roc1, of = "sp")          # or ci.sp(roc1)
ci(roc1, of = "coords", x = "best")}\dontshow{
ci(roc1, of = "thresholds", boot.n = 10)
ci(roc1, of = "se", boot.n = 10)
ci(roc1, of = "sp", boot.n = 10)
ci(roc1, of = "coords", x = "best", boot.n = 10)}

## Parameters of a binormal smoothed curve ##
ci(smooth(roc1), of = "parameters")


## Bootstrap options ##
\dontrun{
# A progress bar is shown in interactive sessions; control it with 'progress'
ci(roc1, method = "bootstrap", progress = FALSE)

# Run the bootstrap in parallel on a cluster you create and stop yourself
library(parallel)
cl <- makeCluster(2)
ci(roc1, method = "bootstrap", cl = cl)
ci(roc1, of = "se", cl = cl)
stopCluster(cl)

# Or give a number of workers and let pROC create the cluster for the call
ci(roc1, method = "bootstrap", cl = 2)}
}

\keyword{univar}
\keyword{nonparametric}
\keyword{utilities}
\keyword{roc}
