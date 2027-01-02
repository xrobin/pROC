\encoding{UTF-8}
\name{roc}
\alias{roc}
\alias{roc_}
\alias{roc.formula}
\alias{roc.data.frame}
\alias{roc.default}
\title{
 Build a ROC curve
}
\description{
  This is the main function of the pROC package. It builds a ROC
  curve and returns a \dQuote{roc} object, a list of class
  \dQuote{roc}. This object can be \code{print}ed, \code{plot}ted, or
  passed to the functions \code{\link{auc}},
  \code{\link[=confint.roc]{confint}}, \code{\link{smooth.roc}} and
  \code{\link{coords}}. Additionally, two
  \code{roc} objects can be compared with \code{\link{roc.test}}. 
}
\usage{
roc(...)
\S3method{roc}{formula}(formula, data, ..., subset, na.action, weights)
\S3method{roc}{data.frame}(data, response, predictor,
ret = c("roc", "coords", "all_coords"), ..., weights = NULL)
\S3method{roc}{default}(response, predictor, controls, cases,
density.controls, density.cases,
levels=base::levels(as.factor(response)), percent=FALSE, na.rm=TRUE,
direction=c("auto", "<", ">"), algorithm = 2, quiet = FALSE, 
smooth=FALSE, auc=TRUE, ci=FALSE, plot=FALSE, smooth.method="binormal",
smooth.n=512, ci.method=NULL, density=NULL, weights=NULL, ...)
roc_(data, response, predictor, ret = c("roc", "coords", "all_coords"), ...,
weights = NULL)
}

\arguments{
  \item{response}{a factor, numeric or character vector of
    responses (true class), typically encoded with 0 (controls) and 1 (cases).
    Only two classes can be used in a ROC curve. If the vector
    contains more than two unique values, or if their order could be
    ambiguous, use \code{levels} to specify which values must be used as
    control and case value.
    If the first argument was a \code{\link{data.frame}}, \code{response}
    should be the name of the column in \code{data} containing the
    response, quoted for \code{roc_}, and optionally quoted for 
    \code{roc.data.frame} (non-standard evaluation or NSE).
  }
  \item{predictor}{a \code{\link{numeric}} or \code{\link{ordered}} vector
  of the same length than \code{response}, containing the predicted
  value of each observation.
    If the first argument was a \code{\link{data.frame}}, \code{predictor}
    should be the name of the column in \code{data} containing the
    predictor, quoted for \code{roc_}, and optionally quoted for 
    \code{roc.data.frame} (non-standard evaluation or NSE).
  }
  \item{controls, cases}{instead of \code{response}, \code{predictor},
    the data can be supplied as two \code{\link{numeric}} or
    \code{\link{ordered}} vectors containing the predictor
    values for control and case observations.
  }
  \item{density.controls, density.cases}{a smoothed ROC curve can be
    built directly from two densities on identical \code{x} points.
    Negative values are set to 0, as
    \code{\link{density}} does. Superseded by \code{\link{density_roc}}
    (see \link{all_in_one_calls}).
  }
  \item{formula, data}{a formula of the type \code{response~predictor}. If multiple predictors 
    are passed, a named list of \code{roc} objects will be returned. Additional arguments
    \code{data}, \code{subset} and \code{na.action} are supported, see
    \code{\link{model.frame}} for more details.
  }
  \item{subset, na.action}{arguments for \code{\link{model.frame}}
    with \code{formula} and \code{data}. \code{na.action} defaults to
    \code{\link{na.pass}}, so that \code{NA} values are handled by
    \code{na.rm}; values other than \code{na.pass} and \code{na.fail}
    give a warning, as they break the pairing detection of
    \code{\link{roc.test}} and \code{\link{are.paired}}.
  }
  \item{levels}{the value of the response for controls and cases
    respectively. By default, the first two values of
    \code{levels(as.factor(response))} are taken, and the remaining levels are ignored.
    It usually captures two-class factor data correctly, but will
    frequently fail for other data types (response factor with more than 2 levels,
    or for example if your response is coded \dQuote{controls} and \dQuote{cases},
    the levels will be inverted) and must then be specified here.
    If your data is coded as \code{0} and \code{1} with \code{0}
    being the controls, you can safely omit this argument.
  }
  \item{percent}{if the sensitivities, specificities and AUC must be
    given in percent (\code{TRUE}) or in fraction (\code{FALSE}, default).
  }
  \item{na.rm}{if \code{TRUE}, the \code{NA} values will be removed.}
  \item{direction}{how are positive observations defined?
    \dQuote{<}: observations are positive when they
    are greater than or equal (\code{>=}) to the threshold.
    \dQuote{>}: observations are positive when they are smaller than or equal 
    (\code{<=}) to the threshold.
    \dQuote{auto} (default): automatically detect in which group the
    median is higher and take the direction accordingly. See details.
    You should set this explicitly to \dQuote{>} or \dQuote{<} whenever
    you are resampling or randomizing the data, otherwise the 
    curves will be biased towards higher AUC values.
  }
  \item{algorithm}{DEPRECATED. A value other than \code{2} will produce a 
    warning. The argument will be removed in a future version.
  }
  \item{ret}{for \code{roc.data.frame} only, whether to return the
	threshold sensitivity and specificity at all thresholds (\dQuote{coords}),
	all the coordinates at all thresholds (\dQuote{all_coords}) or the
	\code{roc} object (\dQuote{roc}). Superseded by
	\code{\link{coords}} on the curve returned by \code{roc} (see
	\link{all_in_one_calls}). As it has the same name, the \code{ret}
	argument of \code{\link{ci.coords}} cannot be passed through
	\code{roc.data.frame} and \code{roc_}: call
	\code{\link[=confint.roc]{confint}(roc1, "coords", ret=\dots)} on the curve returned by
	\code{roc} instead.}
  \item{quiet}{set to \code{TRUE} to turn off \code{\link{message}}s
	 when \code{direction} and \code{levels} are auto-detected.
  }
  \item{smooth}{if TRUE, the ROC curve is passed to \code{\link{smooth}}
    to be smoothed. Superseded by \code{smooth(roc(\dots))} (see
    \link{all_in_one_calls}).
  }
  \item{auc}{compute the area under the curve (AUC)? If \code{TRUE}
    (default), additional arguments can be passed to \code{\link{auc}}.
    Superseded: leave the default, and call \code{\link{auc}} on the
    curve for a partial AUC (see \link{all_in_one_calls}).
  }
  \item{ci}{compute the confidence interval (CI)? If set to \code{TRUE}, 
    additional arguments can be passed to \code{\link{ci}}. Superseded by
    calling \code{\link[=confint.roc]{confint}} on the curve or on its \code{auc} (see
    \link{all_in_one_calls}).
  }
  \item{plot}{plot the ROC curve? If \code{TRUE}, additional
    arguments can be passed to \code{\link{plot.roc}}. Superseded by
    calling \code{\link[=plot.roc]{plot}} on the curve (see
    \link{all_in_one_calls}).
  }
  \item{smooth.method, smooth.n, ci.method}{with the shortcuts only.
	Superseded by \code{\link[=smooth.roc]{smooth}(roc1, method=\dots, n=\dots)} and
	\code{\link[=confint.roc]{confint}(roc1, method=\dots)} on the curve returned by
	\code{roc} (see \link{all_in_one_calls}). In \code{roc.formula} and \code{roc.default}, the
	\code{method} and \code{n} arguments to
	\code{\link[=smooth.roc]{smooth}} (if \code{smooth=TRUE}) and the
	\code{method} argument to \code{\link{ci.auc}}, \code{\link{ci.se}}
	and \code{\link{ci.sp}} (if \code{ci=TRUE}) must be passed as
	\code{smooth.method}, \code{smooth.n} and \code{ci.method} to avoid confusions.
  }
  \item{density}{\code{density} argument passed to
    \code{\link[=smooth.roc]{smooth}}. Superseded by
    \code{smooth(roc1, density=\dots)} (see \link{all_in_one_calls}).}
  \item{weights}{non-negative weights of the observations. A numeric
    vector of the same length as \code{response}. With a
    \code{formula}, \code{weights} is evaluated in \code{data} as in
    \code{\link{model.frame}}. If the first argument was a
    \code{\link{data.frame}}, \code{weights} should be the name of the
    column in \code{data} containing the weights, quoted or not as
    \code{response}.
    Observations with a weight of 0 are removed from the data, and those
    with a missing weight are handled by \code{na.rm}. Not available
    with \code{controls} and \code{cases}. See the \dQuote{Observation
    weights} section.}
  \item{\dots}{further arguments passed to or from other methods. With
    the superseded \code{smooth}, \code{auc}, \code{ci} and \code{plot}
    shortcuts (see \link{all_in_one_calls}), arguments for:
    \itemize{
      \item \code{\link{auc}}: \code{partial.auc}, \code{partial.auc.focus}, \code{partial.auc.correct}.
      \item \code{\link{ci}}: \code{of}, \code{conf.level}, \code{boot.n}, \code{boot.stratified}, \code{progress}
      \item \code{\link{ci.auc}}: \code{reuse.auc}
      \item \code{\link{ci.auc}}, \code{\link{ci.se}} and \code{\link{ci.sp}}: \code{method}
        as \code{ci.method}
      \item \code{\link{ci.thresholds}}: \code{thresholds}
      \item \code{\link{ci.se}}: \code{specificities}
      \item \code{\link{ci.sp}}: \code{sensitivities}
      \item \code{\link{plot.roc}}: \code{add}, \code{col} and most
        other arguments to the \code{\link{plot.roc}} function. See
	\code{\link{plot.roc}} directly for more details.
      \item \code{\link{smooth}}: \code{method} and \code{n} as
        \code{smooth.method} and \code{smooth.n} (\code{n} itself would
        be taken as \code{na.rm}), and all other
        arguments. See \code{\link{smooth}} for more details.
    }
  }
}
\details{
  This function's main job is to build a ROC object. See the
  \dQuote{Value} section to this page for more details. The curve is
  then passed to \code{\link[=smooth.roc]{smooth}}, \code{\link{auc}},
  \code{\link[=confint.roc]{confint}}, \code{\link{coords}} or
  \code{\link[=plot.roc]{plot}}.
  As a shortcut, before returning, \code{roc} will call (in this order) the
  \code{\link[=smooth.roc]{smooth}}, \code{\link{auc}}, \code{\link{ci}}
  and \code{\link{plot.roc}} functions if the \code{smooth}, \code{auc},
  \code{ci} and \code{plot} (respectively) arguments are set to TRUE. By
  default, only \code{auc} is called. These shortcuts are superseded by
  calling the functions on the curve (see \link{all_in_one_calls}).

  Data can be provided as \code{response, predictor}, where the
  predictor is the numeric (or ordered) level of the evaluated signal, and
  the response encodes the observation class (control or case). The
  \code{level} argument specifies which response level must be taken as
  controls (first value of \code{level}) or cases (second). It can
  safely be ignored when the response is encoded as \code{0} and
  \code{1}, but it will frequently fail otherwise. By default, the first
  two values of \code{levels(as.factor(response))} are taken, and the
  remaining levels are ignored. This means that if your response is
  coded \dQuote{control} and \dQuote{case}, the levels will be
  inverted.
	
  In some cases, it is more convenient to pass the data as
  \code{controls, cases}, but they cannot be combined with
  non-\code{NULL} \code{response, predictor} (an error is raised).
  It is also possible to pass density data with the superseded
  \code{density.controls, density.cases}, which results in a smoothed
  ROC curve, but they cannot be combined with
  \code{response, predictor} or \code{controls, cases} either.
  
  Thresholds are selected as the means between any two consecutive values 
  observed in the data. This choice is aimed to facilitate their interpretation,
  as any data point will be unambiguously positive or negative
  regardless of whether the comparison operator includes equality
  or not. As a corollary, thresholds do not correspond to actual values
  in the data.

  Ordered predictors are kept as ordered. Thresholds are the defined
  levels plus one infinite sentinel (\code{Inf} when \code{direction = "<"},
  \code{-Inf} when \code{direction = ">"}). An observation equal to the
  threshold is classified as positive: \code{predictor >= threshold} when
  \code{direction = "<"}, and \code{predictor <= threshold} when
  \code{direction = ">"}. Unused defined levels are retained. Levels of
  \code{cases} and \code{controls} must be identical (same labels, same order).

  With \code{direction="auto"}, the direction is chosen by comparing the
  median of the controls with the median of the cases (the medians of the
  level ranks for ordered predictors): \dQuote{<} if the median of the
  controls is lower than or equal to the median of the cases, and
  \dQuote{>} otherwise. The AUC is not guaranteed to be above 0.5: in
  particular, when both medians are equal (frequent with binary or
  ordered predictors with few levels), \dQuote{<} is chosen whatever the
  AUC. With \code{density.controls, density.cases}, the curve is built
  with \dQuote{<} and turned to \dQuote{>} if its AUC is below that of the
  diagonal (0.5 for a full AUC).
}

\section{Observation weights}{
  With \code{weights}, each observation counts as its weight in the
  sensitivities and specificities, and in everything derived from them
  (AUC, \code{\link{coords}}, plots). The confidence intervals, variances, covariances
  and tests are computed with the bootstrap (see \code{\link[=confint.roc]{confint}},
  \code{\link{var}}, \code{\link{cov}} and \code{\link{roc.test}}),
  where each observation is resampled together with its weight. This
  treats the weights as importance weights, known properties of
  independent observations. It is not appropriate for frequency
  weights (an observation with a weight of 3 is resampled as one
  observation, not three: replicate the rows instead), for weights
  estimated from the same data, or for complex survey designs.

  With \code{direction="auto"}, the weighted medians are compared.
  With weights that are not whole numbers, the ties of
  \code{\link{coords}} (\dQuote{best}, \dQuote{local maximas},
  \dQuote{convex hull}, the
  matching of an input value to a point of the curve and
  \code{interpolate="nearest"}) are decided in floating point.

  The DeLong, Obuchowski and Venkatraman methods, smoothing,
  \code{\link{power.roc.test}} and the precision-recall curve of
  \code{\link{coords}} are not available with observation weights.
}

\section{Shortcuts}{
  The \code{smooth}, \code{auc}, \code{ci} and \code{plot} arguments are
  shortcuts for calling these functions on the curve. With them, a single
  \code{\dots} is shared by \code{\link[=smooth.roc]{smooth}},
  \code{\link{auc}}, \code{\link{ci}} and \code{\link{plot.roc}}, and
  arguments are matched by R as for any function call. Care is needed:
  arguments must be spelled in full, as an abbreviation can match an
  argument of \code{roc} itself (\code{control} for \code{\link{optim}}
  is taken as \code{controls}) or of another function; and names used by
  several of these functions, such as \code{method}, \code{x} or \code{n},
  can collide or reach the wrong function. Calling the functions
  separately avoids all of this, as each argument then goes to the
  function it belongs to:

  \preformatted{
    roc1 <- roc(aSAH$outcome, aSAH$s100b)
    smoothed <- smooth(roc1, method = "density", adjust = 2)
    pauc <- auc(smoothed, partial.auc = c(1, 0.8))
    confint(pauc, boot.n = 100)
    plot(smoothed, main = "S100b")
  }

  The shortcuts are superseded by these calls: see \link{all_in_one_calls}.
}
\value{
  If the data contained any \code{NA} value and \code{na.rm=FALSE}, \code{NA} is
  returned. The superseded methods that build the curve from
  \code{response} and \code{predictor} (or a \code{formula}), such as those
  of \code{\link{auc}} and \code{\link{plot.roc}} (see
  \link{all_in_one_calls}), return \code{NA} (or \code{NaN}) too in that
  case. Otherwise, without smoothing (see below), a list of class
  \code{c("roc", "basic.roc")} with the following fields: 
  \item{auc}{a numeric of class \dQuote{auc} as defined in
    \code{\link{auc}}, absent with the superseded \code{auc=FALSE} (see
    \link{all_in_one_calls}). Get it with \code{\link{auc}}.
  }
  \item{ci}{if called with the superseded \code{ci=TRUE}, a numeric of class \dQuote{ci} as
    defined in \code{\link{ci}}, which is superseded by
    \code{\link[=confint.roc]{confint}}.
  }
  \item{response}{the response vector. Patients whose response is not
    \code{\link{\%in\%}} \code{levels} are discarded. If \code{NA} values
    were removed, a \code{na.action} attribute similar
    to \code{\link{na.omit}} stores the row numbers. 
  }
  \item{predictor}{the predictor vector as used to build the ROC
    curve (numeric, or ordered if an ordered predictor was supplied). Patients whose response is not \code{\link{\%in\%}} \code{levels} are discarded. If
    \code{NA} values were removed, a \code{na.action} attribute similar
    to \code{\link{na.omit}} stores the row numbers.
  }
  \item{original.predictor, original.response}{the response and predictor vectors as passed in argument.}
  \item{response.given}{\code{FALSE} for a curve built with
    \code{controls} and \code{cases}, whose \code{response} was made
    up; absent otherwise.}
  \item{levels}{the levels of the response as defined in argument.}
  \item{controls}{the predictor values for the control observations
    (numeric, or ordered with the same levels as \code{predictor}).}
  \item{cases}{the predictor values for the cases
    (numeric, or ordered with the same levels as \code{predictor}).}
  \item{percent}{if the sensitivities, specificities and AUC are
    reported in percent, as defined in argument.
  }
  \item{direction}{the direction of the comparison, as defined in argument.}
  \item{sensitivities}{the sensitivities defining the ROC curve.}
  \item{specificities}{the specificities defining the ROC curve.}
  \item{thresholds}{the thresholds at which the sensitivities and
    specificities were computed. See below for details.
  }
  \item{call}{how the function was called. See \code{\link{match.call}} for
    more details.
  }
  \item{weights, original.weights}{the observation weights, if any: of the
    observations of the curve (as \code{predictor}), and as passed (as
    \code{original.predictor}).}
  \item{fun.sesp}{DEPRECATED. The value will be removed in a future version.}

  With the superseded \code{density.controls} and \code{density.cases},
  or \code{smooth=TRUE} (see \link{all_in_one_calls}), a list of
  class \dQuote{smooth.roc} as returned
  by \code{\link{smooth}}, with or without additional elements
  \code{auc} and \code{ci} (according to the call).
}

\section{Pipelines}{
	The \code{roc} function can be used in pipelines, for instance with \pkg{dplyr} or \pkg{magrittr}.
	The \code{roc.data.frame} method supports both standard and non-standard evaluation (NSE):
	
    \preformatted{
library(dplyr)
# Standard evaluation:
aSAH \%>\%
    filter(gender == "Female") \%>\%
    roc("outcome", "s100b")
# Non-Standard Evaluation:
aSAH \%>\%
    filter(gender == "Female") \%>\%
    roc(outcome, s100b)
	}
	
	For tasks involving programming and variable column names, the \code{roc_} function provides
	standard evaluation:
	
    \preformatted{
# Standard evaluation:
aSAH \%>\%
    filter(gender == "Female") \%>\%
    roc_("outcome", "s100b")
    }
	
	By default it returns the \code{\link{roc}} object, which can then be piped to
	the \code{\link{coords}} function to extract coordinates that can be used
	in further pipelines.
	
    \preformatted{
# Returns thresholds, sensitivities and specificities:
aSAH  \%>\%
    roc(outcome, s100b) \%>\%
    coords() \%>\%
    filter(sensitivity > 0.6, 
           specificity > 0.6)

# Returns all existing coordinates, then select precision and recall:
aSAH  \%>\%
    roc(outcome, s100b) \%>\%
    coords(ret = "all") \%>\%
    select(precision, recall)
    }
}

\section{Errors}{
  If no control or case observation exist for the given levels of
  response, no ROC curve can be built and an error is triggered with
  message \dQuote{No control observation} or \dQuote{No case
    observation}.

  If the predictor is not a numeric or ordered, as defined by
  \code{\link{as.numeric}} or \code{\link{as.ordered}}, the message
  \dQuote{Predictor must be numeric or ordered} is returned.

  The message \dQuote{No valid data provided} is issued when the data
  wasn't properly passed. Remember you need both \code{response} and
  \code{predictor} of the same (not null) length, or both \code{controls}
  and \code{cases}. Combinations such as \code{predictor} and
  \code{cases} are not valid and will trigger this error.
  
  Infinite values of the predictor cannot always be thresholded by
  infinity and can cause ROC curves to not reach 0 or 100\% 
  specificity or sensitivity. Since version 1.13.0, pROC returns \code{NaN}
  with a warning message \dQuote{Infinite value(s) in predictor} if
  \code{predictor} contains any \link[=is.infinite]{infinite} values.
}

\references{
  Tom Fawcett (2006) ``An introduction to ROC analysis''. \emph{Pattern
    Recognition Letters} \bold{27}, 861--874. DOI:
  \doi{10.1016/j.patrec.2005.10.010}.

  Xavier Robin, Natacha Turck, Alexandre Hainard, \emph{et al.}
  (2011) ``pROC: an open-source package for R and S+ to analyze and
  compare ROC curves''. \emph{BMC Bioinformatics} \bold{12}, 77.
  DOI: \doi{10.1186/1471-2105-12-77}.
}

\seealso{
 \code{\link{auc}}, \code{\link[=confint.roc]{confint}}, \code{\link{plot.roc}}, \code{\link{print.roc}}, \code{\link{roc.test}},
 \code{\link{clustered_roc}}, \code{\link{density_roc}}, \code{\link{average_roc}}
}

\examples{
data(aSAH)

# With a response and a predictor
roc(aSAH$outcome, aSAH$s100b)

# With a formula
roc(outcome ~ s100b, data = aSAH)

# With a data.frame and unquoted column names, as in a dplyr pipeline
roc(aSAH, outcome, s100b)
\dontrun{
library(dplyr)
aSAH \%>\%
    filter(gender == "Female") \%>\%
    roc(outcome, s100b)
}

# With a subset (formula only)
roc(outcome ~ s100b, data = aSAH, subset = (gender == "Female"))

# With controls and cases
roc(controls = aSAH$s100b[aSAH$outcome == "Good"],
    cases = aSAH$s100b[aSAH$outcome == "Poor"])


## Levels and direction ##

# By default, levels are the two values of the response, in order,
# and the direction is detected from the medians:
roc(aSAH$outcome, aSAH$s100b)
# which is equivalent to specifying both:
roc(aSAH$outcome, aSAH$s100b, levels = c("Good", "Poor"), direction = "<")

# Inverting the levels gives the same curve, because of direction = "auto"
roc(aSAH$outcome, aSAH$s100b, levels = c("Poor", "Good"))
# Forcing the direction gives an AUC < 0.5
roc(aSAH$outcome, aSAH$s100b, levels = c("Poor", "Good"), direction = "<")

# Turn off the messages if sure about levels and direction
roc(aSAH$outcome, aSAH$s100b, quiet = TRUE)


## Observation weights ##

# Give women and men the same total weight
aSAH$w <- ifelse(aSAH$gender == "Female", 1 / sum(aSAH$gender == "Female"),
                 1 / sum(aSAH$gender == "Male"))
# As a vector
roc(aSAH$outcome, aSAH$s100b, weights = aSAH$w)
# As a column of the data, with a formula or a data.frame
rocobj <- roc(outcome ~ s100b, data = aSAH, weights = w)
roc(aSAH, outcome, s100b, weights = w)
# Coordinates are weighted too
coords(rocobj, "best", ret = c("threshold", "specificity", "sensitivity"))
# Confidence intervals and tests use the bootstrap
\dontrun{
confint(rocobj)
}


## Other options ##

# Sensitivity and specificity in percent
roc(aSAH$outcome, aSAH$s100b, percent = TRUE)
}

\keyword{univar}
\keyword{nonparametric}
\keyword{utilities}
\keyword{roc}
