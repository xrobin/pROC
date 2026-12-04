\encoding{UTF-8}
\name{ci.se}
\alias{ci.se}
\alias{ci.se.default}
\alias{ci.se.formula}
\alias{ci.se.roc}
\alias{ci.se.smooth.roc}

\title{
  Compute the confidence interval of sensitivities at given specificities
}

\description{
  This function computes the confidence interval (CI) of the sensitivity
  at the given specificity points.

  Superseded by \code{\link[=confint.roc]{confint}(x, "se")} (see
  \link{ci_to_confint}).
}

\usage{
# ci.se(...)
\S3method{ci.se}{roc}(roc, specificities = seq(0, 100, 10) / ifelse(roc$percent,
1, 100), conf.level=0.95, boot.n=2000, boot.stratified=TRUE,
progress = getOption("pROCProgress", interactive()), parallel=FALSE, cl = NULL,
sides = c("two.sided", "lower", "upper"), ...) 
\S3method{ci.se}{smooth.roc}(smooth.roc, specificities = seq(0, 100, 10) /
ifelse(smooth.roc$percent, 1, 100), conf.level=0.95, boot.n=2000,
boot.stratified=TRUE, progress = getOption("pROCProgress", interactive()),
parallel=FALSE, cl = NULL,
sides = c("two.sided", "lower", "upper"), ...)
\S3method{ci.se}{formula}(formula, data, ..., subset, na.action)
\S3method{ci.se}{default}(response, predictor, ...)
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
  \item{specificities}{on which specificities to evaluate the CI.
  }
  \item{conf.level}{the width of the confidence interval as [0,1], never
  in percent. Default: 0.95, resulting in a 95\% CI.
  }
  \item{sides}{the sides of the confidence interval: \dQuote{two.sided}
    (default), \dQuote{lower} for a lower confidence bound only, or
    \dQuote{upper} for an upper confidence bound only. See the details
    of \code{\link{ci.auc}}.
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
  \item{parallel}{DEPRECATED. A value other than \code{FALSE} will produce a warning.
    The argument will be removed in a future version.}
  \item{\dots}{further arguments passed to or from other methods,
    especially arguments for \code{\link{roc}} and \code{ci.se.roc}
    when calling \code{ci.se.default} or \code{ci.se.formula}.
  }
}

\details{
  \code{ci.se.formula} and \code{ci.se.default} are convenience methods
  that build the ROC curve (with the \code{\link{roc}} function) before
  calling \code{ci.se.roc}. You can pass them arguments for both
  \code{\link{roc}} and \code{ci.se.roc}. Simply use \code{ci.se}
  that will dispatch to the correct method.
  
  The \code{ci.se.roc} function creates \code{boot.n} bootstrap replicate of the ROC
  curve, and evaluates the sensitivity at specificities
  given by the \code{specificities} argument. Then it computes the
  confidence interval as the percentiles given by \code{conf.level}.

  For more details about the bootstrap, see the Bootstrap section in
  \link[=pROC-package]{this package's documentation}.

  For \link[=smooth.roc]{smoothed ROC curves}, smoothing is performed again at each
  bootstrap replicate with the parameters originally provided.
  If a density smoothing was performed with user-provided
  \code{density.cases} or \code{density.controls} the bootstrap cannot
  be performed and an error is issued.
}

\section{Warnings}{
  If \code{boot.stratified=FALSE} and the sample has a large imbalance between
  cases and controls, it could happen that one or more of the replicates
  contains no case or control observation, or that there are not enough
  points for smoothing, producing a \code{NA} area.
  The warning \dQuote{NA value(s) produced during bootstrap were ignored.}
  will be issued and the observation will be ignored. If you have a large
  imbalance in your sample, it could be safer to keep
  \code{boot.stratified=TRUE}.
}

\section{Errors}{
  If the ROC curve was smoothed with numeric \code{density.controls}
  and \code{density.cases}, an error is issued.
}

\value{
  A matrix of class \dQuote{ci.se}, \dQuote{ci} and \dQuote{matrix} (in this order)
  containing the given sensitivities. Row (names) are the
  specificities, the first column the lower bound, the 2nd column the
  median and the 3rd column the upper bound.

  Additionally, the list has the following attributes: 
  \item{conf.level}{the width of the CI, in fraction.}
  \item{sides}{the sides of the CI.}
  \item{boot.n}{the number of bootstrap replicates.}
  \item{boot.stratified}{whether or not the bootstrapping was stratified.}
  \item{specificities}{the specificities as given in argument.}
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
  
  Xavier Robin, Natacha Turck, Alexandre Hainard, \emph{et al.}
  (2011) ``pROC: an open-source package for R and S+ to analyze and
  compare ROC curves''. \emph{BMC Bioinformatics}, \bold{12}, 77.
  DOI: \doi{10.1186/1471-2105-12-77}.
}

\seealso{
  \code{\link{roc}},
  \code{\link{ci}},
  \code{\link{ci.sp}},
  \code{\link{plot.ci}}
}

\examples{
data(aSAH)
roc1 <- roc(aSAH$outcome, aSAH$s100b)

# Sensitivity at the default specificities
\dontrun{
ci1 <- ci.se(roc1)}\dontshow{
ci1 <- ci.se(roc1, boot.n = 10)}
ci1

# Plot the CI on the curve
plot(roc1)
plot(ci1)

# Specific specificities, and another confidence level
\dontrun{
ci.se(roc1, c(.95, .9, .85), conf.level = 0.9)}\dontshow{
ci.se(roc1, c(.95, .9, .85), conf.level = 0.9, boot.n = 10)}

# Smoothed curves are bootstrapped as well
\dontrun{
ci.se(smooth(roc1, method = "density"))}\dontshow{
ci.se(smooth(roc1, method = "density"), boot.n = 10)}
}

\keyword{univar}
\keyword{nonparametric}
\keyword{utilities}
\keyword{roc}
