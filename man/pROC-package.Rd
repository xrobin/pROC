\encoding{UTF-8}
\name{pROC-package}
\alias{pROC-package}
\alias{pROC}
\docType{package}
\title{pROC}

\description{
  Tools for visualizing, smoothing and comparing receiver operating
  characteristic (ROC curves). (Partial) area under the curve (AUC) can
  be compared with statistical tests based on U-statistics or
  bootstrap. Confidence intervals can be computed for (p)AUC or ROC
  curves. Sample size / power computation for one or two ROC curves are available.
}

\details{
  The basic unit of the pROC package is the \code{\link{roc}} function. It
  builds a ROC curve, which is then passed to the other functions:
  \code{\link[=smooth.roc]{smooth}} to smooth it, \code{\link{auc}} to
  compute the (partial) area under the curve, \code{\link[=confint.roc]{confint}} for a
  confidence interval (CI), \code{\link{coords}} for the coordinates of
  the curve and \code{\link[=plot.roc]{plot}} to plot it:

  \preformatted{
  roc1 <- roc(aSAH$outcome, aSAH$s100b)
  auc(roc1, partial.auc = c(1, 0.8))
  confint(roc1)
  plot(smooth(roc1))
  }

  Each argument then goes to the function it belongs to, and each
  function documents its own arguments.

  Two paired (that is \code{\link{roc}} objects with the same
  \code{response}) or unpaired (with different \code{response}) ROC
  curves can be compared with the \code{\link{roc.test}} function,
  which also tests a single curve against the absence of discrimination.
}

\section{Superseded and deprecated features}{
  These help pages describe what is superseded or deprecated, how to
  replace it, and what will change in future versions:
  \itemize{
    \item \link{all_in_one_calls}: the all-in-one calls, such as
      \code{roc(smooth = TRUE, ci = TRUE, plot = TRUE)}, and the partial
      AUC arguments outside \code{\link{auc}};
    \item \link{ci_to_confint}: \code{\link{ci}} and the specific
      \code{ci} functions, superseded by \code{\link[=confint.roc]{confint}};
    \item \link{coords_transpose}: the \code{transpose}, \code{as.list},
      \code{as.matrix} and \code{drop} arguments of \code{\link{coords}}.
  }
}

\section{Citation}{
  If you use pROC in published research, please cite the following paper:

  Xavier Robin, Natacha Turck, Alexandre Hainard, Natalia Tiberti,
  Frédérique Lisacek, Jean-Charles Sanchez and Markus Müller (2011)
  ``pROC: an open-source package for R and S+ to analyze and compare ROC
  curves''. \emph{BMC Bioinformatics} \bold{12}, 77. DOI: 
  \doi{10.1186/1471-2105-12-77}.

  Type \code{citation("pROC")} for a BibTeX entry.
}

\section{Abbreviations}{
  The following abbreviations are employed extensively in this package:
  \itemize{
    \item ROC: receiver operating characteristic
    \item AUC: area under the ROC curve
    \item pAUC: partial area under the ROC curve
    \item CI: confidence interval
    \item SP: specificity
    \item SE: sensitivity
  }
}

\section{Functions}{
  \tabular{ll}{
    \code{\link{roc}} \tab Build a ROC curve\cr
    \code{\link{are.paired}} \tab Determine if two ROC curves are paired \cr
    \code{\link{auc}} \tab Compute the area under the ROC curve \cr
    \code{\link{average_roc}} \tab Average ROC curves \cr
    \code{\link{aupr}} \tab Compute the area under the precision-recall curve \cr
    \code{\link{auprg}} \tab Compute the area under the precision-recall-gain curve \cr
    \code{\link{ci}} \tab Superseded by \code{confint} \cr
    \code{\link{ci.auc}} \tab Superseded by \code{confint(x)} \cr
    \code{\link{ci.aupr}} \tab Superseded by \code{confint(aupr)} \cr
    \code{\link{ci.coords}} \tab Superseded by \code{confint(x, "coords")} \cr
    \code{\link{ci.se}} \tab Superseded by \code{confint(x, "se")} \cr
    \code{\link{ci.sp}} \tab Superseded by \code{confint(x, "sp")} \cr
    \code{\link{ci.thresholds}} \tab Superseded by \code{confint(x, "thresholds")} \cr
    \code{\link{clustered_roc}} \tab Build a ROC curve from several observations per patient \cr
    \code{\link[=confint.roc]{confint}} \tab Confidence intervals of the AUC, sensitivity, specificity, thresholds or coordinates \cr
    \code{\link{coords}} \tab Coordinates of the ROC curve \cr
    \code{\link[=cov.roc]{cov}} \tab Covariance between AUCs\cr
    \code{\link{delong_placements}} \tab DeLong's placements of the observations \cr
    \code{\link{density_roc}} \tab Build a ROC curve from densities \cr
    \code{\link{ggroc}} \tab Plot a ROC curve with \pkg{ggplot2}\cr
    \code{\link{has.partial.auc}} \tab Determine if an AUC is partial\cr
    \code{\link{lines.roc}} \tab Add a ROC line to a ROC plot \cr
    \code{\link{multiclass.roc}} \tab Build a multi-class ROC / AUC \cr
    \code{\link{plot.aupr}} \tab Plot a precision-recall or precision-recall-gain curve \cr
    \code{\link{plot.ci}} \tab Superseded by \code{polygon} and \code{arrows} on \code{confint} \cr
    \code{\link[=plot.roc]{plot}} \tab Plot a ROC curve \cr
    \code{\link{power.roc.test}} \tab Sample size and power computation \cr
    \code{\link[=print.roc]{print}} \tab Print a ROC curve object \cr
    \code{\link{roc.test}} \tab Test one or more ROC curves \cr
    \code{\link{roc_convex_hull}} \tab ROC convex hull of one or several curves \cr
    \code{\link[=smooth.roc]{smooth}} \tab Smooth a ROC curve \cr
    \code{\link[=var.roc]{var}} \tab Variance of the AUC
  }
}

\section{Dataset}{
  This package comes with a dataset of 113 patients with aneurysmal
  subarachnoid hemorrhage: \code{\link{aSAH}}.
}

\section{Installing and using}{
  To install this package, make sure you are connected to the internet and issue the following command in the R prompt:
  
  \preformatted{
    install.packages("pROC")
  }
  
  To load the package in R:
 
  \preformatted{
    library(pROC)
  }
}

\section{Pipelines}{
	Since version 1.15.0, \pkg{pROC} can be used in \pkg{dplyr} or \pkg{magrittr} pipelines.
	
	\preformatted{
aSAH \%>\% 
    filter(gender == "Female") \%>\%
    roc(outcome, s100b) \%>\%
    coords() \%>\%
    filter(sensitivity > 0.6, 
           specificity > 0.6)
	}
	More details and use cases are available in the \code{\link{roc}} help page.
}

\section{Bootstrap}{
  All the bootstrap operations for \link[=roc.test]{significance testing}, \link[=confint.roc]{confidence interval}, \link[=var]{variance} and \link[=cov]{covariance} computation are performed with non-parametric stratified or non-stratified resampling (according to the \code{boot.stratified} argument), as described in Carpenter and Bithell (2000) section 2.1. Confidence intervals are computed with the percentile method (their section 3.3), from the quantiles of the replicates as \code{\link{quantile}} computes them by default.

  Stratification of bootstrap can be controlled
  with \code{boot.stratified}. In stratified bootstrap (the default), each replicate
  contains the same number of cases and controls as the original
  sample. This is the two-sample bootstrap described by Efron and Tibshirani
  (1993, section 8.3) and Davison and Hinkley (1997, section 3.2): cases and
  controls are treated as two independent samples, and each is resampled
  separately with its original size. The empirical distribution of each group
  estimates its own population, so resampling within each group reproduces
  the sampling process.
  This reflects studies where the numbers of cases and controls are fixed by
  design, such as case-control studies, and is consistent with the DeLong
  method, whose variance is also conditional on the group sizes.
  If subjects were enrolled without regard to their outcome (cohort design),
  non-stratified resampling from the entire dataset may better reflect the
  study design (Pepe \emph{et al.}, 2009, section 3).
  
  Stratification is especially useful if one group has only
  few observations (because the sample is small or the groups are
  unbalanced), as non-stratified replicates may then contain few or no
  cases or controls.

  With several observations per patient, the patients must be resampled
  instead of the observations: see \code{\link{clustered_roc}}.

  The number of bootstrap replicates is controlled by \code{boot.n}. Higher numbers give more reproducible significance tests and confidence intervals,
  but take more time to compute. The default of 2000 is sufficient to explore the data. We recommend at least 10000 replicates for the results you report,
  especially if a p-value is close to the significance level. See \code{vignette("FAQ", package = "pROC")} for the precision to expect.

	\subsection{Speed}{
	  Bootstrap is the slow way to quantify uncertainty, because it recomputes
	  the ROC curve for every replicate. Where DeLong applies \pkg{pROC} uses it
	  by default, with the O(N log N) algorithm of Sun and Xu (2014), and the
	  difference is large: on 500,000 observations
	  \code{\link[=confint.roc]{confint}} of the AUC takes about 0.07 s with DeLong against 27 s
	  bootstrapping only 100 replicates.

	  DeLong does not always apply. It covers the AUC of an empirical curve, so a
	  smoothed curve (except where the \dQuote{ml} method of binormal and
	  proper smoothing applies), a partial AUC, or an interval of sensitivities,
	  specificities, thresholds or coordinates is bootstrapped by default (see
	  the \code{method} argument of \code{\link[=confint.roc]{confint}} for the
	  alternatives). That is usually why a computation is slow.

	  Within bootstrap, three things help. Prefer the specialised intervals of
	  \code{\link[=confint.roc]{confint}}: \dQuote{thresholds} is the fastest and
	  \dQuote{coords} the slowest, so use \dQuote{coords} only for intervals that
	  \dQuote{thresholds}, \dQuote{se} and \dQuote{sp} cannot give you. Lower \code{boot.n}, at the cost of precision. Or spread
	  the replicates over several processes, as below.
	}

	\subsection{Progress bars}{
	  Bootstrap operations display a text progress bar in interactive sessions,
	  so that a long computation does not look like a hung one. Control it with
	  the \code{progress} argument of \code{\link[=confint.roc]{confint}} and the other bootstrap
	  functions, or set the default for the session with
	  \code{options(pROCProgress = FALSE)}. The bar costs essentially nothing:
	  it is redrawn about a hundred times over the whole bootstrap, not once per
	  replicate. When the bootstrap runs in parallel (see \code{cl} below), no
	  bar is drawn: a single message such as \dQuote{Bootstrapping 2000
	  replicates on 2 workers...} is printed instead.
	}

	\subsection{Parallel processing}{
	    Bootstrap operations can run on several processes with the \code{cl}
	    argument. \pkg{pROC} never takes a core on its own: pass a cluster, or
	    ask for a number of workers explicitly.

        \preformatted{
library(parallel)
cl <- makeCluster(2)            # or type = "FORK", "MPI", "MIRAI"...
confint(roc1, method = "bootstrap", cl = cl)
stopCluster(cl)

confint(roc1, method = "bootstrap", cl = 2)    # pROC creates and stops it

setDefaultCluster(makeCluster(2))
confint(roc1, method = "bootstrap", cl = TRUE) # use the registered cluster
        }

	    Each replicate draws from its own L'Ecuyer-CMRG random number stream,
	    chosen by the replicate's index rather than by the worker that happens
	    to run it. A seeded parallel bootstrap therefore gives the same answer
	    whatever the number of workers, which is not the case for a bootstrap
	    whose streams are assigned per worker. It does differ from a sequential
	    run with the same seed: sequential results are unchanged from earlier
	    versions of \pkg{pROC}.

	    How much this helps depends on how much work a replicate does and how
	    much data has to reach the workers; a bootstrap of a few seconds or
	    more generally gains, a very short one may not.

	    The older \code{parallel} argument is a different thing and remains
	    deprecated: any value other than \code{FALSE} produces a warning, and
	    the argument will be removed in a future version.
  	}
}



\author{
Xavier Robin, Natacha Turck, Jean-Charles Sanchez and Markus Müller

Maintainer: Xavier Robin <pROC-cran@xavamail.net>
}

\references{
  James Carpenter and John Bithell (2000) ``Bootstrap confidence intervals:
  when, which, what? A practical guide for medical statisticians''.
  \emph{Statistics in Medicine} \bold{19}, 1141--1164.
  DOI: \doi{10.1002/(SICI)1097-0258(20000515)19:9<1141::AID-SIM479>3.0.CO;2-F}.

  Anthony C. Davison and David V. Hinkley (1997) \emph{Bootstrap Methods and
  their Application}. Cambridge University Press, Cambridge.
  DOI: \doi{10.1017/CBO9780511802843}.

  Elizabeth R. DeLong, David M. DeLong and Daniel L. Clarke-Pearson (1988)
  ``Comparing the areas under two or more correlated receiver operating
  characteristic curves: a nonparametric approach''. \emph{Biometrics}
  \bold{44}, 837--845. DOI: \doi{10.2307/2531595}.

  Bradley Efron and Robert J. Tibshirani (1993) \emph{An Introduction to
  the Bootstrap}. Chapman & Hall, New York.

  Tom Fawcett (2006) ``An introduction to ROC analysis''. \emph{Pattern
    Recognition Letters} \bold{27}, 861--874. DOI:
  \doi{10.1016/j.patrec.2005.10.010}.

  Margaret Pepe, Gary Longton and Holly Janes (2009) ``Estimation and
  Comparison of Receiver Operating Characteristic Curves''. \emph{The
  Stata Journal} \bold{9}, 1--16. DOI: \doi{10.1177/1536867X0900900101}.

  Xavier Robin, Natacha Turck, Alexandre Hainard, \emph{et al.}
  (2011) ``pROC: an open-source package for R and S+ to analyze and
  compare ROC curves''. \emph{BMC Bioinformatics} \bold{12}, 77.
  DOI: \doi{10.1186/1471-2105-12-77}.

  Xu Sun and Weichao Xu (2014) ``Fast Implementation of DeLong's Algorithm
  for Comparing the Areas Under Correlated Receiver Operating
  Characteristic Curves''. \emph{IEEE Signal Processing Letters}
  \bold{21}, 1389--1393. DOI: \doi{10.1109/LSP.2014.2337313}.
}

\seealso{
CRAN packages \pkg{ROCR}, \pkg{verification} or Bioconductor's \pkg{roc}
for ROC curves.

CRAN packages \pkg{MASS} and \pkg{logcondens} employed in this package.

See \code{vignette("FAQ", package = "pROC")} for frequently asked questions
and \code{vignette("ggroc", package = "pROC")} for ggplot2 plots.
}
\examples{
data(aSAH)

# Build a ROC curve
roc1 <- roc(aSAH$outcome, aSAH$s100b)
roc1
roc2 <- roc(aSAH$outcome, aSAH$wfns)

# Area under the curve
pauc1 <- auc(roc1, partial.auc = c(1, .9))
pauc1

# Extract coordinates
coords(roc1, "best")
coords(pauc1, "best")

# Smooth
smooth(roc1)

# Confidence interval and variance of the AUC
confint(roc1)
var(roc1)

# Compare two curves
cov(roc1, roc2)
roc.test(roc1, roc2)

# Base graphics plot
plot(roc1, panel.first = {
       max_polygon(pauc1)
       polygon(pauc1)
     },
     panel.last = {
      points(pauc1)
      text(confint(roc1))
    })

# ggplot2
if (requireNamespace("ggplot2", quietly = TRUE)) {
  ggroc(roc1) +
    geom_polygon_max_auc(pauc1) +
    geom_polygon_auc(pauc1) +
    geom_roc_threshold(pauc1, thresholds = "best") +
    geom_text_confint(confint(roc1))
}

# Power and sample size
power.roc.test(roc1)
power.roc.test(roc1, roc2)
}

\keyword{package}
\keyword{univar}
\keyword{nonparametric}
\keyword{utilities}
\keyword{print}
\keyword{htest}
\keyword{aplot}
\keyword{hplot}
\keyword{roc}
