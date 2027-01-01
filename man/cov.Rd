\encoding{UTF-8}
\name{cov.roc}
\alias{cov}
\alias{cov.default}
\alias{cov.auc}
\alias{cov.aupr}
\alias{cov.auprg}
\alias{cov.smooth.roc}
\alias{cov.roc}
\alias{cov.list}

\title{
  Covariance of ROC curves
}
\description{
  This function computes the covariance between the AUC of two correlated (or paired) ROC
  curves, or the covariance matrix of the AUCs of a list of ROC curves.
  With \code{\link{aupr}} or \code{\link{auprg}} objects, it computes
  the covariance of the areas under the precision-recall or
  precision-recall-gain curves.
}
\usage{
cov(...)
\S3method{cov}{default}(...)
\S3method{cov}{auc}(roc1, roc2, ...)
\S3method{cov}{smooth.roc}(roc1, roc2, ...)
\S3method{cov}{roc}(roc1, roc2, method=c("delong", "bootstrap", "obuchowski", "ml",
"unbiased", "hanley.mcneil", "hanley.mcneil.exp"),
  reuse.auc=TRUE, boot.n=2000, boot.stratified=TRUE, boot.return=FALSE,
  progress = getOption("pROCProgress", interactive()), parallel=FALSE,
  paired = NULL, cl = NULL, paired.na.action = NULL, ...)
\S3method{cov}{aupr}(roc1, roc2, method="bootstrap", boot.n=2000,
  boot.stratified=TRUE, boot.return=FALSE,
  progress = getOption("pROCProgress", interactive()), paired = NULL,
  cl = NULL, paired.na.action = NULL, ...)
\S3method{cov}{auprg}(roc1, roc2, method="bootstrap", boot.n=2000,
  boot.stratified=TRUE, boot.return=FALSE,
  progress = getOption("pROCProgress", interactive()), paired = NULL,
  cl = NULL, paired.na.action = NULL, ...)
\S3method{cov}{list}(x, ...)
}

\arguments{
  \item{roc1, roc2}{the two ROC curves on which to compute the covariance. Either
	\dQuote{\link{roc}}, \dQuote{\link{auc}} or
	\dQuote{\link{smooth.roc}} objects (types can be mixed as long as
	the original ROC curve are paired). Or two \dQuote{\link{aupr}} or
	two \dQuote{\link{auprg}} objects, for the covariance between the
	areas under the precision-recall or precision-recall-gain curves,
	with \code{method="bootstrap"} only.
  }
  \item{x}{a list of two or more ROC curves, as
    \dQuote{\link{roc}}, \dQuote{\link{auc}} or
    \dQuote{\link{smooth.roc}} objects, or as \dQuote{\link{aupr}}
    objects only or \dQuote{\link{auprg}} objects only. Paired curves
    must share their response. \code{method="obuchowski"} is
    not available (only \code{"bootstrap"} is for \dQuote{aupr} and
    \dQuote{auprg} objects); \code{paired}, \code{paired.na.action}, \code{boot.n}, \code{boot.stratified}, \code{boot.return},
    \code{progress} and \code{cl} apply as for two curves. A list without
    any ROC curve or area is passed to
    \code{\link[stats:cor]{cov}} in the \pkg{stats} package.
  }
  \item{method}{the method to use, either \dQuote{delong},
    \dQuote{bootstrap}, \dQuote{obuchowski}, \dQuote{ml},
    \dQuote{unbiased}, \dQuote{hanley.mcneil} or
    \dQuote{hanley.mcneil.exp}. Unambiguous abbreviations are accepted.
    If omitted, the appropriate method is selected as explained in
    details.
  }
  \item{reuse.auc}{if \code{TRUE} (default) and the \dQuote{roc} objects
    contain an \dQuote{auc} field, re-use these specifications for the
    test. See details.
    Superseded: pass an \code{auc} object instead (see
    \link{all_in_one_calls}).
  }
  \item{boot.n}{for \code{method="bootstrap"} only: the number of
    bootstrap replicates or permutations. Default: \var{2000}.
  }
  \item{boot.stratified}{for \code{method="bootstrap"} only:
    should the bootstrap be stratified (same number 
    of cases/controls in each replicate than in the original sample) or
    not. Default: \var{TRUE}.
  }
  \item{boot.return}{
    if \var{TRUE} and \code{method="bootstrap"}, also return the
    bootstrapped values. See the \dQuote{Value} section for
    more details.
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
  \item{paired}{\code{NULL} (default) to detect pairing with
    \code{\link{are.paired}}, \code{TRUE} to require curves that can be
    paired, \code{FALSE} to treat the curves as unpaired, as in
    \code{\link{roc.test}}. The curves of a list are paired if they all
    are.
  }
  \item{paired.na.action}{for paired curves, the patients compared, as
    in \code{\link{roc.test}}: all the observations of partially paired
    curves with \code{\link{na.pass}}, those of the patients in
    every curve with \code{\link{na.omit}}. \code{NULL} (default) is
    \code{\link{na.omit}} for \code{method="unbiased"} and
    \code{\link{na.pass}} otherwise.
  }
  \item{\dots}{further arguments passed to or from other methods,
    especially arguments for \code{cov.roc} when calling \code{cov},
    \code{cov.auc} or \code{cov.smooth.roc}. Superseded: arguments
    for \code{\link{auc}} (if \code{reuse.auc=FALSE}, see
    \link{all_in_one_calls}). With a list of
    curves, the arguments listed for \code{x}.
  }
}

\details{
  This function computes the covariance between the AUC of two
  correlated (or paired, according to the detection of \code{\link{are.paired}}) ROC
  curves. It is typically called with the two \link{roc} objects of
  interest. Five methods are available: \dQuote{delong},
  \dQuote{bootstrap}, \dQuote{obuchowski}, \dQuote{ml} and
  \dQuote{unbiased} (see \dQuote{Computational
  details} section below). \dQuote{hanley.mcneil} and
  \dQuote{hanley.mcneil.exp} (see \code{\link[=var.roc]{var}}) have no
  covariance: they give 0 for unpaired curves and an error for paired
  curves.

  Paired curves with different missing values (partially paired)
  are compared on all their observations, as described in
  \code{\link{roc.test}}, except with \code{method="obuchowski"}, which
  uses the observations of the patients in both curves only
  (as with \code{paired.na.action = na.omit}), and \code{method="unbiased"},
  which does not support them: by default it compares the patients in
  both curves.

  The default is to use \dQuote{delong} method except with
  partial AUC, smoothed curves and curves with observation weights where
  \dQuote{bootstrap} is employed, and with the full or partial AUC of two
  curves smoothed with \code{method="binormal"} where \dQuote{ml} is employed.
  Using \dQuote{delong} or \dQuote{unbiased} for partial AUC and smoothed
  ROCs is not supported, and \dQuote{ml} only supports curves smoothed with
  \code{method="binormal"}. For a list of
  unpaired curves, \dQuote{ml} is available and selected as in
  \code{\link{roc.test}}. As in \code{\link{roc.test}}, no method is
  selected for curves smoothed with \code{method="proper"}.

  For \link[=smooth.roc]{smoothed ROC curves}, smoothing is performed again at each
  bootstrap replicate with the parameters originally provided.
  If a density smoothing was performed with numeric
  \code{density.cases} or \code{density.controls} the bootstrap cannot
  be performed and an error is issued.

  \code{cov.default} forces the usage of the
  \code{\link[stats:cor]{cov}} function in the \pkg{stats} package, so
  that other code relying on \code{cov} should continue to function
  normally.
}

\section{AUC specification}{
  For a partial AUC, pass an \code{auc} object from \code{\link{auc}}
  instead of a curve. With a curve, the \dQuote{auc} field of the curve is
  used, or the partial AUC arguments in \code{\dots}, depending on
  \code{reuse.auc}: this is superseded (see \link{all_in_one_calls}).
}


\section{Computation details}{
  With \code{method="bootstrap"}, the processing is done as follow:
  \enumerate{
    \item \code{boot.n} bootstrap replicates are drawn from the
    data. If \code{boot.stratified} is \var{TRUE}, each replicate contains
    exactly the same number of controls and cases than the original
    sample, otherwise if \var{FALSE} the numbers can vary.
    \item for each bootstrap replicate, the AUC of the two ROC curves
    are computed and stored.
    \item the covariance of the resampled AUCs of the two ROC curves is
    computed (with \code{\link[stats]{cov}}) and returned.
  }

  With \code{method="delong"}, the processing is done as described in
  Hanley and Hajian-Tilaki (1997) using the algorithm by Sun and Xu (2014). 

  With \code{method="unbiased"}, the covariance is the unbiased estimate
  of Tcheuko \emph{et al.} (2016), Corollary 6.1 (p. 91): DeLong's covariance
  minus the residual covariance of the case-control comparisons of the
  two curves divided by the product of the numbers of cases and controls
  (see \code{\link{var}}). Unlike the variance of one AUC (their Lemma
  10.1, p. 96), the resulting covariance matrix need not be positive
  semi-definite: the variance of a difference of AUCs can be negative.

  With \code{method="obuchowski"}, the processing is done as described
  in Obuchowski and McClish (1997), Table 1 and Equation 5, p. 1531. The
  formulas of Table 1 are used as published. The binormal parameters
  \eqn{A} and \eqn{B} are their maximum-likelihood estimates (pp. 1530--1531),
  those of pROC's binormal smoothing of the curve (see
  \code{\link[=smooth.roc]{smooth}}).
  This covariance is intended for sample size and power calculations (see
  \code{\link{power.roc.test}}), with the variance of \code{\link{var}}.

  With \code{method="ml"}, the bivariate binormal model of Metz
  \emph{et al.} (1998) is fitted to the two predictors together, as
  described in \code{\link{roc.test}}. The covariance of the two AUCs
  is computed by the delta method from the inverse of the expected
  information of this fit (Metz \emph{et al.}, 1998, p. 120; Jiang
  \emph{et al.}, 1996, Eq. 10, p. 747, for partial AUCs).
}

\section{Binormality assumption}{
  The \dQuote{obuchowski} method assumes that the ROC curves are binormal:
  some monotone transformation of each predictor makes it normal in both
  controls and cases. The predictors themselves need not be normal.
  \eqn{A} and \eqn{B} depend only on the ranks of the predictors, but the
  correlations \eqn{r_A}{rA} and \eqn{r_N}{rN} of Equation 5 are Pearson
  correlations of the predictor values, which a monotone transformation
  (such as quantile normalization) changes.

  \dQuote{delong}, \dQuote{unbiased} and \dQuote{bootstrap} methods make no
  such assumption.
}

\value{
  The numeric value of the covariance.

  For a list of curves, the covariance matrix of their AUCs (DeLong
  \emph{et al.}, 1988, p. 840), with the variances on the diagonal.

  If \code{boot.return=TRUE} and \code{method="bootstrap"}, an attribute
  \code{resampled.values} is set with the resampled (bootstrapped)
  values. It contains a matrix with 2 rows representing the two ROC
  curves (one row per curve of a list), and one column per bootstrap
  replicate (replicates that produced \code{NA} values are removed).
}

\section{Errors}{
  If one of the ROC curves was smoothed with numeric \code{density.controls}
  and \code{density.cases}, an error is issued.

  If \code{method="delong"} or \code{"unbiased"} and the AUC specification
  specifies a partial AUC, or one of the ROC curves is smoothed, an error
  is issued, as with \code{method="unbiased"} for partially paired curves
  with \code{paired.na.action = na.pass}.
  The same applies to \code{method="obuchowski"} with a smoothed curve,
  with \code{partial.auc.focus="sensitivity"}, or between a full and a
  partial AUC.
}

\section{Warnings}{
  If \dQuote{auc} specifications are different in both roc objects, the
  warning \dQuote{Different AUC specifications in the ROC
    curves. Enforcing the inconsistency, but unexpected results may be
    produced.} is issued. Unexpected results may be produced.

  If one or both ROC curves are \dQuote{smooth.roc} objects with
  different smoothing specifications, the warning 
  \dQuote{Different smoothing parameters in the ROC curves. Enforcing
    the inconsistency, but unexpected results may be produced.} is issued.
  This warning is benign if you really want to compare two ROC curves
  smoothed differently. To smooth both curves the same way, call
  \code{\link[=smooth.roc]{smooth}} on each curve with the same arguments
  (for example \code{smooth(roc1)} and \code{smooth(roc2)}) rather than
  using \code{roc(\dots, smooth=TRUE)}, where the arguments meant for
  other functions (such as plot) also reach the smoothing.
  The arguments are compared as they were given (see \code{smoothing.args}
  in the Value section of \code{\link[=smooth.roc]{smooth}}): an explicit
  default value or an abbreviation (such as \code{kernel="e"} for
  \code{"epanechnikov"}) counts as a difference.

  If \code{method="delong"}, \code{"unbiased"} or \code{"obuchowski"} and the two
  ROC curves have a different \code{direction}, a warning is issued.
  However, the spurious computation is enforced.

  If \code{boot.stratified=FALSE} and the sample has a large imbalance between
  cases and controls, it could happen that one or more of the replicates
  contains no case or control observation, or that there are not enough
  points for smoothing, producing a \code{NA} area.
  The warning \dQuote{NA value(s) produced during bootstrap were ignored.}
  will be issued and the observation will be ignored. If you have a large
  imbalance in your sample, it could be safer to keep
  \code{boot.stratified=TRUE}.
  
  When both ROC curves have an \code{\link{auc}} of 1 (or 100\%), their covariance will always be null.
  This is true for both \dQuote{delong} and \dQuote{bootstrap} and methods. This result is misleading,
  as the covariance is of course not null.
  A \code{\link{warning}} will be displayed to inform of this condition, and of the misleading output.
}

\section{Messages}{
  The covariance can only be computed on paired data: it is \code{0} for
  unpaired ROC curves. If \code{paired} is not provided, a message tells
  whether the curves were detected as paired, as in
  \code{\link{roc.test}}. For a list of unpaired curves, the matrix only
  holds the variances.
}

\references{
  Elizabeth R. DeLong, David M. DeLong and Daniel L. Clarke-Pearson (1988)
  ``Comparing the areas under two or more correlated receiver operating
  characteristic curves: a nonparametric approach''. \emph{Biometrics}
  \bold{44}, 837--845. DOI: \doi{10.2307/2531595}.

  James A. Hanley and Karim O. Hajian-Tilaki (1997) ``Sampling
  variability of nonparametric estimates of the areas under receiver
  operating characteristic curves: An update''. \emph{Academic
  Radiology} \bold{4}, 49--58. DOI:
  \doi{10.1016/S1076-6332(97)80161-4}.

  Yulei Jiang, Charles E. Metz and Robert M. Nishikawa (1996) ``A receiver
  operating characteristic partial area index for highly sensitive
  diagnostic tests''. \emph{Radiology} \bold{201}, 745--750. DOI:
  \doi{10.1148/radiology.201.3.8939225}.

  Charles E. Metz, Benjamin A. Herman and Cheryl A. Roe (1998)
  ``Statistical comparison of two ROC-curve estimates obtained from
  partially-paired datasets''. \emph{Medical Decision Making}
  \bold{18}, 110--121. DOI: \doi{10.1177/0272989X9801800118}.

  Nancy A. Obuchowski and Donna K. McClish (1997) ``Sample size
  determination for diagnostic accuracy studies involving binormal ROC
  curve indices''. \emph{Statistics in Medicine} \bold{16}, 1529--1542.
  DOI:
  \doi{10.1002/(SICI)1097-0258(19970715)16:13<1529::AID-SIM565>3.0.CO;2-H}.

  Xiao H. Zhou and Constantine A. Gatsonis (1996) ``A simple method for
  comparing correlated ROC curves using incomplete data''.
  \emph{Statistics in Medicine} \bold{15}, 1687--1693. DOI:
  \doi{10.1002/(SICI)1097-0258(19960815)15:15<1687::AID-SIM324>3.0.CO;2-S}.

  Xu Sun and Weichao Xu (2014) ``Fast Implementation of DeLong's Algorithm
  for Comparing the Areas Under Correlated Receiver Operating
  Characteristic Curves''. \emph{IEEE Signal Processing Letters}
  \bold{21}, 1389--1393. DOI: \doi{10.1109/LSP.2014.2337313}.

  Lucas Tcheuko, Brandon Gallas and Frank Samuelson (2016) ``Using
  ANOVA/random-effects variance estimates to compute a two-sample
  U-statistic of order (1,1) estimate of variance''. \emph{Journal of
  Statistical Theory and Practice} \bold{10}, 87--99. DOI:
  \doi{10.1080/15598608.2015.1077759}.
}

\seealso{
  \code{\link{roc}}, \code{\link{var.roc}},
  \code{\link{cov.multiclass.roc}}
}

\examples{
data(aSAH)
roc1 <- roc(aSAH$outcome, aSAH$s100b)
roc2 <- roc(aSAH$outcome, aSAH$wfns)

# DeLong, the default
cov(roc1, roc2)

# Obuchowski
cov(roc1, roc2, method = "obuchowski")

# From an AUC, without smoothing
cov(auc(roc1), roc2)

# Covariance matrix of more than two paired curves
cov(list(s100b = roc1, wfns = roc2, ndka = roc(aSAH$outcome, aSAH$ndka)))

# Bootstrap
\dontrun{
cov(roc1, roc2, method = "bootstrap")}\dontshow{
cov(roc1, roc2, method = "bootstrap", boot.n = 10)}

# Binormal smoothed curves: ML method
cov(smooth(roc1), smooth(roc2))

# Other smoothed curves are bootstrapped, and smoothing is redone at each
# replicate
\dontrun{
cov(smooth(roc1, method = "density"), smooth(roc(aSAH$outcome, aSAH$ndka), method = "density"))}\dontshow{
cov(smooth(roc1, method = "density"), smooth(roc(aSAH$outcome, aSAH$ndka), method = "density"), boot.n = 10)}

# So is the partial AUC, given as auc objects
pauc1 <- auc(roc1, partial.auc = c(1, 0.8), partial.auc.focus = "se")
pauc2 <- auc(roc2, partial.auc = c(1, 0.8), partial.auc.focus = "se")
\dontrun{
cov(pauc1, pauc2)}\dontshow{
cov(pauc1, pauc2, boot.n = 10)}
}

\keyword{multivariate}
\keyword{nonparametric}
\keyword{utilities}
\keyword{roc}
