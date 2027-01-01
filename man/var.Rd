\encoding{UTF-8}
\name{var.roc}
\alias{var}
\alias{var.roc}
\alias{var.auc}
\alias{var.aupr}
\alias{var.auprg}
\alias{var.smooth.roc}
\alias{var.default}
\title{
 Variance of a ROC curve
}
\description{
 These functions compute the variance of the AUC of a ROC curve, or of
 the area under its precision-recall or precision-recall-gain curve.
}
\usage{
var(...)
\S3method{var}{default}(...)
\S3method{var}{auc}(auc, ...)
\S3method{var}{roc}(roc, method=c("delong", "bootstrap", "obuchowski", "ml",
"unbiased", "hanley.mcneil", "hanley.mcneil.exp"),
boot.n = 2000, boot.stratified = TRUE, reuse.auc=TRUE, 
progress = getOption("pROCProgress", interactive()), parallel=FALSE, cl = NULL, ...)
\S3method{var}{smooth.roc}(smooth.roc, ...)
\S3method{var}{aupr}(aupr, method = "bootstrap", boot.n = 2000, boot.stratified = TRUE,
progress = getOption("pROCProgress", interactive()), cl = NULL, ...)
\S3method{var}{auprg}(auprg, method = "bootstrap", boot.n = 2000, boot.stratified = TRUE,
progress = getOption("pROCProgress", interactive()), cl = NULL, ...)
}

\arguments{
  \item{roc, smooth.roc, auc}{a \dQuote{roc} object from the
	\code{\link{roc}} function, a \dQuote{smooth.roc} object from the
	\code{\link[=smooth.roc]{smooth}} function or an \dQuote{auc} object from
	the \code{\link{auc}} function.
  }
  \item{aupr, auprg}{an \dQuote{aupr} or \dQuote{auprg} object from the
    \code{\link{aupr}} or \code{\link{auprg}} function.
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
    especially arguments for \code{var.roc} when calling \code{var},
    \code{var.auc} and \code{var.smooth.roc}. Superseded: arguments
    for \code{\link{auc}} (if \code{reuse.auc=FALSE}, see
    \link{all_in_one_calls}). Not used by
    \code{var.aupr} and \code{var.auprg}.
  }
}

\details{
  The \code{var} function computes the variance of the AUC of a ROC
  curve. It is typically called with the \link{roc} object of
  interest. Seven methods are available: \dQuote{delong},
  \dQuote{bootstrap}, \dQuote{obuchowski}, \dQuote{ml},
  \dQuote{unbiased}, \dQuote{hanley.mcneil} and
  \dQuote{hanley.mcneil.exp} (see \dQuote{Computational details}
  section below).

  The default is to use \dQuote{delong} method except for with
  partial AUC, smoothed curves and curves with observation weights. The full
  and partial AUC of curves smoothed with \code{method="binormal"}, and the
  full AUC of those smoothed with \code{method="proper"}, use \dQuote{ml};
  other partial AUC, other smoothed curves and curves with
  observation weights use \dQuote{bootstrap}.
  Using \dQuote{delong} or \dQuote{unbiased} for partial AUC, smoothed
  ROCs or curves with observation weights is not supported, nor
  \dQuote{ml} for anything else than the AUC of binormal smoothed curves and
  the full AUC of proper smoothed curves.

  For \link[=smooth.roc]{smoothed ROC curves}, smoothing is performed again at each
  bootstrap replicate with the parameters originally provided.
  If a density smoothing was performed with numeric
  \code{density.cases} or \code{density.controls} the bootstrap cannot
  be performed and an error is issued.

  \code{var.default} forces the usage of the
  \code{\link[stats:cor]{var}} function in the \pkg{stats} package, so
  that other code relying on \code{var} should continue to function
  normally.
}

\section{Areas under the precision-recall and precision-recall-gain curves}{
  The variance of an \code{\link{aupr}} or \code{\link{auprg}} object
  is the variance of the area in \code{boot.n} bootstrap replicates, as
  described in \code{\link{confint.roc}}: only \code{method="bootstrap"}
  is available.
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
    \item for each bootstrap replicate, the AUC of the ROC curve
    is computed and stored.
    \item the variance of the resampled AUCs are computed and returned.
  }

  With \code{method="delong"}, the processing is done as described in
  Hanley and Hajian-Tilaki (1997) using the algorithm by Sun and Xu (2014).

  With \code{method="unbiased"}, the variance is the unbiased estimate of
  Tcheuko \emph{et al.} (2016), Equation 7 (p. 90). The AUC is a two-sample
  U-statistic; DeLong's variance is biased high by the residual
  (interaction) variance of the case-control comparisons divided by the
  product of the numbers of cases and controls (section 6, p. 92), which
  this estimate subtracts; the difference is noticeable in small samples
  only. The estimate is unbiased, conditionally on the numbers of cases
  and controls, for independent observations. Only the variance is
  unbiased: its square root, the standard error, is biased low, and the
  confidence intervals and tests computed from it are not necessarily
  more accurate than those of \dQuote{delong}. Its computation time grows
  with the product of the numbers of cases and controls.

  With \code{method="obuchowski"}, the processing is done as described
  in Obuchowski and McClish (1997), Table 1 and Equation 4, p. 1530--1531. The
  formulas of Table 1 are used as published. The binormal parameters
  \eqn{A} and \eqn{B} are their maximum-likelihood estimates (pp. 1530--1531),
  those of pROC's binormal smoothing of the curve (see
  \code{\link[=smooth.roc]{smooth}}).
  This variance is intended for sample size and power calculations (see
  \code{\link{power.roc.test}}). Equation 4 leaves out the covariance of
  \eqn{\hat{A}}{A} and \eqn{\hat{B}}{B}, the third term of Equation 6, to make
  the variance conservative (pp. 1532 and 1534), so it differs from
  \code{cov(roc, roc, method="obuchowski")}. To analyse an observed curve,
  use \dQuote{delong}, or \dQuote{ml} on a binormal smoothed curve.

  With \code{method="hanley.mcneil"} and \code{"hanley.mcneil.exp"}, the
  variance is that of Formula 1 of Hanley and McNeil (1982, p. 32):
  \deqn{\frac{\theta(1-\theta) + (n_A-1)(Q_1-\theta^2) + (n_N-1)(Q_2-\theta^2)}{n_A n_N}}{(theta (1 - theta) + (nA - 1) (Q1 - theta^2) + (nN - 1) (Q2 - theta^2)) / (nA nN)}
  where \eqn{n_A}{nA} and \eqn{n_N}{nN} are the numbers of cases and
  controls, \eqn{Q_1}{Q1} is the probability that two cases both rank
  above one control and \eqn{Q_2}{Q2} that one case ranks above two
  controls. With \code{method="hanley.mcneil"}, \eqn{\theta}{theta}
  is the AUC, and \eqn{Q_1}{Q1} and \eqn{Q_2}{Q2} are counted from the
  observations as in Table II (p. 31): a case tied with a control counts
  \eqn{1/2}, and in \eqn{Q_1}{Q1} and \eqn{Q_2}{Q2} a triplet whose
  first two observations are both tied with the third counts \eqn{1/3}.
  With \code{method="hanley.mcneil.exp"}, they are computed from the AUC
  \eqn{\theta}{theta} of the curve with Equation 2 (p. 33, and footnote 4):
  \eqn{Q_1 = \theta/(2-\theta)}{Q1 = theta / (2 - theta)} and
  \eqn{Q_2 = 2\theta^2/(1+\theta)}{Q2 = 2 theta^2 / (1 + theta)}.
  Both methods are only available for the full AUC of curves that are not
  smoothed and have no observation weights.

  With \code{method="ml"}, the variance is that of the AUC of the
  maximum-likelihood fit of the smoothed curve, by the delta method, from
  the inverse of the expected (Fisher) information matrix of the fit at
  its maximum (Dorfman and Alf, 1969, p. 490):
  \itemize{
    \item for \code{method="binormal"}, with Equation 6 of Obuchowski and
    McClish (1997, p. 1531) and the derivatives of the full or partial AUC
    with respect to \eqn{a} and \eqn{b} in their Table I, or those of
    Jiang \emph{et al.} (1996, Eqs. 6--7c, pp. 746--747) for a partial AUC
    with \code{partial.auc.focus="sensitivity"}. When the log-likelihood is
    nearly flat in one direction (the smallest eigenvalue of the inverse
    of the variance-covariance matrix of \eqn{a} and \eqn{b} is not more
    than \eqn{10^{-6}}{1e-6} times the other one), the variance is
    undefined: \code{NA}, with a warning. Up to \eqn{10^{-4}}{1e-4}
    times (a threshold of pROC, as for \code{method="proper"}), it is
    unreliable: it is returned with a warning;
    \item for \code{method="proper"}, as described by Pesce and Metz
    (2007, pp. 820--821): when the smallest eigenvalue of the information
    matrix is less than \eqn{10^{-6}}{1e-6} times the next one, its
    eigenvector is left out of the inverse (Moore-Penrose pseudo-inverse).
    When it is kept but that eigenvalue is less than
    \eqn{10^{-4}}{1e-4} times the next one (a threshold of pROC, not
    of Pesce and Metz), the variance is unreliable
    (it can be several times too large): a warning is issued.
    At the chance line (an AUC of 0.5), the variance is unstable (Pesce
    and Metz, 2007, p. 828), and with a single point above the chance
    line it does not include the arbitrary AUC of the curve (see
    \code{\link[=smooth.roc]{smooth}}): a warning is issued in both cases.
  }
}

\section{Binormality assumption}{
  The \dQuote{obuchowski} method assumes that the ROC curve is binormal:
  some monotone transformation of the predictor makes it normal in both
  controls and cases. The predictor itself need not be normal. As
  \eqn{A} and \eqn{B} depend only on the ranks of the predictor,
  a monotone transformation of it does not change the variance.

  The \dQuote{hanley.mcneil.exp} method assumes that some monotone
  transformation of the predictor follows negative exponential
  distributions in controls and cases (Hanley and McNeil, 1982, p. 33),
  that is that the ROC curve is \eqn{Se = (1 - Sp)^{(1 -
  \theta)/\theta}}{Se = (1 - Sp)^((1 - theta) / theta)}.

  \dQuote{delong}, \dQuote{unbiased}, \dQuote{bootstrap} and
  \dQuote{hanley.mcneil} methods make no such assumption.
}

\value{
  The numeric value of the variance.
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
  
  When the ROC curve has an \code{\link{auc}} of 1 (or 100\%), the variance will always be null.
  This is true for the \dQuote{delong}, \dQuote{unbiased}, \dQuote{bootstrap}, \dQuote{ml},
  \dQuote{hanley.mcneil} and \dQuote{hanley.mcneil.exp} methods that can
  not properly assess the variance in this case. This result is misleading, as the variance is of course not null.
  A \code{\link{warning}} will be displayed to inform of this condition, and of the misleading output.
}

\section{Errors}{
  If the ROC curve was smoothed with numeric \code{density.controls}
  and \code{density.cases}, an error is issued.

  If \code{method="delong"} or \code{"unbiased"} and the AUC specification specifies a
  partial AUC, or the ROC curve is smoothed, an error is issued. The same
  applies to \code{method="obuchowski"} with a smoothed curve or with
  \code{partial.auc.focus="sensitivity"}, and to \code{method="ml"}
  with a curve that was not smoothed with \code{method="binormal"} or
  \code{"proper"} or with a partial AUC of the latter, and to
  \code{method="hanley.mcneil"} and \code{"hanley.mcneil.exp"} with a
  partial AUC, a smoothed curve or observation weights.
}

\references{
  Elizabeth R. DeLong, David M. DeLong and Daniel L. Clarke-Pearson (1988)
  ``Comparing the areas under two or more correlated receiver operating
  characteristic curves: a nonparametric approach''. \emph{Biometrics}
  \bold{44}, 837--845. DOI: \doi{10.2307/2531595}.

  Donald D. Dorfman and Edward Alf, Jr. (1969) ``Maximum-likelihood
  estimation of parameters of signal-detection theory and determination of
  confidence intervals---rating-method data''. \emph{Journal of
  Mathematical Psychology} \bold{6}, 487--496. DOI:
  \doi{10.1016/0022-2496(69)90019-4}.

  James A. Hanley and Barbara J. McNeil (1982) ``The meaning and use of
  the area under a receiver operating characteristic (ROC) curve''.
  \emph{Radiology} \bold{143}, 29--36. DOI:
  \doi{10.1148/radiology.143.1.7063747}.

  James A. Hanley and Karim O. Hajian-Tilaki (1997) ``Sampling
  variability of nonparametric estimates of the areas under receiver
  operating characteristic curves: An update''. \emph{Academic
  Radiology} \bold{4}, 49--58. DOI:
  \doi{10.1016/S1076-6332(97)80161-4}.

  Yulei Jiang, Charles E. Metz and Robert M. Nishikawa (1996) ``A receiver
  operating characteristic partial area index for highly sensitive
  diagnostic tests''. \emph{Radiology} \bold{201}, 745--750. DOI:
  \doi{10.1148/radiology.201.3.8939225}.

  Nancy A. Obuchowski and Donna K. McClish (1997) ``Sample size
  determination for diagnostic accuracy studies involving binormal ROC
  curve indices''. \emph{Statistics in Medicine} \bold{16}, 1529--1542.
  DOI:
  \doi{10.1002/(SICI)1097-0258(19970715)16:13<1529::AID-SIM565>3.0.CO;2-H}.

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
}

\seealso{
 \code{\link{roc}}, \code{\link{cov.roc}},
 \code{\link{var.multiclass.roc}}
}

\examples{
data(aSAH)
roc1 <- roc(aSAH$outcome, aSAH$s100b)

# DeLong, the default
var(roc1)

# Obuchowski
var(roc1, method = "obuchowski")
# Without the small-sample bias of DeLong's
var(roc1, method = "unbiased")

# Hanley and McNeil, from the data or with the exponential model
var(roc1, method = "hanley.mcneil")
var(roc1, method = "hanley.mcneil.exp")

# From an AUC, without smoothing
var(auc(roc1))

# Bootstrap
\dontrun{
var(roc1, method = "bootstrap")}\dontshow{
var(roc1, method = "bootstrap", boot.n = 10)}

# Binormal and proper smoothed curves: ML method
var(smooth(roc1))

# Other smoothed curves are bootstrapped, and smoothing is redone at each replicate
\dontrun{
var(smooth(roc1, method = "density"))}\dontshow{
var(smooth(roc1, method = "density"), boot.n = 10)}
}

\keyword{univar}
\keyword{nonparametric}
\keyword{utilities}
\keyword{roc}
