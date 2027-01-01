\encoding{UTF-8}
\name{smooth}
\alias{smooth}
\alias{smooth.roc}
\alias{smooth.smooth.roc}
\alias{smooth.default}
\title{
 Smooth a ROC curve
}
\description{
  This function smoothes a ROC curve of numeric predictor. By default, a
  binormal smoothing is performed, but density or custom smoothings are
  supported.
}
\usage{
smooth(...)
\S3method{smooth}{default}(...)
\S3method{smooth}{roc}(roc,
method=c("binormal", "density", "fitdistr", "logcondens",
"logcondens.smooth", "proper"), n=512, bw = "nrd0", density=NULL,
density.controls=density, density.cases=density,
start=NULL, start.controls=start, start.cases=start, 
reuse.auc=TRUE, reuse.ci=FALSE, reltol=1e-12, ...)
\S3method{smooth}{smooth.roc}(smooth.roc, ...)
}

\arguments{
  \item{roc, smooth.roc}{a \dQuote{roc} object from the
	\code{\link{roc}} function, or a \dQuote{smooth.roc} object from the
	\code{\link[=smooth.roc]{smooth}} function.
  }
  \item{method}{\dQuote{binormal}, \dQuote{density}, \dQuote{fitdistr},
    \dQuote{logcondens}, \dQuote{logcondens.smooth}, \dQuote{proper}.
  }
  \item{n}{
    the number of equally spaced points where the smoothed curve will be
    calculated.
  }
  \item{bw}{
    if \code{method="density"} and \code{density.controls} and
    \code{density.cases} are not provided, \code{bw} is passed to
    \code{\link{density}} to determine the bandwidth of the
    density. Can be a character string (\dQuote{nrd0}, \dQuote{nrd},
    \dQuote{ucv}, \dQuote{bcv} or \dQuote{SJ}, but any name
    \link[base:match.fun]{matching} a function prefixed with \dQuote{bw.} is
    supported) or a numeric value, as described in \code{\link{density}}.
    Defaults to \dQuote{\link[stats:bandwidth]{nrd0}}.
  }
  \item{density, density.controls, density.cases}{if
    \code{method="density"}, a numeric value of density (over the y
    axis) or a function returning a density (such as
    \code{\link{density}}). Negative density values are set to 0, as
    \code{\link{density}} does. Numeric values are superseded by
    \code{\link{density_roc}} (see \link{all_in_one_calls}).
    If \code{method="fitdistr"}, a \code{densfun}
    argument for \code{\link[MASS]{fitdistr}}.
    If the value is different for control and case observations,
    \code{density.controls} and \code{density.cases} can be employed
    instead, otherwise \code{density} will be propagated to both
	\code{density.controls} and \code{density.cases}.
  }
  \item{start, start.controls, start.cases}{if
    \code{method="fitdistr"}, \code{start}
    arguments for \code{\link[MASS]{fitdistr}}. They can be omitted for
    some of the distributions named by a character \code{density}, but
    are required when \code{density} is a function (and for the
    \dQuote{beta}, \dQuote{chi-squared} and \dQuote{f} distributions).
    \code{start.controls}
    and \code{start.cases} allow to specify different start values for
    controls and cases.
  }
  \item{reuse.auc, reuse.ci}{if \code{TRUE} (default for reuse.auc) and the \dQuote{roc} objects
    contain \dQuote{auc} or \dQuote{ci} fields, re-use these
    specifications to regenerate \code{\link{auc}} or \code{\link{ci}}
    on the smoothed ROC curve with the original parameters. A CI that
    these parameters cannot give on the smoothed curve (thresholds,
    \code{method="delong"}, or \code{"ml"} without a binormal or proper
    fit) is an error. If
    \code{FALSE}, the object returned will not contain
    \dQuote{auc} or \dQuote{ci} fields. Superseded by calling \code{\link{auc}}
    and \code{\link[=confint.roc]{confint}} on the smoothed curve (see \link{all_in_one_calls}).
  }
  \item{reltol}{if \code{method="proper"}, the relative tolerance
    (\code{reltol}) of \code{\link{optim}}, at which the search of the
    maximum of the likelihood stops. See the Details.
  }
  \item{\dots}{further arguments passed to or from other methods, and
    especially to \code{\link{density}} (only \code{cut}, \code{adjust},
    and \code{kernel}, plus \code{window} for compatibility with S+) and
    \code{\link[MASS]{fitdistr}}.
  }
}

\details{
  If \code{method="binormal"}, the binormal model
  \eqn{\Phi^{-1}(TPF) = a + b \Phi^{-1}(FPF)}{qnorm(TPF) = a + b * qnorm(FPF)}
  is fitted by maximum likelihood (Dorfman and Alf, 1969). The data are
  first grouped into categories: each run of controls or of cases in the
  sorted predictor values is one category, and tied control and case
  values form one category (Metz, Herman and Shen, 1998; Pesce and
  Metz, 2007). As only the ranks of the observations are used, the fit
  does not depend on the scale of the predictor, which need not be
  normally distributed: many pairs of non-normal distributions are close
  to binormal after a monotone transformation (Hanley, 1996).
  The fit starts from
  the least-squares line through the points of the curve on normal
  deviate axes (from \eqn{a = b = 1} if they have none), and maximizes
  the likelihood over \eqn{a}, \eqn{b} and
  the category boundaries by the method of scoring (Dorfman and Alf,
  1969), finished with Newton steps.
  Smoothed sensitivities and specificities are then generated from this
  model on \code{n} points. The curve crosses the chance line unless
  \eqn{b = 1}; it may be visibly hooked when \eqn{b} is far from 1 (see
  Figure 3 of Hanley, 1988).

  With \code{method="proper"}, the \dQuote{proper} binormal model of Metz
  and Pan (1999) is fitted by maximum likelihood. Its decision
  variable is the likelihood ratio of a pair of normal distributions, so
  that the curve is always convex: it has no hook and its AUC is at least
  0.5. The curve is parametrized by \eqn{d_a}{d_a} and \eqn{c}{c}
  (Metz and Pan's Eqs. 33 and 34). It is fitted to the same categories as
  binormal smoothing. The fit starts from the same least-squares line
  and from curves with the empirical AUC,
  and maximizes the
  likelihood over \eqn{d_a}{d_a}, \eqn{c}{c} and the category boundaries
  together, as described by Pesce and Metz (2007), with
  \code{\link{optim}}'s BFGS method.
  Where the log-likelihood is nearly flat in one direction (at small
  \eqn{d_a}{d_a}), the search stops before the end of that direction:
  the curve is then fitted, but \eqn{d_a}{d_a} is not determined. A
  smaller \code{reltol} continues the search further and takes longer,
  in particular with 3 or 4 categories, where the search can then end
  without converging.
  Its full AUC is computed with Metz and Pan's Eq. 36. It
  can smooth curves that binormal smoothing cannot, such as degenerate
  data, but it is much slower: the time of a fit grows about with the
  square of the number of categories, which increases with the number
  of observations and with the overlap of the controls and the cases.

  With \code{method="density"}, the \code{\link{density}}
  function is employed to generate a smooth kernel
  density of the control and case observations (kernel smoothing of ROC
  curves was proposed by Zou \emph{et al.}, 1997, with a bandwidth per
  group and a biweight kernel), unless
  \code{density.controls} or \code{density.cases} are provided
  directly. \code{bw} can be given to
  specify a bandwidth to use with \code{\link{density}}. It can be a
  numeric value or a character string (\dQuote{nrd0}, \dQuote{nrd},
  \dQuote{ucv}, \dQuote{bcv} or \dQuote{SJ}, but any name
  \link[base:match.fun]{matching} a function prefixed with \dQuote{bw.} is
  supported). In the case of a character
  string, the whole predictor data is employed to determine the numeric
  value to use on both controls and cases.
  Depending on your data, it might be a good idea to specify the
  \code{kernel} argument for \code{\link{density}}. By default,
  \dQuote{gaussian} is used, but \dQuote{epanechnikov},
  \dQuote{rectangular}, \dQuote{triangular}, \dQuote{biweight},
  \dQuote{cosine} and \dQuote{optcosine} are supported. As all the
  kernels are symmetrical, it might help to normalize the data first
  (that is, before calling \code{\link{roc}}), for example with quantile
  normalization:
  \preformatted{
    norm.x <- qnorm(rank(x)/(length(x)+1))
    smooth(roc(response, norm.x, ...), ...)
  }

  Additionally, \code{density} can be a function which must return
  either a numeric vector of densities over the y axis or a \link{list}
  with a \dQuote{y} item like the \code{\link{density}} function. It
  must accept the following input:
  \preformatted{
    density.fun(x, n, from, to, bw, kernel, ...)
  }
  It is important to honour \code{n}, \code{from} and \code{to} in order
  to have the densities evaluated on the same points for controls and
  cases. Failing to do so and returning densities of different length
  will produce an error. It is also a good idea to use a constant
  smoothing parameter (such as \code{bw}) especially when controls and
  cases have a different number of observations, to avoid producing
  smoother or rougher densities.

  If \code{method="fitdistr"}, the \code{\link[MASS]{fitdistr}}
  function from the \pkg{MASS} package is employed to fit parameters for
  the density function \code{density} with start parameters
  \code{start} (required when \code{density} is a function). The density functions are fitted
  separately in control (\code{density.controls}, \code{start.controls})
  and case observations (\code{density.cases},
  \code{start.cases}). \code{density} can be one of the character values
  allowed by \code{\link[MASS]{fitdistr}} or a density function (such
  as \code{\link{dnorm}}, \code{\link{dweibull}}, ...).
  Unlike binormal smoothing, the fit depends on the scale of the
  predictor: the distributions are fitted to the observed values, and
  the curve and its AUC can be badly biased when they do not fit, for
  example with normal densities on skewed data with unequal variances
  (Goddard and Hinberg, 1990).
  For the distributions named by a character value, the smoothed curve is
  the exact ROC curve of the fitted distributions, computed from their
  cumulative distribution functions at \code{n} thresholds spread over
  the quantiles of both fits. With a density function, the fitted
  densities are evaluated at \code{n}
  equally spaced points over the range of the observations only, so that
  the curve is an approximation that ignores the tails of the fitted distributions outside of this range.
  The discrete distributions (\dQuote{geometric}, \dQuote{negative
  binomial} and \dQuote{poisson}) require non-negative integer (count)
  values.

  The \code{method="logcondens"} and \code{method="logcondens.smooth"} use the
    \pkg{logcondens} package to generate a non smoothed or smoothed
    (respectively) log-concave density estimate of the control and case
    observations with the \link[logcondens]{logConROC} function.
    With \code{method="logcondens.smooth"}, it evaluates the smoothed
    distribution function of the cases at the quantiles of the non
    smoothed estimate of the controls.

  \code{smooth.default} forces the usage of the
  \code{\link[stats]{smooth}} function in the \pkg{stats} package, so
  that other code relying on \code{smooth} should continue to function
  normally.

  Smoothed ROC curves can be passed to smooth again. In this case, the
  smoothing is not re-applied on the smoothed ROC curve but the
  original \dQuote{\link{roc}} object will be re-used, with the AUC and
  CI of the smoothed curve for \code{reuse.auc} and \code{reuse.ci}.
  
  Note that a \code{smooth.roc} curve has no threshold.
}

\value{
  A list of class \code{c("smooth.roc", "basic.roc")} with the following fields:
  \item{sensitivities}{the smoothed sensitivities defining the ROC curve.}
  \item{specificities}{the smoothed specificities defining the ROC curve.}
  \item{percent}{if the sensitivities, specificities and AUC are
    reported in percent, as in the original \dQuote{\link{roc}} object.
  }
  \item{direction}{the direction of the comparison, as in the original
    \dQuote{\link{roc}} object.}
  \item{call}{how the function was called. See \code{\link{match.call}} for
    more details.
  }
  \item{smoothing.args}{a list of the arguments given to \code{smooth}:
    \code{method}, \code{n}, \code{bw}, the \code{density.*} and
    \code{start.*} arguments, and everything passed in \dots. With the
    superseded \code{\link{roc}(..., smooth=TRUE)} shortcut (see
    \link{all_in_one_calls}), this includes the
    arguments meant for the other functions (such as \code{\link{plot.roc}}
    or \code{\link{ci}}). Defaults filled in by the smoothers themselves
    are not recorded. The list serves to apply the smoothing again in
    bootstrap operations, \code{\link{roc.test}}, \code{\link{cov}} and
    \code{\link{are.paired}}: the stored values are passed again as values,
    not evaluated again. \code{\link{roc.test}} and \code{\link{cov}}
    compare these lists to detect curves smoothed differently.
  }
  \item{auc}{if the original ROC curve contained an AUC, it is computed
    again on the smoothed ROC.
  }
  \item{ci}{if the original ROC curve contained a CI, it is computed
    again on the smoothed ROC.
  }
  \item{fit.controls, fit.cases}{with  \code{method="fitdistr"} only: 
    the result of \pkg{MASS}'s
    \code{\link[MASS]{fitdistr}} function for controls and cases, with an
    additional \dQuote{densfun} item indicating the density function, if
    possible as character.
  }
  \item{logcondens}{with \code{method="logcondens"} and \code{method="logcondens.smooth"} only: 
    the result of \pkg{logcondens}'s \link[logcondens]{logConROC} function.
  }
  \item{binormal}{with \code{method="binormal"} only:
    a list with the estimates \code{a} and \code{b}, the
    \code{cutpoints} (category boundaries on the scale of the controls'
    normal distribution), the maximized log-likelihood \code{logLik}
    (Dorfman and Alf's Eq. 3), and the \code{categories} (as for
    \code{proper}).
  }
  \item{proper}{with \code{method="proper"} only:
    a list with the estimates \code{da} and \code{c}, the
    \code{cutpoints} (category boundaries on Metz and Pan's decision
    variable \eqn{v}), the maximized log-likelihood \code{logLik} (Metz
    and Pan's Eq. 2, without the terms that do not depend on the
    parameters), and the
    \code{categories} (a data frame with the number of \code{controls}
    and \code{cases} in each category, from the least to the most
    \dQuote{positive}). With perfect performance (see
    \sQuote{Warnings}), \code{da} is 0, \code{c} is 1, and the
    \code{cutpoints} and \code{logLik} are \code{NA}.
  }
  \subsection{Attributes}{
    Additionally, the original \code{\link{roc}} object is stored as a
    \dQuote{roc} attribute, without its \code{auc} and \code{ci}.
  }
} 

\section{Warnings}{
  With \code{method="proper"}, no curve
  parameters can be estimated from perfectly separated controls and
  cases (Metz and Pan, 1999, p. 27), nor, more generally, from a curve
  whose points all have a sensitivity of 1 or a specificity of 1: the
  likelihood is maximal only in the limit of an AUC of 1. The curve is
  then this limit, \eqn{d_a = 0} and \eqn{c = 1}, with an AUC of 1,
  whatever the empirical AUC (Zhai and Chakraborty, 2017, p. 2220), and
  a warning is issued.

  A curve with a single point above the chance line (such as that of a
  binary predictor) gives two rates for the three parameters of a proper
  curve through it: the curve and its AUC are arbitrary. The symmetric
  curve (\eqn{c = 0}{c = 0}) through the point is returned, with a warning.
}

\section{Errors}{
  The message \dQuote{The 'density' function must return a numeric
    vector or a list with a 'y' item.} will be displayed if the
  \code{density} function did not return a valid output. The message
  \dQuote{Length of 'density.controls' and 'density.cases' differ.}
  will be displayed if the returned values differ in length.

  Binormal smoothing cannot smooth a ROC curve defined by only one
  point, nor degenerate data, which a binormal curve made of horizontal
  and vertical segments fits exactly (Pan and Metz, 1997): for some
  sensitivity \eqn{s}, the points of the curve with a specificity
  strictly between 0 and 1 all have the sensitivity \eqn{s}, those with
  a specificity of 1 a sensitivity of at most \eqn{s}, and those with a
  specificity of 0 a sensitivity of at least \eqn{s}; or the same with
  sensitivity and specificity exchanged.
  Any such attempt fails with an error. With \code{method="proper"},
  degenerate data can be smoothed. A fit of either method that does not
  converge fails with an error.

  If \code{method="fitdistr"} and \code{\link[MASS]{fitdistr}} fails to
  estimate the parameters of the distribution because the controls or
  the cases take a single distinct value (for example with a
  \dQuote{weibull} or \dQuote{logistic} density), an error is issued.
  With the \dQuote{normal}, \dQuote{lognormal}, \dQuote{exponential},
  \dQuote{poisson} and \dQuote{geometric} densities, \code{fitdistr}
  estimates all the parameters in closed form, so parameters of the
  density (such as \code{mean}) cannot be held fixed: passing them in
  \dots is an error. Use a density function with \code{start} instead.

  If \code{method="logcondens"} or \code{method="logcondens.smooth"} and
  the controls or the cases take fewer than two distinct values, an
  error is issued.

  If the smooth ROC curve was generated by \code{\link{roc}} with
  \code{density.controls} and \code{density.cases} numeric arguments, it
  cannot be smoothed and the error \dQuote{Cannot smooth a ROC curve
    generated directly with numeric 'density.controls' and
    'density.cases'.} is produced.
    
  \code{fitdistr} and \code{density} smoothing methods require a
  \link{numeric} \code{predictor}. If the ROC curve to smooth was
  generated with an ordered factor only binormal and proper smoothing
  can be applied and the message \dQuote{ROC curves of ordered
  predictors can be smoothed only with binormal or proper smoothing.} is
  displayed otherwise.

  \code{fitdistr}, \code{logcondens} and \code{logcondens.smooth} methods,
  and \code{method="proper"}, require additional packages (\pkg{MASS},
  \pkg{logcondens} and \pkg{mvtnorm}, respectively). In an interactive session, you will be offered to install
  a missing package; otherwise an error is issued.
}

\references{
  Donald D. Dorfman and Edward Alf, Jr. (1969) ``Maximum-likelihood
  estimation of parameters of signal-detection theory and determination of
  confidence intervals---rating-method data''. \emph{Journal of
  Mathematical Psychology} \bold{6}, 487--496. DOI:
  \doi{10.1016/0022-2496(69)90019-4}.

  M. J. Goddard and I. Hinberg (1990) ``Receiver operator
  characteristic (ROC) curves and non-normal data: an empirical study''.
  \emph{Statistics in Medicine} \bold{9}, 325--337. DOI:
  \doi{10.1002/sim.4780090315}.

  James A. Hanley (1988) ``The robustness of the "binormal" assumptions
  used in fitting ROC curves''. \emph{Medical Decision Making} \bold{8},
  197--203. DOI: \doi{10.1177/0272989X8800800308}.

  James A. Hanley (1996) ``The use of the "binormal" model for parametric
  ROC analysis of quantitative diagnostic tests''. \emph{Statistics in
  Medicine} \bold{15}, 1575--1585. DOI:
  \doi{10.1002/(SICI)1097-0258(19960730)15:14<1575::AID-SIM283>3.0.CO;2-2}.

  Charles E. Metz, Benjamin A. Herman and Jong-Her Shen (1998) ``Maximum
  likelihood estimation of receiver operating characteristic (ROC) curves
  from continuously-distributed data''. \emph{Statistics in Medicine}
  \bold{17}, 1033--1053.
  DOI: \doi{10.1002/(SICI)1097-0258(19980515)17:9<1033::AID-SIM784>3.0.CO;2-Z}.

  Charles E. Metz and Xiaochuan Pan (1999) ``"Proper" binormal ROC curves:
  theory and maximum-likelihood estimation''. \emph{Journal of
  Mathematical Psychology} \bold{43}, 1--33. DOI:
  \doi{10.1006/jmps.1998.1218}.

  Xiaochuan Pan and Charles E. Metz (1997) ``The "proper" binormal
  model: parametric receiver operating characteristic curve estimation
  with degenerate data''. \emph{Academic Radiology} \bold{4}, 380--389.
  DOI: \doi{10.1016/S1076-6332(97)80121-3}.

  Lorenzo L. Pesce and Charles E. Metz (2007) ``Reliable and
  computationally efficient maximum-likelihood estimation of "proper"
  binormal ROC curves''. \emph{Academic Radiology} \bold{14}, 814--829.
  DOI: \doi{10.1016/j.acra.2007.03.012}.

  Lutz Dümbgen and Kaspar Rufibach (2011) ``logcondens: Computations
  Related to Univariate Log-Concave Density Estimation''. \emph{Journal of
  Statistical Software} \bold{39}, 1--28. DOI:
  \doi{10.18637/jss.v039.i06}.

  Xavier Robin, Natacha Turck, Alexandre Hainard, \emph{et al.}
  (2011) ``pROC: an open-source package for R and S+ to analyze and
  compare ROC curves''. \emph{BMC Bioinformatics} \bold{12}, 77.
  DOI: \doi{10.1186/1471-2105-12-77}.

  Kaspar Rufibach (2012) ``A Smooth ROC Curve Estimator Based on Log-Concave Density Estimates''.
  \emph{The International Journal of Biostatistics} \bold{8}(1), Article 7. DOI: 
  \doi{10.1515/1557-4679.1378}. arXiv:
  \href{https://arxiv.org/abs/1103.1787}{arXiv:1103.1787}.

  William N. Venables and Brian D. Ripley (2002) \emph{Modern Applied
  Statistics with S}. Springer, New York. DOI:
  \doi{10.1007/978-0-387-21706-2}.

  Xuetong Zhai and Dev P. Chakraborty (2017) ``A bivariate contaminated
  binormal model for robust fitting of proper ROC curves to a pair of
  correlated, possibly degenerate, ROC datasets''. \emph{Medical
  Physics} \bold{44}, 2207--2222. DOI: \doi{10.1002/mp.12263}.

  Kelly H. Zou, W. J. Hall and David E. Shapiro (1997) ``Smooth
  non-parametric receiver operating characteristic (ROC) curves for
  continuous diagnostic tests''. \emph{Statistics in Medicine}
  \bold{16}, 2143--2156. DOI: 
  \doi{10.1002/(SICI)1097-0258(19971015)16:19<2143::AID-SIM655>3.0.CO;2-3}.
}

\seealso{
 \code{\link{roc}}
 
CRAN packages \pkg{MASS} and \pkg{logcondens} employed in this function.
}

\examples{
data(aSAH)
roc1 <- roc(aSAH$outcome, aSAH$s100b)

# Binormal smoothing, the default
smooth(roc1)

# Another method
if (requireNamespace("logcondens", quietly = TRUE)) {
smooth(roc1, method = "logcondens")
}

# Fit a different distribution to controls and cases
if (requireNamespace("MASS", quietly = TRUE)) {
smooth(roc1, method = "fitdistr",
       density.controls = "normal", density.cases = "lognormal")
}

# Plot the smoothed curve over the empirical one
plot(roc1)
plot(smooth(roc1), add = TRUE, col = "blue")
legend("bottomright", legend = c("Empirical", "Smoothed"),
       col = c(par("fg"), "blue"), lwd = 2)
}

\keyword{univar}
\keyword{nonparametric}
\keyword{utilities}
\keyword{roc}
\keyword{smooth}
