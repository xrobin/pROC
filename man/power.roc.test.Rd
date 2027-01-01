\encoding{UTF-8}
\name{power.roc.test}
\alias{power.roc.test}
\alias{power.roc.test.numeric}
\alias{power.roc.test.roc}
\alias{power.roc.test.smooth.roc}
\alias{power.roc.test.auc}
\alias{power.roc.test.list}

\title{
  Sample size and power computation for ROC curves
}
\description{
  Computes sample size, power, significance level or minimum AUC for ROC
  curves, or sample size, power or significance level for sensitivities
  and specificities at fixed thresholds. Also computes the sample size of
  the confidence interval of one AUC, sensitivity or specificity.
}
\usage{
power.roc.test(...)
# One or Two ROC curves test with roc objects:
\S3method{power.roc.test}{roc}(roc1, roc2, sig.level = 0.05, 
power = NULL, kappa = NULL, alternative = c("two.sided", "one.sided",
"equivalence"), mu = NULL, reuse.auc=TRUE,
method = c("delong", "bootstrap", "obuchowski", "ml", "hanley.mcneil",
"hanley.mcneil.exp"),
paired = NULL, ncontrols = NULL, ncases = NULL,
paired.na.action = NULL, thresholds = NULL,
rate = c("sensitivity", "specificity"), width = NULL, prevalence = NULL,
...)
\S3method{power.roc.test}{smooth.roc}(roc1, roc2, ...)
\S3method{power.roc.test}{auc}(roc1, roc2, ...)
# One or two unpaired ROC curves with given AUCs:
\S3method{power.roc.test}{numeric}(auc1 = NULL, auc2 = NULL,
ncontrols = NULL, ncases = NULL, sig.level = 0.05, power = NULL,
kappa = 1, alternative = c("two.sided", "one.sided"), mu = NULL,
method = c("obuchowski", "hanley.mcneil.exp"), ..., auc = NULL,
sensitivity1 = NULL, sensitivity2 = NULL, specificity1 = NULL,
specificity2 = NULL, disagreement = NULL, width = NULL, prevalence = NULL)
# Two ROC curves with the given parameters:
\S3method{power.roc.test}{list}(parslist, ncontrols = NULL, 
ncases = NULL, sig.level = 0.05, power = NULL,  kappa = 1, 
alternative = c("two.sided", "one.sided"), ...)
}

\arguments{
  \item{roc1, roc2}{one or two \dQuote{roc} object from the
	\code{\link{roc}} function, \dQuote{smooth.roc} objects from the
	\code{\link[=smooth.roc]{smooth}} function, or \dQuote{auc} objects
	of such curves from the \code{\link{auc}} function, whose curves are
	used with their (partial) AUC specifications.
  }
  \item{auc1, auc2}{
    expected AUCs, numbers: \code{auc1} for one ROC curve, or
    \code{auc1} and \code{auc2} for two unpaired ROC curves. An
    \dQuote{auc} object given as the first argument is taken as its curve
    (\code{roc1}): pass \code{as.numeric()} of it to use its value as the
    expected AUC.
  }
  \item{auc}{superseded name of \code{auc1}, matched by its exact name
    only.
  }
  \item{sensitivity1, sensitivity2, specificity1, specificity2}{
    expected sensitivities or specificities of one or two tests, as
    fractions, instead of AUCs (see the \dQuote{Sensitivity and
    specificity} section). Without a ROC curve, they and
    \code{disagreement}, \code{width} and \code{prevalence} are matched
    by their exact names only.
  }
  \item{thresholds}{the thresholds at which the sensitivity or
    specificity of the ROC curves is taken, one for each curve, as
    \code{x} in \code{\link{coords}} with \code{input="threshold"}: a
    vector, or a list if the curves have different types of predictors
    (see the \dQuote{Sensitivity and specificity} section).
  }
  \item{rate}{with \code{thresholds}, whether the
    \dQuote{sensitivity} (default) or the \dQuote{specificity} is
    tested.
  }
  \item{disagreement}{for two paired tests, the expected probability
    that they disagree on a case (sensitivity) or on a control
    (specificity). Without it, two expected sensitivities or
    specificities are those of unpaired tests.
  }
  \item{width}{the half-width of the confidence interval of level
    1 - \code{sig.level} of one AUC, sensitivity or specificity, on the
    scale of \code{roc1}, for the sample size that gives it. Pass
    \code{width = NULL} with \code{ncases} or \code{ncontrols} to
    compute it instead (default with a ROC curve: its numbers of cases
    and controls).
  }
  \item{prevalence}{the expected proportion of cases, as a fraction, to
    compute the total number of patients \code{n} that provides
    \code{ncases} or \code{ncontrols}.
  }
  \item{parslist}{
    a \code{\link{list}} of parameters for the two ROC curves test with
    Obuchowski variance when no empirical ROC curve is known:
    \describe{
      \item{A1}{binormal A parameter for ROC curve 1}
      \item{B1}{binormal B parameter for ROC curve 1}
      \item{A2}{binormal A parameter for ROC curve 2}
      \item{B2}{binormal B parameter for ROC curve 2}
      \item{rn}{correlation between the variables in control patients}
      \item{ra}{correlation between the variables in case patients}
      \item{delta}{the difference of AUC between the two ROC curves}
    }
    For a partial AUC, the following four additional parameters must be set:
    \describe{
      \item{FPR11, FPR12}{the two bounds (in any order) of the FPR
        (1 - specificity) range of ROC curve 1}
      \item{FPR21, FPR22}{the two bounds (in any order) of the FPR
        (1 - specificity) range of ROC curve 2, which must be the same
        range as for ROC curve 1}
    }
  }
  \item{ncontrols, ncases}{
    number of controls and case observations available. With ROC
    curves, the numbers of a planned study, for each curve (default:
    those of the curves); one can be deduced from the other with
    \code{kappa}. For sensitivities, \code{ncases} only, and for
    specificities \code{ncontrols} only: one number, or two for unpaired
    tests with different numbers, where the one to compute is \code{NA}.
  }
  \item{sig.level}{expected significance level (probability of type I
    error).
  }
  \item{power}{expected power of the test (1 - probability of type II
    error).
  }
  \item{kappa}{
    expected balance between control and case observations. Must be
    positive. Only for sample size determination, that is to determine
    \code{ncontrols} and \code{ncases}, or one of them from the other.
    The bootstrap, ML and \dQuote{hanley.mcneil} variances
    are those of the balance of the curves, with a warning if
    \code{kappa} differs. Not for sensitivities and specificities (see
    \code{prevalence}).
  }
  \item{alternative}{whether a one or two-sided test is performed, or
    with ROC curves the two one-sided tests of equivalence (see the
    \dQuote{Non-inferiority and equivalence} section).}
  \item{mu}{the value under the null hypothesis of the difference
    between the AUCs of \code{roc1} and \code{roc2}, or of the AUC of a
    single curve, on the scale of \code{roc1}, as in
    \code{\link{roc.test}}. If \code{NULL} (default), 0, or for a single
    curve its value without discrimination. With
    \code{alternative="equivalence"}, the equivalence bounds, as in
    \code{\link{roc.test}}. Not available with
    \code{method="obuchowski"} or \code{"hanley.mcneil.exp"}, or with
    expected AUCs. See the
    \dQuote{Non-inferiority and equivalence} section. For one
    sensitivity or specificity, its value under the null hypothesis,
    which has no default.
  }
  \item{reuse.auc}{if \code{TRUE} (default) and the \dQuote{roc} objects
    contain an \dQuote{auc} field, re-use these specifications for the
    test. See the \emph{AUC specification} section for more details.
    Superseded: pass an \code{auc} object instead (see
    \link{all_in_one_calls}).
  }
  \item{method}{the method to compute \link[=var.roc]{variance} and
    \link[=cov.roc]{covariance}, either \dQuote{delong},
    \dQuote{bootstrap}, \dQuote{obuchowski}, \dQuote{ml},
    \dQuote{hanley.mcneil} or \dQuote{hanley.mcneil.exp}. Unambiguous
    abbreviations are accepted. See
    \code{\link{var}} and \code{\link{cov}} documentations for more
    details, and the \dQuote{One ROC curve power calculation} section
    for \dQuote{obuchowski} and \dQuote{hanley.mcneil.exp} with one
    curve. The Hanley and McNeil methods are only available for one
    curve or two unpaired curves. The \dQuote{unbiased} method
    of \code{\link{var}} is not available: its variance is not
    proportional to the inverse of the number of cases.
    Without a ROC curve, the variance of the AUC, either
    \dQuote{obuchowski} (default) or \dQuote{hanley.mcneil.exp}.
  }
  \item{paired}{\code{NULL} (default) to detect pairing with
    \code{\link{are.paired}}, \code{TRUE} to require curves that can be
    paired, \code{FALSE} to treat the curves as unpaired, as in
    \code{\link{roc.test}}.
  }
  \item{paired.na.action}{for paired curves, the patients compared, as
    in \code{\link{roc.test}}: all the observations of partially paired
    curves with \code{\link{na.pass}} (default, also with \code{NULL}),
    those of the patients in both curves with \code{\link{na.omit}}.
  }
  \item{\dots}{further arguments passed to or from other methods,
    especially \code{\link{cov}} and \code{\link{var}} (especially
    arguments \code{method}, \code{boot.n} and \code{boot.stratified}).
    Superseded: arguments for \code{\link{auc}} (with
    \code{reuse.auc=FALSE} or no AUC in the ROC curve, see
    \link{all_in_one_calls}). Ignored (with a warning) with a
    \code{parslist}, and with sensitivities or specificities.
  }
}

\section{One ROC curve power calculation}{
  If one or no ROC curves are passed to \code{power.roc.test}, a one ROC
  curve power calculation is performed. The function expects either
  \code{power}, \code{sig.level} or \code{auc1}, or both \code{ncontrols}
  and \code{ncases} to be missing, so that the parameter is determined
  from the others.

  With a \code{roc} object from the \code{\link{roc}} function or an
  \code{auc} object from the \code{\link{auc}} function, the power is
  that of the test of one curve of \code{\link{roc.test}}: the
  \code{\link[=var.roc]{variance}} of the (partial) AUC estimated from
  the curve is used for both the significance and the power terms, as in
  Jung (2024) for two curves. DeLong's method is used by default for the
  full AUC and the bootstrap for partial AUCs; smoothed curves use the
  method that \code{\link{var}} selects for them. The AUC and, by
  default, the numbers of cases and controls are those of the curve (for
  a smoothed curve, the numbers of the curve it was smoothed from).

  Without a ROC curve, or with \code{method="obuchowski"}, the formula
  by Obuchowski \emph{et al.}, 2004 (formulas 2 and 3, p. 1123) is used.
  It uses only the AUC and the number of patients, for the full AUC.
  With \code{method="hanley.mcneil.exp"}, the same formula uses instead the
  variance of Formula 1 with Equation 2 of Hanley and McNeil (1982, pp.
  32--33) for large samples, as \eqn{V} in their Equation 3 (p. 35): with
  \eqn{\kappa}{kappa} controls per case, \code{ncases} times the
  variance is \eqn{(Q_2 - \theta^2) + (Q_1 - \theta^2)/\kappa}{(Q2 -
  theta^2) + (Q1 - theta^2) / kappa}, where \eqn{\theta}{theta} is the AUC
  (0.5 under the null hypothesis) and \eqn{Q_1}{Q1} and \eqn{Q_2}{Q2} are
  those of \code{\link[=var.roc]{var}}.
  AUC is optimized by \code{\link{uniroot}} while \code{sig.level}
  and \code{power} are solved as quadratic equations.

  For the sample size, \code{ncontrols} is deduced from \code{ncases}
  with \code{kappa} (defaults to the ratio of controls to cases of the
  curve, and to 1 without a curve).
}

\section{Confidence interval of one AUC}{
  With \code{width} and one ROC curve or \code{auc1}, no test is
  involved: the sample size is that of the Wald confidence interval of the
  AUC with this half-width (Zhou \emph{et al.}, 2011, Eq. 6.2, p. 195),
  \deqn{ncases = z^2 V / width^2}{ncases = z^2 V / width^2}
  where \eqn{z}{z} is the quantile \eqn{1 - }{1 - }\code{sig.level}\eqn{
  / 2}{ / 2} of the normal distribution, or \eqn{1 - }{1 -
  }\code{sig.level} with \code{alternative="one.sided"}, and \eqn{V}{V} is
  \code{ncases} times the variance of the (partial) AUC with
  \code{method}, as in the previous section. With DeLong's method, this is
  the interval of \code{\link[=confint.auc]{confint}} with
  \code{scale="auc"}. \code{ncontrols} is deduced from \code{ncases} with
  \code{kappa}. The result is given as fractions.
}

\section{Two paired ROC curves power calculation}{
  If two ROC curves are passed to \code{power.roc.test}, the function
  will compute either the required sample size (if \code{power} is supplied),
  the significance level (if \code{sig.level=NULL} and \code{power} is
  supplied) or the power of a test of a difference between to AUCs
  according to the formula by Obuchowski and McClish, 1997
  (formulas 2 and 3, p. 1530). The null hypothesis is that the AUC
  of \code{roc1} is the same than the AUC of \code{roc2}.

  With \code{method="delong"}, \code{"bootstrap"} or \code{"ml"}, the
  variance of the AUC difference estimated from the curves is used for
  both the significance and the power terms, as in Jung (2024), because
  \code{\link{roc.test}} divides by the variance estimated from the data.
  The result does not depend on which curve is \code{roc1}.
  With \code{method="ml"}, the AUCs, variances and covariance are those
  of the bivariate fit of \code{\link{roc.test}}.
  With \code{method="obuchowski"} and binormal parameter lists, the
  variance under the null hypothesis uses the binormal parameters of
  \code{roc1} for both curves (\code{roc1} is the reference), as in
  Obuchowski and McClish (1997), Example 2.

  Paired curves with different missing values (partially paired) are
  compared on all their observations, as in \code{\link{roc.test}}:
  the numbers of cases and controls are those of the observations in
  either curve, and the sample size is for the same proportions of
  observations missing in one curve. With \code{method="obuchowski"},
  the AUCs, variances, covariance and numbers of cases and controls are
  those of the patients in both curves (as with
  \code{paired.na.action = na.omit}).

  For the sample size, \code{ncases} is computed directly from formula 2
  and ncontrols is deduced with \code{kappa} (defaults to the
  ratio of the numbers of controls and cases above).
  \code{sig.level} and \code{power} are solved as quadratic equations.

  The variance and covariance of the ROC curve are computed with the
  \code{\link{var}} and \code{\link{cov}} functions, except with
  \code{method="ml"} (see above). By default, DeLong
  method using the algorithm by Sun and Xu (2014) is used for full
  AUCs and the bootstrap for partial AUCs; smoothed curves use the
  method that \code{\link{cov}} selects for them. It is
  possible to force the use of Obuchowski's variance by specifying
  \code{method="obuchowski"}.

  Alternatively when no empirical ROC curve is known, or if only one is
  available, a list can be passed to \code{power.roc.test}, with the
  contents defined in the \dQuote{Arguments} section. The variance and
  covariance are computed from Table 1 and Equation 4 and 5 of
  Obuchowski and McClish (1997), p. 1530--1531.
}

\section{Two unpaired ROC curves power calculation}{
  For two unpaired ROC curves (see \code{paired}), the same formula is
  used without the covariance (Obuchowski \emph{et al.}, 2004, p. 1124).
  The variances are those of the unpaired test of
  \code{\link{roc.test}}, and by default the method it selects.
  As for paired curves, with \code{method="delong"}, \code{"bootstrap"}
  or \code{"ml"} the variance of the AUC difference estimated from the
  curves is used for both the significance and the power terms, and
  with \code{method="obuchowski"} the variance under the null
  hypothesis uses the binormal parameters of \code{roc1} for both
  curves. \code{method="hanley.mcneil"} is as \code{"delong"}.
  With \code{method="hanley.mcneil.exp"}, the variances are those for
  large samples of the \dQuote{One ROC curve power calculation}
  section, and that under the null hypothesis uses the AUC of
  \code{roc1} for both curves, as Equation 3 of Hanley and McNeil (1982,
  p. 35).

  The curves can have different numbers of cases and controls, although
  Obuchowski and McClish (1997) assume equal numbers: the power
  and the significance level are those of the test of the curves as
  they are, and \code{ncases} and \code{ncontrols} then hold the
  numbers of \code{roc1} and \code{roc2}. With
  \code{method="obuchowski"}, the variance under the null hypothesis
  is then computed from the binormal parameters of \code{roc1} with the
  numbers of cases and controls of each curve.

  The sample size, and the power or significance level of given
  \code{ncases} and \code{ncontrols}, are for a study with the same
  \code{ncases} and \code{ncontrols} for each of the two curves. The variance of each
  curve is scaled with its own number of cases, and \code{kappa}
  defaults to the ratio of controls to cases of \code{roc1}.

  Without ROC curves, \code{auc1} and \code{auc2} are the expected AUCs
  of the two curves, for the same \code{ncases} and \code{ncontrols}
  each, and the AUC under the null hypothesis is \code{auc1} for both.
  With \code{method="hanley.mcneil.exp"}, this is Equation 3 of Hanley
  and McNeil (1982, p. 35). With \code{method="obuchowski"} (default),
  the variances are those of Equation 4 of Obuchowski and McClish
  (1997, p. 1530) with \eqn{B = 1}{B = 1}, which they recommend as
  conservative when \eqn{B}{B} is unknown, and
  \eqn{A = \sqrt{2}\,\Phi^{-1}(\theta)}{A = sqrt(2) * qnorm(theta)} for
  an AUC \eqn{\theta}{theta}, as in their Example 2 (pp. 1539--1540).

  In a list of parameters, \code{rn = 0} and \code{ra = 0} define
  unpaired curves.
}

\section{Non-inferiority and equivalence}{
  With \code{mu}, the power is that of the test of \code{\link{roc.test}}
  against \code{mu}: the difference between the AUCs (or the AUC of one
  curve) minus \code{mu} replaces the difference in the formulas above
  (Chen \emph{et al.}, 2012, Eq. 5). For the non-inferiority of
  \code{roc1} to \code{roc2} by a margin \eqn{\delta > 0}{delta > 0}, use
  \code{alternative="one.sided"} and \code{mu = -delta}. As without
  \code{mu}, the one-sided test is the one in the direction of the
  expected difference, here from \code{mu}.

  With \code{alternative="equivalence"}, the power is that of the two
  one-sided tests of equivalence of \code{\link{roc.test}}, each at
  \code{sig.level}, with the bounds \eqn{\delta_L}{deltaL} and
  \eqn{\delta_U}{deltaU} in \code{mu}: the probability that both reject
  (Phillips, 1990, Eq. 4). As \code{roc.test} compares the statistics to
  the normal distribution,
  \deqn{
    power = \Phi\left(\frac{\delta_U - d}{s} - z\right) -
    \Phi\left(\frac{\delta_L - d}{s} + z\right)
  }{
    power = Phi((deltaU - d) / s - z) - Phi((deltaL - d) / s + z)
  }
  (or 0 if negative), with \eqn{d}{d} the expected difference between
  the AUCs (or the AUC of one curve), \eqn{s}{s} its standard error
  for \code{ncases}, and \eqn{z}{z} the quantile
  \eqn{1 - }{1 - }\code{sig.level} of the normal distribution.
  The sample size and the significance level are found by solving it
  with \code{\link{uniroot}}. There is no sample size (\code{NaN})
  unless \eqn{d}{d} lies within the bounds.

  \code{method="obuchowski"} and \code{"hanley.mcneil.exp"} are not
  available: their variance under the null hypothesis is that of curves
  with the same AUC.
}

\section{Sensitivity and specificity}{
  With expected sensitivities or specificities, or with ROC curves and
  \code{thresholds}, the power is that of tests of binary tests, which
  are positive or negative at a threshold fixed in advance. A
  sensitivity is a proportion of the cases and a specificity a
  proportion of the controls: a call computes \code{ncases} for
  sensitivities, or \code{ncontrols} for specificities. The formula of
  the previous sections (Obuchowski, 1998, T1 and T3, p. 373) is used
  with the following variances for one case or control under the null
  and the alternative hypotheses, where \eqn{\theta}{theta} is a
  sensitivity or specificity:
  \describe{
    \item{One test against \code{mu}}{\eqn{\mu(1 - \mu)}{mu (1 - mu)}
      and \eqn{\theta(1 - \theta)}{theta (1 - theta)} (Obuchowski,
      1998, p. 377).}
    \item{Two unpaired tests}{\eqn{2\bar\theta(1 -
      \bar\theta)}{2 m (1 - m)} with \eqn{\bar\theta}{m} the mean of
      \eqn{\theta_1}{theta1} and \eqn{\theta_2}{theta2}, and
      \eqn{\theta_1(1 - \theta_1) + \theta_2(1 - \theta_2)}{theta1 (1 -
      theta1) + theta2 (1 - theta2)} (Obuchowski, 1998, Eq. 4.2, p.
      378), without continuity correction, as
      \code{\link{power.prop.test}}. \code{ncases} or \code{ncontrols}
      is the number for each test. With different numbers
      \eqn{n_1}{n1} and \eqn{n_2}{n2} for the two tests, the number of
      the formula is \eqn{n = 2 n_1 n_2 / (n_1 + n_2)}{n = 2 n1 n2 / (n1
      + n2)}, so that \eqn{n_2 = n n_1 / (2 n_1 - n)}{n2 = n n1 / (2 n1 -
      n)} (Obuchowski, 1998, Eq. 4.3, p. 378, applied here to the
      number without continuity correction). This is \code{NaN} when
      \eqn{n_1}{n1} is too small for any \eqn{n_2}{n2}.}
    \item{Two paired tests}{for McNemar's test,
      \eqn{\psi}{psi} and \eqn{\psi - (\theta_1 - \theta_2)^2}{psi -
      (theta1 - theta2)^2}, where \eqn{\psi}{psi} is the
      \code{disagreement} (Connor, 1987, Eq. 3, p. 208). It ranges from
      \eqn{|\theta_1 - \theta_2|}{|theta1 - theta2|} for the highest
      agreement possible to the smaller of \eqn{\theta_1 +
      \theta_2}{theta1 + theta2} and \eqn{2 - \theta_1 - \theta_2}{2 -
      theta1 - theta2}, and is \eqn{\theta_1(1 - \theta_2) + \theta_2(1
      - \theta_1)}{theta1 (1 - theta2) + theta2 (1 - theta1)} for
      independent tests, a conservative choice when it is unknown (p.
      210).}
  }
  These are the tests of \code{\link{prop.test}} (one test against
  \code{mu}, and two unpaired tests) and of \code{\link{mcnemar.test}}
  (two paired tests), both with \code{correct=FALSE}.
  \code{alternative="equivalence"} is not available, nor \code{mu} for
  two tests.

  With \code{width}, no test is involved: the sample size is that of
  the Wald confidence interval of one sensitivity or specificity with
  this half-width, \eqn{z^2\theta(1 - \theta) / width^2}{z^2 theta (1 -
  theta) / width^2}, where \eqn{z}{z} is the quantile \eqn{1 -
  }{1 - }\code{sig.level}\eqn{ / 2}{ / 2} of the normal distribution, or
  \eqn{1 - }{1 - }\code{sig.level} with \code{alternative="one.sided"}
  (Buderer, 1996, p. 897).

  With \code{prevalence}, the total number of patients \code{n} is
  \code{ncases} divided by the prevalence, or \code{ncontrols} divided
  by 1 minus the prevalence (Buderer, 1996, p. 898). For both a
  sensitivity and a specificity, use the larger \code{n} of the two
  calls.

  With ROC curves, the sensitivities or specificities are those of the
  curves at \code{thresholds}. Paired curves are compared on the
  patients in both curves, with their observed proportion of
  disagreement. The thresholds must not have been chosen on the same
  data (such as the \dQuote{best} threshold of
  \code{\link{coords}}): the sensitivity and specificity would be
  optimistic. By default, the power is that of the numbers of cases or
  controls of the curves, those of each curve if they are unpaired.
  Smoothed curves have no thresholds. The result is given as fractions.
}

\section{AUC specification}{
  For a partial AUC, pass an \code{auc} object from \code{\link{auc}}
  instead of a curve. With a curve, the \dQuote{auc} field of the curve is
  used, or the partial AUC arguments in \code{\dots}, depending on
  \code{reuse.auc}: this is superseded (see \link{all_in_one_calls}).

  Corrected partial AUCs (\code{partial.auc.correct=TRUE}) are not
  supported.

  Two curves with different AUC specifications are compared with a
  warning, as in \code{\link{roc.test}}, except with
  \code{method="obuchowski"}: its null hypothesis is defined only for
  the same AUC specification in both curves.
}

\value{
  An object of class \code{power.htest} (such as that given by
  \code{\link{power.t.test}}) with the supplied and computed values.
  Its \code{method} names the test of \code{\link{roc.test}} whose
  power is computed, or Obuchowski's method, or Hanley and McNeil's
  method with the exponential model (\code{method="hanley.mcneil.exp"}),
  or the test of the sensitivities or specificities, or the confidence
  interval.
}

\section{Acknowledgements}{
  The authors would like to thank Christophe Combescure and Anne-Sophie
  Jannot for their help with the implementation of this section of the package.
}

\references{
  Nancy M. Fenn Buderer (1996) ``Statistical methodology: I.
  Incorporating the prevalence of disease into the sample size
  calculation for sensitivity and specificity''. \emph{Academic
  Emergency Medicine} \bold{3}, 895--900. DOI:
  \doi{10.1111/j.1553-2712.1996.tb03538.x}.

  Weijie Chen, Nicholas A. Petrick and Berkman Sahiner (2012)
  ``Hypothesis testing in noninferiority and equivalence MRMC ROC
  studies''. \emph{Academic Radiology} \bold{19}, 1158--1165. DOI:
  \doi{10.1016/j.acra.2012.04.011}.

  Robert J. Connor (1987) ``Sample size for testing differences in
  proportions for the paired-sample design''. \emph{Biometrics}
  \bold{43}, 207--211. DOI: \doi{10.2307/2531961}.

  Elizabeth R. DeLong, David M. DeLong and Daniel L. Clarke-Pearson (1988)
  ``Comparing the areas under two or more correlated receiver operating
  characteristic curves: a nonparametric approach''. \emph{Biometrics}
  \bold{44}, 837--845. DOI: \doi{10.2307/2531595}.

  James A. Hanley and Barbara J. McNeil (1982) ``The meaning and use of
  the area under a receiver operating characteristic (ROC) curve''.
  \emph{Radiology} \bold{143}, 29--36. DOI:
  \doi{10.1148/radiology.143.1.7063747}.

  Sin-Ho Jung (2024) ``Sample size calculation for comparing two ROC
  curves''. \emph{Pharmaceutical Statistics} \bold{23}, 557--569. DOI:
  \doi{10.1002/pst.2371}.

  Nancy A. Obuchowski (1998) ``Sample size calculations in studies of
  test accuracy''. \emph{Statistical Methods in Medical Research}
  \bold{7}, 371--392. DOI: \doi{10.1177/096228029800700405}.

  Nancy A. Obuchowski and Donna K. McClish (1997) ``Sample size
  determination for diagnostic accuracy studies involving binormal ROC
  curve indices''. \emph{Statistics in Medicine} \bold{16}, 1529--1542.
  DOI:
  \doi{10.1002/(SICI)1097-0258(19970715)16:13<1529::AID-SIM565>3.0.CO;2-H}.

  Nancy A. Obuchowski, Michael L. Lieber and Frank H. Wians, Jr. (2004)
  ``ROC Curves in Clinical Chemistry: Uses, Misuses, and Possible
  Solutions''. \emph{Clinical Chemistry} \bold{50}, 1118--1125. DOI:
  \doi{10.1373/clinchem.2004.031823}.

  Kem F. Phillips (1990) ``Power of the two one-sided tests procedure in
  bioequivalence''. \emph{Journal of Pharmacokinetics and
  Biopharmaceutics} \bold{18}, 137--144. DOI: \doi{10.1007/BF01063556}.

  Xu Sun and Weichao Xu (2014) ``Fast Implementation of DeLong's Algorithm
  for Comparing the Areas Under Correlated Receiver Operating
  Characteristic Curves''. \emph{IEEE Signal Processing Letters}
  \bold{21}, 1389--1393. DOI: \doi{10.1109/LSP.2014.2337313}.

  Xiao H. Zhou and Constantine A. Gatsonis (1996) ``A simple method for
  comparing correlated ROC curves using incomplete data''.
  \emph{Statistics in Medicine} \bold{15}, 1687--1693. DOI:
  \doi{10.1002/(SICI)1097-0258(19960815)15:15<1687::AID-SIM324>3.0.CO;2-S}.

  Xiao-Hua Zhou, Nancy A. Obuchowski and Donna K. McClish (2011)
  \emph{Statistical Methods in Diagnostic Medicine}, 2nd edition. Wiley,
  Hoboken. DOI: \doi{10.1002/9780470906514}.
}

\seealso{
 \code{\link{roc}}, \code{\link{roc.test}}
}
\examples{
data(aSAH)

roc1 <- roc(aSAH$outcome, aSAH$s100b)
roc2 <- roc(aSAH$outcome, aSAH$wfns)

#### One ROC curve ####

# Power of roc.test(roc1)
power.roc.test(roc1)

# With the formula of Obuchowski et al. (2004)
power.roc.test(roc1, method = "obuchowski")
# Same as:
power.roc.test(ncases = 41, ncontrols = 72, auc1 = as.numeric(auc(roc1)))

# Sample size
power.roc.test(roc1, power = 0.95)

# Significance level
power.roc.test(roc1, power = 0.95, sig.level = NULL)

# Sample size to estimate the AUC within 0.05 with a 95\% confidence interval
power.roc.test(roc1, width = 0.05)

# Example of Zhou et al. (2011): 46 cases and 46 controls to estimate an
# expected AUC of 0.8 within 0.1
power.roc.test(auc1 = 0.8, width = 0.1)

# Detectable AUC, without a ROC curve
power.roc.test(ncases = 41, ncontrols = 72, sig.level = 0.05, power = 0.95)


#### Two ROC curves ####

# Power, with DeLong variance (default)
power.roc.test(roc1, roc2)

# Sample size
power.roc.test(roc1, roc2, power = 0.9)

# Significance level
power.roc.test(roc1, roc2, power = 0.9, sig.level = NULL)

# With Obuchowski variance
power.roc.test(roc1, roc2, method = "obuchowski")

# Sample size of two unpaired curves of expected AUCs 0.825 and 0.9:
# about 176 cases and 176 controls for each curve in Table III of Hanley
# and McNeil (1982)
power.roc.test(auc1 = 0.825, auc2 = 0.9, power = 0.8, alternative = "one.sided",
               method = "hanley.mcneil.exp")
power.roc.test(auc1 = 0.825, auc2 = 0.9, power = 0.8, alternative = "one.sided")

# Sample size to show that roc2 is not worse than roc1 by more than 0.05
power.roc.test(roc2, roc1, power = 0.9, alternative = "one.sided", mu = -0.05)

# Power to show that the AUCs differ by less than 0.15
power.roc.test(roc1, roc2, alternative = "equivalence", mu = 0.15)

# Sample size of each test if they are done on different patients
power.roc.test(roc1, roc2, power = 0.9, paired = FALSE)

# Partial AUC, given as auc objects, with bootstrap variance by default
pauc1 <- auc(roc1, partial.auc = c(1, 0.9))
pauc2 <- auc(roc2, partial.auc = c(1, 0.9))
\dontrun{
power.roc.test(pauc1, pauc2)}\dontshow{
power.roc.test(pauc1, pauc2, boot.n = 10)}
power.roc.test(pauc1, pauc2, method = "obuchowski")


#### Sensitivity and specificity ####

# Cases to show that a sensitivity expected at 0.8 is above 0.7
power.roc.test(sensitivity1 = 0.8, mu = 0.7, power = 0.8)

# Cases with each of two unpaired tests of sensitivities 0.8 and 0.7
power.roc.test(sensitivity1 = 0.8, sensitivity2 = 0.7, power = 0.8)

# Cases with both tests, if they disagree on 20\% of them
power.roc.test(sensitivity1 = 0.8, sensitivity2 = 0.7, disagreement = 0.2,
               power = 0.8)

# Example of Buderer (1996): 173 patients to estimate a sensitivity of
# 0.9 within 0.1 with a prevalence of 20\%, and 62 for a specificity of 0.85
power.roc.test(sensitivity1 = 0.9, width = 0.1, prevalence = 0.2)
power.roc.test(specificity1 = 0.85, width = 0.1, prevalence = 0.2)

# With ROC curves: power of McNemar's test of the sensitivities of
# S100B at 0.2 and of the WFNS score at 3
power.roc.test(roc1, roc2, thresholds = list(0.2, "3"))

# Controls to estimate the specificity of S100B at 0.2 within 0.05
power.roc.test(roc1, thresholds = 0.2, rate = "specificity", width = 0.05)

#### With only binormal parameters ####
# Example 2 of Obuchowski and McClish (1997): with kappa = 1, the paper
# requires 240 patients in total (120 cases and 120 controls).
ob.params <- list(A1 = 2.6, B1 = 1, A2 = 1.9, B2 = 1, rn = 0.6, ra = 0.6,
                  FPR11 = 0, FPR12 = 0.2, FPR21 = 0, FPR22 = 0.2, delta = 0.037)
power.roc.test(ob.params, power = 0.8, sig.level = 0.05)
}

\keyword{univar}
\keyword{nonparametric}
\keyword{utilities}
\keyword{roc}
