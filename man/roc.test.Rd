\encoding{UTF-8}
\name{roc.test}
\alias{roc.test}
\alias{roc.test.default}
\alias{roc.test.roc}
\alias{roc.test.formula}
\alias{roc.test.auc}
\alias{roc.test.aupr}
\alias{roc.test.auprg}
\alias{roc.test.smooth.roc}
\alias{roc.test.list}

\title{
  Test one or more ROC curves
}
\description{
  This function tests one ROC curve against the absence of
  discrimination, or compares two ROC curves or a list of two or more,
  correlated (paired) or uncorrelated (unpaired). The DeLong, unbiased,
  bootstrap and ML methods test the (partial) AUC: that of one curve against its
  value without discrimination, the difference between two curves, or
  contrasts of the AUCs of a list of curves. The Venkatraman method tests
  if two curves are perfectly superposed, and Metz and Kronman's method
  if one binormal curve is the chance line, or if two paired, or two or
  more unpaired, binormal curves have the same parameters. The sensitivity and specificity
  methods test if the sensitivity (respectively specificity) of two ROC
  curves are different at the given level of specificity (respectively
  sensitivity), as does the ML method of two binormal or proper curves
  when a \code{specificity} or \code{sensitivity} is given.
}
\usage{
# roc.test(...)
\S3method{roc.test}{roc}(roc1, roc2, method=c("delong", "bootstrap",
"venkatraman", "sensitivity", "specificity", "ml", "metz.kronman",
"unbiased", "hanley.mcneil", "hanley.mcneil.exp"),
sensitivity = NULL,
specificity = NULL, alternative = c("two.sided", "less", "greater",
"equivalence"), mu = NULL, paired=NULL, reuse.auc=TRUE, boot.n=2000,
boot.stratified=TRUE, ties.method="random",
progress = getOption("pROCProgress", interactive()),
parallel=FALSE, conf.level=0.95, cl = NULL, paired.na.action = NULL, ...)
\S3method{roc.test}{auc}(roc1, roc2, ...)
\S3method{roc.test}{smooth.roc}(roc1, roc2, ...)
\S3method{roc.test}{aupr}(roc1, roc2, method="bootstrap",
alternative = c("two.sided", "less", "greater", "equivalence"), mu = NULL,
paired=NULL, boot.n=2000,
boot.stratified=TRUE, progress = getOption("pROCProgress", interactive()),
conf.level=0.95, cl = NULL, paired.na.action = NULL, ...)
\S3method{roc.test}{auprg}(roc1, roc2, method="bootstrap",
alternative = c("two.sided", "less", "greater", "equivalence"), mu = NULL,
paired=NULL, boot.n=2000,
boot.stratified=TRUE, progress = getOption("pROCProgress", interactive()),
conf.level=0.95, cl = NULL, paired.na.action = NULL, ...)
\S3method{roc.test}{list}(rocs, contrast=NULL, method=c("delong", "bootstrap", "ml",
"metz.kronman", "unbiased"),
alternative = c("two.sided", "less", "greater", "equivalence"), mu = NULL,
paired=NULL, boot.n=2000,
boot.stratified=TRUE, progress = getOption("pROCProgress", interactive()),
conf.level=0.95, cl = NULL, paired.na.action = NULL, ...)
\S3method{roc.test}{formula}(formula, data, ..., subset, na.action)
\S3method{roc.test}{default}(response, predictor1, predictor2=NULL,
na.rm=TRUE, method=NULL, paired=TRUE, ..., weights=NULL)
}

\arguments{
  \item{roc1, roc2}{the ROC curve to test, or the two ROC curves to
	compare. Either \dQuote{\link{roc}}, \dQuote{\link{auc}} or
	\dQuote{\link{smooth.roc}} objects (types can be mixed).
	If \code{roc2} is omitted, \code{roc1} is tested alone (see the
	\dQuote{Test of one ROC curve} section).
	Or one or two \dQuote{\link{aupr}}, or one or two
	\dQuote{\link{auprg}} objects
	(see the \dQuote{Areas under the precision-recall and
	precision-recall-gain curves} section).
  }
  \item{rocs}{a list of two or more ROC curves, as
    \dQuote{\link{roc}}, \dQuote{\link{auc}} or
    \dQuote{\link{smooth.roc}} objects, or as \dQuote{\link{aupr}}
    objects only or \dQuote{\link{auprg}} objects only. Paired curves
    must share their response.
  }
  \item{contrast}{the contrasts of the AUCs (with
    \code{method="metz.kronman"}, of the binormal parameters) to test
    against 0 (or \code{mu}): a numeric
    vector with one coefficient per curve in \code{rocs}, or a matrix
    with one such row per contrast. If \code{NULL} (default), the
    equality of all the AUCs (or binormal parameters) is tested.
  }
  \item{response}{a vector or factor, as for the \link{roc} function.
    The default and formula methods, which build the curves, are
    superseded: build them with \code{\link{roc}} first (see
    \link{all_in_one_calls}).}
  \item{predictor1}{a numeric or ordered vector as for the \link{roc} function, or
  a matrix or data.frame with predictors two columns.
    Superseded, like \code{response}.}
  \item{predictor2}{only if predictor1 was a vector, the second
    predictor as a numeric vector. If omitted, the curve of
    \code{predictor1} is tested alone. Superseded, like \code{response}.
  }
  \item{formula}{a formula of the type response~predictor1+predictor2,
    or response~predictor to test one curve.
  	Additional arguments  \code{data}, \code{subset} and \code{na.action}
	 are supported, see \code{\link{model.frame}} for more details.
    Superseded, like \code{response}.
  }
  \item{data}{a matrix or data.frame containing the variables in the
    formula. See \code{\link{model.frame}} for more details.
    Superseded, like \code{response}.}
  \item{subset, na.action}{arguments for \code{\link{model.frame}},
    used with \code{formula} and \code{data} to build the \code{\link{roc}} curves.
    Superseded, like \code{response}.
  }
  \item{weights}{observation weights, see \code{\link{roc}} (default method
    only). Superseded, like \code{response}.}
  \item{na.rm}{if \code{TRUE}, the observations with \code{NA} values
    in the response or in either predictor will be removed before the
    two curves are built (only when \code{predictor1} and
    \code{predictor2} are vectors). Setting it to \code{FALSE} does not
    keep the \code{NA}s: \code{\link{roc}} still removes them from each
    curve, and a paired test then re-pairs the curves (see Details).
    Superseded, like \code{response}.
  }
  \item{method}{the method to use, either \dQuote{delong},
    \dQuote{bootstrap}, \dQuote{venkatraman}, \dQuote{sensitivity},
    \dQuote{specificity}, \dQuote{ml}, \dQuote{metz.kronman},
    \dQuote{unbiased}, \dQuote{hanley.mcneil} or \dQuote{hanley.mcneil.exp}. It can be abbreviated, as long as it is not
    ambiguous (\dQuote{s}, \dQuote{m} and \dQuote{h} are not sufficient). If omitted, the
	appropriate method is selected as explained in details.
  }
  \item{sensitivity, specificity}{if \code{method="sensitivity"} or
    \code{method="specificity"}, the respective level where the test
    must be assessed as a numeric of length 1. With \code{method="ml"}
    or without a \code{method}, giving one of them tests the two curves
    at that level instead of their AUC. On the scale of the curves
    (\code{percent}). }
  \item{alternative}{specifies the alternative hypothesis. Either of
    \dQuote{two.sided}, \dQuote{less}, \dQuote{greater} or
    \dQuote{equivalence} (see the \dQuote{Non-inferiority and
    equivalence} section). The first letter is
    sufficient. Default: \dQuote{two.sided}. Only \dQuote{two.sided} is available
    with \code{method="venkatraman"} and \code{"metz.kronman"}, and with several contrasts;
    \dQuote{equivalence} is not available with \code{method="ml"} at a
    given \code{sensitivity} or \code{specificity}.
  }
  \item{mu}{the value under the null hypothesis of the difference
    between the AUCs of \code{roc1} and \code{roc2}, of the
    \code{contrast}, or of the AUC of a single curve, on the scale of
    \code{roc1} (or of the first curve of a list). If \code{NULL}
    (default), 0, or for a single curve its value without discrimination.
    With \code{alternative="equivalence"}, the lower and upper
    equivalence bounds, or a single value \eqn{\delta}{delta} for the bounds
    \eqn{-|\delta|}{-|delta|} and \eqn{|\delta|}{|delta|}. Not available with
    \code{method="venkatraman"} and \code{"metz.kronman"}, with
    \code{method="ml"} at a given \code{sensitivity} or
    \code{specificity}, and with several contrasts.
  }
  \item{paired}{a logical indicating whether you want a paired roc.test.
    If \code{NULL}, the paired status will be auto-detected by \code{\link{are.paired}}.
    \code{TRUE} requires curves that can be paired (see Details), and
    \code{FALSE} treats the curves as unpaired. The curves of a list are
    paired if they all are; if only some are, they are all tested as
    unpaired. Does not apply to the test of one curve.
  }
  \item{paired.na.action}{for paired curves, a function (or its name)
    that chooses the patients compared (see \code{\link{na.action}}). It
    is applied to a data frame with a row per patient of any of the
    curves, the class of the patient in its first column, and a column
    per curve, \code{NA} where the curve lacks the patient.
    \code{\link{na.pass}} compares all the observations of
    partially paired curves (with different missing values),
    \code{\link{na.omit}} only those of the patients in every curve, and
    \code{\link{na.fail}} stops if a curve lacks a patient that another
    curve has. If a curve loses patients, every curve is built again on
    those left. \code{NULL} (default) is \code{\link{na.omit}}, with a
    message if it removes patients, for \code{method="unbiased"}, and
    \code{\link{na.pass}} otherwise.
    Ignored for unpaired curves.
  }
  \item{reuse.auc}{if \code{TRUE} (default) and the \dQuote{roc} objects
    contain an \dQuote{auc} field, re-use these specifications for the
    test. See the \emph{AUC specification} section for more details.
    Superseded: pass an \code{auc} object instead (see
    \link{all_in_one_calls}).

  }
  \item{boot.n}{for \code{method="bootstrap"}, \code{"sensitivity"},
    \code{"specificity"} and \code{"venkatraman"} only: the number of
    bootstrap replicates or permutations. Default: \var{2000}.
  }
  \item{boot.stratified}{for \code{method="bootstrap"},
    \code{"sensitivity"} and \code{"specificity"} only:
    should the bootstrap be stratified (same number 
    of cases/controls in each replicate than in the original sample) or
    not. Ignored with \code{method="venkatraman"}. Default: \var{TRUE}.
  }
  \item{ties.method}{for \code{method="venkatraman"} only: argument for
    \code{\link{rank}} specifying how ties are handled. Defaults to
    \dQuote{random}. With paired curves, the ties of both
    predictors are broken with the same random order of the observations,
    so that identical predictors give identical ranks. No random numbers
    are drawn when there are no ties. The test is designed for continuous
    predictors: with many ties, the p-value depends on the random
    tie-breaking (Venkatraman and Begg, 1996, section 5).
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
  \item{conf.level}{the width of the confidence interval as [0,1], never
    in percent, used for any calculated CI. Default: 0.95, resulting in a
    95\% CI.}
  \item{\dots}{further arguments passed to or from other methods.
    Superseded (see \link{all_in_one_calls}): arguments for
    \code{\link{auc}}, and, with \code{roc.test.default} and
    \code{roc.test.formula}, arguments for \code{\link{roc}} and
    \code{roc.test.roc}. Not used with a list
    of curves.
  }
}

\details{
  The curves are given as \dQuote{\link{roc}}, \dQuote{\link{auc}} or
  \dQuote{\link{smooth.roc}} objects: two of them, a list of two or
  more, or a single one (see the \dQuote{Test of one ROC curve}
  section).

  The \dQuote{delong}, \dQuote{unbiased}, \dQuote{bootstrap},
  \dQuote{ml}, \dQuote{hanley.mcneil} and \dQuote{hanley.mcneil.exp}
  methods test the AUC, \dQuote{venkatraman} and
  \dQuote{metz.kronman} the ROC curves themselves, and
  \dQuote{sensitivity} and \dQuote{specificity} one point of the curves,
  as \dQuote{ml} when \code{sensitivity} or \code{specificity} is given
  (see the \dQuote{Computation details} section below). Only the first
  six and \dQuote{metz.kronman} are available for one curve, and only
  the first four and \dQuote{metz.kronman} for a list of curves.

  If \code{method} is not provided, it is the first that applies of:
  \enumerate{
    \item \dQuote{ml} for unpaired curves all smoothed with
    \code{method="binormal"} or \code{"proper"} (the latter with a full
    AUC), a single such
    curve, or two paired curves smoothed with \code{method="binormal"};
    \item \dQuote{bootstrap} for other partial AUCs and smoothed curves, for curves with
    observation weights and for curves with different \code{direction};
    \item \dQuote{delong}.
  }
  If a \code{sensitivity} or \code{specificity} is given instead, it
  is \dQuote{ml} for two curves smoothed with
  \code{method="binormal"} or \code{"proper"}, and
  \dQuote{sensitivity} or \dQuote{specificity} for other curves. A
  curve smoothed with \code{method="proper"} is only tested with
  \dQuote{ml} by default.
  No method is selected for paired curves of which one is smoothed with
  \code{method="proper"}: they have no \dQuote{ml} method, and the
  bootstrap, which fits the curves again at each replicate, can take
  hours. It must be requested with \code{method="bootstrap"}.
  \dQuote{delong}, \dQuote{unbiased} and \dQuote{venkatraman} do not
  support partial AUCs, smoothed curves nor observation weights,
  \dQuote{unbiased} does not support partially paired curves (but by
  default compares the patients in every curve), and \dQuote{ml} only supports the AUC of
  binormal and the full AUC of proper smoothed curves if they are unpaired, and the AUC of two
  binormal smoothed curves if they are paired; at a given
  \code{sensitivity} or \code{specificity}, it only supports two such
  curves. \dQuote{metz.kronman} only
  supports curves smoothed with \code{method="binormal"}, unpaired if
  there are more than two. \dQuote{hanley.mcneil} and
  \dQuote{hanley.mcneil.exp} only support the full AUC of unpaired
  curves that are not smoothed and have no observation weights.
  \dQuote{delong}, \dQuote{unbiased} and
  \dQuote{venkatraman} ignore the \code{direction} of the curves: with
  different directions the comparison is spurious (a warning is issued
  but the comparison is enforced).

  The \code{alternative} is on the AUC of a single curve, compared to
  its value without discrimination, on the difference between the AUC of
  roc1 and that of roc2, or on the \code{contrast} of a list of curves:
  with \code{alternative="less"}, that the AUC of the single curve is
  smaller than without discrimination, that the AUC of roc1 is smaller
  than the AUC of roc2, or that the \code{contrast} is smaller than 0.
  \code{mu} replaces these null values of 0 and without discrimination.

  If the \code{paired} argument is not provided, the
  \code{\link{are.paired}} function is employed to detect the paired
  status of the ROC curves, and a message tells the result. The detection
  only shows that the curves can be paired: use \code{paired=FALSE} for
  independent samples that have the same \code{response}, for which a
  paired test is not valid. Curves built with \code{controls} and
  \code{cases} are not paired automatically: with the same numbers of
  controls and cases as given (missing values included), a warning is
  given and \code{paired=TRUE} pairs them by position. The curves built
  by the superseded \code{roc.test.default} and \code{roc.test.formula} share their
  response and are paired.

  Paired curves with different missing values (partially paired)
  are compared on all their observations (see the \dQuote{Computation
  details} section), except with \code{method="venkatraman"}, which
  compares the observations of the patients in both curves only
  (as with \code{paired.na.action = na.omit}), and, by default,
  \code{method="unbiased"} (see \code{paired.na.action}): the test
  and the \code{estimate} then refer to these curves, returned as
  \code{roc1} and \code{roc2}.

  For \link[=smooth.roc]{smoothed ROC curves}, smoothing is performed again at each
  bootstrap replicate with the parameters originally provided.
  For paired curves, the bootstrap resamples the patients, with their
  observations in each curve: those of partially paired curves are
  resampled with the patients they lack in one curve.
  If a density smoothing was performed with numeric
  \code{density.cases} or \code{density.controls} the bootstrap cannot
  be performed and an error is issued.
}

\section{Test of one ROC curve}{
  A single curve is tested against the absence of discrimination: with
  \eqn{\theta} its AUC and \var{S} the variance of \eqn{\theta} (see
  \code{\link[=var.roc]{var}}),
  \deqn{
    Z=\frac{\theta - \theta_0}{\sqrt{S}}
  }{
    Z=(\theta - \theta0) / sqrt(S)
  }
  is compared to the normal distribution (DeLong \emph{et al.}, 1988,
  p. 841, with \dQuote{delong} and \dQuote{unbiased}; as the parameters
  of the curve in Dorfman and Alf, 1969, p. 493--494, with
  \dQuote{ml}; as the confidence interval of Hanley and McNeil, 1982,
  p. 34, with \dQuote{hanley.mcneil}
  and \dQuote{hanley.mcneil.exp}). It is named \var{D} with \code{method="bootstrap"}.
  \eqn{\theta_0}{\theta0} is 0.5 (50 with \code{percent=TRUE}), or for a
  partial AUC the area under the diagonal in the same region (0.5 if
  \code{partial.auc.correct=TRUE}), unless \code{mu} is given. The contrasts of a list of curves
  are tested against 0 instead: a contrast on one curve of a list is not
  this test.

  With \code{method="metz.kronman"}, the curve is tested against the
  chance line instead, whose binormal parameters (see
  \code{\link[=smooth.roc]{smooth}}) are \eqn{a = 0} and
  \eqn{b = 1} (Metz and Kronman, 1980, Eq. 2). With \var{d} the vector
  \eqn{(a, b - 1)} and \var{S} the variance-covariance matrix of \var{a}
  and \var{b} (see \code{\link[=vcov.smooth.roc]{vcov}}),
  \deqn{
    X^2=d'S^{-1}d
  }{
    X^2=d' S^-1 d
  }
  is compared to the chi-square distribution with 2 degrees of freedom.
  A curve with an AUC of 0.5 is not the chance line unless
  \eqn{b = 1}. With 50 controls and cases, it rejects more often than
  the significance level (p. 233). The remainder of this section does
  not apply.

  \code{conf.int} is the confidence interval of \eqn{\theta},
  \eqn{\theta \pm z \sqrt{S}}{\theta +/- z sqrt(S)}, so that it agrees
  with the p-value. With \code{method="delong"}, \code{"unbiased"}, \code{"ml"},
  \code{"hanley.mcneil"} or \code{"hanley.mcneil.exp"} and a
  two-sided alternative, it is the interval of \code{\link[=confint.roc]{confint}} with
  \code{scale="auc"}, without truncation; with the bootstrap,
  \code{confint} takes the percentiles instead.

  With \code{direction="auto"}, \code{\link{roc}} selects the direction
  from the data, and a one-sided test is not valid: set the
  \code{direction} explicitly for a one-sided test.

  The AUC of a curve smoothed with \code{method="proper"} cannot be
  lower than 0.5: only \code{alternative="greater"} is meaningful, and
  the normal approximation is doubtful for an AUC close to 0.5.

  An AUC of 0 or 1 has a null variance: the statistic is infinite.
}

\section{Areas under the precision-recall and precision-recall-gain curves}{
  With \dQuote{\link{aupr}} or \dQuote{\link{auprg}} objects, the
  areas under the precision-recall or precision-recall-gain curves are
  tested instead of the AUCs, with \code{method="bootstrap"} only: the
  difference between two areas of the same kind, the contrasts of a list
  of such areas, or one area. The statistics are computed as for the
  AUC, on the areas of the bootstrap replicates.

  One area is tested against its value without discrimination: 0 for
  the area under the precision-recall-gain curve, where the precision
  gain is 0, and the prevalence
  for the area under the precision-recall curve, which is approximately
  that of a random classifier (Keilwagen \emph{et al.}, 2014).

  Both areas depend on the prevalence (see \code{\link{confint.roc}} for
  the bootstrap). Without discrimination, the area under the
  precision-recall curve is about the prevalence: for unpaired curves
  with different prevalences, the difference of these areas also
  reflects the difference of prevalence.
}

\section{Non-inferiority and equivalence}{
  With \code{mu}, the difference \eqn{d}{d} between the AUCs (or the
  contrast, or the AUC of one curve) is tested against \code{mu}
  instead of 0: the statistic is \eqn{(d - \mu) / s}{(d - mu) / s}, with
  \eqn{s}{s} the standard error of \eqn{d}{d} of the method (Liu
  \emph{et al.}, 2006, p. 1222; Chen \emph{et al.}, 2012, Eq. 1).
  The non-inferiority of \code{roc1} to \code{roc2} by a margin
  \eqn{\delta > 0}{delta > 0} (\eqn{H_0: d \le -\delta}{H0: d <= -delta})
  is tested with \code{alternative="greater"} and
  \code{mu = -delta}.

  With \code{alternative="equivalence"}, \code{mu} holds the
  equivalence bounds \eqn{\delta_L < \delta_U}{deltaL < deltaU}, and the
  two one-sided tests (TOST) of \eqn{H_0: d \le \delta_L}{H0: d <= deltaL}
  and of \eqn{H_0: d \ge \delta_U}{H0: d >= deltaU} are performed:
  equivalence is concluded if both are rejected (Liu \emph{et al.}, 2006,
  p. 1222). The p-value is the larger of the two, and the statistic is
  that of the same test. \code{conf.int} is the two-sided interval at
  \code{conf.level}: it lies within the bounds when the p-value is below
  \eqn{(1 - }{(1 - }\code{conf.level}\eqn{) / 2}{) / 2}. The interval
  that matches a test at level \eqn{\alpha}{alpha} is the
  \eqn{1 - 2\alpha}{1 - 2 alpha} one (\code{conf.level = 0.9} for
  \eqn{\alpha = 0.05}{alpha = 0.05}; Liu \emph{et al.}, 2006, p. 1226).

  The margin must be set before the data are seen (Chen \emph{et al.},
  2012, p. 1163). Liu \emph{et al.} (2006, pp. 1227, 1230 and
  1233--1234) report a type I error rate above the nominal level for
  DeLong's test with correlated predictors (0.5 or more) and a large
  AUC, with ordinal data, and most with skewed data.
  See \code{\link{power.roc.test}} for the sample size.
}

\section{AUC specification}{
  For a partial AUC, pass an \code{auc} object from \code{\link{auc}}
  instead of a curve. With a curve, the \dQuote{auc} field of the curve is
  used, or the partial AUC arguments in \code{\dots}, depending on
  \code{reuse.auc}: this is superseded (see \link{all_in_one_calls}).

  The tests of Venkatraman and of Metz and Kronman compare the whole
  curves: they fail with an error if a curve has a partial AUC specification.
}


\section{Computation details}{
  This section describes the comparison of two curves and of a list of
  curves; see the \dQuote{Test of one ROC curve} section for a single
  curve.

  With \code{method="bootstrap"}, the processing is done as follow:
  \enumerate{
    \item \code{boot.n} bootstrap replicates are drawn from the
    data. If \code{boot.stratified} is \var{TRUE}, each replicate contains
    exactly the same number of controls and cases than the original
    sample, otherwise if \var{FALSE} the numbers can vary.
    \item for each bootstrap replicate, the AUC of the two ROC curves
    are computed and the difference is stored.
    \item The following formula is used:
    \deqn{D=\frac{AUC1-AUC2}{s}}{D=(AUC1-AUC2)/s}
    where s is the standard deviation of
    the bootstrap differences and AUC1 and AUC2 the AUC of the two
    (original) ROC curves.
    \item \var{D} is then compared to the normal distribution,
    according to the value of \code{alternative}.
    \item The confidence interval is \eqn{AUC1-AUC2 \pm z s}{AUC1-AUC2 +/- z s},
    with \var{z} the quantile of the normal distribution, so that it
    agrees with the p-value.
  }

  See also the Bootstrap section in
  \link[=pROC-package]{this package's documentation}.

  With \code{method="delong"}, the processing is done as described in
  DeLong \emph{et al.} (1988) for paired ROC curves, using the algorithm
  of Sun and Xu (2014). For unpaired ROC curves, the statistic
  \deqn{
    D=\frac{\theta^r - \theta^s}{\sqrt{S^r + S^s}}
  }{
    D=(\theta^r - \theta^s) / sqrt(S^r + S^s)
  }
  is compared to the normal distribution (Hanley and McNeil, 1983).
  With \code{method="hanley.mcneil"} and \code{"hanley.mcneil.exp"}, the
  same statistic, named \var{Z}, uses the variances of
  \code{\link[=var.roc]{var}} with these methods (Hanley and McNeil, 1982,
  Formula 1; Hanley and McNeil, 1983, Equations 1 and 3 with
  \eqn{r = 0}).
  With different missing values in paired curves, the AUC and the
  variance of each curve are those of all its observations, and the
  covariance of two curves is computed from the placements of the
  patients in both (Zhou and Gatsonis, 1996, p. 1690).

  With \code{method="unbiased"}, the processing is that of
  \code{method="delong"} with the unbiased variances and covariance of
  Tcheuko \emph{et al.} (2016) (see \code{\link{var}} and
  \code{\link[=cov.roc]{cov}}). The variance of a difference or of a
  contrast can then be negative, mostly in very small samples: its
  statistic and p-value are then \code{NaN} or \code{NA}.

  With \code{method="ml"}, the variances \eqn{V^r}{V^r} and
  \eqn{V^s}{V^s} of the AUC of the two curves are computed as described in
  \code{\link{var}}, and the Wald statistic
  \deqn{
    Z=\frac{\theta^r - \theta^s}{\sqrt{V^r + V^s}}
  }{
    Z=(\theta^r - \theta^s) / sqrt(V^r + V^s)
  }
  is compared to the normal distribution (as the parameters of the curve
  in Dorfman and Alf, 1969, p. 494; Pesce and Metz, 2007, p. 822).

  For two paired curves, \code{method="ml"} fits the bivariate binormal
  model of Metz \emph{et al.} (1998) to the two predictors together: the
  pairs of results of the controls, and those of the cases, follow a
  bivariate normal distribution (after an unknown monotone
  transformation of each predictor), each with its own correlation
  (Zhai and Chakraborty, 2017, Eqs. 14--15 and p. 2220). The model is
  fitted by maximum likelihood to the categories of binormal smoothing
  (see \code{\link[=smooth.roc]{smooth}}) of the two predictors, with
  the method of scoring. Ratings are merged into these categories as
  well, so the estimates can differ from those of programs that fit
  every rating category. The correlations are at most 0.9999 in
  absolute value: if the likelihood still increases at this bound, which
  can happen when no two controls (or no two cases) are ordered
  differently by the two predictors, the fit is that at the bound, with
  a warning.
  With different missing values in the two
  curves, the observations of only one predictor follow its own binormal
  model, and their log-likelihood is added to that of the paired
  observations (Metz \emph{et al.}, 1998, Eq. 3); the categories of
  each predictor are those of all its observations. The Wald statistic
  \deqn{
    Z=\frac{\theta^r - \theta^s}{\sqrt{V^r + V^s - 2 C^{rs}}}
  }{
    Z=(\theta^r - \theta^s) / sqrt(V^r + V^s - 2 C^rs)
  }
  is compared to the normal distribution (Metz \emph{et al.}, 1998,
  p. 120, with the opposite sign; Jiang \emph{et al.}, 1996, Eqs. 8--10,
  p. 747, for partial AUCs). The AUCs, their variances and their covariance
  \eqn{C^{rs}}{C^rs} (see \code{\link[=cov.roc]{cov}}) are those of this
  fit: the AUCs tested and returned as \code{estimate} differ slightly
  from those of the two curves, which are fitted separately. If the
  variance of one of the two curves is undefined (see
  \code{\link{var}}), the pair is not fitted: \code{estimate} holds the
  AUCs of the two curves, and the statistic is \code{NA}. The type I
  error rate of this test can differ from the nominal level with highly
  correlated predictors and few controls or cases (Metz \emph{et al.},
  1998, p. 118): a warning is issued when a correlation is above 0.9
  with 50 controls or cases or less, or above 0.85 with 40 or less.

  With \code{method="metz.kronman"}, the binormal parameters \var{a} and
  \var{b} of the two curves (see \code{\link[=smooth.roc]{smooth}}) are
  compared together (Metz and Kronman, 1980, Eq. 5). With
  \var{d} the vector of their differences \eqn{(a^r - a^s, b^r - b^s)}{(a^r -
  a^s, b^r - b^s)}, and \var{W} the sum of the variance-covariance
  matrices (the inverse of the expected information, as for the variance
  of the AUC in \code{\link{var}}) of \var{a} and \var{b} of the two
  curves, the statistic
  \deqn{
    X^2=d'W^{-1}d
  }{
    X^2=d' W^-1 d
  }
  is compared to the chi-square distribution with 2 degrees of
  freedom. With 50 controls and
  cases, it rejects much less often than the significance level for
  high curves (pp. 233 and 237).

  This test requires independent data (p. 220). For two paired curves,
  \var{a}, \var{b} and their variance-covariance matrix are those of the
  bivariate binormal fit described above for \code{method="ml"}, and
  \var{W} is the variance-covariance matrix of the differences, which
  includes the covariances between the parameters of the two curves. This
  is the bivariate chi-square test of the CORROC2 program of Metz, and
  that of ROCKIT for partially paired curves (Metz \emph{et al.}, 1998,
  p. 113).

  For a list of \var{k} ROC curves, with \eqn{\theta} the vector
  of their AUCs, \var{S} its covariance matrix (see
  \code{\link[=cov.roc]{cov}}) and \var{L} the \code{contrast},
  DeLong \emph{et al.} (1988, p. 841) is applied. With
  \code{method="bootstrap"}, \var{S} is the covariance matrix of the
  (partial) AUCs of the \code{boot.n} bootstrap replicates, so that the
  test of two curves is the bootstrap test above. Unpaired curves are
  independent: with \code{method="delong"}, \code{"unbiased"} and \code{"ml"} \var{S}
  only holds their variances, and with \code{method="bootstrap"} each
  curve is resampled separately. With one contrast,
  \deqn{
    Z=\frac{L\theta}{\sqrt{LSL'}}
  }{
    Z=L\theta / sqrt(LSL')
  }
  is compared to the normal distribution, and \code{conf.int} is the
  confidence interval of \eqn{L\theta}. With several contrasts,
  \deqn{
    X^2=(L\theta)'(LSL')^{-1}(L\theta)
  }{
    X^2=(L\theta)' (LSL')^-1 (L\theta)
  }
  is compared to the chi-square distribution with the rank of
  \eqn{LSL'} as degrees of freedom (Equation 5). The default
  \code{contrast} is the \eqn{k-1} differences between successive
  curves. A contrast without variance, for instance between curves that
  rank the observations identically, gives a statistic of 0 if it is 0
  and an infinite statistic otherwise, as for two curves.

  With \code{method="metz.kronman"}, each contrast of a list of \var{k}
  binormal curves is tested on \var{a} and on \var{b}
  together: \eqn{\theta} holds \var{a} and \var{b} of each curve,
  \var{S} their variance-covariance matrices, and \var{L} each
  contrast twice, once for \var{a} and once for \var{b}. \eqn{X^2} is
  always computed, with 2 degrees of freedom per linearly independent
  contrast. The default \code{contrast} gives the test of \var{k}
  curves of Metz and Kronman (1980, Eq. 8), with \eqn{2(k-1)} degrees of
  freedom. For two paired curves, \eqn{\theta} and \var{S} are those of
  their bivariate binormal fit. A single contrast gives the statistic of their Equation 10,
  with 2 degrees of freedom, which suits a contrast chosen before seeing the
  data: for a \emph{post-hoc} contrast, Metz and Kronman compare it to
  the chi-square distribution with the \eqn{2(k-1)} degrees of freedom
  of the overall test (p. 226). Contrasts that compare curves have
  coefficients that sum to 0.

  With \code{method="venkatraman"}, the processing is done as described
  in Venkatraman and Begg (1996) (for paired ROC curves) and Venkatraman
  (2000) (for unpaired ROC curves) with \code{boot.n} permutation of
  sample ranks (ties broken at random, see \code{ties.method}). For consistency reasons, the same argument \code{boot.n} as
  in bootstrap defines the number of permutations to execute,
  even though no bootstrap is performed.

  For \code{method="specificity"}, the test assesses if the sensitivity of
  the ROC curves are different at the level of specificity given by the
  \code{specificity} argument, which must be a numeric of length 1. Bootstrap is employed as with \code{method="bootstrap"}
  and \code{boot.n} and \code{boot.stratified} are available. This is
  identical to the test proposed by Pepe \emph{et al.} (2009).
  The \code{method="sensitivity"} is very similar, but assesses if the specificity of
  the ROC curves are different at the level of sensitivity given by the
  \code{sensitivity} argument.

  With \code{method="ml"} and a \code{specificity}, the sensitivities
  of two curves smoothed with \code{method="binormal"} are compared at
  that specificity on the scale of normal deviates, where their
  distribution is more symmetric (McNeil and Hanley, 1984, p. 141).
  With \var{a} and \var{b} the binormal parameters of a curve (see
  \code{\link[=smooth.roc]{smooth}}) and \eqn{z = \Phi^{-1}(1 -
  specificity)}{z = qnorm(1 - specificity)}, the deviate of its
  sensitivity is \eqn{u = a + b z}, with variance
  \eqn{V = var(a) + z^2 var(b) + 2 z cov(a, b)} (their Eqs. 2--3, whose
  deviates have the opposite sign). The statistic
  \deqn{
    Z=\frac{u^r - u^s}{\sqrt{V^r + V^s - 2 C^{rs}}}
  }{
    Z=(u^r - u^s) / sqrt(V^r + V^s - 2 C^rs)
  }
  is compared to the normal distribution (their Eqs. 4--5). The
  covariance \eqn{C^{rs}}{C^rs} of the two deviates is 0 for unpaired
  curves. For paired curves, the parameters, their variances and their
  covariances between the curves are those of the bivariate binormal
  fit described above, as in the CORROC2 program of Metz. With a
  \code{sensitivity}, the specificities are compared in the same way
  on their deviates \eqn{(a - \Phi^{-1}(sensitivity)) / b}{(a -
  qnorm(sensitivity)) / b}, whose variances (Ma and Hall, 1993, p. 194)
  and covariance derive from those of the parameters by the delta
  method. For unpaired curves smoothed with \code{method="proper"},
  the deviates and their variances are those of the \dQuote{ml}
  intervals of \code{\link[=confint.roc]{confint}}, with the same
  warnings: the variance can be too small, and the p-value with it,
  when the log-likelihood is flat in one direction. \code{estimate}
  holds the sensitivities (or specificities) of the fit. The test is not
  that of their difference on its own scale: no \code{conf.int} is
  returned, and \code{mu} is not available.
}

\section{Warnings}{
  Curves with different \dQuote{auc} specifications or different
  smoothing parameters are compared as they are, with a warning.
  Smoothing arguments are compared as they were given (see
  \code{smoothing.args} in the Value section of
  \code{\link[=smooth.roc]{smooth}}): an explicit default value or an
  abbreviation (such as \code{kernel="e"} for \code{"epanechnikov"})
  counts as a difference. To smooth curves the same way, call
  \code{\link[=smooth.roc]{smooth}} on each of them with the same
  arguments rather than using \code{roc(\dots, smooth=TRUE)}, where the
  arguments meant for other functions (such as plot) also reach the
  smoothing.

  Bootstrap replicates without an area are ignored, with a warning: those
  without a case or control observation, which can happen with
  \code{boot.stratified=FALSE} and a large imbalance between cases and
  controls, and those without enough points for smoothing.

  When all the curves have an \code{\link{auc}} of 1 (or 100\%), their
  variances and covariances are estimated as null and the p-value of
  a difference is always 1. This result is misleading, and comes with a warning.
}

\value{
  A list of class "htest" with following content:
  \item{p.value}{the p-value of the test.}
  \item{statistic}{the value of the Z (\code{method="delong"} and
    \code{"unbiased"}, paired curves or one curve, \code{method="ml"},
    \code{"hanley.mcneil"} and \code{"hanley.mcneil.exp"}), D
    (\code{method="delong"} and \code{"unbiased"} with unpaired curves,
    \code{method="bootstrap"}, \code{"sensitivity"} and
    \code{"specificity"}), E (\code{method="venkatraman"}) or X-squared
    (\code{method="metz.kronman"}) statistics.
    For a list of curves, Z or D as above with one contrast, and
    X-squared with several or with \code{method="metz.kronman"}.
    With \code{alternative="equivalence"}, that of the one-sided test
    with the larger p-value.
  }
  \item{conf.int}{the confidence interval of the difference or contrast tested,
    or of the AUC of one curve
    (not returned with \code{method="venkatraman"} or \code{"metz.kronman"}, with \code{method="ml"} at a
    given \code{sensitivity} or \code{specificity}, or with several contrasts). Has an attribute \code{conf.level} specifying the level of the test.
    Two-sided with \code{alternative="equivalence"}.}
  \item{alternative}{the alternative hypothesis.}
  \item{method}{a character string describing the test, such as
    \dQuote{DeLong's test for one ROC curve},
    \dQuote{DeLong's test for two correlated ROC curves} (if
    \code{method="delong"} with paired curves) or
    \dQuote{Bootstrap test for two ROC curves} (if
    \code{method="bootstrap"} with unpaired curves).
  }
  \item{null.value}{the expected value of the statistic under the null
    hypothesis: \code{mu}, or 0 for a difference or a contrast and the AUC without
    discrimination for one curve (see the \dQuote{Test of one ROC
    curve} section). The two bounds with \code{alternative="equivalence"}. With \code{method="metz.kronman"} and one curve,
    the parameters \var{a} and \var{b} of the chance line. Not returned
    with several contrasts, or for a list of curves with
    \code{method="metz.kronman"}.}
  \item{estimate}{the AUC of the ROC curve or curves (with two paired curves,
    the curves rebuilt on the observations complete in both, see
    Details), or the specificities (at a given \code{sensitivity}) or
    sensitivities (at a given \code{specificity}) of the two curves, or the binormal parameters \var{a} and \var{b} of
    the curves (\code{method="metz.kronman"}). Not returned with \code{method="venkatraman"}.}
  \item{data.name}{the names of the data that was used.}
  \item{roc1, roc2}{the ROC curve that was tested (\code{roc1} only),
    or the two ROC curves that were compared (with paired
    curves, rebuilt on the observations complete in both, see Details).}
  \item{parameter}{for \code{method="bootstrap"}, \code{"sensitivity"}
    and \code{"specificity"}: the values of the \code{boot.n} and
    \code{boot.stratified} arguments. For \code{method="venkatraman"}: the
    value of \code{boot.n}. For \code{method="metz.kronman"}: the degrees of
    freedom. For a list of curves with several contrasts: also the
    degrees of freedom.
  }
  \item{rocs, contrast}{for a list of curves: the ROC curves that were
    compared, and the matrix of contrasts that was tested.}
}

\section{Acknowledgements}{
  We would like to thank E. S. Venkatraman and Colin B. Begg for their
  support in the implementation of their test.
}

\references{
  Weijie Chen, Nicholas A. Petrick and Berkman Sahiner (2012)
  ``Hypothesis testing in noninferiority and equivalence MRMC ROC
  studies''. \emph{Academic Radiology} \bold{19}, 1158--1165. DOI:
  \doi{10.1016/j.acra.2012.04.011}.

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

  James A. Hanley and Barbara J. McNeil (1983) ``A method of comparing the
  areas under receiver operating characteristic curves derived from the
  same cases''. \emph{Radiology} \bold{148}, 839--843. DOI:
  \doi{10.1148/radiology.148.3.6878708}.

  Yulei Jiang, Charles E. Metz and Robert M. Nishikawa (1996) ``A receiver
  operating characteristic partial area index for highly sensitive
  diagnostic tests''. \emph{Radiology} \bold{201}, 745--750. DOI:
  \doi{10.1148/radiology.201.3.8939225}.

  Jens Keilwagen, Ivo Grosse and Jan Grau (2014) ``Area under
  Precision-Recall Curves for Weighted and Unweighted Data''.
  \emph{PLoS ONE} \bold{9}, e92209.
  DOI: \doi{10.1371/journal.pone.0092209}.

  Jen-Pei Liu, Mi-Chia Ma, Chin-yu Wu and Jia-Yen Tai (2006) ``Tests of
  equivalence and non-inferiority for diagnostic accuracy based on the
  paired areas under ROC curves''. \emph{Statistics in Medicine}
  \bold{25}, 1219--1238. DOI: \doi{10.1002/sim.2358}.

  Guangqin Ma and W. J. Hall (1993) ``Confidence bands for receiver
  operating characteristic curves''. \emph{Medical Decision Making}
  \bold{13}, 191--197. DOI: \doi{10.1177/0272989X9301300304}.

  Barbara J. McNeil and James A. Hanley (1984) ``Statistical approaches
  to the analysis of receiver operating characteristic (ROC) curves''.
  \emph{Medical Decision Making} \bold{4}, 137--150.
  DOI: \doi{10.1177/0272989X8400400203}.

  Charles E. Metz and Helen B. Kronman (1980) ``Statistical significance
  tests for binormal ROC curves''. \emph{Journal of Mathematical
  Psychology} \bold{22}, 218--243.
  DOI: \doi{10.1016/0022-2496(80)90020-6}.

  Charles E. Metz, Benjamin A. Herman and Cheryl A. Roe (1998)
  ``Statistical comparison of two ROC-curve estimates obtained from
  partially-paired datasets''. \emph{Medical Decision Making}
  \bold{18}, 110--121. DOI: \doi{10.1177/0272989X9801800118}.

  Margaret Pepe, Gary Longton and Holly Janes (2009) ``Estimation and
  Comparison of Receiver Operating Characteristic Curves''. \emph{The
  Stata Journal} \bold{9}, 1--16. DOI: \doi{10.1177/1536867X0900900101}.

  Lorenzo L. Pesce and Charles E. Metz (2007) ``Reliable and
  computationally efficient maximum-likelihood estimation of "proper"
  binormal ROC curves''. \emph{Academic Radiology} \bold{14}, 814--829.
  DOI: \doi{10.1016/j.acra.2007.03.012}.

  Xavier Robin, Natacha Turck, Alexandre Hainard, \emph{et al.}
  (2009) ``Combination of protein biomarkers''. \emph{useR! 2009}, Rennes.
  \url{https://www.r-project.org/nosvn/conferences/useR-2009/abstracts/user_author.html}.

  Xavier Robin, Natacha Turck, Alexandre Hainard, \emph{et al.}
  (2011) ``pROC: an open-source package for R and S+ to analyze and
  compare ROC curves''. \emph{BMC Bioinformatics} \bold{12}, 77.
  DOI: \doi{10.1186/1471-2105-12-77}.

  Xu Sun and Weichao Xu (2014) ``Fast Implementation of DeLong's Algorithm
  for Comparing the Areas Under Correlated Receiver Operating
  Characteristic Curves''. \emph{IEEE Signal Processing Letters}
  \bold{21}, 1389--1393. DOI: \doi{10.1109/LSP.2014.2337313}.

  Lucas Tcheuko, Brandon Gallas and Frank Samuelson (2016) ``Using
  ANOVA/random-effects variance estimates to compute a two-sample
  U-statistic of order (1,1) estimate of variance''. \emph{Journal of
  Statistical Theory and Practice} \bold{10}, 87--99. DOI:
  \doi{10.1080/15598608.2015.1077759}.

  E. S. Venkatraman and Colin B. Begg (1996) ``A distribution-free
  procedure for comparing receiver operating characteristic curves from
  a paired experiment''. \emph{Biometrika} \bold{83}, 835--848.
  DOI: \doi{10.1093/biomet/83.4.835}.

  E. S. Venkatraman (2000) ``A Permutation Test to Compare Receiver
  Operating Characteristic Curves''. \emph{Biometrics} \bold{56},
  1134--1138. DOI: \doi{10.1111/j.0006-341X.2000.01134.x}.

  Xuetong Zhai and Dev P. Chakraborty (2017) ``A bivariate contaminated
  binormal model for robust fitting of proper ROC curves to a pair of
  correlated, possibly degenerate, ROC datasets''. \emph{Medical
  Physics} \bold{44}, 2207--2222. DOI: \doi{10.1002/mp.12263}.

  Xiao H. Zhou and Constantine A. Gatsonis (1996) ``A simple method for
  comparing correlated ROC curves using incomplete data''.
  \emph{Statistics in Medicine} \bold{15}, 1687--1693. DOI:
  \doi{10.1002/(SICI)1097-0258(19960815)15:15<1687::AID-SIM324>3.0.CO;2-S}.
}

\seealso{
  \code{\link{roc}}, \code{\link{power.roc.test}},
  \code{\link{roc.test.multiclass.roc}}
}

\examples{
data(aSAH)
roc1 <- roc(aSAH$outcome, aSAH$s100b)
roc2 <- roc(aSAH$outcome, aSAH$wfns)

# One curve: is the AUC different from 0.5?
roc.test(roc1)

# Two curves: DeLong's test, the default
roc.test(roc1, roc2)

# One-sided: AUC of roc1 is lower than AUC of roc2
roc.test(roc1, roc2, alternative = "less")

# Non-inferiority: the AUC of roc2 is not lower than that of roc1 by more
# than 0.05
roc.test(roc2, roc1, alternative = "greater", mu = -0.05)

# Equivalence: the difference is between -0.1 and 0.1
roc.test(roc1, roc2, alternative = "equivalence", mu = 0.1)

# From an AUC, without smoothing
roc.test(auc(roc1), roc2)

# Force an unpaired test
roc.test(roc1, roc2, paired = FALSE)

# More than two paired curves: are all the AUCs equal?
rocs <- list(s100b = roc1, wfns = roc2, ndka = roc(aSAH$outcome, aSAH$ndka))
roc.test(rocs)
# One contrast: s100b against the mean of the other two
roc.test(rocs, contrast = c(1, -0.5, -0.5))
# Several contrasts, one per row
roc.test(rocs, contrast = rbind(c(1, -1, 0), c(1, 0, -1)))
# Partial AUCs are bootstrapped
paucs <- lapply(rocs, auc, partial.auc = c(1, 0.8))
\dontrun{
roc.test(paucs)}\dontshow{
roc.test(paucs, boot.n = 10)}

# Bootstrap
\dontrun{
roc.test(roc1, roc2, method = "bootstrap")}\dontshow{
roc.test(roc1, roc2, method = "bootstrap", boot.n = 10)}

# Unpaired binormal or proper smoothed curves: ML method
male <- aSAH$gender == "Male"
roc.test(smooth(roc(aSAH$outcome[male], aSAH$s100b[male])),
         smooth(roc(aSAH$outcome[!male], aSAH$s100b[!male])))

# Do they have the same binormal parameters a and b?
roc.test(smooth(roc(aSAH$outcome[male], aSAH$s100b[male])),
         smooth(roc(aSAH$outcome[!male], aSAH$s100b[!male])),
         method = "metz.kronman")

# Is the first one different from the chance line (a = 0 and b = 1)?
roc.test(smooth(roc(aSAH$outcome[male], aSAH$s100b[male])),
         method = "metz.kronman")

# Two paired binormal smoothed curves: ML method
roc.test(smooth(roc1), smooth(roc2))
roc.test(smooth(roc1), smooth(roc2), method = "metz.kronman")
# Do they have the same sensitivity at 90\% specificity?
roc.test(smooth(roc1), smooth(roc2), specificity = 0.9)

# Other smoothed curves are bootstrapped, and smoothing is redone at each
# replicate
\dontrun{
roc.test(smooth(roc1, method = "density"), smooth(roc(aSAH$outcome, aSAH$ndka), method = "density"))}\dontshow{
roc.test(smooth(roc1, method = "density"), smooth(roc(aSAH$outcome, aSAH$ndka), method = "density"), boot.n = 10)}

# So is the partial AUC, given as auc objects
pauc1 <- auc(roc1, partial.auc = c(1, 0.8), partial.auc.focus = "se")
pauc2 <- auc(roc2, partial.auc = c(1, 0.8), partial.auc.focus = "se")
\dontrun{
roc.test(pauc1, pauc2)}\dontshow{
roc.test(pauc1, pauc2, boot.n = 10)}

# Comparison of the whole ROC curves, or at a given specificity
\dontrun{
roc.test(roc1, roc2, method = "venkatraman")
roc.test(roc1, roc2, method = "specificity", specificity = 0.9)}\dontshow{
roc.test(roc1, roc2, method = "venkatraman", boot.n = 10)
roc.test(roc1, roc2, method = "specificity", specificity = 0.9, boot.n = 10)}
}

\keyword{multivariate}
\keyword{nonparametric}
\keyword{utilities}
\keyword{htest}
\keyword{roc}
