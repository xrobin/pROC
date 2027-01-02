\encoding{UTF-8}
\name{clustered_roc}
\alias{clustered_roc}
\alias{clustered_roc.default}
\alias{clustered_roc.formula}

\title{
  Build a ROC curve from several observations per patient
}
\description{
  This function builds the ROC curve of clustered data: several
  observations of the same patient (such as eyes, lesions or repeated
  measures), or of any other unit, which are not independent.
}
\usage{
clustered_roc(...)
\S3method{clustered_roc}{formula}(formula, data, ..., cluster, subset, na.action)
\S3method{clustered_roc}{default}(response, predictor, cluster, levels,
  percent = FALSE, na.rm = TRUE, direction = c("auto", "<", ">"),
  quiet = FALSE, ...)
}

\arguments{
  \item{response}{a factor, numeric or character vector of responses, one
    for each observation, as in \code{\link{roc}}. The observations of a
    patient can have different responses.
  }
  \item{predictor}{a \code{numeric} or \code{\link{ordered}} vector of the
    same length as \code{response}, as in \code{\link{roc}}.
  }
  \item{cluster}{the patient (or other cluster) of each observation: a
    vector or factor of the same length as \code{response}. In the formula
    method, it is evaluated in \code{data}, as \code{subset} is. An
    observation without a cluster (\code{NA}) is a missing value.
  }
  \item{formula}{a formula of the type \code{response~predictor}. With
    several predictors (\code{response~predictor1+predictor2}), a named
    list of curves is returned.
  }
  \item{data}{a data.frame containing the variables in the
    formula and the \code{cluster}. See \code{\link{model.frame}} for more
    details.}
  \item{subset, na.action}{see \code{\link{model.frame}}. Missing values
    are kept by default, and removed according to \code{na.rm}.}
  \item{levels, percent, na.rm, direction, quiet}{as in
    \code{\link{roc}}.}
  \item{\dots}{in the formula method, the arguments of the default method
    from \code{levels} on. Any other argument is an error.
  }
}

\details{
  The curve has the points and the AUC that \code{\link{roc}} gives for the
  same observations: each one counts once, whatever its cluster. What the
  clusters change is the variance, and so the confidence intervals and the
  tests. Those of \code{\link{roc}} assume independent observations, and are
  often too optimistic with several observations per patient.

  Two observations are in the same cluster if they have the same value of
  \code{cluster}. Observations of different clusters must be independent.
  If each patient has an identifier only within a center, for instance, use
  \code{cluster = paste(center, patient)}.

  The functions that describe the curve are available:
  \code{\link[=plot.roc]{plot}}, \code{\link[=lines.roc]{lines}},
  \code{\link{ggroc}} and what they can be completed with,
  \code{\link{auc}}, \code{\link{coords}}, \code{\link{roc_convex_hull}},
  \code{\link{aupr}}, \code{\link{auprg}} and \code{\link{average_roc}}.
}

\section{Variance, confidence intervals and tests}{
  \code{\link[=var.roc]{var}}, \code{\link[=cov.roc]{cov}},
  \code{\link[=confint.roc]{confint}} and \code{\link{roc.test}} take the
  clusters into account. With \code{method="delong"}, the default for the
  AUC, they use the extension of DeLong's method to clustered data of
  Obuchowski (1997, Equations 4 to 6, pp. 570--571): the placements of the
  observations are summed over each cluster, and the clusters are the
  independent units. With one observation per cluster, it is DeLong's
  method. It is \code{NA} if fewer than two clusters have cases, or
  controls. It relies on a large number of clusters: with few of them, the
  confidence intervals can be too narrow.

  The bootstrap draws clusters with all their observations (Rutter, 2000;
  Obuchowski and Bullen, 2018, p. 19). With \code{boot.stratified=TRUE}, the
  default, the clusters with at least one case and the clusters without any
  are drawn separately, so that each replicate has the same number of both as
  the original sample (Rutter, 2000, p. 415). With
  \code{boot.stratified=FALSE}, they are drawn together. The number of cases
  and controls varies between the replicates either way. The bootstrap is
  available for everything it is with the curves of \code{\link{roc}}:
  partial AUC, sensitivities, specificities, thresholds, coordinates and
  areas under the precision-recall curves. As the above, it relies on a large
  number of clusters.

  With \code{method="asymptotic"}, the intervals of \dQuote{thresholds} in
  \code{\link[=confint.roc]{confint}}, and of \dQuote{coords} at thresholds,
  are computed without bootstrap. The sensitivity at a fixed threshold is a
  proportion of the cases, and the specificity of the controls. The variance
  of the sensitivity \eqn{Se} is (Zhou \emph{et al.}, 2011, Equation 4.22, p.
  111)
  \deqn{\frac{1}{I (I - 1)} \sum_i \left(\frac{N_i}{\bar{N}}\right)^2 (Se_i - Se)^2}{sum_i (N_i / mean(N))^2 (Se_i - Se)^2 / (I (I - 1))}
  with \eqn{I} the number of clusters with cases, \eqn{N_i}{N_i} the number
  of cases of cluster \eqn{i} and \eqn{Se_i}{Se_i} the sensitivity in that
  cluster. That of the specificity is the same with the controls. The
  interval is normal on the scale given by \code{scale}: \dQuote{auc} (the
  default), the sensitivity or specificity itself, can be too narrow with few
  clusters or close to 0 and 1, where \dQuote{logit} is better. A sensitivity
  or specificity of 0 or 1 has a null variance, and an interval of null width.

  The methods that assume independent observations are not available.
}

\section{Smoothed curves}{
  \code{\link[=smooth.roc]{smooth}} gives the same smoothed curve as for a
  curve of \code{\link{roc}}. Its variance, confidence intervals and tests
  take the clusters into account.

  With \code{method="binormal"} (the default), they are computed by default
  with \code{method="ml"}: the variance-covariance matrix of the parameters
  \eqn{a} and \eqn{b} is the robust one of Toledano and Gatsonis (1996,
  Equation 4, p. 1812), \eqn{I^{-1} (\sum_i u_i u_i^T) I^{-1}}{I^-1 (sum_i
  u_i u_i') I^-1}, with \eqn{I} the expected information and
  \eqn{u_i}{u_i} the sum of the scores of the observations of cluster
  \eqn{i}. For two paired curves, which are fitted separately, \eqn{u_i}{u_i}
  holds the scores of both. It is \code{NA} if fewer than two clusters have
  cases, or controls, and relies on a large number of clusters.

  The bootstrap draws clusters and smooths the curve of each replicate again
  (Zhou \emph{et al.}, 2011, p. 188). It is the only method for the other
  smoothings. With \code{method="proper"} it is slow: for the full AUC, the
  sensitivities and the specificities, it only runs with
  \code{method="bootstrap"}.
}

\section{Comparison of clustered curves}{
  Two curves are paired if they have the same observations of the same
  clusters (see \code{\link{are.paired}}). If the predictor of one of them
  is missing for some observations, they are compared on the
  observations of both curves by default
  (\code{paired.na.action = na.omit}). The bootstrap can use all the
  observations of each curve (\code{paired.na.action = na.pass}).
  They are unpaired if they have no cluster in common.

  Otherwise, the curves are neither paired nor independent, and cannot be
  compared: this is an error, as is the comparison with a curve of
  \code{\link{roc}}. Use \code{paired = FALSE} if you know that they hold
  different patients, for instance if the patients of two studies were both
  numbered from 1.
}

\value{
  If the data contained any \code{NA} value and \code{na.rm=FALSE},
  \code{NA} is returned, and \code{NaN} with infinite values of the
  predictor. Otherwise, a list of class
  \code{c("clustered.roc", "basic.roc")} with the fields of a
  \code{\link{roc}} curve, and:
  \item{cluster}{the cluster of each observation of \code{predictor} and
    \code{response}.}
  \item{original.cluster}{the clusters as passed in argument.}

  The AUC in \code{auc} is a numeric of class
  \code{c("clustered.auc", "basic.auc", "numeric")}.
  \code{\link[=smooth.roc]{smooth}} returns a curve of class
  \code{c("clustered.smooth.roc", "basic.roc")}.

  The curve is not of class \code{"roc"}: a function written for
  independent observations does not take it by mistake.
}

\references{
  Nancy A. Obuchowski (1997) ``Nonparametric analysis of clustered ROC
  curve data''. \emph{Biometrics} \bold{53}, 567--578.
  DOI: \doi{10.2307/2533958}.

  Nancy A. Obuchowski and Jennifer A. Bullen (2018) ``Receiver operating
  characteristic (ROC) curves: review of methods with applications in
  diagnostic medicine''. \emph{Physics in Medicine & Biology} \bold{63},
  07TR01. DOI: \doi{10.1088/1361-6560/aab4b1}.

  Carolyn M. Rutter (2000) ``Bootstrap estimation of diagnostic accuracy
  with patient-clustered data''. \emph{Academic Radiology} \bold{7},
  413--419. DOI: \doi{10.1016/S1076-6332(00)80381-5}.

  Alicia Y. Toledano and Constantine Gatsonis (1996) ``Ordinal regression
  methodology for ROC curves derived from correlated data''.
  \emph{Statistics in Medicine} \bold{15}, 1807--1826. DOI:
  \doi{10.1002/(SICI)1097-0258(19960830)15:16<1807::AID-SIM333>3.0.CO;2-U}.

  Xiao-Hua Zhou, Nancy A. Obuchowski and Donna K. McClish (2011)
  \emph{Statistical Methods in Diagnostic Medicine}, 2nd edition. Wiley.
  DOI: \doi{10.1002/9780470906514}.
}

\seealso{
  \code{\link{roc}}, \code{\link{auc}}, \code{\link{coords}},
  \code{\link[=plot.roc]{plot}}, \code{\link[=confint.roc]{confint}},
  \code{\link{roc.test}}, \code{\link[=smooth.roc]{smooth}}
}

\examples{
# Three lesions in each of 40 patients: the lesions of a patient are alike
set.seed(42)
lesions <- data.frame(patient = rep(1:40, each = 3))
lesions$malignant <- rbinom(120, 1, runif(40)[lesions$patient])
lesions$marker <- rnorm(40)[lesions$patient] + rnorm(120, sd = 0.5) + lesions$malignant
lesions$score <- lesions$marker + rnorm(120, sd = 0.5)

curve <- clustered_roc(malignant ~ marker, data = lesions, cluster = patient)
curve

# or
clustered_roc(lesions$malignant, lesions$marker, lesions$patient)

coords(curve, "best")
plot(curve)

confint(curve)
confint(curve, "se", specificities = c(0.5, 0.9), boot.n = 100) # reduced for speed
# as if the lesions were independent: too narrow
confint(roc(malignant ~ marker, data = lesions))

# Two markers of the same lesions
curves <- clustered_roc(malignant ~ marker + score, data = lesions, cluster = patient)
roc.test(curves$marker, curves$score)

# The sensitivity and the specificity at a threshold
confint(curve, "thresholds", thresholds = 1, method = "asymptotic", scale = "logit")

# Binormal smoothing
confint(smooth(curve))
}

\keyword{univar}
\keyword{nonparametric}
\keyword{utilities}
\keyword{roc}
