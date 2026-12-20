\encoding{UTF-8}
\name{delong_placements}
\alias{delong_placements}
\alias{delong_placements.roc}
\alias{delong_placements.auc}
\alias{delong_placements.list}

\title{
  DeLong's placements of the observations of ROC curves
}
\description{
  This function returns the placements (Hanley and Hajian-Tilaki,
  1997) behind DeLong's variance and covariance of the AUC, tied to the
  observations of the data, for one ROC curve or several paired curves.
}
\usage{
delong_placements(x, ...)
\S3method{delong_placements}{roc}(x, ...)
\S3method{delong_placements}{auc}(x, ...)
\S3method{delong_placements}{list}(x, ...)
}

\arguments{
  \item{x}{a \dQuote{roc} object from the \code{\link{roc}} function,
    its full \dQuote{auc} object from the \code{\link{auc}} function, or
    a list of these, which must be paired.
  }
  \item{\dots}{for \dQuote{roc} and \dQuote{auc} objects, more of
    them: \code{delong_placements(x, \dots)} is the same as
    \code{delong_placements(list(x, \dots))}. Ignored, with a warning,
    for a list.}
}

\details{
  The placement of a case is the share of the controls below it, and
  that of a control the share of the cases above it, ties counting half
  (Hanley and Hajian-Tilaki, 1997, pp. 51--52). They are the \eqn{X}-
  and \eqn{Y}-components \eqn{V_{10}}{V10} and \eqn{V_{01}}{V01} of
  DeLong et al. (1988, p. 840), computed with the algorithm of Sun and
  Xu (2014). \dQuote{Below} and \dQuote{above}
  follow the \code{direction} of the curve: the mean of the placements
  of the cases and that of the controls are both the AUC. The
  placements are proportions in [0, 1], also for curves with
  \code{percent = TRUE}, and they are those of the full curve, also if
  it holds a partial AUC.

  Pepe (2003, pp. 105--106) defines the placement value of a case the
  other way round, as the share of the controls above it: it is one
  minus the placement of the case here. The placement value of a
  control is its placement here. Pepe counts ties in full.

  With a list, the curves are paired as in \code{\link{cov}(x, paired =
  TRUE)}, keeping the patients that only some curves hold (partially
  paired curves). Curves built from \code{controls} and \code{cases}
  are paired on the order of their observations. For curves that hold
  the same patients, the DeLong covariance matrix of the AUCs is the
  sum of the covariance matrices of the placements of the cases and of
  the controls, each divided by its number of rows (see the examples).
}

\section{Unsupported curves}{
  Placements are not available for smoothed curves, partial AUCs,
  multiclass curves, and curves with observation weights.
}

\value{
  For one curve, a \code{data.frame} with a row per observation of the
  curve and the following columns:
  \item{observation}{the index of the observation in the response and
    predictor given to \code{\link{roc}} (in the data after
    \code{subset} and \code{na.action} with the formula method), or in
    \code{c(controls, cases)}.}
  \item{status}{a factor with levels \dQuote{control} and
    \dQuote{case}.}
  \item{predictor}{the value of the predictor.}
  \item{placement}{the placement.}
  The AUC, as a proportion, is in attribute \dQuote{auc}.

  For a list, a \code{data.frame} with a row per patient held by any of
  the curves, with columns \dQuote{observation} (in the data of the
  first curve that holds the patient) and \dQuote{status}, and a column
  of placements per curve, named as the list (made unique with
  \code{\link{make.unique}}), or \dQuote{placement.\var{i}} where it
  has no names, with \code{NA} where
  the curve lacks the patient. The AUCs are in attribute \dQuote{auc}.

  The rows are in the order of the observations.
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

  Margaret Sullivan Pepe (2003) \emph{The Statistical Evaluation of
  Medical Tests for Classification and Prediction}. Oxford University
  Press, Oxford. DOI: \doi{10.1093/oso/9780198509844.001.0001}.

  Xu Sun and Weichao Xu (2014) ``Fast Implementation of DeLong's Algorithm
  for Comparing the Areas Under Correlated Receiver Operating
  Characteristic Curves''. \emph{IEEE Signal Processing Letters}
  \bold{21}, 1389--1393. DOI: \doi{10.1109/LSP.2014.2337313}.
}

\seealso{
  \code{\link{cov}}, \code{\link{var}}, \code{\link{roc}}
}

\examples{
data(aSAH)
roc1 <- roc(aSAH$outcome, aSAH$s100b)
roc2 <- roc(aSAH$outcome, aSAH$wfns)

# One curve
p <- delong_placements(roc1)
head(p)
tapply(p$placement, p$status, mean)
auc(roc1)

# Two paired curves, and the DeLong covariance matrix of their AUCs
p <- delong_placements(list(s100b = roc1, wfns = roc2))
cases <- p[p$status == "case", c("s100b", "wfns")]
controls <- p[p$status == "control", c("s100b", "wfns")]
cov(cases) / nrow(cases) + cov(controls) / nrow(controls)
cov(list(roc1, roc2))
}

\keyword{univar}
\keyword{nonparametric}
\keyword{utilities}
\keyword{roc}
