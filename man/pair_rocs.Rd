\encoding{UTF-8}
\name{pair_rocs}
\alias{pair_rocs}

\title{
  Pair ROC curves
}
\description{
  This function pairs ROC curves built on the same patients: it matches
  the observations of each patient in the curves.
}
\usage{
pair_rocs(..., na.action = na.pass)
}

\arguments{
  \item{\dots}{two or more ROC curves built on the same patients: \dQuote{\link{roc}},
    \dQuote{\link{smooth.roc}}, \dQuote{\link{auc}},
    \dQuote{\link{aupr}} or \dQuote{\link{auprg}} objects (types can be
    mixed). Names are kept in the value.
  }
  \item{na.action}{a function (or its name) applied to a data frame with
    a row per patient and a column per curve, \code{NA} where a curve
    lacks the patient (see \code{\link{na.action}}).
    \code{\link{na.pass}} keeps every patient of every curve (partially
    paired curves), \code{\link{na.omit}} keeps only the patients in
    all the curves, and \code{\link{na.fail}} stops if a curve lacks a
    patient that another curve has.
  }
}

\details{
  Each curve is paired with the first one, on the observations they
  share: those at the same positions if the curves hold the same
  observations, or otherwise those in the same rows of their
  \code{response} (with its missing values, as given to
  \code{\link{roc}}). They must have the same \code{levels} and
  observation weights. Curves built from
  \code{controls} and \code{cases} are paired on the positions in
  \code{controls} and \code{cases}.

  If a curve loses observations to \code{na.action}, every curve is
  built again on those left, with the smoothing of a smoothed curve and
  the specification of the area of its AUC or of the
  \dQuote{\link{auc}} given.
}

\value{
  A list with the following elements:
  \item{rocs}{the curves, as given, or built again if a curve lost
    observations. An area given in \code{\dots} gives its curve, with
    the area in its \code{auc} element.
  }
  \item{controls, cases}{integer matrices with a row per control or
    case patient and a column per curve: the position of the patient in
    the \code{controls} or \code{cases} of the curve, \code{NA} if the
    curve lacks the patient.
  }
}

\seealso{
\code{\link{are.paired}}, \code{\link{roc.test}}, \code{\link{cov}}
}

\examples{
data(aSAH)
s100b <- replace(aSAH$s100b, 1:5, NA)
ndka <- replace(aSAH$ndka, 4:10, NA)
roc1 <- roc(aSAH$outcome, s100b)
roc2 <- roc(aSAH$outcome, ndka)
roc3 <- roc(aSAH$outcome, aSAH$wfns)

# Every patient, with NA where a curve lacks it
pair <- pair_rocs(s100b = roc1, ndka = roc2, wfns = roc3)
head(pair$cases)

# The curves built again on the patients they share
pair <- pair_rocs(roc1, roc2, na.action = na.omit)
pair$rocs
}

\keyword{programming}
\keyword{roc}
