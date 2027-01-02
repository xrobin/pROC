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
  \item{data}{a matrix or data.frame containing the variables in the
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

  The curve is not of class \code{"roc"}: a function written for
  independent observations does not take it by mistake.
}

\seealso{
  \code{\link{roc}}, \code{\link{auc}}, \code{\link{coords}},
  \code{\link[=plot.roc]{plot}}
}

\examples{
# Two lesions in each of 40 patients: the lesions of a patient are alike
set.seed(42)
lesions <- data.frame(patient = rep(1:40, each = 2))
lesions$malignant <- rbinom(80, 1, 0.4)
lesions$marker <- rnorm(40)[lesions$patient] + rnorm(80) + 1.5 * lesions$malignant

curve <- clustered_roc(malignant ~ marker, data = lesions, cluster = patient)
curve

# or
clustered_roc(lesions$malignant, lesions$marker, lesions$patient)

coords(curve, "best")
plot(curve)
}

\keyword{univar}
\keyword{nonparametric}
\keyword{utilities}
\keyword{roc}
