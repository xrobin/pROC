\encoding{UTF-8}
\name{are.paired}
\alias{are.paired}
\alias{are.paired.smooth.roc}
\alias{are.paired.auc}
\alias{are.paired.aupr}
\alias{are.paired.auprg}
\alias{are.paired.roc}
\alias{are.paired.clustered.roc}
\alias{are.paired.clustered.smooth.roc}
\alias{are.paired.clustered.auc}

\title{
  Are two ROC curves paired?
}
\description{
  This function detects if two ROC curves are paired.
}
\usage{
are.paired(...)
\S3method{are.paired}{auc}(roc1, roc2, ...)
\S3method{are.paired}{aupr}(roc1, roc2, ...)
\S3method{are.paired}{auprg}(roc1, roc2, ...)
\S3method{are.paired}{smooth.roc}(roc1, roc2, ...)
\S3method{are.paired}{roc}(roc1, roc2, return.paired.rocs=FALSE,
  reuse.auc = TRUE, reuse.ci = FALSE, reuse.smooth=TRUE, ...)
}
		   
\arguments{
  \item{roc1, roc2}{the two ROC curves to compare. Either
    \dQuote{\link{roc}}, \dQuote{\link{auc}}, \dQuote{\link{aupr}},
    \dQuote{\link{auprg}} or \dQuote{\link{smooth.roc}} objects (types
    can be mixed).
  }
  \item{return.paired.rocs}{if \code{TRUE} and the ROC curves can be
    paired, the two paired ROC curves with \code{NA}s removed will be
    returned. Superseded by building the curves on the observations
    complete in both predictors, or by
    \code{paired.na.action = na.omit} in \code{\link{roc.test}},
    \code{\link{cov}} and \code{\link{power.roc.test}} (see
    \link{all_in_one_calls}).
  }
  \item{reuse.auc, reuse.ci, reuse.smooth}{
    if \code{return.paired.rocs=TRUE}, determines if \code{\link{auc}},
    \code{\link{ci}} and \code{\link[=smooth.roc]{smooth}} should be re-computed
    (with the same parameters than the original ROC curves).
    With \code{reuse.smooth=FALSE}, the empirical curve returned for a
    smoothed curve takes the AUC specification of the smoothed curve, and
    its CI is computed again with the arguments of the CI of the smoothed
    curve.
    Superseded by calling \code{\link{auc}},
    \code{\link[=confint.roc]{confint}} and \code{\link[=smooth.roc]{smooth}}
    on the paired curves (see \link{all_in_one_calls}).
  }
  \item{\dots}{additional arguments for \code{are.paired.roc}. Ignored
    in \code{are.paired.roc}
  }
}

\details{
  Two ROC curves are paired if they are built on two variables observed
  on the same sample.

  In practice, the paired status is granted if the \code{response} and \code{levels} vector
  of both ROC curves are \link{identical}. If the \code{response}s are different, this can be
  due to missing values differing between the curves. In this case, the
  function will strip all \code{NA}s in both curves and check for
  identity again. Curves with different observation weights (see
  \code{\link{roc}}) are not paired. The curves of
  \code{\link{clustered_roc}} must also have the same clusters.

  This only shows that the curves can be paired. It raises false
  positives if the responses are identical but correspond to different
  patients. Curves built with \code{controls} and \code{cases} have no
  \code{response} to compare and are never detected as paired.
}

\value{
  \code{TRUE} if \code{roc1} and \code{roc2} are paired, \code{FALSE}
  otherwise. 

  In addition, if \code{TRUE} and \code{return.paired.rocs=TRUE}, the
  following attributes are defined:
  \item{roc1, roc2}{the two ROC curve with all \code{NA}s values removed
    in both curves. With \code{reuse.auc=TRUE}, the curve returned for an
    \dQuote{\link{auc}} has its AUC and no CI.
  }
}

\seealso{
\code{\link{roc}}, \code{\link{roc.test}},
\code{\link{are.paired.multiclass.roc}}
}

\examples{
data(aSAH)
aSAH.copy <- aSAH

# artificially insert NAs for demonstration purposes
aSAH.copy$outcome[42] <- NA
aSAH.copy$s100b[24] <- NA
aSAH.copy$ndka[1:10] <- NA

# Call roc() on the whole data
roc1 <- roc(aSAH.copy$outcome, aSAH.copy$s100b)
roc2 <- roc(aSAH.copy$outcome, aSAH.copy$ndka)
# are.paired can still find that the curves were paired
are.paired(roc1, roc2) # TRUE

# Removing the NAs manually before passing to roc() un-pairs the ROC curves
nas <- is.na(aSAH.copy$outcome) | is.na(aSAH.copy$ndka)
roc3 <- roc(aSAH.copy$outcome[!nas], aSAH.copy$ndka[!nas])
are.paired(roc1, roc3) # FALSE

# The two ROC curves on the observations complete in both predictors,
# and the first one smoothed
complete <- complete.cases(aSAH.copy[c("outcome", "s100b", "ndka")])
paired.roc1 <- smooth(roc(aSAH.copy$outcome[complete], aSAH.copy$s100b[complete]))
paired.roc2 <- roc(aSAH.copy$outcome[complete], aSAH.copy$ndka[complete])
# Or compare roc1 and roc2 on the observations of both curves
roc.test(roc1, roc2, paired.na.action = na.omit)
}

\keyword{programming}
\keyword{logic}
\keyword{roc}
