\encoding{UTF-8}
\name{has.partial.auc}
\alias{has.partial.auc}
\alias{has.partial.auc.smooth.roc}
\alias{has.partial.auc.auc}
\alias{has.partial.auc.basic.auc}
\alias{has.partial.auc.roc}
\alias{has.partial.auc.basic.roc}

\title{
  Is an AUC partial?
}
\description{
  This function determines if an AUC, or the AUC stored in a ROC curve,
  is partial.
}
\usage{
has.partial.auc(roc)
\S3method{has.partial.auc}{basic.auc}(roc)
\S3method{has.partial.auc}{basic.roc}(roc)
}
		   
\arguments{
  \item{roc}{an \code{\link{auc}} object, or a ROC curve, whose stored
    AUC is checked.}
}

\value{
  \code{TRUE} if the AUC is a partial AUC, \code{FALSE} otherwise.

  For a curve without an AUC (built with the superseded \code{auc=FALSE}
  of \code{\link{roc}}, see \link{all_in_one_calls}), returns
  \code{NULL}.
}

\seealso{
\code{\link{auc}}
}

\examples{
data(aSAH)

# Full AUC
roc1 <- roc(aSAH$outcome, aSAH$s100b)
has.partial.auc(roc1)
has.partial.auc(auc(roc1))
has.partial.auc(smooth(roc1))

# Partial AUC
has.partial.auc(auc(roc1, partial.auc = c(1, 0.9)))
has.partial.auc(auc(smooth(roc1), partial.auc = c(1, 0.9)))
}

\keyword{programming}
\keyword{logic}
\keyword{roc}
