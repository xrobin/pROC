\encoding{UTF-8}
\name{groupGeneric}
\alias{groupGeneric}
\alias{groupGeneric.pROC}
\alias{groupGeneric.auc}
\alias{groupGeneric.ci.se}
\alias{groupGeneric.ci.sp}
\alias{Ops}
\alias{Math}
\alias{Ops.auc}
\alias{Ops.basic.auc}
\alias{Math.auc}
\alias{Math.basic.auc}
\alias{Ops.aupr}
\alias{Math.aupr}
\alias{Ops.auprg}
\alias{Math.auprg}
\alias{Ops.vus}
\alias{Math.vus}
\alias{Ops.hum}
\alias{Math.hum}
\alias{Ops.ci.se}
\alias{Math.ci.se}
\alias{Ops.ci.sp}
\alias{Math.ci.sp}
\alias{Ops.ci.parameters}
\alias{Math.ci.parameters}
\alias{Ops.ci.auc}
\alias{Math.ci.auc}
\alias{Ops.ci.aupr}
\alias{Math.ci.aupr}
\alias{Ops.ci.auprg}
\alias{Math.ci.auprg}


\title{
  pROC Group Generic Functions
}
\description{
  Redefine \pkg{base} groupGeneric functions to handle \code{\link{auc}}, \code{\link{aupr}}, \code{\link{auprg}}, \code{\link{vus}}, \code{\link{hum}} and superseded \code{\link{ci}} objects (of class \dQuote{ci.auc}, \dQuote{ci.aupr}, \dQuote{ci.auprg}, \dQuote{ci.se}, \dQuote{ci.sp} and \dQuote{ci.parameters}) properly on operations and mathematical operations.
  Attributes are dropped so that the AUC/CI behaves as a numeric value/matrix, respectively.
  In the case of AUC, AUPR, AUPRG, VUS and HUM, all attributes are dropped, while in CI only the CI-specific attributes are, keeping those necessary for the matrices.
}
\usage{
\special{Math(x, \dots)}
\special{Ops(e1, e2)}
}
		   
\arguments{
  \item{x, e1, e2}{\code{\link{auc}}, \code{\link{aupr}}, \code{\link{auprg}}, \code{\link{vus}}, \code{\link{hum}}, \code{\link{ci.auc}}, \code{\link{ci.aupr}},
    \code{\link{ci.auprg}}, \code{\link{ci.se}},
    \code{\link{ci.sp}} or \code{ci.parameters} objects, or mixed numerics and such objects.
  }
  \item{\dots}{further arguments passed to other Math methods.
  }
}


\seealso{
\code{\link{groupGeneric}}, \code{\link{auc}}
}
\examples{
data(aSAH)

# Create two auc objects:
auc1 <- auc(roc(aSAH$outcome, aSAH$s100b))
auc2 <- auc(roc(aSAH$outcome, aSAH$wfns))

# Math
sqrt(auc1)
round(auc2, digits = 1)

# Ops
auc1 * 2
2 * auc2
auc1 + auc2

# With CI
ci1 <- ci(auc1)
ci1 * 2
sqrt(ci1)
}

\keyword{methods}
