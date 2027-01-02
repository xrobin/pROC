\encoding{UTF-8}
\name{print}
\alias{print.roc}
\alias{print.smooth.roc}
\alias{print.multiclass.roc}
\alias{print.mv.multiclass.roc}
\alias{print.ci.auc}
\alias{print.ci.aupr}
\alias{print.ci.auprg}
\alias{print.ci.thresholds}
\alias{print.ci.coords}
\alias{print.ci.parameters}
\alias{print.ci.se}
\alias{print.ci.sp}
\alias{print.confint.roc}
\alias{print.auc}
\alias{print.clustered.roc}
\alias{print.clustered.smooth.roc}
\alias{print.basic.auc}
\alias{print.aupr}
\alias{print.auprg}
\alias{print.multiclass.auc}
\alias{print.average.roc}
\alias{print.density.roc}

\title{
  Print a ROC curve object
}
\description{
  This function prints a ROC curve, AUC or CI object and return it invisibly.
}
\usage{
\S3method{print}{roc}(x, digits=max(3, getOption("digits") - 3), call=TRUE, ...)
\S3method{print}{multiclass.roc}(x, digits=max(3, getOption("digits") -
  3), call=TRUE, ...) 
\S3method{print}{mv.multiclass.roc}(x, digits=max(3, getOption("digits") -
  3), call=TRUE, ...) 
\S3method{print}{smooth.roc}(x, digits=max(3, getOption("digits") - 3),
call=TRUE, ...)
\S3method{print}{average.roc}(x, digits=max(3, getOption("digits") - 3),
call=TRUE, ...)
\S3method{print}{density.roc}(x, digits=max(3, getOption("digits") - 3),
call=TRUE, ...)
\S3method{print}{clustered.roc}(x, digits=max(3, getOption("digits") - 3),
call=TRUE, ...)
\S3method{print}{clustered.smooth.roc}(x, digits=max(3, getOption("digits") - 3),
call=TRUE, ...)
\S3method{print}{basic.auc}(x, digits=max(3, getOption("digits") - 3), ...)
\S3method{print}{multiclass.auc}(x, digits=max(3, getOption("digits") - 3), ...)
\S3method{print}{aupr}(x, digits=max(3, getOption("digits") - 3), ...)
\S3method{print}{auprg}(x, digits=max(3, getOption("digits") - 3), ...)
\S3method{print}{ci.auc}(x, digits=max(3, getOption("digits") - 3), ...)
\S3method{print}{ci.aupr}(x, digits=max(3, getOption("digits") - 3), ...)
\S3method{print}{ci.auprg}(x, digits=max(3, getOption("digits") - 3), ...)
\S3method{print}{ci.thresholds}(x, digits=max(3, getOption("digits") - 3), ...)
\S3method{print}{ci.se}(x, digits=max(3, getOption("digits") - 3), ...)
\S3method{print}{ci.sp}(x, digits=max(3, getOption("digits") - 3), ...)
\S3method{print}{ci.coords}(x, digits=max(3, getOption("digits") - 3), ...)
\S3method{print}{ci.parameters}(x, digits=max(3, getOption("digits") - 3), ...)
\S3method{print}{confint.roc}(x, digits=max(3, getOption("digits") - 3), ...)
}

		   
\arguments{
  \item{x}{a roc, auc, aupr, auprg, confint.roc or ci object, from the
    \link{roc}, \link{auc}, \link{aupr}, \link{auprg},
    \link[=confint.roc]{confint} or superseded \link{ci} functions
    respectively, or a curve from \link{clustered_roc},
    \link{average_roc} or \link{density_roc}.
  }
  \item{call}{if the call is printed.}
  \item{digits}{the number of significant figures to print. See
    \link{signif} for more details.
  }
  \item{\dots}{further arguments passed to or from other methods. In
    particular, \code{print.roc} calls \code{print.basic.auc} and the
    \code{print.ci} variants internally, and a \code{digits} argument is
    propagated. Not used in the print.basic.auc, print.aupr, print.auprg and
    print.ci variants.
  }
}

\value{
  These functions return the object they were passed invisibly.
}

\seealso{
\code{\link{roc}}, \code{\link{auc}}, \code{\link[=confint.roc]{confint}}, \code{\link{coords}}
}
\examples{
data(aSAH)

# Print a roc object:
roc1 <- roc(aSAH$outcome, aSAH$s100b)
print(roc1)

# Print a smoothed roc object
print(smooth(roc1))

# implicit printing
 roc(aSAH$outcome, aSAH$s100b)

# Print an AUC and its confidence interval:
print(auc(roc1))
print(confint(roc1))
}

\keyword{univar}
\keyword{nonparametric}
\keyword{utilities}
\keyword{print}
\keyword{roc}
