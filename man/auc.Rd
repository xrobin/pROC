\encoding{UTF-8}
\name{auc}
\alias{auc}
\alias{auc.default}
\alias{auc.formula}
\alias{auc.roc}
\alias{auc.basic.roc}
\alias{auc.smooth.roc}
\alias{auc.multiclass.roc}

\title{
  Compute the area under the ROC curve
}
\description{
  This function computes the numeric value of area under the ROC curve
  (AUC) of a ROC curve built with \code{\link{roc}}, with the trapezoidal
  rule, or smoothed with \code{\link[=smooth.roc]{smooth}} (see
  \sQuote{Smoothed ROC curves}).
  By default, the total AUC is computed, but a portion of the ROC curve
  can be specified with \code{partial.auc}.
}
\usage{
auc(...)
\S3method{auc}{basic.roc}(roc, partial.auc=FALSE, partial.auc.focus=c("specificity",
"sensitivity"), partial.auc.correct=FALSE, 
allow.invalid.partial.auc.correct = FALSE, ...)
\S3method{auc}{roc}(roc, ...)
\S3method{auc}{smooth.roc}(smooth.roc, ...)
\S3method{auc}{multiclass.roc}(multiclass.roc, ..., average=c("macro", "weighted",
"direction", "pairs", "micro"))
\S3method{auc}{formula}(formula, data, ..., subset, na.action)
\S3method{auc}{default}(response, predictor, ...)
}

\arguments{
  \item{roc, smooth.roc, multiclass.roc}{a \dQuote{roc} object from the
	\code{\link{roc}} function, a \dQuote{smooth.roc} object from the
	\code{\link[=smooth.roc]{smooth}} function, or a \dQuote{multiclass.roc}
	or \dQuote{mv.multiclass.roc} from the \code{\link{multiclass.roc}} function.
  }
  \item{average}{how the AUCs of the curves of a
    \code{\link{multiclass.roc}} are averaged. See
    \sQuote{Multi-class AUCs}.
  }
  \item{response, predictor}{arguments for the \code{\link{roc}} function.
    Superseded: build the curve with \code{\link{roc}} first (see
    \link{all_in_one_calls}).}
  \item{formula, data}{a formula (and possibly a data object) of type response~predictor for the \code{\link{roc}} function.
    Superseded, like \code{response}.}
  \item{subset, na.action}{arguments for \code{\link{model.frame}},
    used with \code{formula} and \code{data} to build the \code{\link{roc}} curve.
    Superseded, like \code{formula}.
  }
  \item{partial.auc}{either \code{FALSE} (default: consider total area) or a
    numeric vector of length 2: boundaries of the AUC to consider in
    [0,1] (or [0,100] if percent is \code{TRUE}).
  }
  \item{partial.auc.focus}{if \code{partial.auc} is not \code{FALSE} and a partial
    AUC is computed, specifies if \code{partial.auc} specifies the bounds in
    terms of specificity (default) or sensitivity. Can be shortened to spec/sens
    or even sp/se. Ignored if \code{partial.auc=FALSE}.
  }
  \item{partial.auc.correct}{logical indicating if the correction of
    AUC must be applied in order to have a maximal AUC of 1.0 and a
    non-discriminant AUC of 0.5 whatever the \code{partial.auc}
    defined. Ignored if \code{partial.auc=FALSE}. Default: \code{FALSE}.
  }
  \item{allow.invalid.partial.auc.correct}{logical indicating if
  the correction must return \code{NA} (with a \code{\link{warning}})
  when attempting to correct a pAUC below the diagonal.
  Set to \code{TRUE} to return a (probably invalid) corrected AUC.
  This is useful especially to avoid introducing a bias against low
  pAUCs in bootstrap operations.}
  \item{\dots}{further arguments passed to or from other methods: with
    the superseded \code{auc.default} and \code{auc.formula}, arguments
    for \code{\link{roc}}, except its \code{auc} argument. Unused in
	\code{auc.basic.roc}. Passed to \code{auc.basic.roc} by \code{auc.roc}
	and \code{auc.smooth.roc}.
  }
}

\details{
  \code{auc.formula} and \code{auc.default} build the ROC curve with
  \code{\link{roc}} first, and return only its AUC (superseded, see
  \link{all_in_one_calls}).

  By default the total area under the curve is computed, but a partial AUC (pAUC)
  can be
  specified with the \code{partial.auc} argument. It specifies the bounds of
  specificity or sensitivity (depending on \code{partial.auc.focus}) between
  which the AUC will be computed. As it specifies specificities or
  sensitivities, you must adapt it in relation to the 'percent'
  specification (see details in \code{\link{roc}}).
  
  \code{partial.auc.focus} is ignored if
  \code{partial.auc=FALSE} (default). If a partial AUC is computed,
  \code{partial.auc.focus} specifies if the bounds specified in
  \code{partial.auc} must be interpreted as sensitivity or
  specificity. Any other value will produce an error. It is recommended to
  draw the area with \code{\link[=polygon.auc]{polygon}} on the
  \code{\link[=plot.roc]{plot}} of the curve, to make sure the
  specification is correct.
  
  If a pAUC is defined, it can be standardized (corrected). This correction is 
  controlled by the \code{partial.auc.correct} argument. If \code{partial.auc.correct=TRUE},
  the correction by McClish will be applied:
  
  \deqn{\frac{1+\frac{auc-min}{max-min}}{2}}{(1+(auc-min)/(max-min))/2}
  
  where auc is the uncorrected pAUC computed in the region defined by \code{partial.auc},
  min is the value of the non-discriminant AUC (with an AUC of 0.5 or 50%)
  in the region and max is the maximum possible AUC in the region. With this correction, the AUC
  will be 0.5 if non discriminant and 1.0 if maximal, whatever the region
  defined. This correction is fully compatible with \code{percent}.
  The corrected pAUC still depends on the region: corrected pAUCs over
  different regions are not comparable. For a concave ROC curve and a
  region of high specificity starting at 100\%, the corrected pAUC increases
  as the region widens (Ma \emph{et al.}, 2013, Proposition 2).
  
  Note that this correction is undefined for curves below the diagonal (auc < min). Attempting
  to correct such an AUC will return \code{NA} with a warning.
}
\section{Smoothed ROC curves}{
  For full AUCs of curves smoothed with \code{method="binormal"}, the
  classical binormal AUC formula is applied:

  \deqn{auc=\phi\frac{a}{\sqrt{1 + b^2}}.}{pnorm(a/sqrt(1+b^2)).}

  With \code{method="proper"}, the AUC of the \dQuote{proper} binormal
  model is computed with Eq. 36 of Metz and Pan (1999) (see the references
  in \code{\link{smooth}}).

  With \code{method="logcondens"} or \code{method="logcondens.smooth"},
  the AUC is the one that \link[logcondens]{logConROC} computes by numerical
  integration of the log-concave ROC curve (Rufibach, 2012; see the references
  in \code{\link{smooth}}).

  The partial AUC of binormal and proper binormal curves is the integral of the fitted curve
  between the bounds (Ma \emph{et al.}, 2013), computed with
  \code{\link{integrate}}.

  If the ROC curve is smoothed with any other \code{method}, or if a partial AUC
  of a \code{logcondens} curve is requested, the empirical AUC described in the
  previous section is applied.
}
\section{Multi-class AUCs}{
  With an object of class \dQuote{multiclass.roc} or
  \dQuote{mv.multiclass.roc}, a multi-class AUC is computed from the AUCs
  of its curves (see \code{\link{multiclass.roc}}). \dQuote{macro},
  \dQuote{weighted} and \dQuote{micro} have the definitions of
  scikit-learn's \code{roc_auc_score}:
  \describe{
    \item{\code{average="macro"}}{the mean of the AUCs. For one-vs-one
      curves it is the average of the pairwise AUCs, in the form of Hand
      and Till's equation 7 (see \code{\link{multiclass.roc}} for how
      the univariate measure differs from their \eqn{M}):
      \deqn{auc=\frac{2}{c(c-1)}\sum{aucs}}{2/(count * (count -
      1))*sum(aucs)}
      with aucs all the pairwise AUCs. With \code{score="difference"}
      it is \eqn{AUC_\mu}{AUCmu} (see \code{\link{multiclass.roc}}).}
    \item{\code{average="weighted"}}{the mean of the AUCs weighted by the
      number of observations: of the two classes for the AUC of a pair
      (one-vs-one), or of the class for the AUC of a class against the
      rest (one-vs-rest; Provost and Domingos, 2000).}
    \item{\code{average="direction"}}{the mean of the AUCs weighted by
      the number of observations of one class: the class of the column
      for each of the two curves of a pair (one-vs-one with one column
      per class and \code{score="class"}). It is the measure AU1P of
      Ferri \emph{et al.} (2009), divided by \eqn{c - 1} instead of
      \eqn{c(c - 1)}, with \eqn{c} the number of classes, so that the
      weights sum to 1. For the other curves, which are built
      on both classes of a pair or on a class against the rest, it is
      the same as \dQuote{weighted}.}
    \item{\code{average="pairs"}}{the mean of the AUCs weighted by the
      number of pairs of observations of the two classes, the product
      of their numbers of observations. With \code{score="difference"}
      it is the measure \eqn{AUCS_\mu}{AUCSmu} of Kleiman and Page
      (2019, equation 5). Only for one-vs-one curves.}
    \item{\code{average="micro"}}{the AUC of a single curve built on
      all the pairs of an observation and a class, which are cases if
      the class is that of the observation. It compares the columns of
      the predictor with each other, so they must be on the same scale.
      Only for one-vs-rest curves with one column per class.}
  }
  The partial AUC arguments apply to the AUC of each curve.
}

\value{
  The numeric AUC value, of class \code{c("auc", "basic.auc", "numeric")} (or
  \code{c("multiclass.auc", "numeric")} or \code{c("mv.multiclass.auc", "numeric")}
  if a \dQuote{multiclass.roc} was supplied), in
  fraction of the area or in percent if \code{percent=TRUE}, with the
  following attributes:
  \item{partial.auc}{if the AUC is full (FALSE) or partial (and in this
    case the bounds), as defined in argument.}
  \item{partial.auc.focus}{only for a partial AUC, if the bound specifies
    the sensitivity or specificity, as defined in argument.}
  \item{partial.auc.correct}{only for a partial AUC, was it corrected?
    As defined in argument.}
  \item{percent}{whether the AUC is given in percent or fraction.}
  \item{roc}{the original ROC curve, as a \dQuote{\link{roc}},
    \dQuote{\link{smooth.roc}} or \dQuote{\link{multiclass.roc}} object,
    without its \code{auc} and \code{ci}.}
  \item{average}{only for a multi-class AUC, as defined in argument.}
  \item{versus}{only for a multi-class AUC, \code{"one"} (one-vs-one) or
    \code{"rest"} (one-vs-rest), as the \code{versus} of the curve.}
  \item{score}{only for a multivariate multi-class AUC, the
    \code{score} of the curve.}
  \item{aucs}{only for a multi-class AUC, the AUC of each pair of
    classes (one-vs-one) or of each class (one-vs-rest), named as the
    curves. Not with \code{average="micro"}.}
}
\references{
  Tom Fawcett (2006) ``An introduction to ROC analysis''. \emph{Pattern
    Recognition Letters} \bold{27}, 861--874. DOI:
  \doi{10.1016/j.patrec.2005.10.010}.

  David J. Hand and Robert J. Till (2001). A Simple Generalisation of
  the Area Under the ROC Curve for Multiple Class Classification
  Problems. \emph{Machine Learning} \bold{45}(2), p. 171--186. DOI:
  \doi{10.1023/A:1010920819831}.

  C. Ferri, J. Hernández-Orallo and R. Modroiu (2009) ``An
  experimental comparison of performance measures for classification''.
  \emph{Pattern Recognition Letters} \bold{30}, 27--38. DOI:
  \doi{10.1016/j.patrec.2008.08.010}.

  Ross S. Kleiman and David Page (2019)
  \eqn{AUC_\mu}{AUCmu}: A Performance Metric for Multi-Class Machine
  Learning Models. \emph{Proceedings of the 36th International
  Conference on Machine Learning}, PMLR \bold{97}, p. 3439--3447.
  \url{https://proceedings.mlr.press/v97/kleiman19a.html}.

  Foster Provost and Pedro Domingos (2000). Well-trained PETs: Improving
  probability estimation trees. CeDER Working Paper IS-00-04, Stern
  School of Business, New York University.

  scikit-learn 1.9.1, \code{sklearn.metrics.roc_auc_score}.
  \url{https://scikit-learn.org/stable/modules/model_evaluation.html#roc-metrics}

  Donna Katzman McClish (1989) ``Analyzing a Portion of the ROC
  Curve''. \emph{Medical Decision Making} \bold{9}(3), 190--195. DOI:
  \doi{10.1177/0272989X8900900307}.
  
  Hua Ma, Andriy I. Bandos, Howard E. Rockette and David Gur (2013)
  ``On use of partial area under the ROC curve for evaluation of
  diagnostic performance''. \emph{Statistics in Medicine} \bold{32}(20),
  3449--3458. DOI: \doi{10.1002/sim.5777}.

  Xavier Robin, Natacha Turck, Alexandre Hainard, \emph{et al.}
  (2011) ``pROC: an open-source package for R and S+ to analyze and
  compare ROC curves''. \emph{BMC Bioinformatics}, \bold{12}, 77.
  DOI: \doi{10.1186/1471-2105-12-77}.
}

\seealso{
  \code{\link{roc}}, \code{\link[=confint.roc]{confint}}, \code{\link{plot.roc}},
  \code{\link[=polygon.auc]{polygon}}, \code{\link[=text.auc]{text}}
}
\examples{
data(aSAH)
roc1 <- roc(aSAH$outcome, aSAH$s100b)

# Get the full AUC
auc(roc1)

# Get the partial AUC:
auc(roc1, partial.auc = c(1, .8), partial.auc.focus = "se", partial.auc.correct = TRUE)
}

\keyword{univar}
\keyword{nonparametric}
\keyword{utilities}
\keyword{roc}
