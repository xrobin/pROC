\encoding{UTF-8}
\name{multiclass.roc}
\alias{multiclass.roc}
\alias{multiclass.roc.default}
\alias{multiclass.roc.formula}
\title{
 Multi-class AUC
}
\description{
  This function builds multiple ROC curves to compute a multi-class
  AUC: one curve per pair of classes, following Hand and Till (2001), or
  one curve per class against all the others.
}
\usage{
multiclass.roc(...)
\S3method{multiclass.roc}{formula}(formula, data, ..., subset, na.action, weights)
\S3method{multiclass.roc}{default}(response, predictor,
levels=base::levels(as.factor(response)), 
percent=FALSE, direction = c("auto", "<", ">"),
versus = c("one", "rest"), ..., weights = NULL,
score = c("class", "difference"), ordered = FALSE)

}

\arguments{
  \item{response}{a factor, numeric or character vector of
    responses (true class), with two classes or more.
  }
  \item{predictor}{either a numeric vector, containing the value of each
    observation, as in \code{\link{roc}}, or, a matrix giving the decision value
    (e.g. probability) for each class.
  }
  \item{formula}{a formula of the type \code{response~predictor}.}
  \item{data}{a matrix or data.frame containing the variables in the
    formula. See \code{\link{model.frame}} for more details.}
  \item{subset, na.action}{arguments for \code{\link{model.frame}},
    used with \code{formula} and \code{data} to build the \code{\link{roc}} curves.
  }
  \item{levels}{the classes of the response to use. In contrast with
    the \code{levels} argument to \code{\link{roc}}, all the levels are
    used to compute the multiclass AUC. The observations of the other
    classes are ignored.
  }
  \item{percent}{if the sensitivities, specificities and AUC must be
    given in percent (\code{TRUE}) or in fraction (\code{FALSE}, default).
  }
  \item{direction}{in which direction to make the comparison?
    \dQuote{auto} (default for univariate curves):
    automatically define in which group the
    median is higher and take the direction accordingly. 
    Not available for multivariate curves.
    \dQuote{>} (default for multivariate curves):
    if the predictor values for the control group are
    higher than the values of the case group (controls > t >= cases).
    \dQuote{<}: if the predictor values for the control group are lower
    or equal than the values of the case group (controls < t <= cases).
    For multivariate curves the control group is the class of the column:
    with \dQuote{>}, the observations of a class have higher values in
    its column (see \sQuote{Details}).
  }
  \item{versus}{\dQuote{one} (default) to compare each class with each
    other class (one-vs-one), or \dQuote{rest} to compare each class
    with all the others together (one-vs-rest).
  }
  \item{score}{what the one-vs-one curves of a multivariate
    \code{predictor} are built on: \dQuote{class} (default) for two
    curves per pair of classes, one on the column of each class, or
    \dQuote{difference} for one curve per pair, on the difference of
    the two columns (see \sQuote{Details}).
  }
  \item{ordered}{if the classes are ordered by a single
    \code{predictor}, in the order of \code{levels}. All the pairwise
    curves then have the same \code{direction}: with \dQuote{auto},
    that of the first and the last class. Only for one-vs-one curves
    without \code{weights}. The default \code{levels} of a character
    \code{response} are in alphabetical order. See \code{\link{vus}}.
  }
  \item{weights}{non-negative weights of the observations, as in
    \code{\link{roc}}. With \code{formula}, \code{weights} is evaluated
    in \code{data}.
  }
  \item{...}{further arguments passed to \code{\link{roc}}. The partial
    AUC arguments of \code{\link{auc}} are superseded by calling
    \code{\link{auc}} on the result (see \link{all_in_one_calls}).
  }
}
\details{
The \code{multiclass.roc} function can handle two types of datasets: uni- and multi-variate.
In the univariate case, a single \code{predictor} vector is passed.
In the multivariate case, a \code{\link{matrix}} or \code{\link{data.frame}}
is passed as \code{predictor}. The columns must be named according to the
levels of the \code{response}.

\subsection{One-vs-one}{
With \code{versus="one"}, two-class ROC curves are built for each pair
of levels.

Only the multivariate case, with one column of predictions per class,
computes the measure \eqn{M} defined by Hand and Till. For each pair of
levels \eqn{i} and \eqn{j} it builds two curves: one on the column of
\eqn{i} and one on the column of \eqn{j}, with the class of the column
as controls. In the univariate
case, a two-class ROC curve is built on the single predictor for each
pair of levels, and the multi-class AUC is the mean of their AUCs, in
the form of Hand and Till's equation 7. With the default
\code{direction="auto"}, the direction of each of these curves is
chosen separately for each pair of levels (see \code{\link{roc}}),
unless \code{ordered=TRUE}.

The two curves of a pair can disagree, so that \eqn{M} can be below 1
when every observation has its highest prediction in the column of its
class. With \code{score="difference"}, a single curve is built for
each pair of levels \eqn{i} and \eqn{j}, on the difference between the
columns of \eqn{i} and \eqn{j}, with \eqn{i} as controls: the
position of the observations relative to the boundary between the two
classes. The multi-class AUC is then the measure
\eqn{AUC_\mu}{AUCmu} of Kleiman and Page (2019, equation 4, with the
argmax partition matrix), which is 1 in that case. An observation with
a missing value in one of the two columns is not in the curve of the
pair.
}

\subsection{One-vs-rest}{
With \code{versus="rest"}, a two-class ROC curve is built for each
level, with the observations of the level as cases and all the others
as controls, on the column of the level (multivariate) or on the single
predictor (univariate). The multi-class AUC is the mean of their AUCs.

In the multivariate case \code{direction} keeps the meaning it has for
the pairwise curves. As the class of the column is here the cases, the
\code{direction} stored in the curves is the opposite: \dQuote{<} with
the default \code{direction=">"}.

In the univariate case, a class in the middle of the others is not
separated from them by a threshold: a predictor that separates three
ordered classes perfectly has an AUC of 1 for the first and the last
class, but not for the second one against the rest (0.5 with classes
of the same size). With the default
\code{direction="auto"}, the direction is chosen separately for each
level.
}

\code{\link{auc}} computes other averages of the AUCs of these curves
with its \code{average} argument, and partial AUCs.

With \code{weights}, each observation counts as its weight in every
curve (see the \sQuote{Observation weights} section of
\code{\link{roc}}), and in the numbers of observations of
the weighted averages of \code{\link{auc}}.

Multiclass curves can be plotted (see
\code{\link{plot.multiclass.roc}}), and their AUC has a confidence
interval, a variance and a comparison test (see
\link[=var.multiclass.roc]{Confidence interval, variance and comparison of multiclass AUCs}). \code{\link{vus}} computes the volume under the ROC surface
of a curve of ordered classes (\code{ordered=TRUE}), and \code{\link{hum}} the
hypervolume under the ROC manifold of one column of predictions per class. Smoothing is not implemented. The functions that work on a
single curve, such as \code{\link{coords}}, can be applied to each
curve in \code{rocs}.
}

\value{
  A list of class \dQuote{multiclass.roc} if \code{predictor} is a vector
  (univariate), also of class \dQuote{ordered.multiclass.roc} with
  \code{ordered=TRUE}, or \dQuote{mv.multiclass.roc} if it is a matrix or
  data.frame (multivariate), with the following fields: 
  \item{auc}{the multi-class AUC, always computed: a numeric of class
    \dQuote{multiclass.auc} (univariate) or \dQuote{mv.multiclass.auc}
    (multivariate). Note that this is not the standard AUC
    but a multi-class AUC (see \sQuote{Details}).
  }
  \item{response}{the response vector as passed in argument.
  }
  \item{predictor}{the predictor vector, matrix or data.frame as passed in argument.
  }
  \item{levels}{the levels of the response used to build the curves: the
    levels defined in argument, without those that were ignored (see
    \sQuote{Warnings}).}
  \item{rocs}{the ROC curves. With \code{versus="one"}, a list named by
    pair of levels (such as \dQuote{a/b}) of \dQuote{\link{roc}}
    objects (univariate, or \code{score="difference"}), or of two
    \dQuote{\link{roc}} objects each, built on the predictor columns of
    the two levels (multivariate with \code{score="class"}).
    With \code{versus="rest"}, a list of \dQuote{\link{roc}} objects
    named by level.}
  \item{versus}{\dQuote{one} or \dQuote{rest}, as defined in argument.}
  \item{score}{\dQuote{class} or \dQuote{difference}, as defined in
    argument (multivariate only).}
  \item{weights}{the observation weights as passed in argument, as
    numeric, or \code{NULL}.}
  \item{percent}{if the sensitivities, specificities and AUC are
    reported in percent, as defined in argument.
  }
  \item{call}{how the function was called. See \code{\link{match.call}} for
    more details.
  }
}

\section{Warnings}{
  If one of the levels specified in \code{levels} has no observation in
  \code{response}, a warning is issued and the level is ignored.
}

\references{
  David J. Hand and Robert J. Till (2001). A Simple Generalisation of
  the Area Under the ROC Curve for Multiple Class Classification
  Problems. \emph{Machine Learning} \bold{45}(2), p. 171--186. DOI:
  \doi{10.1023/A:1010920819831}.

  Ross S. Kleiman and David Page (2019)
  \eqn{AUC_\mu}{AUCmu}: A Performance Metric for Multi-Class Machine
  Learning Models. \emph{Proceedings of the 36th International
  Conference on Machine Learning}, PMLR \bold{97}, p. 3439--3447.
  \url{https://proceedings.mlr.press/v97/kleiman19a.html}.
}

\seealso{
 \code{\link{auc}}, \code{\link{vus}}, \code{\link{hum}}, \code{\link{plot.multiclass.roc}},
 \code{\link[=confint.roc]{confint}}, \code{\link[=var.multiclass.roc]{var}}
}

\examples{
####
# Examples for a univariate decision value
####
data(aSAH)

# Basic example
multiclass.roc(aSAH$gos6, aSAH$s100b)
# Produces an innocuous warning because one level has no observation

# Select only 3 of the aSAH$gos6 levels:
multiclass.roc(aSAH$gos6, aSAH$s100b, levels = c(3, 4, 5))

# Give the result in percent
multiclass.roc(aSAH$gos6, aSAH$s100b, percent = TRUE)

####
# Examples for multivariate decision values (e.g. class probabilities)
####

\dontrun{
# Example with a multinomial log-linear model from nnet
# We use the iris dataset and split into a training and test set
requireNamespace("nnet")
data(iris)
iris.sample <- sample(1:150)
iris.train <- iris[iris.sample[1:75],]
iris.test <- iris[iris.sample[76:150],]
mn.net <- nnet::multinom(Species ~ ., iris.train)

# Use predict with type="prob" to get class probabilities
iris.predictions <- predict(mn.net, newdata = iris.test, type = "prob")
head(iris.predictions)

# This can be used directly in multiclass.roc:
multiclass.roc(iris.test$Species, iris.predictions)
}


# Let's see another example with an artificial dataset
n <- c(100, 80, 150)
responses <- factor(c(rep("X1", n[1]), rep("X2", n[2]), rep("X3", n[3])))
# construct prediction matrix: one column per class

preds <- lapply(n, function(x) runif(x, 0.4, 0.6))
predictor <- as.matrix(data.frame(
                "X1" = c(preds[[1]], runif(n[2] + n[3], 0, 0.7)),
                "X2" = c(runif(n[1], 0.1, 0.4), preds[[2]], runif(n[3], 0.2, 0.8)),
                "X3" = c(runif(n[1] + n[2], 0.3, 0.7), preds[[3]])
             ))
multiclass.roc(responses, predictor)

# One can change direction, percent, etc:
multiclass.roc(responses, predictor, direction = ">")
mroc <- multiclass.roc(responses, predictor, percent = TRUE)
# and compute a partial AUC with auc():
auc(mroc, partial.auc = c(100, 90), partial.auc.focus = "se")


# One curve per pair, on the difference of the columns (AUCmu)
multiclass.roc(responses, predictor, score = "difference")

# One curve per class against all the others, and other averages
mroc.rest <- multiclass.roc(responses, predictor, versus = "rest")
mroc.rest
auc(mroc.rest, average = "weighted")
auc(mroc.rest, average = "micro")
# The best threshold of each class
lapply(mroc.rest$rocs, coords, x = "best")

# Limit set of levels
multiclass.roc(responses, predictor, levels = c("X1", "X2"))
# Use with formula. Here we need a data.frame to store the responses as characters
data <- cbind(as.data.frame(predictor), "response" = responses)
multiclass.roc(response ~ X1+X3, data)

}

\keyword{univar}
\keyword{nonparametric}
\keyword{utilities}
\keyword{roc}
