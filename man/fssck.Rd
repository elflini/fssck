\name{fssck}
\alias{fssck}
\title{Fit a Flexible Spline Model with Structural-Change-Guided Knots}
\usage{
fssck(
  data,
  time,
  event,
  cutoff = NULL,
  max_knots = 3L
)
}
\arguments{
  \item{data}{A data frame containing the survival data.}
  \item{time}{Time-to-event variable, supplied as a bare column name or a single character string.}
  \item{event}{Event indicator variable, supplied as a bare column name or a single character string. Values must be 0 for censoring and 1 for an event.}
  \item{cutoff}{Administrative follow-up cutoff. If \code{NULL}, the maximum observed time is used. Data must already be censored at or before this cutoff.}
  \item{max_knots}{Maximum number of candidate internal knots retained before final BIC subset selection. Default is 3.}
}
\description{
Runs structural-change-guided knot selection and fits the selected hazard-scale Royston-Parmar flexible parametric survival model. Prediction is intentionally separated from fitting and is performed with \code{predict()}.
}
\value{
A fitted object that retains all components produced by \code{flexsurv::flexsurvspline()} / \code{flexsurvreg}, with additional structural-knot information, BIC, and metadata used by the package \code{predict()} and \code{plot()} methods.
}
\examples{
fit <- fssck(
  sim2_example,
  time = time,
  event = status,
  cutoff = 36
)

fit$n_selected_knots
fit$selected_knots
fit$AIC
fit$BIC

pred <- predict(fit, times = c(36, 60, 84, 120))
pred

plot(fit)
}
