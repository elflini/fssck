\name{predict.fssck_model}
\alias{predict.fssck_model}
\alias{predict.fssck_extrap}
\title{Predict from fssck Package Model Fits}
\usage{
\method{predict}{fssck_model}(
  object,
  times = NULL,
  horizon = 120,
  step = 0.1,
  type = "survival",
  conf.int = TRUE,
  conf.level = 0.95,
  B = 1000L,
  ci = NULL,
  level = NULL,
  ...
)

\method{predict}{fssck_extrap}(
  object,
  times = NULL,
  horizon = 120,
  step = 0.1,
  type = "survival",
  conf.int = TRUE,
  conf.level = 0.95,
  B = 1000L,
  models = NULL,
  ci = NULL,
  level = NULL,
  ...
)
}
\arguments{
  \item{object}{An individual model returned by \code{fssck()} or stored in \code{extrap(...)$fits}, or an \code{fssck_extrap} object.}
  \item{times}{Optional numeric prediction times. If omitted, a grid from zero to \code{horizon} is generated.}
  \item{horizon}{Prediction horizon used when \code{times} is omitted. Default is 120. If \code{times} is supplied, \code{horizon} is ignored.}
  \item{step}{Grid spacing when \code{times} is omitted. Default 0.1.}
  \item{type}{Prediction type passed to \code{summary.flexsurvreg}. Default \code{"survival"}.}
  \item{conf.int}{Include model-based confidence limits. Default \code{TRUE}.}
  \item{conf.level}{Confidence level. Default 0.95.}
  \item{B}{Number of simulations from the asymptotic normal distribution of fitted parameters used by \code{flexsurv} to calculate confidence intervals. Default 1000.}
  \item{models}{For an \code{fssck_extrap} object, optional names of fitted models to predict. Default uses all successful fits.}
  \item{ci}{Backward-compatible alias for \code{conf.int}. If supplied, it overrides \code{conf.int}.}
  \item{level}{Backward-compatible alias for \code{conf.level}. If supplied, it overrides \code{conf.level}.}
  \item{...}{Additional arguments passed to \code{summary()} for the underlying flexsurv fit.}
}
\description{
Standardizes prediction output across parametric, conventional spline, fssck, and multi-model extrapolation results. Model-based confidence intervals are returned by default.
}
\details{
Confidence intervals are obtained through \code{flexsurv::summary.flexsurvreg()} by simulating fitted parameters from their asymptotic normal distribution. These intervals quantify parameter uncertainty conditional on the fitted model and do not represent uncertainty across alternative extrapolation model structures.

The returned object retains the observed Kaplan-Meier curve, observed-data cutoff, selected fssck knots, and related plotting metadata. Therefore \code{plot()} can be called directly on the prediction object without refitting the underlying models.
}
\value{
An object of class \code{fssck_prediction} and \code{data.frame} with columns \code{model}, \code{family}, \code{time}, \code{estimate}, \code{lower}, and \code{upper}.
}
\examples{
fit <- fssck(sim2_example, time = time, event = status, cutoff = 36)
pred <- predict(fit, times = c(36, 60, 84, 120))
pred
plot(pred)

# Point estimates only
predict(fit, times = c(36, 60, 120), conf.int = FALSE)

multi <- extrap(
  sim2_example,
  time = time,
  event = status,
  models = c("weibull", "fssck"),
  cutoff = 36
)
pred_multi <- predict(multi)
plot(pred_multi)
plot(pred_multi, km = FALSE)
}
