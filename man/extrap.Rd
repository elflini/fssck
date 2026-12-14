\name{extrap}
\alias{extrap}
\title{Fit Parametric, Conventional Spline, and fssck Survival Models}
\usage{
extrap(
  data,
  time,
  event,
  models = "all",
  cutoff = NULL,
  spline_k = 1:3,
  spline_scale = "hazard",
  max_knots = 3L,
  continue_on_error = TRUE
)
}
\arguments{
  \item{data}{A data frame containing survival data.}
  \item{time}{Time-to-event variable, supplied as a bare column name or a single character string.}
  \item{event}{Event indicator variable, supplied as a bare column name or a single character string. Values must be 0/1.}
  \item{models}{Character vector specifying models to fit. Parametric distributions accepted by \code{flexsurv::flexsurvreg()} may be supplied directly. Special values are \code{"parametric"}, \code{"spline"}, \code{"fssck"}, and \code{"all"}. Default \code{"all"} fits the six standard parametric models, conventional RP splines, and fssck.}
  \item{cutoff}{Administrative follow-up cutoff. If \code{NULL}, the maximum observed time is used. Data must already be censored at or before it.}
  \item{spline_k}{Number or vector of numbers of internal knots for conventional Royston-Parmar spline models. Default is \code{1:3}.}
  \item{spline_scale}{Scale for conventional RP spline models: \code{"hazard"}, \code{"odds"}, or \code{"normal"}. Default is \code{"hazard"}.}
  \item{max_knots}{Maximum candidate-knot count passed to \code{fssck()}. Default is 3.}
  \item{continue_on_error}{If \code{TRUE}, a failed fit is recorded and remaining requested models are still attempted.}
}
\description{
Provides a common interface for fitting parametric models with \code{flexsurvreg()}, conventional Royston-Parmar spline models with \code{flexsurvspline()}, and structural-change-guided fssck models.
}
\details{
The standard parametric set used by \code{models = "parametric"} or \code{models = "all"} is exponential, Weibull, Gompertz, log-normal, log-logistic, and generalized gamma, represented internally by \code{exp}, \code{weibull}, \code{gompertz}, \code{lnorm}, \code{llogis}, and \code{gengamma}.

Each successful underlying flexsurv fit is retained in full in \code{fits}. The model-comparison table uses the fit's AIC and computes BIC as \code{-2 * logLik + log(n) * p}, where \code{n} is the number of rows used for fitting and \code{p} is the number of estimated parameters.
}
\value{
An object of class \code{fssck_extrap} containing \code{fits}, \code{metrics}, \code{failures}, the Kaplan-Meier fit, and model metadata. Individual underlying models can be inspected directly, for example \code{x$fits$weibull} or \code{x$fits$fssck}.
}
\examples{
fit_all <- extrap(
  sim2_example,
  time = time,
  event = status,
  models = c("weibull", "gengamma", "spline", "fssck"),
  spline_k = c(1, 2),
  cutoff = 36
)

fit_all$metrics
fit_all$fits$weibull
fit_all$fits$spline_k1
fit_all$fits$fssck

predict(fit_all, times = c(36, 60, 84, 120))
plot(fit_all)
}
