\name{plot.fssck_model}
\alias{plot.fssck_model}
\alias{plot.fssck_extrap}
\alias{plot.fssck_prediction}
\title{Plot Kaplan-Meier Data with Fitted or Predicted Survival Extrapolations}
\usage{
\method{plot}{fssck_model}(
  x,
  horizon = 120,
  step = 0.1,
  conf.int = TRUE,
  model.conf.int = FALSE,
  model.conf.level = 0.95,
  model.B = 1000L,
  model.ci.lty = 3,
  model.ci.lwd = 1,
  show_knots = TRUE,
  show_cutoff = TRUE,
  xlab = "Time",
  ylab = "Survival probability",
  main = NULL,
  ylim = c(0, 1),
  lwd = 2,
  ...
)

\method{plot}{fssck_extrap}(
  x,
  horizon = 120,
  step = 0.1,
  models = NULL,
  conf.int = TRUE,
  model.conf.int = FALSE,
  model.conf.level = 0.95,
  model.B = 1000L,
  model.ci.lty = 3,
  model.ci.lwd = 1,
  show_knots = TRUE,
  show_cutoff = TRUE,
  xlab = "Time",
  ylab = "Survival probability",
  main = "Kaplan-Meier and survival extrapolation models",
  ylim = c(0, 1),
  lwd = 2,
  ...
)

\method{plot}{fssck_prediction}(
  x,
  models = NULL,
  km = TRUE,
  km.conf.int = TRUE,
  model.conf.int = FALSE,
  model.ci.lty = 3,
  model.ci.lwd = 1,
  show_knots = TRUE,
  show_cutoff = TRUE,
  xlim = NULL,
  ylim = c(0, 1),
  xlab = "Time",
  ylab = "Survival probability",
  main = NULL,
  lwd = 2,
  ...
)
}
\arguments{
  \item{x}{An individual model fit created by this package, an \code{fssck_extrap} object, or an \code{fssck_prediction} object returned by \code{predict()}.}
  \item{horizon}{For fitted-model objects, plotting and prediction horizon. Default is 120. The fitted-object plot method delegates prediction to \code{predict()}.}
  \item{step}{For fitted-model objects, prediction-grid spacing. Default 0.1.}
  \item{models}{Optional names of fitted or predicted models to plot.}
  \item{conf.int}{For fitted-model objects, plot the Kaplan-Meier confidence interval. Default \code{TRUE}.}
  \item{km}{For prediction objects, include the observed Kaplan-Meier curve. Default \code{TRUE}.}
  \item{km.conf.int}{For prediction objects, include the Kaplan-Meier confidence interval when \code{km = TRUE}. Default \code{TRUE}.}
  \item{model.conf.int}{Plot model-based confidence limits. For fitted-model objects they are calculated during plotting; for prediction objects the limits already stored in \code{x} are used. Default \code{FALSE}.}
  \item{model.conf.level}{For fitted-model objects, confidence level for model-based intervals. Default 0.95.}
  \item{model.B}{For fitted-model objects, number of flexsurv parameter simulations used for model confidence intervals. Default 1000.}
  \item{model.ci.lty}{Line type for model confidence limits. Default 3.}
  \item{model.ci.lwd}{Line width for model confidence limits. Default 1.}
  \item{show_knots}{Show fssck structural knot locations when available. Default \code{TRUE}.}
  \item{show_cutoff}{Show the observed-data cutoff. Default \code{TRUE}.}
  \item{xlim,ylim}{Plot limits. Prediction plots use the range of prediction times when \code{xlim} is not supplied.}
  \item{xlab,ylab,main}{Standard plot labels.}
  \item{lwd}{Line width for fitted or predicted model curves.}
  \item{...}{Additional graphical arguments passed to the initial plot.}
}
\description{
Plots observed Kaplan-Meier survival together with fitted or already-predicted extrapolation curves. The Kaplan-Meier curve is black, its confidence limits are red, fssck predictions are blue, and fssck knot locations are gray. Prediction objects can be plotted directly without refitting, and include the Kaplan-Meier curve by default.
}
\value{
For fitted-model objects, the prediction data used to draw fitted curves are returned invisibly. For an \code{fssck_prediction} object, \code{x} itself is returned invisibly.
}
\examples{
fit <- fssck(sim2_example, time = time, event = status, cutoff = 36)
plot(fit)
plot(fit, model.conf.int = TRUE)

multi <- extrap(
  sim2_example,
  time = time,
  event = status,
  models = c("weibull", "spline", "fssck"),
  spline_k = 2,
  cutoff = 36
)
plot(multi)

pred <- predict(multi)
plot(pred)                         # km = TRUE by default
plot(pred, km = FALSE)             # predictions only
plot(pred, models = c("weibull", "fssck"), model.conf.int = TRUE)
}
