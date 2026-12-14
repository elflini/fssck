#' Fit a Flexible Spline Model with Structural-Change-Guided Knots
#'
#' Runs structural-change-guided knot selection and fits the selected
#' hazard-scale Royston-Parmar flexible parametric survival model. Prediction
#' is performed separately with `predict()`.
#'
#' @param data A data frame containing the survival data.
#' @param time Time-to-event variable. Supply either a bare column name or a
#'   single character string.
#' @param event Event indicator variable. Supply either a bare column name or a
#'   single character string. Values must be 0 for censoring and 1 for an event.
#' @param cutoff Administrative follow-up cutoff. If `NULL`, the maximum
#'   observed time is used. The supplied data must already be censored at or
#'   before this cutoff.
#' @param max_knots Maximum number of candidate internal knots retained before
#'   final BIC subset selection. Default is 3.
#'
#' @return A fitted `flexsurvspline`/`flexsurvreg` object with all original
#'   components retained, plus structural-knot information, BIC, and fssck
#'   metadata used by `predict()` and `plot()`.
#'
#' @examples
#' fit <- fssck(
#'   sim2_example,
#'   time = time,
#'   event = status,
#'   cutoff = 36
#' )
#' fit$selected_knots
#' pred <- predict(fit)
#' head(pred)
#' plot(fit)
#'
#' @export
fssck <- function(
  data,
  time,
  event,
  cutoff = NULL,
  max_knots = 3L
) {
  vars <- .fssck_resolve_time_event(
    data,
    substitute(time),
    substitute(event),
    parent.frame()
  )

  checked <- .fssck_validate(
    data,
    vars$time,
    vars$event,
    cutoff,
    max_knots
  )

  result <- .fssck_core(
    data = data,
    time = vars$time,
    event = vars$event,
    cutoff = checked$cutoff,
    max_knots = checked$max_knots
  )

  fit <- result$fit
  fit$n_selected_knots <- result$n_selected_knots
  fit$selected_knots <- result$selected_knots
  fit$candidate_knots <- result$candidate_knots
  fit$raw_changepoints <- result$raw_changepoints
  fit$knot_selection_bic <- result$bic_table

  .fssck_attach_model(
    fit = fit,
    data = data,
    formula = result$formula,
    time = vars$time,
    event = vars$event,
    cutoff = checked$cutoff,
    model_name = "fssck",
    model_type = "fssck",
    knots = result$selected_knots,
    fssck_fit = TRUE
  )
}
