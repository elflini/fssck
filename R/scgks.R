#' Structural-Change-Guided Knot Selection
#'
#' Selects internal knot locations for a hazard-scale Royston-Parmar flexible
#' parametric survival model using regression changepoints in log Nelson-Aalen
#' cumulative hazard versus log time, support-based pruning, and final BIC
#' subset selection.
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
#' @return A list with `n_selected_knots`, the number of selected internal
#'   knots, and `selected_knots`, their locations on the original time scale.
#'
#' @examples
#' sel <- scgks(
#'   sim2_example,
#'   time = time,
#'   event = status,
#'   cutoff = 36,
#'   max_knots = 3
#' )
#' sel
#'
#' # Plot KM survival and selected knot locations.
#' km <- survival::survfit(
#'   survival::Surv(time, status) ~ 1,
#'   data = sim2_example
#' )
#' plot(km, conf.int = FALSE, col = "black", lwd = 2,
#'      xlim = c(0, 36), ylim = c(0, 1), mark.time = FALSE)
#' lines(c(0, km$time), c(1, km$lower), type = "s",
#'       col = "red", lty = 2)
#' lines(c(0, km$time), c(1, km$upper), type = "s",
#'       col = "red", lty = 2)
#' if (length(sel$selected_knots)) {
#'   abline(v = sel$selected_knots, col = "gray60", lty = 2)
#' }
#'
#' @export
scgks <- function(data, time, event, cutoff = NULL, max_knots = 3L) {
  vars <- .fssck_resolve_time_event(
    data,
    substitute(time),
    substitute(event),
    parent.frame()
  )

  result <- .fssck_core(
    data = data,
    time = vars$time,
    event = vars$event,
    cutoff = cutoff,
    max_knots = max_knots
  )

  list(
    n_selected_knots = result$n_selected_knots,
    selected_knots = result$selected_knots
  )
}
