#' Fit Parametric, Conventional Spline, and fssck Survival Models
#'
#' Fits one or more survival extrapolation models using a common interface.
#' Parametric models are fitted with `flexsurv::flexsurvreg()`, conventional
#' Royston-Parmar spline models with `flexsurv::flexsurvspline()`, and the
#' structural-change-guided spline model with `fssck()`.
#'
#' @param data A data frame containing the survival data.
#' @param time Time-to-event variable, supplied as a bare column name or a
#'   single character string.
#' @param event Event indicator variable, supplied as a bare column name or a
#'   single character string. Values must be 0/1.
#' @param models Character vector specifying models to fit. Parametric
#'   distributions accepted by `flexsurvreg()` may be supplied directly.
#'   Special values are `"parametric"` for the six standard parametric models,
#'   `"spline"` for conventional RP spline models, `"fssck"`, and `"all"`.
#'   Default is `"all"`.
#' @param cutoff Administrative follow-up cutoff. If `NULL`, the maximum
#'   observed time is used. Data must already be censored at or before it.
#' @param spline_k Number(s) of internal knots for conventional RP spline
#'   models. Default `1:3`.
#' @param spline_scale Scale for conventional RP spline models. Default
#'   `"hazard"`.
#' @param max_knots Maximum number of candidate knots considered by `fssck()`.
#'   Default 3.
#' @param continue_on_error If `TRUE`, failed model fits are recorded and the
#'   remaining requested models are still fitted. Default `TRUE`.
#'
#' @return An object of class `fssck_extrap` containing `fits`, a named list of
#'   full `flexsurvreg`/`flexsurvspline` fit objects; `metrics`, a table of AIC,
#'   BIC, log-likelihood and parameter counts; and `failures` if any fits fail.
#'
#' @examples
#' fit_all <- extrap(
#'   sim2_example,
#'   time = time,
#'   event = status,
#'   models = c("weibull", "gengamma", "spline", "fssck"),
#'   spline_k = c(1, 2),
#'   cutoff = 36
#' )
#' fit_all$metrics
#' fit_all$fits$weibull
#' predict(fit_all, times = c(36, 60, 84, 120))
#' plot(fit_all)
#'
#' @export
extrap <- function(
  data,
  time,
  event,
  models = "all",
  cutoff = NULL,
  spline_k = 1:3,
  spline_scale = "hazard",
  max_knots = 3L,
  continue_on_error = TRUE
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
  cutoff <- checked$cutoff
  max_knots <- checked$max_knots

  if (!is.character(models) || length(models) == 0L || anyNA(models)) {
    stop("'models' must be a nonempty character vector.", call. = FALSE)
  }
  if (!is.logical(continue_on_error) || length(continue_on_error) != 1L || is.na(continue_on_error)) {
    stop("'continue_on_error' must be TRUE or FALSE.", call. = FALSE)
  }
  if (!is.numeric(spline_k) || length(spline_k) == 0L || any(!is.finite(spline_k)) ||
      any(spline_k < 0) || any(spline_k != floor(spline_k))) {
    stop("'spline_k' must contain nonnegative integers.", call. = FALSE)
  }
  spline_k <- unique(as.integer(spline_k))
  spline_scale <- match.arg(spline_scale, c("hazard", "odds", "normal"))

  standard_parametric <- c("exp", "weibull", "gompertz", "lnorm", "llogis", "gengamma")
  requested <- unique(tolower(models))
  if ("all" %in% requested) {
    requested <- c(standard_parametric, "spline", "fssck")
  } else {
    if ("parametric" %in% requested) {
      requested <- c(setdiff(requested, "parametric"), standard_parametric)
    }
  }
  requested <- unique(requested)

  aliases <- c(
    exponential = "exp",
    lognormal = "lnorm",
    `log-normal` = "lnorm",
    loglogistic = "llogis",
    `log-logistic` = "llogis",
    `generalized-gamma` = "gengamma",
    generalizedgamma = "gengamma",
    weibullph = "weibullPH"
  )
  requested <- vapply(
    requested,
    function(x) if (x %in% names(aliases)) unname(aliases[[x]]) else x,
    character(1)
  )
  requested <- unique(requested)

  formula <- .fssck_formula(vars$time, vars$event)
  km <- .fssck_km(data, formula)
  fits <- list()
  metric_rows <- list()
  failure_rows <- list()

  add_failure <- function(model, family, condition) {
    failure_rows[[length(failure_rows) + 1L]] <<- data.frame(
      model = model,
      family = family,
      message = conditionMessage(condition),
      stringsAsFactors = FALSE
    )
  }

  fit_one <- function(expr, name, family) {
    out <- tryCatch(expr, error = function(e) e)
    if (inherits(out, "error")) {
      add_failure(name, family, out)
      if (!continue_on_error) stop(out)
      return(NULL)
    }
    fits[[name]] <<- out
    metric_rows[[length(metric_rows) + 1L]] <<- .fssck_model_metrics(out, name, family)
    invisible(out)
  }

  reserved <- c("spline", "fssck")
  parametric_models <- setdiff(requested, reserved)

  for (dist in parametric_models) {
    name <- dist
    fit_one(
      {
        fit <- flexsurv::flexsurvreg(formula, data = data, dist = dist)
        .fssck_attach_model(
          fit, data, formula, vars$time, vars$event, cutoff,
          model_name = name,
          model_type = "parametric"
        )
      },
      name,
      "parametric"
    )
  }

  if ("spline" %in% requested) {
    for (k in spline_k) {
      name <- paste0("spline_k", k)
      fit_one(
        {
          fit <- flexsurv::flexsurvspline(
            formula,
            data = data,
            k = k,
            scale = spline_scale
          )
          knots_time <- if (!is.null(fit$knots) && length(fit$knots) > 2L) {
            if (identical(fit$timescale, "identity")) {
              fit$knots[-c(1L, length(fit$knots))]
            } else {
              exp(fit$knots[-c(1L, length(fit$knots))])
            }
          } else {
            numeric(0)
          }
          .fssck_attach_model(
            fit, data, formula, vars$time, vars$event, cutoff,
            model_name = name,
            model_type = "spline",
            knots = knots_time
          )
        },
        name,
        "spline"
      )
    }
  }

  if ("fssck" %in% requested) {
    fit_one(
      fssck(
        data = data,
        time = vars$time,
        event = vars$event,
        cutoff = cutoff,
        max_knots = max_knots
      ),
      "fssck",
      "fssck"
    )
  }

  metrics <- if (length(metric_rows)) {
    do.call(rbind, metric_rows)
  } else {
    data.frame(
      model = character(), family = character(), AIC = numeric(), BIC = numeric(),
      logLik = numeric(), npar = integer(), n = integer(), stringsAsFactors = FALSE
    )
  }
  rownames(metrics) <- NULL

  failures <- if (length(failure_rows)) {
    do.call(rbind, failure_rows)
  } else {
    data.frame(model = character(), family = character(), message = character(), stringsAsFactors = FALSE)
  }
  rownames(failures) <- NULL

  structure(
    list(
      call = match.call(),
      fits = fits,
      metrics = metrics,
      failures = failures,
      time = vars$time,
      event = vars$event,
      cutoff = cutoff,
      spline_k = spline_k,
      spline_scale = spline_scale,
      max_knots = max_knots,
      km = km,
      n = nrow(data)
    ),
    class = "fssck_extrap"
  )
}

#' @export
print.fssck_extrap <- function(x, ...) {
  cat("Survival extrapolation model set\n")
  cat("Time:", x$time, " | Event:", x$event, "\n")
  cat("Observed cutoff:", format(x$cutoff), "\n\n")
  if (nrow(x$metrics)) {
    out <- x$metrics
    out$AIC <- round(out$AIC, 2)
    out$BIC <- round(out$BIC, 2)
    out$logLik <- round(out$logLik, 2)
    print(out, row.names = FALSE)
  } else {
    cat("No models were fitted successfully.\n")
  }
  if (nrow(x$failures)) {
    cat("\nFailed fits:\n")
    print(x$failures, row.names = FALSE)
  }
  invisible(x)
}
