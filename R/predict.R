#' Predict from fssck Package Model Fits
#'
#' Produces standardized predictions from individual parametric, conventional
#' spline, or fssck fits created by this package, and from multi-model objects
#' returned by `extrap()`.
#'
#' @param object A model object returned by `fssck()`, an individual fit stored
#'   in `extrap(...)$fits`, or an `fssck_extrap` object.
#' @param times Optional numeric vector of prediction times. If omitted, a grid
#'   from 0 to `horizon` is generated.
#' @param horizon Prediction horizon used when `times` is omitted. Default
#'   is 120 on the same time scale as the fitted survival time. If `times` is
#'   supplied, `horizon` is ignored.
#' @param step Grid spacing when `times` is omitted. Default 0.1.
#' @param type Prediction type passed to `summary.flexsurvreg`. Default
#'   `"survival"`.
#' @param conf.int Include model-based confidence limits. Default `TRUE`.
#' @param conf.level Confidence level. Default 0.95.
#' @param B Number of simulations from the asymptotic normal distribution of
#'   the fitted parameters used by `flexsurv` for confidence intervals.
#'   Default 1000.
#' @param models For an `fssck_extrap` object, optional names of fitted models
#'   to predict. Default uses all successful fits.
#' @param ci Backward-compatible alias for `conf.int`. If supplied, it
#'   overrides `conf.int`.
#' @param level Backward-compatible alias for `conf.level`. If supplied, it
#'   overrides `conf.level`.
#' @param ... Additional arguments passed to `summary()` for the underlying
#'   flexsurv fit.
#'
#' @return An object of class `fssck_prediction` and `data.frame` with
#'   standardized columns `model`, `family`, `time`, `estimate`, `lower`, and
#'   `upper`. Plotting metadata are retained so `plot()` can add the observed
#'   Kaplan-Meier curve without refitting.
#'
#' @export
predict.fssck_model <- function(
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
) {
  if (!is.null(ci)) conf.int <- ci
  if (!is.null(level)) conf.level <- level

  if (!is.logical(conf.int) || length(conf.int) != 1L || is.na(conf.int)) {
    stop("'conf.int' must be TRUE or FALSE.", call. = FALSE)
  }
  if (!is.numeric(conf.level) || length(conf.level) != 1L ||
      !is.finite(conf.level) || conf.level <= 0 || conf.level >= 1) {
    stop("'conf.level' must be one number strictly between 0 and 1.", call. = FALSE)
  }
  if (!is.numeric(B) || length(B) != 1L || !is.finite(B) ||
      B < 0 || B != floor(B)) {
    stop("'B' must be one nonnegative integer.", call. = FALSE)
  }
  B <- as.integer(B)

  meta <- object$fssck_meta
  if (is.null(meta)) {
    stop("The model does not contain fssck prediction metadata.", call. = FALSE)
  }
  if (is.null(times)) {
    if (!is.numeric(horizon) || length(horizon) != 1L || !is.finite(horizon) || horizon <= 0) {
      stop("'horizon' must be one positive finite number.", call. = FALSE)
    }
    if (horizon < meta$cutoff) {
      stop("'horizon' must be greater than or equal to the observed-data cutoff.", call. = FALSE)
    }
    times <- .fssck_prediction_times(as.numeric(horizon), step)
    prediction_horizon <- as.numeric(horizon)
  } else {
    if (!is.numeric(times) || anyNA(times) || any(!is.finite(times)) || any(times < 0)) {
      stop("'times' must contain nonnegative finite numeric values.", call. = FALSE)
    }
    times <- sort(unique(as.numeric(times)))
    if (length(times) == 0L) {
      stop("'times' must contain at least one value.", call. = FALSE)
    }
    prediction_horizon <- max(times)
  }

  if (!identical(type, "survival") && any(times == 0)) {
    stop("Prediction at time 0 is supported automatically only for type = 'survival'.", call. = FALSE)
  }

  zero_survival <- identical(type, "survival") && any(times == 0)
  eval_times <- if (zero_survival) times[times > 0] else times

  pieces <- list()
  if (zero_survival) {
    pieces[[1L]] <- data.frame(
      time = 0,
      est = 1,
      lcl = if (conf.int) 1 else NA_real_,
      ucl = if (conf.int) 1 else NA_real_,
      stringsAsFactors = FALSE
    )
  }

  if (length(eval_times)) {
    sm <- summary(
      object,
      type = type,
      t = eval_times,
      ci = conf.int,
      cl = conf.level,
      B = B,
      ...
    )
    sm <- as.data.frame(sm[[1L]])
    if (!"time" %in% names(sm)) sm$time <- eval_times
    if (!"est" %in% names(sm)) {
      stop("Unexpected flexsurv prediction output: column 'est' was not found.", call. = FALSE)
    }
    if (!"lcl" %in% names(sm)) sm$lcl <- NA_real_
    if (!"ucl" %in% names(sm)) sm$ucl <- NA_real_
    pieces[[length(pieces) + 1L]] <- sm[, c("time", "est", "lcl", "ucl"), drop = FALSE]
  }

  out <- do.call(rbind, pieces)
  out <- out[order(out$time), , drop = FALSE]
  rownames(out) <- NULL

  ans <- data.frame(
    model = meta$model_name,
    family = meta$model_type,
    time = out$time,
    estimate = out$est,
    lower = out$lcl,
    upper = out$ucl,
    stringsAsFactors = FALSE
  )

  pred_meta <- list(
    km = meta$km,
    cutoff = meta$cutoff,
    horizon = as.numeric(prediction_horizon),
    time = meta$time,
    event = meta$event,
    knots = sort(as.numeric(meta$knots)),
    models = meta$model_name,
    source = "model"
  )

  structure(
    ans,
    class = c("fssck_prediction", "data.frame"),
    fssck_prediction_meta = pred_meta
  )
}

#' @rdname predict.fssck_model
#' @export
predict.fssck_extrap <- function(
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
) {
  if (!is.null(ci)) conf.int <- ci
  if (!is.null(level)) conf.level <- level

  if (is.null(models)) models <- names(object$fits)
  if (!is.character(models) || any(!models %in% names(object$fits))) {
    stop("'models' must contain names found in object$fits.", call. = FALSE)
  }
  out <- lapply(
    models,
    function(name) {
      as.data.frame(
        predict(
          object$fits[[name]],
          times = times,
          horizon = horizon,
          step = step,
          type = type,
          conf.int = conf.int,
          conf.level = conf.level,
          B = B,
          ...
        )
      )
    }
  )

  if (!length(out)) {
    ans <- data.frame(
      model = character(), family = character(), time = numeric(),
      estimate = numeric(), lower = numeric(), upper = numeric(),
      stringsAsFactors = FALSE
    )
  } else {
    ans <- do.call(rbind, out)
    rownames(ans) <- NULL
  }

  knots <- numeric(0)
  if ("fssck" %in% models && !is.null(object$fits$fssck$fssck_meta$knots)) {
    knots <- sort(as.numeric(object$fits$fssck$fssck_meta$knots))
  }

  pred_meta <- list(
    km = object$km,
    cutoff = object$cutoff,
    horizon = if (is.null(times)) as.numeric(horizon) else max(as.numeric(times)),
    time = object$time,
    event = object$event,
    knots = knots,
    models = models,
    source = "extrap"
  )

  structure(
    ans,
    class = c("fssck_prediction", "data.frame"),
    fssck_prediction_meta = pred_meta
  )
}
