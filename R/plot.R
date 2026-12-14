#' Plot Kaplan-Meier Data with Fitted Survival Extrapolations
#'
#' Plots the observed Kaplan-Meier curve and its confidence interval together
#' with fitted/extrapolated survival curves from individual or multiple models.
#'
#' @param x An individual fit created by `fssck()` or `extrap()`, or an
#'   `fssck_extrap` object.
#' @param horizon Plotting/prediction horizon. Default 120. For fitted
#'   objects, `plot()` is a convenience wrapper around `predict(..., horizon=)`.
#' @param step Prediction-grid spacing. Default 0.1.
#' @param models For an `fssck_extrap` object, optional model names to plot.
#' @param conf.int Plot the Kaplan-Meier confidence interval. Default `TRUE`.
#' @param model.conf.int Plot model-based confidence intervals around fitted
#'   extrapolation curves. Default `FALSE` to avoid clutter and unnecessary
#'   simulation when many models are plotted.
#' @param model.conf.level Confidence level for model-based intervals. Default
#'   0.95.
#' @param model.B Number of simulations used by `flexsurv` to calculate model
#'   confidence intervals. Default 1000.
#' @param model.ci.lty Line type for model confidence limits. Default 3.
#' @param model.ci.lwd Line width for model confidence limits. Default 1.
#' @param show_knots Show structural-change-guided knot locations when an
#'   fssck fit is present. Default `TRUE`.
#' @param show_cutoff Show the observed-data cutoff. Default `TRUE`.
#' @param xlab,ylab,main,ylim Standard plot labels and limits.
#' @param lwd Line width for fitted model curves.
#' @param ... Additional graphical arguments passed to the initial KM plot.
#'
#' @return Invisibly returns the prediction data used to draw fitted curves.
#'
#' @export
plot.fssck_model <- function(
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
) {
  meta <- x$fssck_meta
  if (is.null(meta)) stop("The model does not contain plotting metadata.", call. = FALSE)
  if (is.null(main)) main <- paste0("Kaplan-Meier and ", meta$model_name, " extrapolation")

  graphics::plot(
    meta$km,
    conf.int = FALSE,
    xlim = c(0, horizon),
    ylim = ylim,
    xlab = xlab,
    ylab = ylab,
    main = main,
    mark.time = FALSE,
    col = "black",
    lty = 1,
    lwd = 2,
    ...
  )

  if (isTRUE(conf.int)) {
    graphics::lines(c(0, meta$km$time), c(1, meta$km$lower), type = "s", col = "red", lty = 2, lwd = 1.2)
    graphics::lines(c(0, meta$km$time), c(1, meta$km$upper), type = "s", col = "red", lty = 2, lwd = 1.2)
  }

  pred <- predict(
    x,
    horizon = horizon,
    step = step,
    type = "survival",
    conf.int = model.conf.int,
    conf.level = model.conf.level,
    B = model.B
  )
  model_col <- if (identical(meta$model_type, "fssck")) "blue" else "#0072B2"

  if (isTRUE(model.conf.int) && any(is.finite(pred$lower)) && any(is.finite(pred$upper))) {
    ci_col <- grDevices::adjustcolor(model_col, alpha.f = 0.65)
    graphics::lines(pred$time, pred$lower, col = ci_col, lty = model.ci.lty, lwd = model.ci.lwd)
    graphics::lines(pred$time, pred$upper, col = ci_col, lty = model.ci.lty, lwd = model.ci.lwd)
  }
  graphics::lines(pred$time, pred$estimate, col = model_col, lty = 1, lwd = lwd)

  if (isTRUE(show_knots) && length(meta$knots)) {
    graphics::abline(v = meta$knots, col = "gray60", lty = 2, lwd = 1.2)
  }
  if (isTRUE(show_cutoff)) {
    graphics::abline(v = meta$cutoff, col = "black", lty = 3, lwd = 1)
  }

  legend_text <- c("Kaplan-Meier")
  legend_col <- c("black")
  legend_lty <- c(1)
  legend_lwd <- c(2)
  if (isTRUE(conf.int)) {
    legend_text <- c(legend_text, "KM CI")
    legend_col <- c(legend_col, "red")
    legend_lty <- c(legend_lty, 2)
    legend_lwd <- c(legend_lwd, 1.2)
  }
  legend_text <- c(legend_text, meta$model_name)
  legend_col <- c(legend_col, model_col)
  legend_lty <- c(legend_lty, 1)
  legend_lwd <- c(legend_lwd, lwd)
  if (isTRUE(model.conf.int)) {
    legend_text <- c(legend_text, paste0(round(100 * model.conf.level), "% model CI"))
    legend_col <- c(legend_col, grDevices::adjustcolor(model_col, alpha.f = 0.65))
    legend_lty <- c(legend_lty, model.ci.lty)
    legend_lwd <- c(legend_lwd, model.ci.lwd)
  }
  if (isTRUE(show_knots) && length(meta$knots)) {
    legend_text <- c(legend_text, "Knot")
    legend_col <- c(legend_col, "gray60")
    legend_lty <- c(legend_lty, 2)
    legend_lwd <- c(legend_lwd, 1.2)
  }
  if (isTRUE(show_cutoff)) {
    legend_text <- c(legend_text, "Observed-data cutoff")
    legend_col <- c(legend_col, "black")
    legend_lty <- c(legend_lty, 3)
    legend_lwd <- c(legend_lwd, 1)
  }
  graphics::legend(
    "topright",
    legend = legend_text,
    col = legend_col,
    lty = legend_lty,
    lwd = legend_lwd,
    bty = "n"
  )

  invisible(pred)
}

#' @rdname plot.fssck_model
#' @export
plot.fssck_extrap <- function(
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
) {
  if (is.null(models)) models <- names(x$fits)
  if (!length(models)) stop("No successful fitted models are available to plot.", call. = FALSE)
  if (any(!models %in% names(x$fits))) stop("Unknown model name in 'models'.", call. = FALSE)

  graphics::plot(
    x$km,
    conf.int = FALSE,
    xlim = c(0, horizon),
    ylim = ylim,
    xlab = xlab,
    ylab = ylab,
    main = main,
    mark.time = FALSE,
    col = "black",
    lty = 1,
    lwd = 2,
    ...
  )

  if (isTRUE(conf.int)) {
    graphics::lines(c(0, x$km$time), c(1, x$km$lower), type = "s", col = "red", lty = 2, lwd = 1.2)
    graphics::lines(c(0, x$km$time), c(1, x$km$upper), type = "s", col = "red", lty = 2, lwd = 1.2)
  }

  pred <- predict(
    x,
    horizon = horizon,
    step = step,
    type = "survival",
    conf.int = model.conf.int,
    conf.level = model.conf.level,
    B = model.B,
    models = models
  )
  palette <- grDevices::hcl.colors(length(models), palette = "Dark 3")
  names(palette) <- models
  if ("fssck" %in% models) palette["fssck"] <- "blue"

  for (name in models) {
    d <- pred[pred$model == name, , drop = FALSE]
    if (isTRUE(model.conf.int) && any(is.finite(d$lower)) && any(is.finite(d$upper))) {
      ci_col <- grDevices::adjustcolor(palette[[name]], alpha.f = 0.55)
      graphics::lines(d$time, d$lower, col = ci_col, lty = model.ci.lty, lwd = model.ci.lwd)
      graphics::lines(d$time, d$upper, col = ci_col, lty = model.ci.lty, lwd = model.ci.lwd)
    }
    graphics::lines(d$time, d$estimate, col = palette[[name]], lwd = lwd, lty = 1)
  }

  knot_values <- numeric(0)
  if (isTRUE(show_knots) && "fssck" %in% models) {
    knot_values <- x$fits$fssck$fssck_meta$knots
    if (length(knot_values)) {
      graphics::abline(v = knot_values, col = "gray60", lty = 2, lwd = 1.2)
    }
  }
  if (isTRUE(show_cutoff)) {
    graphics::abline(v = x$cutoff, col = "black", lty = 3, lwd = 1)
  }

  legend_text <- c("Kaplan-Meier")
  legend_col <- c("black")
  legend_lty <- c(1)
  legend_lwd <- c(2)
  if (isTRUE(conf.int)) {
    legend_text <- c(legend_text, "KM CI")
    legend_col <- c(legend_col, "red")
    legend_lty <- c(legend_lty, 2)
    legend_lwd <- c(legend_lwd, 1.2)
  }
  legend_text <- c(legend_text, models)
  legend_col <- c(legend_col, unname(palette[models]))
  legend_lty <- c(legend_lty, rep(1, length(models)))
  legend_lwd <- c(legend_lwd, rep(lwd, length(models)))
  if (isTRUE(model.conf.int)) {
    legend_text <- c(legend_text, paste0(round(100 * model.conf.level), "% model CIs"))
    legend_col <- c(legend_col, "gray40")
    legend_lty <- c(legend_lty, model.ci.lty)
    legend_lwd <- c(legend_lwd, model.ci.lwd)
  }
  if (length(knot_values)) {
    legend_text <- c(legend_text, "fssck knot")
    legend_col <- c(legend_col, "gray60")
    legend_lty <- c(legend_lty, 2)
    legend_lwd <- c(legend_lwd, 1.2)
  }
  if (isTRUE(show_cutoff)) {
    legend_text <- c(legend_text, "Observed-data cutoff")
    legend_col <- c(legend_col, "black")
    legend_lty <- c(legend_lty, 3)
    legend_lwd <- c(legend_lwd, 1)
  }
  graphics::legend(
    "topright",
    legend = legend_text,
    col = legend_col,
    lty = legend_lty,
    lwd = legend_lwd,
    bty = "n",
    cex = if (length(models) > 7L) 0.75 else 0.85
  )

  invisible(pred)
}

#' Plot Standardized fssck Predictions
#'
#' Plots a prediction object returned by `predict()` without refitting the
#' underlying survival models. The observed Kaplan-Meier curve is included by
#' default when the prediction object retains the package plotting metadata.
#'
#' @param x An `fssck_prediction` object returned by `predict()`.
#' @param models Optional character vector of model names contained in `x`.
#'   Default plots all models in the prediction object.
#' @param km Include the observed Kaplan-Meier curve. Default `TRUE`.
#' @param km.conf.int Include the Kaplan-Meier confidence interval when
#'   `km = TRUE`. Default `TRUE`.
#' @param model.conf.int Plot model-based confidence limits already stored in
#'   `x`. Default `FALSE` to avoid clutter when many models are present.
#' @param model.ci.lty Line type for model confidence limits. Default 3.
#' @param model.ci.lwd Line width for model confidence limits. Default 1.
#' @param show_knots Show fssck knot locations when available and fssck is
#'   among the displayed models. Default `TRUE`.
#' @param show_cutoff Show the observed-data cutoff. Default `TRUE`.
#' @param xlim,ylim Plot limits. By default the x-axis spans the prediction
#'   times and the y-axis spans 0 to 1.
#' @param xlab,ylab,main Standard plot labels.
#' @param lwd Line width for predicted survival curves. Default 2.
#' @param ... Additional graphical arguments passed to the initial plot.
#'
#' @return The prediction object, returned invisibly.
#'
#' @examples
#' fit <- extrap(
#'   sim2_example,
#'   time = time,
#'   event = status,
#'   models = c("weibull", "gengamma", "fssck"),
#'   cutoff = 36
#' )
#' pred <- predict(fit)
#' plot(pred)
#' plot(pred, km = FALSE)
#' plot(pred, models = c("gengamma", "fssck"), model.conf.int = TRUE)
#'
#' @export
plot.fssck_prediction <- function(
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
) {
  meta <- attr(x, "fssck_prediction_meta", exact = TRUE)
  if (is.null(meta)) {
    stop("The prediction object does not contain fssck plotting metadata.", call. = FALSE)
  }
  if (!is.logical(km) || length(km) != 1L || is.na(km)) {
    stop("'km' must be TRUE or FALSE.", call. = FALSE)
  }
  if (!is.logical(km.conf.int) || length(km.conf.int) != 1L || is.na(km.conf.int)) {
    stop("'km.conf.int' must be TRUE or FALSE.", call. = FALSE)
  }
  if (!is.logical(model.conf.int) || length(model.conf.int) != 1L || is.na(model.conf.int)) {
    stop("'model.conf.int' must be TRUE or FALSE.", call. = FALSE)
  }

  available <- unique(as.character(x$model))
  if (is.null(models)) models <- available
  if (!is.character(models) || length(models) == 0L || anyNA(models)) {
    stop("'models' must be a nonempty character vector.", call. = FALSE)
  }
  if (any(!models %in% available)) {
    stop("Unknown model name in 'models'.", call. = FALSE)
  }

  dplot <- x[x$model %in% models, , drop = FALSE]
  if (!nrow(dplot)) {
    stop("No prediction rows are available for the requested models.", call. = FALSE)
  }

  if (is.null(xlim)) {
    xr <- range(dplot$time, finite = TRUE)
    xlim <- c(min(0, xr[1L]), xr[2L])
  }
  if (is.null(main)) {
    main <- if (isTRUE(km)) {
      "Kaplan-Meier and predicted survival"
    } else {
      "Predicted survival"
    }
  }

  if (isTRUE(km)) {
    if (is.null(meta$km)) {
      stop("Kaplan-Meier information is not available in this prediction object.", call. = FALSE)
    }
    graphics::plot(
      meta$km,
      conf.int = FALSE,
      xlim = xlim,
      ylim = ylim,
      xlab = xlab,
      ylab = ylab,
      main = main,
      mark.time = FALSE,
      col = "black",
      lty = 1,
      lwd = 2,
      ...
    )
    if (isTRUE(km.conf.int)) {
      graphics::lines(
        c(0, meta$km$time), c(1, meta$km$lower),
        type = "s", col = "red", lty = 2, lwd = 1.2
      )
      graphics::lines(
        c(0, meta$km$time), c(1, meta$km$upper),
        type = "s", col = "red", lty = 2, lwd = 1.2
      )
    }
  } else {
    graphics::plot(
      NA_real_, NA_real_,
      type = "n",
      xlim = xlim,
      ylim = ylim,
      xlab = xlab,
      ylab = ylab,
      main = main,
      ...
    )
  }

  palette <- grDevices::hcl.colors(length(models), palette = "Dark 3")
  names(palette) <- models
  if ("fssck" %in% models) palette["fssck"] <- "blue"

  for (name in models) {
    d <- dplot[dplot$model == name, , drop = FALSE]
    d <- d[order(d$time), , drop = FALSE]
    if (isTRUE(model.conf.int) &&
        any(is.finite(d$lower)) && any(is.finite(d$upper))) {
      ci_col <- grDevices::adjustcolor(palette[[name]], alpha.f = 0.55)
      graphics::lines(
        d$time, d$lower,
        col = ci_col, lty = model.ci.lty, lwd = model.ci.lwd
      )
      graphics::lines(
        d$time, d$upper,
        col = ci_col, lty = model.ci.lty, lwd = model.ci.lwd
      )
    }
    graphics::lines(
      d$time, d$estimate,
      col = palette[[name]], lty = 1, lwd = lwd
    )
  }

  knot_values <- numeric(0)
  if (isTRUE(show_knots) && "fssck" %in% models && length(meta$knots)) {
    knot_values <- sort(as.numeric(meta$knots))
    graphics::abline(v = knot_values, col = "gray60", lty = 2, lwd = 1.2)
  }
  if (isTRUE(show_cutoff) && is.finite(meta$cutoff)) {
    graphics::abline(v = meta$cutoff, col = "black", lty = 3, lwd = 1)
  }

  legend_text <- character(0)
  legend_col <- character(0)
  legend_lty <- numeric(0)
  legend_lwd <- numeric(0)

  if (isTRUE(km)) {
    legend_text <- c(legend_text, "Kaplan-Meier")
    legend_col <- c(legend_col, "black")
    legend_lty <- c(legend_lty, 1)
    legend_lwd <- c(legend_lwd, 2)
    if (isTRUE(km.conf.int)) {
      legend_text <- c(legend_text, "KM CI")
      legend_col <- c(legend_col, "red")
      legend_lty <- c(legend_lty, 2)
      legend_lwd <- c(legend_lwd, 1.2)
    }
  }

  legend_text <- c(legend_text, models)
  legend_col <- c(legend_col, unname(palette[models]))
  legend_lty <- c(legend_lty, rep(1, length(models)))
  legend_lwd <- c(legend_lwd, rep(lwd, length(models)))

  if (isTRUE(model.conf.int)) {
    legend_text <- c(legend_text, "Model CI")
    legend_col <- c(legend_col, "gray40")
    legend_lty <- c(legend_lty, model.ci.lty)
    legend_lwd <- c(legend_lwd, model.ci.lwd)
  }
  if (length(knot_values)) {
    legend_text <- c(legend_text, "fssck knot")
    legend_col <- c(legend_col, "gray60")
    legend_lty <- c(legend_lty, 2)
    legend_lwd <- c(legend_lwd, 1.2)
  }
  if (isTRUE(show_cutoff) && is.finite(meta$cutoff)) {
    legend_text <- c(legend_text, "Observed-data cutoff")
    legend_col <- c(legend_col, "black")
    legend_lty <- c(legend_lty, 3)
    legend_lwd <- c(legend_lwd, 1)
  }

  graphics::legend(
    "topright",
    legend = legend_text,
    col = legend_col,
    lty = legend_lty,
    lwd = legend_lwd,
    bty = "n",
    cex = if (length(models) > 7L) 0.75 else 0.85
  )

  invisible(x)
}
