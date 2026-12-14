# Internal utilities -------------------------------------------------------

.fssck_resolve_col <- function(data, expr, env, label) {
  name <- NULL

  if (is.symbol(expr)) {
    candidate <- as.character(expr)
    if (candidate %in% names(data)) {
      name <- candidate
    } else {
      value <- try(eval(expr, envir = env), silent = TRUE)
      if (!inherits(value, "try-error") && is.character(value) && length(value) == 1L) {
        name <- value
      }
    }
  } else {
    value <- try(eval(expr, envir = env), silent = TRUE)
    if (!inherits(value, "try-error") && is.character(value) && length(value) == 1L) {
      name <- value
    }
  }

  if (is.null(name) || !nzchar(name)) {
    stop(
      sprintf("'%s' must identify one column in 'data' by bare name or character string.", label),
      call. = FALSE
    )
  }
  if (!name %in% names(data)) {
    stop(sprintf("Column '%s' supplied to '%s' was not found in 'data'.", name, label), call. = FALSE)
  }
  name
}

.fssck_resolve_time_event <- function(data, time_expr, event_expr, env) {
  list(
    time = .fssck_resolve_col(data, time_expr, env, "time"),
    event = .fssck_resolve_col(data, event_expr, env, "event")
  )
}

.fssck_quote_name <- function(x) {
  if (grepl("`", x, fixed = TRUE)) {
    stop("Column names containing a backtick are not supported.", call. = FALSE)
  }
  paste0("`", x, "`")
}

.fssck_formula <- function(time, event) {
  stats::as.formula(
    paste0(
      "survival::Surv(",
      .fssck_quote_name(time),
      ", ",
      .fssck_quote_name(event),
      ") ~ 1"
    )
  )
}

.fssck_validate <- function(data, time, event, cutoff, max_knots) {
  if (!is.data.frame(data)) {
    stop("'data' must be a data.frame.", call. = FALSE)
  }
  if (nrow(data) == 0L) {
    stop("'data' contains no observations.", call. = FALSE)
  }

  time_values <- data[[time]]
  event_values <- data[[event]]

  if (anyNA(time_values) || anyNA(event_values)) {
    stop("The selected time and event variables must not contain missing values.", call. = FALSE)
  }
  if (!is.numeric(time_values) || any(!is.finite(time_values)) || any(time_values < 0)) {
    stop("The selected time variable must contain nonnegative finite numeric values.", call. = FALSE)
  }
  if (!all(event_values %in% c(0, 1))) {
    stop("The selected event variable must be coded 0 for censoring and 1 for an event.", call. = FALSE)
  }

  event_times <- time_values[event_values == 1]
  if (length(event_times) == 0L) {
    stop("At least one observed event is required.", call. = FALSE)
  }
  if (any(event_times <= 0)) {
    stop("Observed event times must be strictly positive because the algorithm uses log(time).", call. = FALSE)
  }

  if (is.null(cutoff)) {
    cutoff <- max(time_values)
  }
  if (!is.numeric(cutoff) || length(cutoff) != 1L || !is.finite(cutoff) || cutoff <= 0) {
    stop("'cutoff' must be NULL or one positive finite number.", call. = FALSE)
  }
  if (any(time_values > cutoff + sqrt(.Machine$double.eps))) {
    stop(
      "'data' contains follow-up beyond 'cutoff'. Administratively censor the data at the desired cutoff before fitting.",
      call. = FALSE
    )
  }

  if (!is.numeric(max_knots) || length(max_knots) != 1L ||
      !is.finite(max_knots) || max_knots < 0 || max_knots != floor(max_knots)) {
    stop("'max_knots' must be one nonnegative integer.", call. = FALSE)
  }


  list(
    cutoff = as.numeric(cutoff),
    max_knots = as.integer(max_knots)
  )
}

.fssck_bic <- function(fit, n) {
  -2 * fit$loglik + log(n) * fit$npars
}

.fssck_km <- function(data, formula) {
  survival::survfit(formula, data = data)
}

.fssck_attach_model <- function(
  fit,
  data,
  formula,
  time,
  event,
  cutoff,
  model_name,
  model_type,
  knots = numeric(0),
  fssck_fit = FALSE
) {
  fit$BIC <- .fssck_bic(fit, nrow(data))
  fit$fssck_meta <- list(
    model_name = model_name,
    model_type = model_type,
    time = time,
    event = event,
    cutoff = cutoff,
    n = nrow(data),
    km = .fssck_km(data, formula),
    knots = sort(as.numeric(knots))
  )

  old_class <- class(fit)
  if (fssck_fit) {
    class(fit) <- unique(c("fssck_fit", "fssck_model", old_class))
  } else {
    class(fit) <- unique(c("fssck_model", old_class))
  }
  fit
}

.fssck_model_metrics <- function(fit, model, family) {
  data.frame(
    model = model,
    family = family,
    AIC = as.numeric(fit$AIC),
    BIC = as.numeric(fit$BIC),
    logLik = as.numeric(fit$loglik),
    npar = as.integer(fit$npars),
    n = as.integer(fit$fssck_meta$n),
    stringsAsFactors = FALSE
  )
}

.fssck_prediction_times <- function(horizon, step) {
  if (!is.numeric(step) || length(step) != 1L || !is.finite(step) || step <= 0) {
    stop("'step' must be one positive finite number.", call. = FALSE)
  }
  grid <- if (step <= horizon) seq(step, horizon, by = step) else numeric(0)
  unique(sort(c(0, grid, horizon)))
}

.fssck_core <- function(data, time, event, cutoff = NULL, max_knots = 3L) {
  checked <- .fssck_validate(data, time, event, cutoff, max_knots)
  cutoff <- checked$cutoff
  max_knots <- checked$max_knots
  formula <- .fssck_formula(time, event)

  minseglen_pelt <- 3L
  min_duration <- 0.10 * cutoff
  min_events <- 10L
  n_subjects <- nrow(data)
  time_values <- data[[time]]
  event_values <- data[[event]]

  # Nelson-Aalen cumulative hazard at observed event times.
  na_fit <- survival::survfit(
    formula,
    data = data,
    stype = 1,
    ctype = 1
  )
  na <- summary(na_fit)
  keep <- na$time <= cutoff & na$n.event > 0 & na$cumhaz > 0
  tt <- na$time[keep]
  cumhaz <- na$cumhaz[keep]

  if (length(tt) == 0L) {
    stop("No observed events are available for changepoint detection.", call. = FALSE)
  }

  x <- log(tt)
  y <- log(cumhaz)

  # Cumulative sufficient statistics for fast local linear-regression RSS.
  cs_x <- c(0, cumsum(x))
  cs_y <- c(0, cumsum(y))
  cs_x2 <- c(0, cumsum(x * x))
  cs_y2 <- c(0, cumsum(y * y))
  cs_xy <- c(0, cumsum(x * y))

  interval_rss <- function(lower, upper) {
    first <- findInterval(lower, tt) + 1L
    last <- findInterval(upper, tt)
    n_seg <- last - first + 1L

    if (n_seg <= 1L) {
      return(0)
    }

    sx <- cs_x[last + 1L] - cs_x[first]
    sy <- cs_y[last + 1L] - cs_y[first]
    sx2 <- cs_x2[last + 1L] - cs_x2[first]
    sy2 <- cs_y2[last + 1L] - cs_y2[first]
    sxy <- cs_xy[last + 1L] - cs_xy[first]

    sxx <- sx2 - sx * sx / n_seg
    syy <- sy2 - sy * sy / n_seg
    sxy_centered <- sxy - sx * sy / n_seg

    if (!is.finite(sxx) || sxx <= .Machine$double.eps) {
      return(max(syy, 0))
    }

    rss <- syy - (sxy_centered * sxy_centered) / sxx
    max(rss, 0)
  }

  cp_support <- function(k, boundaries) {
    rss_left <- interval_rss(boundaries[k], boundaries[k + 1L])
    rss_right <- interval_rss(boundaries[k + 1L], boundaries[k + 2L])
    rss_merged <- interval_rss(boundaries[k], boundaries[k + 2L])
    rss_merged - (rss_left + rss_right)
  }

  observed_event_times <- sort(time_values[event_values == 1 & time_values <= cutoff])
  segment_event_counts <- function(boundaries) {
    as.integer(diff(findInterval(boundaries, observed_event_times)))
  }

  # Initial regression changepoints: PELT + MBIC.
  if (length(tt) < 2L * minseglen_pelt) {
    cp_raw <- numeric(0)
  } else {
    pelt_fit <- changepoint::cpt.reg(
      cbind(y, 1, x),
      method = "PELT",
      penalty = "MBIC",
      minseglen = minseglen_pelt
    )
    cp_index <- changepoint::cpts(pelt_fit)
    cp_raw <- if (length(cp_index) == 0L) numeric(0) else sort(unique(tt[cp_index]))
  }

  # Boundary eligibility.
  cp_candidate <- cp_raw[
    cp_raw >= min_duration & cp_raw <= cutoff - min_duration
  ]
  cp_candidate <- sort(unique(cp_candidate))

  # Segment duration/event-count eligibility with local-support pruning.
  repeat {
    if (length(cp_candidate) == 0L) break

    boundaries <- c(0, cp_candidate, cutoff)
    segment_duration <- diff(boundaries)
    segment_events <- segment_event_counts(boundaries)

    bad_segment <- which(
      segment_duration < min_duration | segment_events < min_events
    )
    if (length(bad_segment) == 0L) break

    cp_to_check <- unique(c(bad_segment - 1L, bad_segment))
    cp_to_check <- cp_to_check[
      cp_to_check >= 1L & cp_to_check <= length(cp_candidate)
    ]
    if (length(cp_to_check) == 0L) {
      stop("Unable to resolve a segment-eligibility violation.", call. = FALSE)
    }

    delta <- vapply(
      cp_to_check,
      cp_support,
      numeric(1),
      boundaries = boundaries
    )
    edge_distance <- pmin(
      cp_candidate[cp_to_check],
      cutoff - cp_candidate[cp_to_check]
    )

    removal_order <- order(
      delta,
      edge_distance,
      cp_candidate[cp_to_check]
    )
    remove_index <- cp_to_check[removal_order[1L]]
    cp_candidate <- cp_candidate[-remove_index]
  }

  # User-controlled maximum number of candidate knots.
  while (length(cp_candidate) > max_knots) {
    boundaries <- c(0, cp_candidate, cutoff)
    delta <- vapply(
      seq_along(cp_candidate),
      cp_support,
      numeric(1),
      boundaries = boundaries
    )
    edge_distance <- pmin(cp_candidate, cutoff - cp_candidate)
    remove_index <- order(delta, edge_distance, cp_candidate)[1L]
    cp_candidate <- cp_candidate[-remove_index]
  }

  fit_rp <- function(knots = numeric(0)) {
    fit <- if (length(knots) == 0L) {
      flexsurv::flexsurvspline(
        formula,
        data = data,
        k = 0,
        scale = "hazard"
      )
    } else {
      flexsurv::flexsurvspline(
        formula,
        data = data,
        knots = log(knots),
        scale = "hazard"
      )
    }

    bic <- -2 * fit$loglik + log(n_subjects) * fit$npars
    list(fit = fit, BIC = bic)
  }

  n_models <- 1L + if (length(cp_candidate) == 0L) 0L else 2L^length(cp_candidate) - 1L
  bic_rows <- vector("list", n_models)
  row_id <- 1L

  fit0 <- fit_rp()
  best_fit <- fit0$fit
  best_bic <- fit0$BIC
  best_K <- 0L
  best_knots <- numeric(0)
  bic_rows[[row_id]] <- data.frame(
    model = "K0",
    K = 0L,
    knots = "none",
    BIC = fit0$BIC,
    fit_order = row_id,
    stringsAsFactors = FALSE
  )
  row_id <- row_id + 1L

  if (length(cp_candidate) > 0L) {
    for (K in seq_along(cp_candidate)) {
      knot_sets <- utils::combn(cp_candidate, K, simplify = FALSE)
      for (s in seq_along(knot_sets)) {
        knots_now <- knot_sets[[s]]
        fit_now <- fit_rp(knots_now)
        bic_rows[[row_id]] <- data.frame(
          model = paste0("K", K, "_", s),
          K = as.integer(K),
          knots = paste(round(knots_now, 2), collapse = ", "),
          BIC = fit_now$BIC,
          fit_order = row_id,
          stringsAsFactors = FALSE
        )

        better_model <- fit_now$BIC < best_bic ||
          (fit_now$BIC == best_bic && K < best_K)
        if (better_model) {
          best_fit <- fit_now$fit
          best_bic <- fit_now$BIC
          best_K <- as.integer(K)
          best_knots <- knots_now
        }
        row_id <- row_id + 1L
      }
    }
  }

  bic_table <- do.call(rbind, bic_rows)
  bic_table <- bic_table[
    order(bic_table$BIC, bic_table$K, bic_table$fit_order),
    ,
    drop = FALSE
  ]
  bic_table$fit_order <- NULL
  rownames(bic_table) <- NULL

  list(
    raw_changepoints = cp_raw,
    candidate_knots = cp_candidate,
    n_selected_knots = best_K,
    selected_knots = sort(as.numeric(best_knots)),
    bic_table = bic_table,
    fit = best_fit,
    cutoff = cutoff,
    max_knots = max_knots,
    formula = formula
  )
}
