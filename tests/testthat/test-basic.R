test_that("example data has required survival columns", {
  expect_s3_class(sim2_example, "data.frame")
  expect_true(all(c("time", "status") %in% names(sim2_example)))
  expect_equal(nrow(sim2_example), 1000L)
})

test_that("scgks accepts explicit bare and character variable names", {
  ans1 <- scgks(sim2_example, time = time, event = status, max_knots = 3)
  ans2 <- scgks(sim2_example, time = "time", event = "status", max_knots = 3)

  expect_named(ans1, c("n_selected_knots", "selected_knots"))
  expect_equal(ans1, ans2)
  expect_equal(ans1$n_selected_knots, 2L)
  expect_lt(max(abs(ans1$selected_knots - c(6, 18))), 0.2)
})

test_that("fssck fits without storing a prediction horizon", {
  fit <- fssck(
    sim2_example,
    time = time,
    event = status,
    cutoff = 36,
    max_knots = 3
  )

  expect_true(inherits(fit, "fssck_fit"))
  expect_true(inherits(fit, "flexsurvreg"))
  expect_false("horizon" %in% names(fit$fssck_meta))
  expect_equal(fit$fssck_meta$cutoff, 36)
  expect_length(fit$selected_knots, fit$n_selected_knots)
  expect_true(is.finite(fit$AIC))
  expect_true(is.finite(fit$BIC))
})

test_that("predict standardizes fssck model output", {
  fit <- fssck(sim2_example, time = time, event = status, cutoff = 36)
  pred <- predict(fit, times = c(0, 36, 120), conf.int = FALSE)

  expect_named(pred, c("model", "family", "time", "estimate", "lower", "upper"))
  expect_equal(pred$time, c(0, 36, 120))
  expect_equal(pred$estimate[1], 1)
  expect_true(all(pred$estimate >= 0 & pred$estimate <= 1))
})

test_that("extrap fits selected parametric, spline, and fssck models", {
  fit <- extrap(
    sim2_example,
    time = time,
    event = status,
    models = c("weibull", "spline", "fssck"),
    spline_k = 1,
    cutoff = 36
  )

  expect_s3_class(fit, "fssck_extrap")
  expect_false("horizon" %in% names(fit))
  expect_true(all(c("weibull", "spline_k1", "fssck") %in% names(fit$fits)))
  expect_true(all(c("AIC", "BIC", "logLik", "npar") %in% names(fit$metrics)))
  expect_equal(nrow(fit$metrics), 3L)

  expect_true(inherits(fit$fits$weibull, "flexsurvreg"))
  expect_true(inherits(fit$fits$spline_k1, "flexsurvreg"))
  expect_true(inherits(fit$fits$fssck, "flexsurvreg"))
})

test_that("predict works for individual extrap fits and model sets", {
  fit <- extrap(
    sim2_example,
    time = time,
    event = status,
    models = c("weibull", "fssck"),
    cutoff = 36
  )

  p1 <- predict(fit$fits$weibull, times = c(36, 120), conf.int = FALSE)
  p2 <- predict(fit, times = c(36, 120), conf.int = FALSE)

  expect_equal(p1$model, rep("weibull", 2))
  expect_equal(sort(unique(p2$model)), c("fssck", "weibull"))
  expect_equal(nrow(p2), 4L)
})


test_that("predict returns model confidence intervals by default", {
  set.seed(123)
  fit <- extrap(
    sim2_example,
    time = time,
    event = status,
    models = "weibull",
    cutoff = 36
  )

  p <- predict(fit$fits$weibull, times = c(36, 60, 120), B = 100)

  expect_true(all(is.finite(p$lower)))
  expect_true(all(is.finite(p$upper)))
  expect_true(all(p$lower <= p$estimate))
  expect_true(all(p$estimate <= p$upper))
})


test_that("predict returns plottable fssck_prediction objects", {
  fit <- extrap(
    sim2_example,
    time = time,
    event = status,
    models = c("weibull", "fssck"),
    cutoff = 36
  )

  p <- predict(fit, horizon = 120, conf.int = FALSE)
  expect_s3_class(p, "fssck_prediction")
  expect_s3_class(p, "data.frame")

  meta <- attr(p, "fssck_prediction_meta", exact = TRUE)
  expect_true(inherits(meta$km, "survfit"))
  expect_equal(meta$cutoff, 36)
  expect_equal(meta$horizon, 120)
  expect_false("horizon" %in% names(fit))
  expect_equal(sort(meta$models), c("fssck", "weibull"))
  expect_true(length(meta$knots) > 0L)
})


test_that("prediction horizon belongs to predict and times take priority", {
  fit <- fssck(sim2_example, time = time, event = status, cutoff = 36)

  p80 <- predict(fit, horizon = 80, conf.int = FALSE)
  expect_equal(max(p80$time), 80)

  p_times <- predict(fit, times = c(36, 60, 140), horizon = 40, conf.int = FALSE)
  expect_equal(p_times$time, c(36, 60, 140))
  meta <- attr(p_times, "fssck_prediction_meta", exact = TRUE)
  expect_equal(meta$horizon, 140)
})
