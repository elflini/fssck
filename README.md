<div class="fssck-hero">
  <div class="fssck-hero-inner">
    <h1>fssck</h1>
    <p class="fssck-hero-subtitle">Structural-change-guided Survival Extrapolation</p>
    <div class="fssck-hero-actions">
      <a class="fssck-hero-button" href="https://github.com/elflini/fssck">View on GitHub</a>
      <a class="fssck-hero-button" href="https://github.com/elflini/fssck/zipball/main">Download .zip</a>
      <a class="fssck-hero-button" href="https://github.com/elflini/fssck/tarball/main">Download .tar.gz</a>
    </div>
  </div>
</div>

# fssck

**Structural-change-guided Survival Extrapolation**

Jin Hyun Nam

**fssck** is an R package for structural-change-guided knot selection and long-term survival extrapolation. It provides a unified workflow for parametric survival models, conventional Royston-Parmar splines, and structural-change-guided Royston-Parmar splines, with model fitting, prediction, confidence intervals, and Kaplan-Meier-based visualization.

The package separates model fitting from extrapolation: `fssck()` and `extrap()` fit models, `predict()` generates fitted or extrapolated survival estimates to a user-specified horizon, and `plot()` visualizes those predictions with the observed Kaplan-Meier curve and confidence interval.

> Structural changes in the observed survival trajectory are used to guide spline-knot placement while preserving a standard model-fitting, prediction, and plotting workflow.

## Installation from GitHub

The public distribution source for **fssck** is GitHub. The package declares `survival`, `flexsurv`, and `changepoint` as dependencies.

```r
if (!requireNamespace("remotes", quietly = TRUE)) {
  install.packages("remotes", repos = "https://cloud.r-project.org")
}

remotes::install_github(
  "elflini/fssck",
  dependencies = TRUE,
  upgrade = "never"
)

library(fssck)
```

To install a specific GitHub release or tag, append the tag to the repository name, for example:

```r
remotes::install_github(
  "elflini/fssck@v1.0",
  dependencies = TRUE,
  upgrade = "never"
)
```


## Package website

The package website is built with `pkgdown` and deployed automatically with GitHub Actions. The public site is:

<https://elflini.github.io/fssck/>

For the initial repository setup, GitHub Pages should be configured under **Settings > Pages > Build and deployment** with **Source: GitHub Actions**. After the package source is pushed to `main` (or `master`), the `pkgdown` workflow builds the site and deploys it to GitHub Pages. The workflow can also be started manually from the **Actions** tab using **Run workflow**.

To preview the website locally before pushing:

```r
if (!requireNamespace("pkgdown", quietly = TRUE)) {
  install.packages("pkgdown", repos = "https://cloud.r-project.org")
}

pkgdown::build_site()
```

## Local development and testing

Development and testing are intended to be performed locally before pushing a release to GitHub.

After cloning or extracting the repository, a typical development workflow is:

```r
# Run from the package root directory
if (!requireNamespace("devtools", quietly = TRUE)) {
  install.packages("devtools", repos = "https://cloud.r-project.org")
}

devtools::load_all()
devtools::test()
devtools::check()
```

A source-package check can also be performed from a terminal:

```text
R CMD build .
R CMD check fssck_1.0.tar.gz
```

The GitHub repository should contain the package source rather than a locally installed package directory or generated `.Rcheck` files.

## Main workflow

The API separates model selection/fitting, prediction, and plotting:

1. `scgks()` selects structural-change-guided internal knots.
2. `fssck()` selects knots and fits the selected hazard-scale Royston-Parmar model.
3. `extrap()` fits one or more parametric, conventional spline, and fssck models through one interface.
4. `predict()` generates fitted/extrapolated survival estimates and model-based confidence intervals.
5. `plot()` visualizes prediction results, with the observed Kaplan-Meier curve and confidence interval included by default.

Both bare column names and character strings are accepted for `time` and `event`.

## Example dataset

`sim2_example` is available immediately after `library(fssck)`. It is an illustrative realization of Simulation Setting 2 with known structural changes at 6 and 18 months. The final fssck procedure selects knots near 5.91 and 17.92 months.

```r
head(sim2_example)
table(sim2_example$status)
```

## 1. Structural-change-guided knot selection

```r
sel <- scgks(
  sim2_example,
  time = time,
  event = status,
  cutoff = 36,
  max_knots = 3
)

sel$n_selected_knots
sel$selected_knots
```

Character variable names are also accepted:

```r
scgks(
  sim2_example,
  time = "time",
  event = "status",
  cutoff = 36
)
```

## 2. Fit an fssck model

`fssck()` performs knot selection and model fitting only. The extrapolation horizon belongs to `predict()`, not to the fitted model.

```r
fit <- fssck(
  sim2_example,
  time = time,
  event = status,
  cutoff = 36,
  max_knots = 3
)

fit$n_selected_knots
fit$selected_knots
fit$AIC
fit$BIC
```

The complete underlying `flexsurvspline` / `flexsurvreg` fit remains available in the returned object, so parameter estimates, covariance information, log-likelihood, and other standard fit components can still be inspected directly.

## 3. Predict survival

When `times` is omitted, `predict()` creates a prediction grid through `horizon = 120` by default.

```r
pred <- predict(fit)
head(pred)
tail(pred)
```

Change the extrapolation horizon without refitting:

```r
pred_80  <- predict(fit, horizon = 80)
pred_180 <- predict(fit, horizon = 180)
```

For selected time points, supply `times`. Explicit `times` take priority over `horizon`.

```r
pred_selected <- predict(
  fit,
  times = c(36, 60, 84, 120)
)

pred_selected
```

Model-based confidence intervals are included by default:

```r
pred_ci <- predict(
  fit,
  times = c(36, 60, 84, 120),
  conf.int = TRUE,
  conf.level = 0.95,
  B = 1000
)
```

Turn confidence intervals off when only point estimates are needed:

```r
pred_point <- predict(
  fit,
  times = c(36, 60, 120),
  conf.int = FALSE
)
```

## 4. Fit multiple extrapolation models with `extrap()`

### One parametric model

```r
fit_weibull <- extrap(
  sim2_example,
  time = time,
  event = status,
  models = "weibull",
  cutoff = 36
)

fit_weibull$metrics
fit_weibull$fits$weibull
```

### Selected parametric models plus fssck

```r
fit_selected <- extrap(
  sim2_example,
  time = time,
  event = status,
  models = c("weibull", "gengamma", "fssck"),
  cutoff = 36
)

fit_selected$metrics
```

### Conventional Royston-Parmar splines

```r
fit_spline <- extrap(
  sim2_example,
  time = time,
  event = status,
  models = "spline",
  spline_k = c(1, 2, 3),
  cutoff = 36
)

fit_spline$metrics
fit_spline$fits$spline_k1
fit_spline$fits$spline_k2
fit_spline$fits$spline_k3
```

### All standard models

```r
fit_all <- extrap(
  sim2_example,
  time = time,
  event = status,
  models = "all",
  spline_k = 1:3,
  cutoff = 36
)

fit_all$metrics
```

`models = "all"` fits the six standard parametric distributions (`exp`, `weibull`, `gompertz`, `lnorm`, `llogis`, `gengamma`), conventional RP splines for the requested `spline_k`, and fssck.

Each original model object is retained in `fits`:

```r
fit_all$fits$weibull
fit_all$fits$spline_k2
fit_all$fits$fssck
```

The comparison table contains AIC, BIC, log-likelihood, and parameter counts:

```r
fit_all$metrics
```

## 5. Common prediction interface

The same `predict()` interface works for individual package model fits and multi-model `extrap()` results.

```r
predict(
  fit_all$fits$weibull,
  times = c(36, 60, 84, 120)
)

predict(
  fit_all$fits$spline_k2,
  times = c(36, 60, 84, 120)
)

predict(
  fit_all$fits$fssck,
  times = c(36, 60, 84, 120)
)
```

Predict all fitted models together:

```r
pred_all <- predict(
  fit_all,
  horizon = 120
)

head(pred_all)
```

Or select particular models:

```r
pred_subset <- predict(
  fit_all,
  models = c("weibull", "spline_k2", "fssck"),
  horizon = 120
)
```

## 6. Plot predicted and extrapolated survival

`predict()` returns an `fssck_prediction` object that can be plotted directly. The Kaplan-Meier curve is included by default (`km = TRUE`).

```r
pred_grid <- predict(fit_all, horizon = 120)
plot(pred_grid)
```

Default plot behavior includes:

- Kaplan-Meier: black solid line
- Kaplan-Meier confidence limits: red dashed lines
- fitted/extrapolated model curves
- fssck curve: blue solid line
- selected fssck knots: gray dashed vertical lines
- observed-data cutoff: black dotted vertical line

Show prediction curves without Kaplan-Meier survival:

```r
plot(pred_grid, km = FALSE)
```

Show selected models and their model-based confidence limits:

```r
plot(
  pred_grid,
  models = c("gengamma", "fssck"),
  model.conf.int = TRUE
)
```

Fitted objects can also be plotted directly as a convenience. In that case `plot()` delegates prediction to `predict()`:

```r
plot(fit, horizon = 120)
plot(fit_all, horizon = 180)
```

For reusable prediction results, the explicit Fit -> Predict -> Plot workflow is recommended:

```r
fit_all <- extrap(
  sim2_example,
  time = time,
  event = status,
  models = c("weibull", "gengamma", "fssck"),
  cutoff = 36
)

pred_all <- predict(fit_all, horizon = 120)
plot(pred_all)
```

## Help pages

```r
?scgks
?fssck
?extrap
?predict.fssck_model
?plot.fssck_model
?plot.fssck_prediction
?sim2_example
```

## Author

**Jin Hyun Nam**  
GitHub: [@elflini](https://github.com/elflini)
