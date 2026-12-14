# fssck 1.0

First public release of **fssck**.

- Structural-change-guided knot selection with `scgks()` using explicit `time` and `event` variables.
- Structural-change-guided Royston-Parmar model fitting with `fssck()`.
- Unified multi-model fitting with `extrap()` for standard parametric models, conventional Royston-Parmar splines, and fssck.
- Model comparison tables including AIC, BIC, log-likelihood, and number of parameters while retaining the complete underlying `flexsurvreg` / `flexsurvspline` fit objects.
- Unified `predict()` methods for individual fitted models and multi-model `extrap()` objects.
- Prediction horizon handled by `predict()` (`horizon = 120` by default when `times` is omitted); explicit `times` take priority.
- Model-based prediction confidence intervals returned by default.
- `fssck_prediction` objects can be plotted directly; Kaplan-Meier survival and its confidence interval are displayed by default (`km = TRUE`).
- Plot methods support fitted/extrapolated survival curves, model confidence limits, selected fssck knot locations, and the observed-data cutoff.
- Includes `sim2_example`, an illustrative survival dataset with structural changes near 6 and 18 months.
- Automated pkgdown documentation website at `https://elflini.github.io/fssck/` deployed with GitHub Actions.
