\name{scgks}
\alias{scgks}
\title{Structural-Change-Guided Knot Selection}
\usage{
scgks(data, time, event, cutoff = NULL, max_knots = 3L)
}
\arguments{
  \item{data}{A data frame containing the survival data.}
  \item{time}{Time-to-event variable, supplied as a bare column name or a single character string.}
  \item{event}{Event indicator variable, supplied as a bare column name or a single character string. Values must be 0 for censoring and 1 for an event.}
  \item{cutoff}{Administrative follow-up cutoff. If \code{NULL}, the maximum observed time is used. Data must already be censored at or before this cutoff.}
  \item{max_knots}{Maximum number of candidate internal knots retained before final BIC subset selection. Default is 3.}
}
\description{
Selects internal knot locations for a hazard-scale Royston-Parmar model using regression changepoints in log Nelson-Aalen cumulative hazard versus log time, support-based pruning, and final BIC subset selection.
}
\details{
The selection algorithm uses PELT with the MBIC penalty and a technical minimum segment length of 3 event-time points. Each retained segment must span at least 10 percent of observed follow-up and contain at least 10 observed events. Poorly supported changepoints are removed using the increase in local linear-regression residual sum of squares after adjacent segments are merged. After enforcing \code{max_knots}, all retained candidate subsets, including the zero-knot model, are compared by BIC. Exact BIC ties favor fewer internal knots.
}
\value{
A list with \code{n_selected_knots} and \code{selected_knots}. Knot locations are returned on the original time scale.
}
\examples{
sel <- scgks(
  sim2_example,
  time = time,
  event = status,
  cutoff = 36,
  max_knots = 3
)
sel

# Character variable names are also supported.
scgks(sim2_example, time = "time", event = "status", cutoff = 36)

# KM in black, KM confidence limits in red, selected knots in gray.
km <- survival::survfit(
  survival::Surv(time, status) ~ 1,
  data = sim2_example
)
plot(km, conf.int = FALSE, col = "black", lwd = 2,
     xlim = c(0, 36), ylim = c(0, 1), mark.time = FALSE)
lines(c(0, km$time), c(1, km$lower), type = "s",
      col = "red", lty = 2)
lines(c(0, km$time), c(1, km$upper), type = "s",
      col = "red", lty = 2)
if (length(sel$selected_knots)) {
  abline(v = sel$selected_knots, col = "gray60", lty = 2)
}
}
