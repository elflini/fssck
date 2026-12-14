\name{sim2_example}
\alias{sim2_example}
\title{Simulation Setting 2 Example Survival Data}
\description{
A single simulated dataset from the continuous multiphase Setting 2 data-generating process used to illustrate \code{scgks()} and \code{fssck()}.
}
\format{
A data frame with 1000 rows and 5 variables:
\describe{
  \item{id}{Subject identifier.}
  \item{event_time}{Latent event time before censoring.}
  \item{dropout_time}{Latent independent dropout time.}
  \item{time}{Observed follow-up time, administratively censored at 36 months.}
  \item{status}{Event indicator: 1 = event, 0 = censored.}
}
}
\details{
The true hazard decreases from 0.070 to 0.012 during months 0-6, remains at 0.012 through month 18, and then increases smoothly toward 0.018. Structural changes occur at 6 and 18 months. The dataset uses n = 1000, a 36-month administrative cutoff, and approximately 10 percent independent dropout. This illustrative realization was selected from the same prespecified Setting 2 data-generating process because the final structural-change-guided BIC procedure recovers knots close to the known locations, at approximately 5.91 and 17.92 months. It is intended to demonstrate package behavior and is not used as evidence of method performance.
}
\source{Simulated from the prespecified Setting 2 data-generating process.}
\examples{
head(sim2_example)
scgks(sim2_example, time = time, event = status)
}
\keyword{datasets}
