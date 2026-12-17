# Measles models

These dependency-free R models simulate daily measles transmission in an
age-structured population. They are exploratory models, not forecasts.

## Run

From the repository directory, in R:

```r
source("measles_model.R")
set.seed(123)
result <- simulate_measles()
daily <- aggregate(cbind(S, E, I, R, new_exposures, new_infectious) ~ day,
                   data = result, sum)
head(daily)
plot(daily$day, daily$I, type = "l", xlab = "Day",
     ylab = "Infectious people")
```

Each row of `result` represents one age and day. `S`, `E`, `I` and `R` are
susceptible, exposed (infected but not infectious), infectious, and immune
(initially immune or recovered); incidence columns count transitions on that
day. Day 0 includes the seeded infectious people, not new transitions. Use
different random seeds and repeat simulations to assess stochastic variation.

For the deterministic counterpart, use the same arguments and output format:

```r
deterministic <- simulate_measles_deterministic(days = 90)
```

It uses expected immune and susceptible counts and allocates initial infections
proportionally among susceptible age groups. Daily transitions are the expected
counts for the current state, so counts can be fractional. It does not use or
modify the random seed. Because transmission is nonlinear, its trajectory is
not necessarily the average of stochastic simulations.

Run the checks with `Rscript tests/test_model.R`.

## SIA cases averted

`measles_one_dose.R` requires the R packages `deSolve`, `ggplot2`, and `tibble`.
After running `source("measles_one_dose.R")`, `cases_averted_by_age` contains
the cumulative infections in each model age band for routine vaccination alone
and routine vaccination plus the scheduled SIAs, and their difference. Age
bands include the lower bound and exclude the upper bound. Counts are by age at
infection, cover the full simulation, exclude initially infectious people, and
can be fractional. A negative difference means more infections in the SIA
scenario over the chosen period.

These are total cases averted in each age band, not indirect effects alone:
the model does not track vaccination status or distinguish direct protection
from reduced transmission. For another comparison, run both simulations with
`track_cases = TRUE` and pass them to `cases_averted_by_age_band()`.
Run the SIA checks with `Rscript tests/test_sia_cases.R`.

`SIA_onedose.R` is an exploratory draft with a two-year simulation. First
source `pop_est_vaccine.R`, then source `SIA_onedose.R`. It requires `deSolve`,
`tidyverse`, and `socialmixr`, plus network access to the Census data. Its
`infections_by_age` table compares cumulative new infections (excluding the
seed) across the routine and SIA scenarios, with and without a shared initial
campaign.

The draft tracks both routine and total recorded doses (zero, one, or two or
more) for each disease state. Initial dose shares are illustrative assumptions
consistent with the population table; their recorded doses are assumed to
have been routine doses. Any additional immunity needed to match the table is
assigned across the remaining nonimmune people. Routine uptake is conditional
on routine-dose history: 75% of entrants with no routine dose at age 1, 60%
of those still without one at age 2, and 92.5% of one-routine-dose entrants at
age 5. An SIA does not cancel routine eligibility. These are not population
coverage targets: for example, in the absence of other events, the implied
two-routine-dose fraction after age 5 is 83.25%, not 92.5%. There is no
additional catch-up after age 2. First-dose response is 93%; the assumed
conditional response to a second dose is (0.97 - 0.93) / (1 - 0.93), under
an all-or-nothing model. A campaign reaches the same fraction of each disease
and dose state, counts as a dose, and has no additional effect after two doses.
The model does not enforce a minimum interval between doses. The shared
initial campaign covers ages 1–17; neither infant band is targeted.
These assumptions require sensitivity analysis and should not be taken as
estimated uptake or clinical guidance.

Maternal protection has its own state and wanes into susceptibility. Initially,
the younger infant band uses the population table's 35% protected assumption,
and the older band has none. Illustrative defaults put 80% of newborns in this
state and use a waning rate of 4 per year; these values are not fitted to the
initial table and should be calibrated together. Maternal protection is not
boosted by vaccination. The coarse bands retain exponential ageing, so
vaccination and waning do not occur at precise individual ages. Initial and
dynamic coverage need not match, and neither the model nor these defaults
should be used as a forecast without further calibration and validation.
Run its focused checks with `Rscript tests/test_sia_initial.R` and
`Rscript tests/test_sia_onedose_cases.R`; the latter requires `deSolve`.

## Population and immunity

The default population has 100,000 people and an **illustrative**, approximate
U.S.-like age distribution, not official Census counts. Its 5-year age-band
shares are in `us_age_population()`; people within each band are distributed
uniformly by age, and the 85+ band is represented by ages 85–100. The
distribution is fixed for any chosen start year. For analyses, supply
year-specific U.S. counts instead as a numeric vector named by single-year age:

```r
population <- c("0" = 1000, "31" = 1200, "64" = 800)
set.seed(123)
result <- simulate_measles(population = population, start_year = 2020,
                           initial_infectious = 1)
```

Birth year is approximated as `start_year - age` (birthdays within the year are
not represented). Initially, individuals are independently immune with the
following probabilities:

* Born before 1957: 100%.
* Born 1958–1989: 93% (one dose).
* Born 1990 onward: 97% (two doses).

The request does not specify those born in 1957. The default assumes 93%
immunity for this cohort; set `immunity_1957` to a different probability if
needed. Vaccine effectiveness is treated as individual all-or-nothing
protection, with complete uptake, including young children. Actual coverage,
vaccination schedules, waning, and natural immunity after 1956 are not modeled.

## Transmission assumptions

The stochastic model uses binomial daily transitions in a closed SEIR
population, with homogeneous mixing across ages. The deterministic model
uses the corresponding expected transitions in the same discrete-time model.
The force of infection is
`R0 * (1 - exp(-1 / infectious_days)) * I / N` per day. Exposed and infectious
people progress with daily probabilities `1 - exp(-1 / latent_days)` and
`1 - exp(-1 / infectious_days)`, respectively; new exposures cannot progress
until a later day. Defaults are R0 = 15, latent period = 8 days, and infectious
period = 7 days. These are illustrative parameters, not a fitted model.
Age-specific contact patterns, births, deaths, migration, aging and vaccination
over time are not included. Cohort immunity and ages are fixed at simulation
start, so long simulations should be interpreted with particular caution.
The stochastic model samples initial infectious cases from the initially
susceptible population and errors if too few susceptible people are sampled.
The deterministic model errors if its expected susceptible population is
smaller than the requested number of initial infectious cases.
