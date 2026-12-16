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

`SIA_onedose.R` also creates and prints `infections_by_age`, a table of
cumulative new infections by age group over its 180-day simulation. It includes
infections and infections averted for routine vaccination versus routine plus
SIA, both with and without the initial SIA campaign. These fractional model
counts exclude the initially infectious person.

In `SIA_onedose.R`, routine vaccination targets the population immunity
assumptions at age 1 (75% one-dose coverage at 93% effectiveness) and age 5
(92.5% two-dose coverage at 97% effectiveness plus 3.5% one-dose coverage).
These doses apply to cohorts aging into those age bands during the simulation;
the initial age-specific susceptibility is set separately.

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
