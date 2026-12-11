# Stochastic measles model

This dependency-free R model simulates daily measles transmission in an
age-structured population. It is an exploratory model, not a forecast.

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

Run the checks with `Rscript tests/test_model.R`.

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

The model uses binomial daily transitions in a closed SEIR population, with
homogeneous mixing across ages. The force of infection is
`R0 * (1 - exp(-1 / infectious_days)) * I / N` per day. Exposed and infectious
people progress with daily probabilities `1 - exp(-1 / latent_days)` and
`1 - exp(-1 / infectious_days)`, respectively; new exposures cannot progress
until a later day. Defaults are R0 = 15, latent period = 8 days, and infectious
period = 7 days. These are illustrative parameters, not a fitted model.
Age-specific contact patterns, births, deaths, migration, aging and vaccination
over time are not included. Cohort immunity and ages are fixed at simulation
start, so long simulations should be interpreted with particular caution.
The initial infectious cases are sampled from the initially susceptible
population; the model errors if too few susceptible people are sampled.
