source("measles_model.R")

stopifnot(identical(unname(cohort_immunity(c(1956, 1957, 1958, 1989, 1990))),
                    c(1, 0.93, 0.93, 0.93, 0.97)))
stopifnot(cohort_immunity(1957, immunity_1957 = 0.5) == 0.5)
stopifnot(sum(us_age_population(12345)) == 12345,
          length(us_age_population()) == 101)

set.seed(42)
cohorts <- simulate_measles(c("64" = 100000, "63" = 100000,
                              "62" = 100000, "31" = 100000,
                              "30" = 100000),
                            days = 0, initial_infectious = 0)
stopifnot(cohorts$S[1] == 0,
          all(abs(cohorts$S[2:4] / 100000 - 0.07) < 0.003),
          abs(cohorts$S[5] / 100000 - 0.03) < 0.003)

set.seed(123)
run <- simulate_measles(days = 90)
set.seed(123)
stopifnot(identical(run, simulate_measles(days = 90)))
initial <- run[run$day == 0, ]
stopifnot(sum(initial$I) == 10, all(initial$E == 0),
          all(run$S >= 0 & run$E >= 0 & run$I >= 0 & run$R >= 0),
          all(run$S + run$E + run$I + run$R ==
                rep(us_age_population(), 91)))
for (age in unique(run$age)) {
  group <- run[run$age == age, ]
  stopifnot(all(-diff(group$S) == group$new_exposures[-1]),
            all(diff(group$E) == group$new_exposures[-1] -
                  group$new_infectious[-1]))
}

set.seed(99)
no_cases <- simulate_measles(days = 20, initial_infectious = 0)
stopifnot(all(no_cases$I == 0), all(no_cases$E == 0),
          all(no_cases$new_exposures == 0))
bad_input <- try(simulate_measles(c("64" = 100), initial_infectious = 1),
                 silent = TRUE)
stopifnot(inherits(bad_input, "try-error"))
stopifnot(inherits(try(simulate_measles(c("young" = 100)), silent = TRUE),
                   "try-error"))

population <- c("64" = 100, "63" = 100, "30" = 100)
set.seed(123)
seed_before <- .Random.seed
deterministic <- simulate_measles_deterministic(
  population, days = 2, initial_infectious = 5, immunity_1957 = 0.5)
stopifnot(identical(seed_before, .Random.seed))
set.seed(456)
stopifnot(identical(deterministic, simulate_measles_deterministic(
  population, days = 2, initial_infectious = 5, immunity_1957 = 0.5)))
initial <- deterministic[deterministic$day == 0, ]
expected_susceptible <- c(0, 50, 3)
expected_infectious <- 5 * expected_susceptible / sum(expected_susceptible)
stopifnot(isTRUE(all.equal(initial$I, expected_infectious)),
          isTRUE(all.equal(initial$S, expected_susceptible - expected_infectious)),
          all(initial$E == 0),
          isTRUE(all.equal(initial$R, unname(population) - expected_susceptible)))

day1 <- deterministic[deterministic$day == 1, ]
day2 <- deterministic[deterministic$day == 2, ]
recovery_probability <- -expm1(-1 / 7)
progression_probability <- -expm1(-1 / 8)
expected_exposures <- initial$S * -expm1(-15 * recovery_probability * 5 / 300)
stopifnot(isTRUE(all.equal(day1$new_exposures, expected_exposures)),
          all(day1$new_infectious == 0),
          isTRUE(all.equal(day1$I, initial$I * (1 - recovery_probability))),
          isTRUE(all.equal(day2$new_infectious, day1$E * progression_probability)),
          all(deterministic$S >= 0 & deterministic$E >= 0 &
                deterministic$I >= 0 & deterministic$R >= 0),
          isTRUE(all.equal(deterministic$S + deterministic$E +
                             deterministic$I + deterministic$R,
                           rep(unname(population), 3))))

no_cases <- simulate_measles_deterministic(c("64" = 100), days = 2,
                                           initial_infectious = 0)
stopifnot(all(no_cases$I == 0), all(no_cases$E == 0),
          all(no_cases$new_exposures == 0),
          inherits(try(simulate_measles_deterministic(
            c("64" = 100), initial_infectious = 1), silent = TRUE), "try-error"),
          inherits(try(simulate_measles_deterministic(
            c("young" = 100)), silent = TRUE), "try-error"))
cat("All model tests passed\n")
