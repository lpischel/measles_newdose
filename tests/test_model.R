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
cat("All model tests passed\n")
