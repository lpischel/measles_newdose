us_age_population <- function(population_size = 100000) {
  if (length(population_size) != 1L || !is.numeric(population_size) ||
      !is.finite(population_size) || population_size < 1 ||
      population_size != floor(population_size)) {
    stop("population_size must be a positive whole number")
  }

  # Illustrative shares in five-year age bands, ending with 85+.
  shares <- c(6.0, 6.1, 6.4, 6.5, 6.8, 7.0, 7.0, 6.7, 6.4, 6.2,
              6.4, 6.3, 6.0, 5.6, 4.9, 3.8, 2.8, 1.8, 1.3)
  ages <- 0:100
  bands <- pmin(ages %/% 5L + 1L, length(shares))
  weights <- shares[bands] / tabulate(bands)[bands]
  expected <- population_size * weights / sum(weights)
  population <- floor(expected)
  remainder <- as.integer(population_size - sum(population))
  if (remainder > 0L) {
    indices <- order(expected - population, decreasing = TRUE)[seq_len(remainder)]
    population[indices] <- population[indices] + 1
  }
  setNames(population, ages)
}

cohort_immunity <- function(birth_year, immunity_1957 = 0.93) {
  if (!is.numeric(birth_year) || any(!is.finite(birth_year)) ||
      any(birth_year != floor(birth_year))) {
    stop("birth_year must contain whole years")
  }
  if (length(immunity_1957) != 1L || !is.numeric(immunity_1957) ||
      !is.finite(immunity_1957) || immunity_1957 < 0 || immunity_1957 > 1) {
    stop("immunity_1957 must be a probability")
  }
  ifelse(birth_year < 1957, 1,
         ifelse(birth_year == 1957, immunity_1957,
                ifelse(birth_year <= 1989, 0.93, 0.97)))
}

simulate_measles <- function(population = us_age_population(), start_year = 2020,
                             days = 365, initial_infectious = 10, R0 = 15,
                             latent_days = 8, infectious_days = 7,
                             immunity_1957 = 0.93) {
  .simulate_measles(population, start_year, days, initial_infectious, R0,
                    latent_days, infectious_days, immunity_1957, FALSE)
}

simulate_measles_deterministic <- function(
    population = us_age_population(), start_year = 2020,
    days = 365, initial_infectious = 10, R0 = 15,
    latent_days = 8, infectious_days = 7, immunity_1957 = 0.93) {
  .simulate_measles(population, start_year, days, initial_infectious, R0,
                    latent_days, infectious_days, immunity_1957, TRUE)
}

.simulate_measles <- function(population, start_year, days, initial_infectious,
                              R0, latent_days, infectious_days, immunity_1957,
                              deterministic) {
  scalar_whole <- function(x, minimum) {
    length(x) == 1L && is.numeric(x) && is.finite(x) &&
      x >= minimum && x == floor(x)
  }
  positive_scalar <- function(x) {
    length(x) == 1L && is.numeric(x) && is.finite(x) && x > 0
  }
  ages <- suppressWarnings(as.numeric(names(population)))
  if (!is.numeric(population) || !length(population) ||
      is.null(names(population)) || any(!is.finite(population)) ||
      any(population < 0 | population != floor(population)) ||
      sum(population) < 1 || any(!is.finite(ages)) ||
      any(ages < 0 | ages != floor(ages)) || anyDuplicated(ages)) {
    stop("population must be a nonempty named vector of counts by whole age")
  }
  if (!scalar_whole(start_year, 0) || !scalar_whole(days, 0) ||
      !scalar_whole(initial_infectious, 0)) {
    stop("start_year, days, and initial_infectious must be nonnegative whole numbers")
  }
  if (!positive_scalar(R0) || !positive_scalar(latent_days) ||
      !positive_scalar(infectious_days)) {
    stop("R0, latent_days, and infectious_days must be positive")
  }

  birth_year <- start_year - ages
  immunity <- cohort_immunity(birth_year, immunity_1957)
  susceptible <- if (deterministic) {
    population * (1 - immunity)
  } else {
    rbinom(length(population), population, 1 - immunity)
  }
  if (initial_infectious > sum(susceptible)) {
    stop(if (deterministic) {
      "initial_infectious exceeds the expected susceptible population"
    } else {
      "initial_infectious exceeds the sampled susceptible population"
    })
  }
  infectious <- numeric(length(population))
  if (deterministic) {
    if (initial_infectious > 0) {
      infectious <- initial_infectious * susceptible / sum(susceptible)
    }
  } else {
    remaining_cases <- initial_infectious
    remaining_population <- sum(susceptible)
    for (i in seq_along(susceptible)) {
      if (remaining_cases > 0) {
        infectious[i] <- rhyper(1, susceptible[i],
                                remaining_population - susceptible[i], remaining_cases)
        remaining_cases <- remaining_cases - infectious[i]
      }
      remaining_population <- remaining_population - susceptible[i]
    }
  }
  susceptible <- susceptible - infectious
  exposed <- numeric(length(population))
  recovered <- population - susceptible - infectious
  progression_probability <- -expm1(-1 / latent_days)
  recovery_probability <- -expm1(-1 / infectious_days)
  beta <- R0 * recovery_probability

  result <- vector("list", days + 1)
  for (day in 0:days) {
    new_exposures <- new_infectious <- numeric(length(population))
    if (day > 0) {
      force <- beta * sum(infectious) / sum(population)
      if (deterministic) {
        new_exposures <- susceptible * -expm1(-force)
        new_infectious <- exposed * progression_probability
        new_recoveries <- infectious * recovery_probability
      } else {
        new_exposures <- rbinom(length(population), susceptible, -expm1(-force))
        new_infectious <- rbinom(length(population), exposed, progression_probability)
        new_recoveries <- rbinom(length(population), infectious, recovery_probability)
      }
      susceptible <- susceptible - new_exposures
      exposed <- exposed + new_exposures - new_infectious
      infectious <- infectious + new_infectious - new_recoveries
      recovered <- recovered + new_recoveries
    }
    result[[day + 1]] <- data.frame(
      day = day, age = ages, birth_year = birth_year,
      S = susceptible, E = exposed, I = infectious, R = recovered,
      new_exposures = new_exposures, new_infectious = new_infectious
    )
  }
  do.call(rbind, result)
}
