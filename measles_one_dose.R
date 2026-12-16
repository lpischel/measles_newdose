
library(deSolve)
library(ggplot2)
library(tibble)

theme_set (theme_minimal())

age_upper <- c(seq(1, 20), seq(25, 65, by = 5), 80)
age_lower <- c(0, head(age_upper, -1))
age_width <- age_upper - age_lower
n_age <- length(age_upper)

s_age <- seq_len(n_age)
i_age <- n_age + s_age
r_age <- 2 * n_age + s_age
juveniles <- which(age_upper <= 20)
adults <- which(age_lower >= 20)

beta_mat <- matrix(0.005, nrow = n_age, ncol = n_age)
beta_mat[juveniles, juveniles] <- 0.02
beta_mat[adults, adults] <- 0.01

aging_mat <- diag(-1 / age_width)
aging_mat[row(aging_mat) - col(aging_mat) == 1] <-
  1 / head(age_width, -1)
# set S number 
initial_age <- c(
  S = c(rep(100, 20), rep(0, 5), rep(200, 5)),
  I = c(rep(0, 25), 1, rep(0, 4)),
  R = c(rep(0, 20), rep(1000, 5), rep(0, 5))
)


#' Calculate rates of change in the age-structured SIR model
#'
#' Describe transmission, recovery, ageing, and births between campaigns.
#' Routine vaccination immunises susceptible people as they enter the
#' one-year age band.
#' R represents immunity from either recovery or vaccination.
#'
#' @param t Current simulation time in years, supplied by deSolve.
#'   The rates do not depend explicitly on time.
#' @param x Numeric vector of population counts, ordered as all susceptible
#'   age bands, then all infectious age bands, then all immune age bands.
#' @param p Parameter list containing s_index, i_index, and r_index (positions
#'   of each state in x), beta_mat (transmission rates between age bands),
#'   recovery (recovery rate per year), births (people born per year), and
#'   aging_mat (rates of movement between age bands, including deaths),
#'   routine_coverage (the fraction immunised at 12 months), and
#'   routine_age_index (the index of the age band starting at 12 months).
#' @param ... Additional arguments accepted for compatibility with deSolve;
#'   not used here.
#'
#' @details Campaign transfers are handled separately by sia_event().
#' @return A list containing one numeric vector of rates of change in people
#'   per year, in the same order as x. This is the format deSolve expects
#'   from an ODE function, not a completed simulation.
age_vaccination_model <- function(t, x, p, ...) {
  # Unpack all states from the vector using the relevant indices
  s_index <- p[["s_index"]]
  i_index <- p[["i_index"]]
  r_index <- p[["r_index"]]
  
  s <- x[s_index]
  i <- x[i_index]
  r <- x[r_index]
  
  # Unpack parameters
  beta_mat <- p[["beta_mat"]]
  recovery <- p[["recovery"]]
  births <- p[["births"]]
  aging_mat <- p[["aging_mat"]]
  routine_coverage <- p[["routine_coverage"]]
  
  lambda <- beta_mat %*% i
  
  dsdt <- -lambda * s + aging_mat %*% s
  didt <- lambda * s + aging_mat %*% i - recovery * i
  drdt <- aging_mat %*% r + recovery * i
  
  # Apply routine vaccination to susceptible people aging into the
  # one-year age band rather than to newborns.
  if (routine_coverage > 0) {
    routine_age_index <- p[["routine_age_index"]]
    if (
      length(routine_age_index) != 1 ||
      !is.finite(routine_age_index) ||
      routine_age_index != as.integer(routine_age_index) ||
      routine_age_index < 2 ||
      routine_age_index > length(s)
    ) {
      stop("routine_age_index must identify an age band after the first band.")
    }
    aging_outflow <- -aging_mat[routine_age_index - 1, routine_age_index - 1] *
      s[routine_age_index - 1]
    immunised <- routine_coverage * aging_outflow
    dsdt[routine_age_index] <- dsdt[routine_age_index] - immunised
    drdt[routine_age_index] <- drdt[routine_age_index] + immunised
  }
  
  # Return the ODEs in a list
  list(c(dsdt, didt, drdt))
}

#' Add cumulative infections by age at infection to the SIR model
age_vaccination_model_with_cases <- function(t, x, p, ...) {
  rates <- age_vaccination_model(t, x, p, ...)[[1]]
  incidence <- (p$beta_mat %*% x[p$i_index]) * x[p$s_index]
  list(c(rates, incidence))
}

#' Apply one age-specific SIA campaign
#'
#' Move a fraction of susceptible people in each age band into the immune
#' state instantaneously. Infectious and already immune people are unchanged,
#' and the total population in each age band is conserved.
#'
#' @param t Campaign time in years, supplied by deSolve. The same coverage
#'   is applied at every scheduled campaign, regardless of t.
#' @param x Numeric vector of population counts immediately before the
#'   campaign, ordered as susceptible, infectious, and immune age bands.
#' @param p Parameter list containing s_index and r_index (positions of the
#'   susceptible and immune age bands in x) and sia_coverage (one proportion
#'   between 0 and 1 per age band; zero means that band is not targeted).
#'
#' @return Numeric vector of population counts immediately after the
#'   campaign, with the same length and ordering as x.
sia_event <- function(t, x, p) {
  s_index <- p[["s_index"]]
  i_index <- p[["i_index"]]
  r_index <- p[["r_index"]]
  
  sia_coverage <- p[["sia_coverage"]]
  immunised <- sia_coverage * x[s_index]
  x[s_index] <- x[s_index] - immunised
  x[r_index] <- x[r_index] + immunised
  
  x
}

end_year <- 100
routine_coverage <- 0.1
routine_age_index <- which(age_lower == 1)

# Run SIA campaigns every 5 years until the end of the simulation
sia_years <- seq(3, end_year, by = 5)

sia_min_age <- 0
sia_max_age <- 5
sia_target_coverage <- 0.7

stopifnot(
  sia_min_age %in% c(0, age_upper),
  sia_max_age %in% c(0, age_upper),
  sia_min_age <= sia_max_age
)

# Create a vector of vaccination coverage rates by age group
sia_coverage <- rep(0, n_age)
sia_coverage[
  age_lower >= sia_min_age & age_upper <= sia_max_age
] <- sia_target_coverage

vaccination_params <- list(
  beta_mat = beta_mat,
  recovery = 10,
  births = 100,
  aging_mat = aging_mat,
  s_index = s_age,
  i_index = i_age,
  r_index = r_age,
  routine_coverage = routine_coverage,
  routine_age_index = routine_age_index,
  sia_coverage = sia_coverage
)

# simulate campaigns as instantaneous events

#' Check vaccination settings before running the simulation
#'
#' Stop with an explanatory error if the end year, coverage, or campaign
#' schedule is invalid. Coverage values are proportions, not percentages.
#'
#' @param end_year Single positive, finite number giving the simulation
#'   duration in years.
#' @param routine_coverage Single proportion between 0 and 1 giving the
#'   fraction of susceptible people immunised when they reach 12 months.
#' @param sia_coverage Numeric vector with one proportion between 0 and 1
#'   per age band, giving the fraction of susceptibles immunised per campaign.
#' @param sia_years Numeric vector of campaign years measured from simulation
#'   start. Every year must be between 0 and end_year, including both endpoints.
#'   Use numeric(0) for no campaigns. Duplicate years are allowed here;
#'   the simulator removes duplicates before scheduling events.
#' @param n_age Number of age bands; determines the required length of
#'   sia_coverage.
#'
#' @return NULL when the checked settings are valid. Otherwise, stops with
#'   an error identifying the setting to fix; does not modify the settings.
#' @examples
#' validate_vaccination_settings(
#'   end_year = 20, routine_coverage = 0.8,
#'   sia_coverage = rep(0.9, 30), sia_years = c(5, 10), n_age = 30
#' )
validate_vaccination_settings <- function(
    end_year,
    routine_coverage,
    sia_coverage,
    sia_years,
    n_age
) {
  # The simulation needs one positive end year.
  if (!is.numeric(end_year) || length(end_year) != 1) {
    stop("end_year must be a single number, for example 40.")
  }
  if (!is.finite(end_year) || end_year <= 0) {
    stop(
      "end_year must be greater than zero and cannot be missing or infinite."
    )
  }
  
  # Routine vaccination uses one coverage value for people reaching 12 months.
  if (!is.numeric(routine_coverage) || length(routine_coverage) != 1) {
    stop("routine_coverage must be a single proportion, for example 0.8.")
  }
  if (!is.finite(routine_coverage)) {
    stop("routine_coverage cannot be missing or infinite.")
  }
  if (routine_coverage < 0 || routine_coverage > 1) {
    stop(
      "routine_coverage must be between 0 and 1 (not a percentage such as 80)."
    )
  }
  
  # Each age band needs its own SIA coverage, including zero for untargeted bands.
  if (!is.numeric(sia_coverage) || length(sia_coverage) != n_age) {
    stop("sia_coverage must contain one numeric coverage value per age band.")
  }
  if (!all(is.finite(sia_coverage))) {
    stop("sia_coverage cannot contain missing or infinite values.")
  }
  if (!all(sia_coverage >= 0 & sia_coverage <= 1)) {
    stop("Every value in sia_coverage must be between 0 and 1.")
  }
  
  # An empty numeric vector is allowed: it means there are no campaigns.
  if (!is.numeric(sia_years)) {
    stop("sia_years must be a numeric vector, such as c(5, 9), or numeric(0).")
  }
  if (!all(is.finite(sia_years))) {
    stop("sia_years cannot contain missing or infinite values.")
  }
  if (!all(sia_years >= 0 & sia_years <= end_year)) {
    stop(
      "Every entry in sia_years must be between 0 and end_year, including both endpoints."
    )
  }
}

#' Simulate routine vaccination with optional SIA campaigns
#'
#' Validate the settings and solve the age-structured SIR model using
#' deSolve. Routine vaccination operates throughout the simulation;
#' scheduled SIAs are additional instantaneous events.
#'
#' @param y Initial numeric vector of population counts, ordered as all
#'   susceptible age bands, then infectious age bands, then immune age bands.
#' @param p Parameter list used by age_vaccination_model() and sia_event(),
#'   including routine_coverage and the age-specific sia_coverage vector.
#' @param end_year Single positive, finite simulation duration in years.
#' @param sia_years Numeric vector of campaign years between 0 and end_year,
#'   including both endpoints. Defaults to numeric(0), meaning routine only.
#'   Years are sorted and duplicates removed so each campaign runs once.
#' @param track_cases If TRUE, append cumulative infection counts for each
#'   age band, starting at zero and excluding initially infectious people.
#'
#' @details Uses fixed-step RK4 with internal steps of 0.005 years, matching
#'   the JavaScript implementation. Output times are spaced 0.1 years apart,
#'   with end_year and all campaign years added to ensure campaigns occur
#'   at their specified times.
#'   Endpoint campaigns are applied explicitly: the first and last rows show
#'   post-campaign counts when a campaign is scheduled at that endpoint.
#'   Interior campaign rows show pre-campaign counts, following deSolve.
#' @return A deSolve simulation matrix with a time column followed by
#'   population counts in the same state order as y. When track_cases is TRUE,
#'   cumulative infection counts are appended as cases_1, cases_2, and so on.
simulate_age_vaccination <- function(
    y,
    p,
    end_year,
    sia_years = numeric(0),
    track_cases = FALSE
) {
  validate_vaccination_settings(
    end_year = end_year,
    routine_coverage = p$routine_coverage,
    sia_coverage = p$sia_coverage,
    sia_years = sia_years,
    n_age = length(p$s_index)
  )

  if (!is.logical(track_cases) || length(track_cases) != 1 || is.na(track_cases)) {
    stop("track_cases must be TRUE or FALSE.")
  }
  if (track_cases) {
    case_names <- paste0("cases_", seq_along(p$s_index))
    y <- c(y, setNames(rep(0, length(case_names)), case_names))
  }
  
  campaign_times <- sort(unique(sia_years))
  
  # Create a vector of times to simulate and return in a deSolve object,
  # ensuring all SIA campaign times are included
  times <- sort(unique(c(
    seq(0, end_year, by = 0.1),
    end_year,
    campaign_times
  )))
  
  # Apply a year-0 campaign to the initial population before integration.
  if (0 %in% campaign_times) {
    y <- sia_event(0, y, p)
  }
  
  # Let deSolve handle only campaigns strictly inside the simulation window.
  interior_campaigns <- campaign_times[
    campaign_times > 0 & campaign_times < end_year
  ]
  events <- if (length(interior_campaigns) > 0) {
    list(func = sia_event, time = interior_campaigns)
  } else {
    NULL
  }
  
  solution <- deSolve::ode(
    y = y,
    times = times,
    func = if (track_cases) age_vaccination_model_with_cases else age_vaccination_model,
    parms = p,
    events = events,
    method = "rk4",
    hini = 0.005
  )
  
  # Do not use an incomplete or numerically invalid trajectory in the plots.
  if (
    nrow(solution) != length(times) ||
    !all(is.finite(solution)) ||
    any(solution[, -1] < -1e-10)
  ) {
    stop(
      "Integration failed to return a complete, valid population trajectory."
    )
  }
  
  # Include a final-year campaign in the returned population counts.
  if (end_year %in% campaign_times) {
    final_row <- nrow(solution)
    solution[final_row, -1] <- sia_event(
      end_year,
      solution[final_row, -1],
      p
    )
  }
  
  solution
}

# Run both intervetnios scenarios from same initial population
routine_only <- simulate_age_vaccination(
  initial_age,
  vaccination_params,
  end_year,
  track_cases = TRUE
)

routine_and_sia <- simulate_age_vaccination(
  initial_age,
  vaccination_params,
  end_year,
  sia_years,
  track_cases = TRUE
)

library(tibble)

#' Compare cumulative infections by age at infection across two scenarios
cases_averted_by_age_band <- function(baseline, intervention) {
  case_names <- paste0("cases_", seq_len(n_age))
  if (!all(case_names %in% colnames(baseline)) ||
      !all(case_names %in% colnames(intervention))) {
    stop("Both simulations must use track_cases = TRUE.")
  }
  if (baseline[1, "time"] != intervention[1, "time"] ||
      baseline[nrow(baseline), "time"] != intervention[nrow(intervention), "time"]) {
    stop("Both simulations must cover the same time period.")
  }
  baseline_cases <- unname(baseline[nrow(baseline), case_names])
  sia_cases <- unname(intervention[nrow(intervention), case_names])
  tibble(
    age_lower = age_lower,
    age_upper = age_upper,
    routine_only_cases = baseline_cases,
    routine_and_sia_cases = sia_cases,
    cases_averted = baseline_cases - sia_cases
  )
}

cases_averted_by_age <- cases_averted_by_age_band(routine_only, routine_and_sia)
print(cases_averted_by_age, n = n_age)

# The display groups aggregate existing model bands; they do not change ageing.
plot_age_groups <- list(
  "0–1" = 1,
  "1–2" = 2,
  "2–3" = 3,
  "3–4" = 4,
  "4–5" = 5,
  "5–10" = 6:10,
  "10–15" = 11:15,
  "15+" = 16:n_age
)

#' Summarise infectious counts for the displayed age groups
#'
#' Show one-year bands below age 5, five-year bands from 5 to 15, and
#' a final 15+ group. Counts are currently infectious people, not new cases.
#'
#' @param solution Simulation matrix returned by simulate_age_vaccination(),
#'   with time in the first column and state counts in the remaining columns.
#' @param scenario Single character label identifying the vaccination
#'   strategy, for example "Routine only" or "Routine + SIA".
#'
#' @details Uses the worksheet's i_age indices and plot_age_groups list.
#'   Age ranges include their lower boundary and exclude their upper boundary.
#'   The 15+ group includes all remaining model bands, through age 80.
#' @return Long-format data frame with columns time (years), infectious
#'   (total count), age_group (ordered factor), and scenario.
infectious_by_age <- function(solution, scenario) {
  group_data <- lapply(names(plot_age_groups), function(age_group) {
    indices <- plot_age_groups[[age_group]]
    tibble(
      time = solution[, "time"],
      infectious = rowSums(solution[, 1 + i_age[indices], drop = FALSE]),
      age_group = factor(age_group, levels = names(plot_age_groups)),
      scenario = scenario
    )
  })
  do.call(rbind, group_data)
}

vaccination_comparison <- rbind(
  infectious_by_age(routine_only, "Routine only"),
  infectious_by_age(routine_and_sia, "Routine + SIA")
)

# Fix the column order: routine vaccination first, then routine plus SIAs.
vaccination_comparison$scenario <- factor(
  vaccination_comparison$scenario,
  levels = c("Routine only", "Routine + SIA")
)

ggplot(
  vaccination_comparison,
  aes(time, infectious, colour = scenario)
) +
  geom_vline(
    xintercept = sort(unique(sia_years)),
    linetype = "dashed",
    colour = "grey30"
  ) +
  geom_line(linewidth = 1.5) +
  facet_wrap(~age_group, scales = "free_y", ncol = 1) +
  scale_colour_manual(
    values = c(
      `Routine + SIA` = "#17643A",
      `Routine only` = "#5B2C83"
    )
  ) +
  labs(
    x = "Years since simulation start",
    y = "Number infectious",
    colour = "Vaccination strategy",
    linetype = "Vaccination strategy"
  ) +
  theme(legend.position = "top")


#' update initial vaccine timing so that both RI and RI + SIA start with a single
#' SIA with 80% coverage for children between 0 and 15 years wtih all subsequent
#' SIAs and RI + SIA having the original coverage
#' 

initial_sia_params <- vaccination_params 
initial_sia_params$sia_coverage[
  age_lower >=0 & age_upper <=15
]  <0.08

# apply initial campgian once before eith simulation
initial_after_sia <-sia_event(0,initial_age, initial_sia_params)

routine_only_initial_sia <- simulate_age_vaccination(
  initial_after_sia,
  vaccination_params,
  end_year
)

routine_and_sia_initial_sia <- simulate_age_vaccination(
  initial_after_sia,
  vaccination_params,
  end_year,
  sia_years
)

initial_sia_comparison <- rbind(
  infectious_by_age(routine_only_initial_sia, "Routine only"),
  infectious_by_age(routine_and_sia_initial_sia, "Routine + SIA")
)


initial_sia_comparison$scenario <- factor(
  initial_sia_comparison$scenario,
  levels = levels(vaccination_comparison$scenario)
)

ggplot(
  initial_sia_comparison,
  aes(time, infectious, colour = scenario)
) +
  geom_vline(
    xintercept = sort(unique(c(0, sia_years))),
    linetype = "dashed",
    colour = "grey30"
  ) +
  geom_line(linewidth = 1.5) +
  facet_wrap(~age_group, scales = "free_y", ncol = 1) +
  scale_colour_manual(
    values = c(
      `Routine + SIA` = "#17643A",
      `Routine only` = "#5B2C83"
    )
  ) +
  labs(
    subtitle = "Both strategies begin with an 80% SIA for ages 0–15",
    x = "Years since simulation start",
    y = "Number infectious",
    colour = "Vaccination strategy",
    linetype = "Vaccination strategy"
  ) +
  theme(legend.position = "top")
# from https://training-measles-analytics.org/content/interactive-sessions/age-structured-interventions



