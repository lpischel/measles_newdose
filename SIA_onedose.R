
# packages 
library(deSolve)
library(ggplot2)
library(tibble)
library(tidyverse)

theme_set (theme_minimal())

# run pop_est_vaccine.R first 

# create age groups by vaccination
age_upper <- c(0.5, 1, 2, 5, 18, 38, 57, 68, 80)
age_lower <- c(0, head(age_upper, -1))
age_width <- age_upper - age_lower
n_age <- length(age_upper)
age_groups <- c(
  "<6 months", 
  "6–12 months", 
  "1",
  "2–4",
  "5–17",
  "18–37", 
  "38–56", 
  "57–67",
  "68+"
)

# Scale the estimated US age distribution and susceptibility to 100,000 people.
population_by_age <- res %>% filter(bracket != "Total") %>% pull(population) 


table_susceptible_by_age <- res %>%
  filter(bracket != "Total") %>%
  pull(susceptible)


population_scaling_factor <- 100000 / sum(population_by_age)
population_by_age <- population_by_age * population_scaling_factor
table_susceptible_by_age <- table_susceptible_by_age * population_scaling_factor
recovered_by_age <- population_by_age - table_susceptible_by_age

s_age <- seq_len(n_age)
e_age <- n_age + s_age
i_age <- 2 * n_age + s_age
r_age <- 3 * n_age + s_age
juveniles <- which(age_upper <= 18)
adults <- which(age_lower >= 18)

e_age
i_age
r_age

# Measles natural history. Simulation time is in years, so convert the
# daily periods into rates per year.
R0 <- 15
latent_days <- 10
infectious_days <- 8
progression_rate <- 365 / latent_days   # ~36.5 per year
recovery_rate <- 365 / infectious_days  # ~45.6 per year

# --- Age mixing --------------------------------------------------------------
# Contacts per day by age come from the POLYMOD survey (Mossong et al. 2008,
# bundled with socialmixr), reweighted to the 2025 U.S. population and made
# reciprocal (total contacts from group a to b equal those from b to a).
# POLYMOD records age in whole years, so the two infant bands share the
# under-1 row, and contacts with under-1s are split between them by population.
library(socialmixr)
use_contact_matrix <- TRUE  # FALSE gives uniform mixing, as before

contact_age_limits <- c(0, 1, 2, 5, 18, 38, 57, 68)
us_single_year_pop <- aggregate(POPESTIMATE2025 ~ AGE, data = pop, FUN = sum)
names(us_single_year_pop) <- c("lower.age.limit", "population")

set.seed(20251)  # missing contact ages are sampled
polymod_us <- suppressMessages(contact_matrix(
  polymod,
  survey.pop = us_single_year_pop,
  age.limits = contact_age_limits,
  symmetric = TRUE,
  missing.contact.age = "sample",
  weigh.dayofweek = TRUE
))$matrix

# Expand the 8 POLYMOD groups to the model's 9 bands (rows: the person
# making contacts; columns: the age of the person contacted).
band_to_contact_group <- c(1, 1, 2:8)
contact_mat <- polymod_us[band_to_contact_group, band_to_contact_group]
infant_share <- population_by_age[1:2] / sum(population_by_age[1:2])
contact_mat[, 1:2] <- sweep(contact_mat[, 1:2], 2, infant_share, "*")
dimnames(contact_mat) <- list(age_groups, age_groups)

if (!use_contact_matrix) {
  contact_mat[,] <- matrix(population_by_age, n_age, n_age, byrow = TRUE) /
    sum(population_by_age)
}

# Force of infection on band a: q * sum_b contact_mat[a, b] * I_b / N_b, so
# beta_mat[a, b] = q * contact_mat[a, b] / N_b (lambda = beta_mat %*% I).
# The next-generation matrix is K[a, b] = beta_mat[a, b] * N_a / recovery,
# and q is set so its largest eigenvalue (R0, fully susceptible) is 15.
next_generation_R <- function(beta_mat, susceptible, recovery) {
  max(Re(eigen(beta_mat * susceptible / recovery, only.values = TRUE)$values))
}
unscaled_beta <- sweep(contact_mat, 2, population_by_age, "/")
transmission_prob <- R0 / next_generation_R(
  unscaled_beta, population_by_age, recovery_rate
)
beta_mat <- transmission_prob * unscaled_beta

# Births keep the youngest band at its starting size (about 1,060 per
# 100,000 per year, close to the U.S. birth rate). Newborns enter S.
births_per_year <- population_by_age[1] / age_width[1]

aging_mat <- diag(-1 / age_width)
aging_mat[row(aging_mat) - col(aging_mat) == 1] <-
  1 / head(age_width, -1)

# Preserve the worksheet's one infectious seed and count it within the
# susceptible total for its age group.
initial_infectious_by_age <- numeric(n_age)
initial_infectious_by_age[6] <- 1
initial_susceptible_by_age <- table_susceptible_by_age
initial_susceptible_by_age[6] <- initial_susceptible_by_age[6] - 1

initial_age <- c(
  S = initial_susceptible_by_age,
  E = rep(0, n_age),
  I = initial_infectious_by_age,
  R = recovered_by_age
)

#' Calculate rates of change in the age-structured SEIR model
#'
#' Describe transmission, latent progression, recovery, ageing, and births
#' between campaigns. Routine vaccination immunises susceptible people as
#' they enter the one-year age band. R represents immunity from either
#' recovery or vaccination.
#'
#' @param t Current simulation time in years, supplied by deSolve.
#'   The rates do not depend explicitly on time.
#' @param x Numeric vector of population counts, ordered as all susceptible
#'   age bands, then all exposed, infectious, and immune age bands.
#' @param p Parameter list containing s_index, e_index, i_index, and r_index
#'   (positions of each state in x), beta_mat (transmission rates between age
#'   bands), progression (latent-to-infectious rate per year), recovery
#'   (recovery rate per year), births (people born per year), aging_mat (rates
#'   of movement between age bands, including deaths),
#'   routine_immunity_targets (the target immune fractions at 12 months and
#'   5 years), and routine_age_indices (the corresponding age-band indices).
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
  e_index <- p[["e_index"]]
  i_index <- p[["i_index"]]
  r_index <- p[["r_index"]]
  
  s <- x[s_index]
  e <- x[e_index]
  i <- x[i_index]
  r <- x[r_index]
  
  # Unpack parameters
  beta_mat <- p[["beta_mat"]]
  progression <- p[["progression"]]
  recovery <- p[["recovery"]]
  births <- p[["births"]]
  aging_mat <- p[["aging_mat"]]
  routine_immunity_targets <- p[["routine_immunity_targets"]]
  routine_age_indices <- p[["routine_age_indices"]]
  
  lambda <- beta_mat %*% i
  
  dsdt <- -lambda * s + aging_mat %*% s
  dsdt[1] <- dsdt[1] + births
  dedt <- lambda * s + aging_mat %*% e - progression * e
  didt <- progression * e + aging_mat %*% i - recovery * i
  drdt <- aging_mat %*% r + recovery * i
  
  # Apply each dose as people age into its target band. Since vaccination
  # status is not tracked, immunise enough susceptible entrants to reach the
  # estimated total immune fraction for that age group.
  for (dose in seq_along(routine_immunity_targets)) {
    routine_age_index <- routine_age_indices[[dose]]
    target_immunity <- routine_immunity_targets[[dose]]
    if (target_immunity > 0) {
      previous_age_index <- routine_age_index - 1
      aging_rate <- -aging_mat[previous_age_index, previous_age_index]
      susceptible_outflow <- max(0, aging_rate * s[previous_age_index])
      immune_outflow <- aging_rate * r[previous_age_index]
      total_outflow <- max(
        0,
        aging_rate * (
          s[previous_age_index] + e[previous_age_index] +
            i[previous_age_index] + r[previous_age_index]
        )
      )
      immunised <- min(
        susceptible_outflow,
        max(0, target_immunity * total_outflow - immune_outflow)
      )
      dsdt[routine_age_index] <- dsdt[routine_age_index] - immunised
      drdt[routine_age_index] <- drdt[routine_age_index] + immunised
    }
  }
  
  # Return the ODEs in a list
  list(c(dsdt, dedt, didt, drdt))
}

# Track new infections by age at infection, excluding the initial infectious
# seed, by integrating incidence alongside the population states.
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
#'   campaign, ordered as susceptible, exposed, infectious, and immune age
#'   bands.
#' @param p Parameter list containing s_index and r_index (positions of the
#'   susceptible and immune age bands in x) and sia_coverage (one proportion
#'   between 0 and 1 per age band; zero means that band is not targeted).
#'
#' @return Numeric vector of population counts immediately after the
#'   campaign, with the same length and ordering as x.
sia_event <- function(t, x, p) {
  s_index <- p[["s_index"]]
  r_index <- p[["r_index"]]
  
  sia_coverage <- p[["sia_coverage"]]
  immunised <- sia_coverage * x[s_index]
  x[s_index] <- x[s_index] - immunised
  x[r_index] <- x[r_index] + immunised
  
  x
}

end_year <- 2  # years

dose1_effectiveness <- 0.93
dose2_effectiveness <- 0.97
routine_immunity_targets <- c(
  "12_months" = 0.75 * dose1_effectiveness,
  "5_years" = 0.925 * dose2_effectiveness + 0.035 * dose1_effectiveness
)
routine_age_indices <- c(
  "12_months" = which(age_lower == 1),
  "5_years" = which(age_lower == 5)
)



# Schedule the SIA at day 0; simulation times are measured in years.
sia_years <- 0

sia_min_age <- 38
sia_max_age <- 68
sia_target_coverage <- 0.7

stopifnot(
  sia_min_age %in% c(0, age_upper),
  sia_max_age %in% c(0, age_upper),
  sia_min_age <= sia_max_age
)

# Create a vector of SIA immunisation rates by age group. A campaign reaches
# sia_target_coverage of susceptibles, and one dose protects
# dose1_effectiveness of those reached.
sia_coverage <- rep(0, n_age)
sia_coverage[
  age_lower >= sia_min_age & age_upper <= sia_max_age
] <- sia_target_coverage * dose1_effectiveness

vaccination_params <- list(
  beta_mat = beta_mat,
  progression = progression_rate,
  recovery = recovery_rate,
  births = births_per_year,
  aging_mat = aging_mat,
  s_index = s_age,
  e_index = e_age,
  i_index = i_age,
  r_index = r_age,
  routine_immunity_targets = routine_immunity_targets,
  routine_age_indices = routine_age_indices,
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
#' @param routine_immunity_targets Numeric vector of two proportions between
#'   0 and 1 giving target immunity at 12 months and 5 years. These targets
#'   use the age-specific population assumptions: 75% one-dose coverage at
#'   age 1, and 92.5% two-dose plus 3.5% one-dose coverage at age 5.
#' @param routine_age_indices Age-band indices corresponding to the two
#'   routine_immunity_targets.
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
#'   end_year = 20, routine_immunity_targets = c(0.7, 0.93),
#'   routine_age_indices = c(3, 5),
#'   sia_coverage = rep(0.9, 30), sia_years = c(5, 10), n_age = 30
#' )
validate_vaccination_settings <- function(
    end_year,
    routine_immunity_targets,
    routine_age_indices,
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
  
  # The two routine doses target immunity at 12 months and 5 years.
  if (!is.numeric(routine_immunity_targets) ||
      length(routine_immunity_targets) != 2) {
    stop("routine_immunity_targets must contain two proportions.")
  }
  if (!all(is.finite(routine_immunity_targets))) {
    stop("routine_immunity_targets cannot contain missing or infinite values.")
  }
  if (!all(routine_immunity_targets >= 0 & routine_immunity_targets <= 1)) {
    stop(
      "Every routine_immunity_targets value must be between 0 and 1."
    )
  }
  if (!is.numeric(routine_age_indices) || length(routine_age_indices) != 2 ||
      !all(is.finite(routine_age_indices)) ||
      any(routine_age_indices != as.integer(routine_age_indices)) ||
      any(routine_age_indices < 2 | routine_age_indices > n_age) ||
      anyDuplicated(routine_age_indices)) {
    stop(
      "routine_age_indices must identify two distinct age bands after the first."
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
#' Validate the settings and solve the age-structured SEIR model using
#' deSolve. Routine vaccination operates throughout the simulation;
#' scheduled SIAs are additional instantaneous events.
#'
#' @param y Initial numeric vector of population counts, ordered as all
#'   susceptible, exposed, infectious, and immune age bands.
#' @param p Parameter list used by age_vaccination_model() and sia_event(),
#'   including the routine immunity targets and their age-band indices, plus
#'   the age-specific sia_coverage vector.
#' @param end_year Single positive, finite simulation duration in years.
#' @param sia_years Numeric vector of campaign years between 0 and end_year,
#'   including both endpoints. Defaults to numeric(0), meaning routine only.
#'   Years are sorted and duplicates removed so each campaign runs once.
#' @param track_cases If TRUE, append cumulative new infections by age at
#'   infection, starting at zero and excluding initially infectious people.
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
#'   cumulative infection columns cases_1, cases_2, and so on are appended.
simulate_age_vaccination <- function(
    y,
    p,
    end_year,
    sia_years = numeric(0),
    track_cases = FALSE
) {
  validate_vaccination_settings(
    end_year = end_year,
    routine_immunity_targets = p$routine_immunity_targets,
    routine_age_indices = p$routine_age_indices,
    sia_coverage = p$sia_coverage,
    sia_years = sia_years,
    n_age = length(p$s_index)
  )

  if (!is.logical(track_cases) || length(track_cases) != 1 ||
      is.na(track_cases)) {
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
    seq(0, end_year, by = 7 / 365),  # weekly output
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
    func = if (track_cases) {
      age_vaccination_model_with_cases
    } else {
      age_vaccination_model
    },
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

# Run both interventions scenarios from same initial population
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

# Effective R at the start of each scenario: the largest eigenvalue of the
# next-generation matrix using the susceptibles left after any day-0 SIA.
effective_R_start <- c(
  routine_only = next_generation_R(
    beta_mat, initial_age[s_age], recovery_rate
  ),
  routine_and_sia = next_generation_R(
    beta_mat, sia_event(0, initial_age, vaccination_params)[s_age],
    recovery_rate
  )
)
print(round(effective_R_start, 2))


# Display each model band using its source table's age-group label.
plot_age_groups <- setNames(as.list(seq_len(n_age)), age_groups)

#' Summarise infectious counts for the table's age groups
#'
#' Counts are currently infectious people, not new cases.
#'
#' @param solution Simulation matrix returned by simulate_age_vaccination(),
#'   with time in the first column and state counts in the remaining columns.
#' @param scenario Single character label identifying the vaccination
#'   strategy, for example "Routine only" or "Routine + SIA".
#'
#' @details Uses the model's i_age indices and plot_age_groups list. Age ranges
#'   include their lower boundary and exclude their upper boundary. The 68+
#'   table group is represented by the model's 68–80 band.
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

#' Summarise the total number of currently infectious people
#'
#' @param solution Simulation matrix returned by simulate_age_vaccination().
#' @param scenario Single character label identifying the vaccination strategy.
#' @return Data frame with time, total infectious count, and scenario.
total_infectious <- function(solution, scenario) {
  tibble(
    time = solution[, "time"],
    infectious = rowSums(solution[, 1 + i_age, drop = FALSE]),
    scenario = scenario
  )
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
  geom_line(linewidth = 1.5, alpha = 0.6 ) +
  facet_wrap(~age_group, scales = "free_y", ncol = 1) +
  scale_colour_manual(
    values = c(
      `Routine + SIA` = "#b73779",
      `Routine only` = "#51127c"
    )
  ) +
  labs(
    x = "Years since simulation start",
    y = "Number infectious",
    colour = "Vaccination strategy",
    linetype = "Vaccination strategy"
  ) +
  theme(legend.position = "top")


#' Update initial vaccine timing so that both RI and RI + SIA start with a single
#' SIA with 80% coverage for children between 0 and 17 years, with all subsequent
#' SIAs and RI + SIA having the original coverage.
#' 

# Start from zero coverage so the initial campaign reaches children only,
# not the adult SIA age groups as well.
initial_sia_target_coverage <- 0.8
initial_sia_params <- vaccination_params
initial_sia_params$sia_coverage <- rep(0, n_age)
initial_sia_params$sia_coverage[
  age_lower >= 0 & age_upper <= 18
] <- initial_sia_target_coverage * dose1_effectiveness

# apply initial campgian once before eith simulation
initial_after_sia <-sia_event(0,initial_age, initial_sia_params)

routine_only_initial_sia <- simulate_age_vaccination(
  initial_after_sia,
  vaccination_params,
  end_year,
  track_cases = TRUE
)

routine_and_sia_initial_sia <- simulate_age_vaccination(
  initial_after_sia,
  vaccination_params,
  end_year,
  sia_years,
  track_cases = TRUE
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
  facet_wrap(~age_group,scales= "free_y",  ncol = 1) +
  scale_colour_manual(
    values = c(
      `Routine + SIA` = "#17643A",
      `Routine only` = "#5B2C83"
    )
  ) +
  labs(
    subtitle = "Both strategies begin with an 80% SIA for ages 0–17",
    x = "Years since simulation start",
    y = "Number infectious",
    colour = "Vaccination strategy",
    linetype = "Vaccination strategy"
  ) +
  theme(legend.position = "top")

total_infectious_comparison <- rbind(
  total_infectious(routine_only, "Routine only"),
  total_infectious(routine_and_sia, "Routine + SIA"),
  total_infectious(routine_only_initial_sia, "Initial SIA + routine only"),
  total_infectious(
    routine_and_sia_initial_sia,
    "Initial SIA + routine + SIA"
  )
)

total_infectious_comparison$scenario <- factor(
  total_infectious_comparison$scenario,
  levels = c(
    "Routine only",
    "Routine + SIA",
    "Initial SIA + routine only",
    "Initial SIA + routine + SIA"
  )
)

# 
# ggplot(
#   total_infectious_comparison,
#   aes(time, infectious, colour = scenario)
# ) +
#   geom_vline(
#     xintercept = sort(unique(c(0, sia_years))),
#     linetype = "dashed",
#     colour = "grey30"
#   ) +
#   geom_line(linewidth = 1.2) +
#   scale_colour_manual(
#     values = c(
#       "Routine only" = "#5B2C83",
#       "Routine + SIA" = "#17643A",
#       "Initial SIA + routine only" = "#D97706",
#       "Initial SIA + routine + SIA" = "#147D92"
#     )
#   ) +
#   labs(
#     x = "Years since simulation start",
#     y = "Total currently infectious individuals",
#     colour = "Vaccination strategy"
#   ) +
#   theme(legend.position = "top")
# from https://training-measles-analytics.org/content/interactive-sessions/age-structured-interventions


# Create a total infections table
cases_averted_by_age_band <- function(baseline, intervention) {
  case_names <- paste0("cases_", seq_len(n_age))
  if (!all(case_names %in% colnames(baseline)) ||
      !all(case_names %in% colnames(intervention))) {
    stop("Both simulations must use track_cases = TRUE.")
  }
  if (
    baseline[1, "time"] != intervention[1, "time"] ||
    baseline[nrow(baseline), "time"] != intervention[nrow(intervention), "time"]
  ) {
    stop("Both simulations must cover the same time period.")
  }

  baseline_cases <- unname(baseline[nrow(baseline), case_names])
  intervention_cases <- unname(intervention[nrow(intervention), case_names])
  tibble(
    age_group = age_groups,
    baseline_infections = baseline_cases,
    intervention_infections = intervention_cases,
    infections_averted = baseline_cases - intervention_cases
  )
}

routine_cases_by_age <- cases_averted_by_age_band(
  routine_only,
  routine_and_sia
)
initial_sia_cases_by_age <- cases_averted_by_age_band(
  routine_only_initial_sia,
  routine_and_sia_initial_sia
)

infections_by_age <- tibble(
  age_group = age_groups,
  routine_only_infections = routine_cases_by_age$baseline_infections,
  routine_and_sia_infections = routine_cases_by_age$intervention_infections,
  infections_averted = routine_cases_by_age$infections_averted,
  initial_sia_routine_only_infections =
    initial_sia_cases_by_age$baseline_infections,
  initial_sia_routine_and_sia_infections =
    initial_sia_cases_by_age$intervention_infections,
  infections_averted_after_initial_sia =
    initial_sia_cases_by_age$infections_averted
)

print(infections_by_age, n = n_age)

plot_df <- infections_by_age |>
  select(age_group, `Routine only` = routine_only_infections,
         `Routine + SIA` = routine_and_sia_infections) |>
  pivot_longer(-age_group, names_to = "scenario", values_to = "infections") |>
  mutate(age_group = factor(age_group, levels = age_groups))

ggplot(plot_df, aes(age_group, infections, fill = scenario)) +
  geom_col(position = position_dodge(width = 0.8), width = 0.75) +
  scale_fill_manual(values = c("Routine only" = "#5B2C83", "Routine + SIA" = "#B73779")) +
  labs(x = NULL, y = "Infections per 100,000", fill = NULL,
       title = paste0("Infections by age at infection, per 100,000 (", end_year, " years)")) +
  theme_minimal(base_size = 13) +
  theme(legend.position = "bottom", panel.grid.major.x = element_blank())

sum(infections_by_age$infections_averted)  # total averted 



