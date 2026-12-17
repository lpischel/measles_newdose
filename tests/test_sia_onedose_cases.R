# Evaluate the model functions without downloading data or running the plots.
model_functions <- c(
  "age_vaccination_model", "age_vaccination_model_with_cases", "sia_event",
  "validate_vaccination_settings", "simulate_age_vaccination"
)
for (expr in parse("SIA_onedose.R")) {
  if (is.call(expr) && identical(expr[[1]], as.name("<-")) &&
      is.symbol(expr[[2]]) && as.character(expr[[2]]) %in% model_functions) {
    eval(expr)
  }
}

n_age <- 3
indices <- lapply(0:4, function(k) {
  matrix(k * 9 * n_age + seq_len(9 * n_age), nrow = n_age)
})
names(indices) <- c("S", "E", "I", "R", "M")
p <- list(
  n_age = n_age, state_indices = indices,
  beta_mat = matrix(0, n_age, n_age), progression = 36.5, recovery = 45,
  births = 100, aging_mat = matrix(0, n_age, n_age),
  maternal_birth_fraction = 0.8, maternal_waning_rate = 4,
  dose_response = c(0.93, (0.97 - 0.93) / (1 - 0.93)),
  routine_age_indices = c(2, 3), routine_previous_doses = c(0, 1),
  routine_uptake = c(0.75, 0.9), sia_coverage = c(0, 0.5, 0.5)
)
p$aging_mat[1, 1] <- -1
p$aging_mat[2, 1] <- 1
p$aging_mat[2, 2] <- -1
p$aging_mat[3, 2] <- 1
y <- numeric(45 * n_age)

# Births enter maternal and susceptible states; waning preserves dose history.
birth <- age_vaccination_model(0, y, p)[[1]]
stopifnot(isTRUE(all.equal(birth[indices$M[1, 1]], 80)),
          isTRUE(all.equal(birth[indices$S[1, 1]], 20)))
p$births <- 0
y[indices$M[1, 1]] <- 10
rates <- age_vaccination_model(0, y, p)[[1]]
stopifnot(rates[indices$M[1, 1]] == -50,
          rates[indices$S[1, 1]] == 40,
          isTRUE(all.equal(sum(rates), 0)))

# Prior natural immunity does not reduce uptake among susceptible entrants.
y[] <- 0
y[indices$S[1, 1]] <- 100
y[indices$R[1, 1]] <- 100
rates <- age_vaccination_model(0, y, p)[[1]]
stopifnot(
  isTRUE(all.equal(rates[indices$S[2, 1]], 25)),
  isTRUE(all.equal(rates[indices$S[2, 5]], 75 * 0.07)),
  isTRUE(all.equal(rates[indices$R[2, 5]], 75 + 75 * 0.93)),
  isTRUE(all.equal(sum(rates), 0))
)

# An SIA does not remove eligibility for the later routine dose.
y[] <- 0
y[indices$S[1, 1]] <- 100
campaign_params <- p
campaign_params$sia_coverage <- c(1, 0, 0)
after_sia <- sia_event(0, y, campaign_params)
rates <- age_vaccination_model(0, after_sia, p)[[1]]
stopifnot(
  isTRUE(all.equal(rates[indices$S[2, 6]] + rates[indices$R[2, 6]], 75)),
  isTRUE(all.equal(sum(rates), 0))
)

# Campaigns record a dose for immune as well as susceptible people and use
# the conditional second-dose response without vaccinating anyone twice.
y[] <- 0
y[indices$S[2, 1]] <- 100
y[indices$S[2, 2]] <- 100
y[indices$R[2, 1]] <- 100
after <- sia_event(0, y, p)
stopifnot(
  isTRUE(all.equal(sum(after), sum(y))),
  isTRUE(all.equal(after[indices$S[2, 1]], 50)),
  isTRUE(all.equal(after[indices$S[2, 2]], 50 + 50 * 0.07)),
  isTRUE(all.equal(after[indices$S[2, 3]],
                   50 * (1 - p$dose_response[2]))),
  isTRUE(all.equal(after[indices$R[2, 2]], 50 + 50 * 0.93)),
  isTRUE(all.equal(after[indices$R[2, 3]], 50 * p$dose_response[2]))
)

# Integration retains cumulative incidence and campaign effects.
p$aging_mat[,] <- 0
p$maternal_waning_rate <- 0
p$beta_mat[,] <- 0.01
y[] <- 0
y[indices$S[2, 1]] <- 99
y[indices$I[2, 1]] <- 1
baseline <- simulate_age_vaccination(y, p, 1, track_cases = TRUE)
campaign <- simulate_age_vaccination(y, p, 1, sia_years = 0,
                                     track_cases = TRUE)
stopifnot(
  all(diff(baseline[, "cases_2"]) >= 0),
  baseline[nrow(baseline), "cases_2"] > campaign[nrow(campaign), "cases_2"],
  isTRUE(all.equal(sum(baseline[nrow(baseline), 2:(1 + length(y))]), 100,
                   tolerance = 1e-7))
)
cat("SIA vaccination and maternal immunity tests passed\n")
