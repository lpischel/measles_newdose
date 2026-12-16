source("SIA_onedose.R")

routine_test_params <- vaccination_params
routine_test_params$beta_mat[,] <- 0
birth_rates <- age_vaccination_model(
  0, numeric(4 * n_age), routine_test_params
)[[1]]
transition_state <- numeric(4 * n_age)
transition_state[s_age[routine_age_index - 1]] <- 100
routine_test_params$births <- 0
transition_rates <- age_vaccination_model(
  0, transition_state, routine_test_params
)[[1]]
transition_outflow <- -aging_mat[routine_age_index - 1, routine_age_index - 1] *
  100
stopifnot(
  birth_rates[s_age[1]] == vaccination_params$births,
  birth_rates[r_age[1]] == 0,
  isTRUE(all.equal(
    transition_rates[s_age[routine_age_index]],
    (1 - routine_coverage) * transition_outflow
  )),
  isTRUE(all.equal(
    transition_rates[r_age[routine_age_index]],
    routine_coverage * transition_outflow
  )),
  isTRUE(all.equal(sum(transition_rates), 0))
)

case_names <- paste0("cases_", seq_len(n_age))
solutions <- list(
  routine_only,
  routine_and_sia,
  routine_only_initial_sia,
  routine_and_sia_initial_sia
)

stopifnot(
  nrow(infections_by_age) == n_age,
  identical(
    names(infections_by_age),
    c(
      "age_group",
      "routine_only_infections",
      "routine_and_sia_infections",
      "infections_averted",
      "initial_sia_routine_only_infections",
      "initial_sia_routine_and_sia_infections",
      "infections_averted_after_initial_sia"
    )
  ),
  all(vapply(solutions, function(solution) {
    all(case_names %in% colnames(solution)) &&
      all(solution[1, case_names] == 0) &&
      all(apply(solution[, case_names, drop = FALSE], 2, diff) >= -1e-8) &&
      all(solution[nrow(solution), case_names] >= 0)
  }, logical(1))),
  isTRUE(all.equal(
    infections_by_age$infections_averted,
    infections_by_age$routine_only_infections -
      infections_by_age$routine_and_sia_infections
  )),
  isTRUE(all.equal(
    infections_by_age$infections_averted_after_initial_sia,
    infections_by_age$initial_sia_routine_only_infections -
      infections_by_age$initial_sia_routine_and_sia_infections
  ))
)

cat("SIA one-dose infection table tests passed\n")
