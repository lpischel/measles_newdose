source("SIA_onedose.R")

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
