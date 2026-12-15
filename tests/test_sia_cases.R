source("measles_one_dose.R")

p <- list(
  beta_mat = matrix(0.01, 1, 1),
  recovery = 1,
  births = 0,
  aging_mat = matrix(0, 1, 1),
  s_index = 1,
  i_index = 2,
  r_index = 3,
  routine_coverage = 0,
  sia_coverage = 0.5
)
y <- c(S = 99, I = 1, R = 0)
baseline <- simulate_age_vaccination(y, p, 1, track_cases = TRUE)
untracked <- simulate_age_vaccination(y, p, 1)
campaign <- simulate_age_vaccination(y, p, 1, sia_years = 0,
                                     track_cases = TRUE)
interior <- simulate_age_vaccination(y, p, 1, sia_years = 0.5,
                                     track_cases = TRUE)
interior_untracked <- simulate_age_vaccination(y, p, 1, sia_years = 0.5)
end_campaign <- simulate_age_vaccination(y, p, 1, sia_years = 1,
                                         track_cases = TRUE)

stopifnot(
  isTRUE(all.equal(unname(baseline[, 2:4]), unname(untracked[, 2:4]),
                   tolerance = 1e-8)),
  isTRUE(all.equal(unname(interior[, 2:4]), unname(interior_untracked[, 2:4]),
                   tolerance = 1e-8)),
  baseline[1, "cases_1"] == 0,
  all(diff(interior[, "cases_1"]) >= 0),
  interior[nrow(interior), "cases_1"] < baseline[nrow(baseline), "cases_1"],
  isTRUE(all.equal(unname(end_campaign[nrow(end_campaign), "cases_1"]),
                   unname(baseline[nrow(baseline), "cases_1"]))),
  isTRUE(all.equal(unname(baseline[nrow(baseline), "cases_1"]),
                   99 - unname(baseline[nrow(baseline), "S"]),
                   tolerance = 1e-8)),
  isTRUE(all.equal(unname(campaign[nrow(campaign), "cases_1"]),
                   49.5 - unname(campaign[nrow(campaign), "S"]),
                   tolerance = 1e-8)),
  campaign[nrow(campaign), "cases_1"] < baseline[nrow(baseline), "cases_1"]
)

identical_scenarios <- cases_averted_by_age_band(routine_only, routine_only)
stopifnot(
  nrow(cases_averted_by_age) == n_age,
  all(identical_scenarios$cases_averted == 0),
  isTRUE(all.equal(cases_averted_by_age$cases_averted,
                   cases_averted_by_age$routine_only_cases -
                     cases_averted_by_age$routine_and_sia_cases)),
  inherits(try(cases_averted_by_age_band(routine_only, routine_only[-1, ]),
               silent = TRUE), "try-error"),
  inherits(try(cases_averted_by_age_band(routine_only, untracked),
               silent = TRUE), "try-error")
)
cat("SIA cases averted tests passed\n")
