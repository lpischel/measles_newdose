source("SIA_onedose.R")

p <- list(
  s_index = 1:2, e_index = 3:4, i_index = 5:6, r_index = 7:8,
  beta_mat = matrix(c(0.01, 0.005, 0.005, 0.01), 2),
  progression = 1, recovery = 1, births = 0,
  aging_mat = matrix(0, 2, 2), routine_coverage = 0,
  sia_coverage = c(0.5, 0.5)
)
y <- c(S = c(100, 50), E = c(0, 0), I = c(1, 0), R = c(0, 0))
incidence <- paste0("cumulative_infections_", 1:2)

routine <- simulate_age_vaccination(y, p, 1)
campaign <- simulate_age_vaccination(y, p, 1, 0.5)
baseline <- deSolve::ode(
  y, seq(0, 1, by = 0.1), age_vaccination_model, p,
  method = "rk4", hini = 0.005
)
stopifnot(
  isTRUE(all.equal(as.numeric(routine[, 1:9]), as.numeric(baseline))),
  isTRUE(all.equal(as.numeric(routine[nrow(routine), incidence]),
                   as.numeric(y[p$s_index] -
                                routine[nrow(routine), 1 + p$s_index]))),
  all(campaign[nrow(campaign), incidence] < routine[nrow(routine), incidence])
)

before_campaign <- campaign[campaign[, "time"] == 0.5, 1 + p$s_index]
immunised <- p$sia_coverage * before_campaign
stopifnot(isTRUE(all.equal(
  as.numeric(campaign[nrow(campaign), incidence]),
  y[p$s_index] - campaign[nrow(campaign), 1 + p$s_index] - immunised,
  check.attributes = FALSE
)))

y[p$i_index] <- 0
p$aging_mat <- matrix(c(-1, 1, 0, 0), 2)
no_infections <- simulate_age_vaccination(y, p, 1)
stopifnot(all(no_infections[, incidence] == 0))

stopifnot(
  identical(cumulative_infections_by_age$age_group, age_groups),
  isTRUE(all.equal(
    cumulative_infections_by_age$routine_only,
    as.numeric(routine_only[nrow(routine_only), incidence_columns])
  )),
  isTRUE(all.equal(
    cumulative_infections_by_age$routine_and_sia,
    as.numeric(routine_and_sia[nrow(routine_and_sia), incidence_columns])
  ))
)
cat("All SIA model tests passed\n")
