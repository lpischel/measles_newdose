# Exercise initialization with representative population sizes, including the
# whole-person rounding performed by pop_est_vaccine.R.
wanted <- c("age_upper", "age_lower", "age_width", "n_age", "state_indices",
            "s_age", "e_age", "i_age", "r_age", "m_age",
            "dose1_effectiveness", "dose2_effectiveness", "initial_one_dose",
            "initial_two_dose", "initial_dose_shares", "initialize_population")
for (expr in parse("SIA_onedose.R")) {
  if (is.call(expr) && identical(expr[[1]], as.name("<-")) &&
      is.symbol(expr[[2]]) && as.character(expr[[2]]) %in% wanted) {
    eval(expr)
  }
}
counts <- c(1809449, 1809449, 3642657, 11230312, 53529481,
            92584081, 79609846, 45171283, 52398299)
immune <- c(0.35, 0, 0.75 * 0.93, 0.9 * 0.93,
            0.925 * 0.97 + 0.035 * 0.93,
            0.925 * 0.97 + 0.035 * 0.93,
            0.925 * 0.93, 0.925 * 0.93, 0.99)
scaling <- 100000 / sum(counts)
population <- counts * scaling
susceptible <- round(counts * (1 - immune)) * scaling
indices <- list(S = s_age, E = e_age, I = i_age, R = r_age, M = m_age)
initial <- initialize_population(population, susceptible, initial_dose_shares,
                                 c(0.93, 0.97), scaling, indices)
by_age <- function(index) rowSums(matrix(initial[index], nrow = n_age))
stopifnot(
  all(initial >= 0),
  isTRUE(all.equal(sum(initial), 100000)),
  isTRUE(all.equal(by_age(s_age) + by_age(e_age) + by_age(i_age) +
                     by_age(r_age) + by_age(m_age), population)),
  isTRUE(all.equal(by_age(s_age) + by_age(i_age), susceptible)),
  isTRUE(all.equal(by_age(m_age)[1], 0.35 * population[1], tolerance = 1e-5)),
  all(by_age(m_age)[-1] == 0),
  isTRUE(all.equal(sum(initial[i_age]), 1))
)
cat("SIA initial population tests passed\n")
