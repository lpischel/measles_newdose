expressions <- parse("SIA_onedose.R")
for (expr in expressions) {
  if (is.call(expr) && identical(expr[[1]], as.name("<-"))) {
    eval(expr)
    if (identical(expr[[2]], as.name("vaccination_params"))) break
  }
}

original_population <- c(
  3618898, 3642657, 11230312, 53529481,
  92584081, 79609846, 45171283, 52398299
)
original_susceptible <- c(
  3618898, 1101904, 1830541, 3757770,
  7406726, 5572689, 2258564, 523983
)
stopifnot(
  isTRUE(all.equal(sum(initial_age), 100000)),
  isTRUE(all.equal(population_by_age / sum(population_by_age),
                   original_population / sum(original_population))),
  isTRUE(all.equal(table_susceptible_by_age / population_by_age,
                   original_susceptible / original_population)),
  isTRUE(all.equal(unname(initial_age[s_age] + initial_age[i_age]),
                   table_susceptible_by_age)),
  isTRUE(all.equal(unname(initial_age[s_age] + initial_age[e_age] +
                            initial_age[i_age] + initial_age[r_age]),
                   population_by_age)),
  sum(initial_age[i_age]) == 1,
  isTRUE(all.equal(vaccination_params$progression, 365.25 / 10)),
  isTRUE(all.equal(vaccination_params$recovery, 365.25 / 8)),
  abs(max(Mod(eigen(
    diag(population_by_age) %*% vaccination_params$beta_mat /
      vaccination_params$recovery,
    only.values = TRUE
  )$values)) - 15) < 1e-10
)
cat("SIA initial population tests passed\n")
