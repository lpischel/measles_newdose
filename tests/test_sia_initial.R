expressions <- parse("SIA_onedose.R")
for (expr in expressions) {
  if (is.call(expr) && identical(expr[[1]], as.name("<-"))) {
    eval(expr)
    if (identical(expr[[2]], as.name("initial_age"))) break
  }
}

original_population <- c(
  1809449, 1809449, 3642657, 11230312, 53529481,
  92584081, 79609846, 45171283, 52398299
)
original_susceptible <- c(
  1809449, 1809449, 1101904, 1830541, 3757770,
  7406726, 5572689, 2258564, 523983
)
stopifnot(
  n_age == 9,
  identical(age_groups[1:2], c("<6 months", "6–12 months")),
  isTRUE(all.equal(age_upper[1:2], c(0.5, 1))),
  isTRUE(all.equal(age_width[1:2], c(0.5, 0.5))),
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
  sum(initial_age[i_age]) == 1
)
cat("SIA initial population tests passed\n")
