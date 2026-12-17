# Estimated number of people susceptible to measles in the U.S., by age bracket
# Population: U.S. Census Bureau, Vintage 2025 estimates, resident population on July 1, 2025
#             (file nc-est2025-agesex-res.csv, both sexes, single year of age)
# Immunity:   assumptions per bracket (see table below) -- edit them to test scenarios.

url <- "https://www2.census.gov/programs-surveys/popest/datasets/2020-2025/national/asrh/nc-est2025-agesex-res.csv"
pop <- read.csv(url)

head(pop)

# SEX == 0 is both sexes; AGE 999 is the total row; AGE 100 means 100+
pop <- subset(pop, SEX == 0 & AGE != 999, select = c(AGE, POPESTIMATE2025))

# Age brackets follow vaccination history (birth years are for ages on July 1, 2025)
breaks <- c(1, 2, 5, 18, 38, 57, 68, Inf)

labels <- c("0-6m", "6-12m",
            "1",       # first dose being given during this year
            "2-4",     # 1 dose expected
            "5-17",    # 2 doses expected (school-entry requirement)
            "18-37",   # born 1989-2007: grew up with the 2-dose schedule
            "38-56",   # born 1969-1989: mostly 1 dose, some catch-up
            "57-67",   # born 1957-1968: mix of early vaccine and natural infection
            "68+")     # born before 1957: presumed immune (CDC), via natural infection
pop$bracket <- as.character(cut(
  pop$AGE, breaks = breaks, labels = labels[-c(1, 2)], right = FALSE
))

# Census reports infants as one annual age; split that estimate evenly into
# two six-month bands, assigning any remainder to the older band.
under_one <- pop[pop$AGE == 0, c("AGE", "POPESTIMATE2025")]
if (nrow(under_one) != 1L) {
  stop("Expected exactly one Census population row for AGE 0.")
}
first_six_months <- floor(under_one$POPESTIMATE2025 / 2)
infants <- data.frame(
  AGE = c(0, 0),
  POPESTIMATE2025 = c(
    first_six_months,
    under_one$POPESTIMATE2025 - first_six_months
  ),
  bracket = labels[1:2]
)
pop <- rbind(pop[pop$AGE != 0, ], infants)
pop$bracket <- factor(pop$bracket, levels = labels)

# --- Immunity assumptions (share of each bracket that is immune) -------------
# MMR effectiveness: 1 dose ~93%, 2 doses ~97% (CDC)
eff1 <- 0.93
eff2 <- 0.97
immune <- c(
  "0-6m" = 0.35,                    # unclear effect of maternal AB in 
                                    #post-elimination era; wane by 3 mo, 
                                    # not everyone vaccinates, 0.35  an estimate
                                    # of average immunity from 0-6 mo 
  #https://publications.aap.org/pediatrics/article-abstract/144/6/e20190630/37957/Measles-Antibody-Levels-in-Young-Infants?redirectedFrom=fulltext
  # retain the former <1 fully susceptible assumption
  "6-12m" = 0,                    # MMR dose 1 is due at 12-15 months
  "1"     = 0.75 * eff1,                # ~75% have had dose 1 at some point during age 1
  "2-4"   = 0.90 * eff1,                # ~90% have >=1 dose by age 2 (NIS-Child)
  "5-17"  = 0.925 * eff2 + 0.035 * eff1,# ~92.5% kindergarten 2-dose coverage; ~3.5% with 1 dose
  "18-37" = 0.925 * eff2 + 0.035 * eff1, # prelim parameters
  "38-56" = 0.925 * eff1,                       #  prelim parameters 92.5% ppl with 1 dose
  "57-67" = 0.925 * eff1,                       #  prelim parameters, 92.5% ppl with 1 dose
  "68+"   = 0.99                        # prelim parameters
)

# --- Calculate -----------------------------------------------------------------
res <- aggregate(POPESTIMATE2025 ~ bracket, data = pop, FUN = sum)
names(res)[2] <- "population"
res$pct_immune      <- round(100 * immune[as.character(res$bracket)], 1)
res$pct_susceptible <- round(100 - res$pct_immune, 1)
res$susceptible     <- round(res$population * (1 - immune[as.character(res$bracket)]))

total <- data.frame(bracket = "Total",
                    population = sum(res$population),
                    pct_immune = round(100 * (1 - sum(res$susceptible) / sum(res$population)), 1),
                    pct_susceptible = round(100 * sum(res$susceptible) / sum(res$population), 1),
                    susceptible = sum(res$susceptible))
res <- rbind(res, total)

print(res, row.names = FALSE)
write.csv(res, "measles_susceptible_by_age.csv", row.names = FALSE)

# Optional bar chart
barplot(head(res$susceptible, -1) / 1e6, names.arg = head(res$bracket, -1),
        ylab = "Susceptible people (millions)", xlab = "Age",
        main = "Estimated measles-susceptible U.S. population, 2025",
        col = "#4C78A8", border = NA)


res

# maternal antibodies: https://www.cidrap.umn.edu/sites/default/files/2026-11/Vaccine%20Integrity%20Project%20Special%20Report_%20Measles%20Zero%20Dose%20Vaccination_2.pdf
# Infant measles parameters: https://publications.aap.org/aapnews/news/13890/Study-Infants-measles-protection-from-mothers?autologincheck=redirected


# est vaccine coverage 91-93% since 2000 https://immunizationdata.who.int/global/wiise-detail-page/measles-vaccination-coverage?CODE=USA&ANTIGEN=MCV1&YEAR=


# Guides: 
# UK https://www.nature.com/articles/s41467-025-63710-w?fromPaywallRec=false

# Optimal age: https://pubmed.ncbi.nlm.nih.gov/39548065/
