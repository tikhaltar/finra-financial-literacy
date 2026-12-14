# ============================================================
# Utah Financial Literacy Mandate — DiD Analysis
# NFCS State-by-State Survey, 2009–2021
#
# Treatment: Utah (mandate effective class of 2008)
# Control:   Arizona, Colorado, Idaho, Nevada (no mandate through 2021)
# Treated cohort:  age 18–24 (young) — fully post-mandate in Utah by 2015
# Outcome 1: rainy_day   — binary, has 3-month emergency fund
# Outcome 2: satisfaction — financial satisfaction, 1–10 scale
# ============================================================

library(tidyverse)
library(survey)       # for weighted analysis
library(lmtest)       # for coeftest
library(sandwich)     # for HC3 robust SEs

# ── 0. LOAD DATA ─────────────────────────────────────────────
full   <- read_csv("nfcs_utah_full_panel.csv")
young  <- read_csv("nfcs_young_cohort.csv")   # age 18-24 only
post   <- read_csv("nfcs_post_mandate.csv")   # 2015, 2018, 2021 only

# Variable reference:
#   wave        : 2009, 2012, 2015, 2018, 2021
#   state_name  : "Utah", "Arizona", "Colorado", "Idaho", "Nevada"
#   utah        : 1=Utah, 0=comparison state
#   young       : 1=age 18-24, 0=other
#   old         : 1=age 35-54 (pre-mandate for all states)
#   did         : utah × young  ← main DiD interaction
#   rainy_day   : 1=has 3-month fund, 0=does not, NA=refused
#   satisfaction: 1–10 scale, NA=refused
#   income      : 1–8 bracket (1=<$15k, 8=>$150k)
#   educ        : 1–7 education level
#   female      : 1=female, 0=male
#   weight      : WGT_S3 state-level survey weight


# ── 1. SURVEY DESIGN (weighted) ──────────────────────────────
# Always use survey weights for NFCS — quota-sampled online panel

svy_full <- svydesign(ids = ~1, data = full,   weights = ~weight)
svy_post <- svydesign(ids = ~1, data = post,   weights = ~weight)
svy_young <- svydesign(ids = ~1, data = young, weights = ~weight)


# ── 2. DESCRIPTIVE DiD TABLE ─────────────────────────────────
# Rainy day fund rate: Utah young vs comparison young, by wave

rd_by_wave <- full %>%
  filter(!is.na(rainy_day)) %>%
  group_by(wave, utah) %>%
  summarise(
    rd_rate = mean(rainy_day, na.rm = TRUE),
    n       = n(),
    .groups = "drop"
  ) %>%
  pivot_wider(names_from = utah, values_from = c(rd_rate, n),
              names_prefix = "") %>%
  rename(utah_rate = `rd_rate_1`, comp_rate = `rd_rate_0`,
         n_utah = `n_1`, n_comp = `n_0`) %>%
  mutate(gap = utah_rate - comp_rate)

# Young cohort only
rd_young <- young %>%
  filter(!is.na(rainy_day)) %>%
  group_by(wave, utah) %>%
  summarise(rd_rate = mean(rainy_day, na.rm = TRUE), n = n(), .groups = "drop") %>%
  pivot_wider(names_from = utah, values_from = c(rd_rate, n)) %>%
  mutate(gap_young = rd_rate_1 - rd_rate_0)

print("=== RAINY DAY FUND: YOUNG COHORT (18-24) BY WAVE ===")
print(rd_young)

# DiD vs 2009 baseline
baseline_gap <- rd_young$gap_young[rd_young$wave == 2009]
rd_young <- rd_young %>%
  mutate(did_vs_2009 = gap_young - baseline_gap)
print(rd_young %>% select(wave, rd_rate_1, rd_rate_0, gap_young, did_vs_2009))


# ── 3. REGRESSION DiD — RAINY DAY FUND (LPM) ────────────────
# Linear probability model with HC3 robust SEs
# Sample: post-mandate waves (2015, 2018, 2021), all ages
# utah × young is the DiD estimator

lpm_rd <- lm(
  rainy_day ~ utah + young + did + income + educ + female +
    factor(wave) + factor(state_id),
  data = post
)
coeftest(lpm_rd, vcov = vcovHC(lpm_rd, type = "HC3"))

# Extract DiD coefficient
did_rd <- coeftest(lpm_rd, vcov = vcovHC(lpm_rd, type = "HC3"))["did", ]
cat("\n=== LPM DiD: RAINY DAY FUND ===\n")
cat(sprintf("Coefficient: %+.4f (%+.1f pp)\n", did_rd[1], did_rd[1]*100))
cat(sprintf("Std. Error:   %.4f (%.1f pp)\n",  did_rd[2], did_rd[2]*100))
cat(sprintf("p-value:      %.4f\n",             did_rd[4]))
cat(sprintf("95%% CI:      [%.3f, %.3f] pp\n",
  (did_rd[1] - 1.96*did_rd[2])*100,
  (did_rd[1] + 1.96*did_rd[2])*100))


# ── 4. REGRESSION DiD — FINANCIAL SATISFACTION (OLS) ─────────
ols_sat <- lm(
  satisfaction ~ utah + young + did + income + educ + female +
    factor(wave) + factor(state_id),
  data = post
)
coeftest(ols_sat, vcov = vcovHC(ols_sat, type = "HC3"))

did_sat <- coeftest(ols_sat, vcov = vcovHC(ols_sat, type = "HC3"))["did", ]
cat("\n=== OLS DiD: FINANCIAL SATISFACTION (1-10) ===\n")
cat(sprintf("Coefficient: %+.4f points\n", did_sat[1]))
cat(sprintf("Std. Error:   %.4f points\n", did_sat[2]))
cat(sprintf("p-value:      %.4f %s\n",     did_sat[4],
  ifelse(did_sat[4]<0.01, "***", ifelse(did_sat[4]<0.05, "**", ifelse(did_sat[4]<0.1, "*", "")))))
cat(sprintf("95%% CI:      [%.3f, %.3f] points\n",
  did_sat[1] - 1.96*did_sat[2],
  did_sat[1] + 1.96*did_sat[2]))


# ── 5. WEIGHTED REGRESSION (survey package) ──────────────────
# Mirrors above but respects the complex survey weights

svy_lpm_rd <- svyglm(
  rainy_day ~ utah + young + did + income + educ + female +
    factor(wave) + factor(state_id),
  design = svy_post,
  family  = gaussian()   # LPM; swap for quasibinomial() for logistic
)
summary(svy_lpm_rd)

svy_ols_sat <- svyglm(
  satisfaction ~ utah + young + did + income + educ + female +
    factor(wave) + factor(state_id),
  design = svy_post
)
summary(svy_ols_sat)


# ── 6. LOGIT MODEL — RAINY DAY FUND ─────────────────────────
# Optional: logit with marginal effects
logit_rd <- glm(
  rainy_day ~ utah + young + did + income + educ + female +
    factor(wave) + factor(state_id),
  data   = post,
  family = binomial(link = "logit")
)
coeftest(logit_rd, vcov = vcovHC(logit_rd, type = "HC3"))

# Marginal effect of DiD term (install margins package if needed):
# install.packages("margins")
# library(margins)
# margins(logit_rd, variables = "did")


# ── 7. EVENT STUDY PLOT ──────────────────────────────────────
# Estimate gap (Utah young - Comp young) separately for each wave
# Relative to 2009 baseline — check for pre-trend flatness

event_study <- function(outcome_var) {
  waves <- c(2009, 2012, 2015, 2018, 2021)
  gaps <- map_dfr(waves, function(w) {
    d <- full %>%
      filter(wave == w, young == 1, !is.na(.data[[outcome_var]]))
    u_mean <- mean(d[[outcome_var]][d$utah == 1], na.rm = TRUE)
    c_mean <- mean(d[[outcome_var]][d$utah == 0], na.rm = TRUE)
    
    # Bootstrap SE for the gap
    boot_gaps <- replicate(500, {
      u_s <- sample(d[[outcome_var]][d$utah==1], replace=TRUE)
      c_s <- sample(d[[outcome_var]][d$utah==0], replace=TRUE)
      mean(u_s, na.rm=TRUE) - mean(c_s, na.rm=TRUE)
    })
    tibble(
      wave = w,
      gap  = u_mean - c_mean,
      se   = sd(boot_gaps),
      ci_lo = quantile(boot_gaps, 0.025),
      ci_hi = quantile(boot_gaps, 0.975)
    )
  })
  
  # Normalize to 2009 baseline
  base <- gaps$gap[gaps$wave == 2009]
  gaps <- gaps %>% mutate(
    did_gap = gap - base,
    did_lo  = ci_lo - base,
    did_hi  = ci_hi - base
  )
  gaps
}

rd_event   <- event_study("rainy_day")
sat_event  <- event_study("satisfaction")

# Plot: rainy day fund event study
p_rd <- ggplot(rd_event, aes(x = wave, y = did_gap)) +
  geom_hline(yintercept = 0, linetype = "dashed", color = "gray50") +
  geom_vline(xintercept = 2008, linetype = "dotted", color = "steelblue",
             linewidth = 0.8, alpha = 0.7) +
  geom_ribbon(aes(ymin = did_lo, ymax = did_hi), fill = "steelblue", alpha = 0.2) +
  geom_line(color = "steelblue", linewidth = 1.2) +
  geom_point(color = "steelblue", size = 3) +
  scale_x_continuous(breaks = c(2009, 2012, 2015, 2018, 2021)) +
  scale_y_continuous(labels = scales::percent_format(accuracy = 1)) +
  labs(
    title    = "Event Study: Utah vs Comparison States",
    subtitle = "Rainy Day Fund Rate — Young Cohort (18–24), Relative to 2009",
    x        = "NFCS Wave",
    y        = "DiD Gap (Utah − Comparison, normalized to 2009)",
    caption  = "Comparison states: AZ, CO, ID, NV. Shaded band = 95% bootstrap CI.\nVertical dotted line = Utah mandate effective date (class of 2008)."
  ) +
  theme_minimal(base_size = 13)

p_sat <- ggplot(sat_event, aes(x = wave, y = did_gap)) +
  geom_hline(yintercept = 0, linetype = "dashed", color = "gray50") +
  geom_vline(xintercept = 2008, linetype = "dotted", color = "coral",
             linewidth = 0.8, alpha = 0.7) +
  geom_ribbon(aes(ymin = did_lo, ymax = did_hi), fill = "coral", alpha = 0.2) +
  geom_line(color = "coral", linewidth = 1.2) +
  geom_point(color = "coral", size = 3) +
  scale_x_continuous(breaks = c(2009, 2012, 2015, 2018, 2021)) +
  labs(
    title    = "Event Study: Utah vs Comparison States",
    subtitle = "Financial Satisfaction (1–10) — Young Cohort (18–24), Relative to 2009",
    x        = "NFCS Wave",
    y        = "DiD Gap (Utah − Comparison, normalized to 2009)",
    caption  = "Comparison states: AZ, CO, ID, NV. Shaded band = 95% bootstrap CI.\nVertical dotted line = Utah mandate effective date (class of 2008)."
  ) +
  theme_minimal(base_size = 13)

print(p_rd)
print(p_sat)

# Save plots
ggsave("event_study_rainy_day.png",    p_rd,  width=8, height=5, dpi=150)
ggsave("event_study_satisfaction.png", p_sat, width=8, height=5, dpi=150)
cat("\nPlots saved.\n")


# ── 8. ROBUSTNESS: TRIPLE DiD ────────────────────────────────
# Adds a third dimension: young vs old within each state-wave cell
# Controls for any Utah-specific time trends affecting all age groups
# Model: outcome ~ utah×young×post + controls + FEs
# Here "post" = wave >= 2015 (young cohort fully treated)

full_rob <- full %>%
  mutate(post = as.integer(wave >= 2015),
         did3 = utah * young * post)

lpm_triple <- lm(
  rainy_day ~ utah + young + post +
    utah:young + utah:post + young:post + did3 +
    income + educ + female + factor(wave) + factor(state_id),
  data = full_rob
)
cat("\n=== TRIPLE DiD (robustness check) ===\n")
did3_coef <- coeftest(lpm_triple, vcov = vcovHC(lpm_triple, type = "HC3"))["did3", ]
cat(sprintf("Triple DiD (utah×young×post): %+.4f (%+.1f pp), p=%.4f\n",
    did3_coef[1], did3_coef[1]*100, did3_coef[4]))

cat("\nDone.\n")
