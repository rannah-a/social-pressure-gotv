# ==============================================================================
# 03 - Heterogeneous effects & covariate-adjusted models
# Prerequisite: run 01_data_prep_diagnostics.R to create `social`
# ==============================================================================

## ------------------------------------------------------------------
## Extension 1: Campaign Impact Simulation (Aggregate ITT)
## ------------------------------------------------------------------

# 1) Create binary treated indicator (any mailer vs control)
social <- social %>%
  mutate(treated_any = ifelse(treatment == "Control", 0, 1))

# 2) Estimate aggregate ITT with household-clustered SEs
library(lmtest)
library(sandwich)

agg_model <- lm(y_turnout ~ treated_any, data = social)
agg_vcov  <- vcovCL(agg_model, cluster = ~ hh_id)
agg_tidy  <- broom::tidy(coeftest(agg_model, vcov = agg_vcov)) %>%
  mutate(
    across(estimate:statistic, round, 3),
    estimate_pp = estimate * 100,
    conf.low_pp = (estimate - 1.96 * std.error) * 100,
    conf.high_pp = (estimate + 1.96 * std.error) * 100
  )

agg_tidy

# 3) Visualize 
agg_turnout <- social %>%
  group_by(treated_any) %>%
  summarise(turnout_rate = mean(y_turnout, na.rm = TRUE) * 100)

ggplot(
  agg_turnout,
  aes(
    x    = factor(treated_any, labels = c("Control", "Any Mailer")),
    y    = turnout_rate,
    fill = factor(treated_any)
  )
) +
  geom_col(width = 0.6, show.legend = FALSE) +
  geom_text(
    aes(label = sprintf("%.1f%%", turnout_rate)),
    vjust = -0.5, size = 5
  ) +
  labs(
    title    = "Aggregate Impact of Receiving Any Mailer on Turnout (2006 Primary)",
    subtitle = "Treatment vs Control Comparison",
    x        = "",
    y        = "Turnout Rate (%)"
  ) +
  theme_minimal(base_size = 13) +
  theme(
    plot.title       = element_text(face = "bold"),
    axis.text        = element_text(color = "gray20"),
    panel.grid.minor = element_blank()
  )

## ------------------------------------------------------------------
## Extension 2: Heterogeneous Treatment Effects (HET)
## ------------------------------------------------------------------

# 1) Define subgroups
social <- social %>%
  mutate(
    age_group = cut(
      age_2006,
      breaks = c(0, 35, 50, 65, 100),
      labels = c("Under 35", "35–49", "50–64", "65+"),
      right  = FALSE
    ),
    # Prior primary engagement: voted in 2004 primary or not
    prior_voter = ifelse(p2004 == 1, 1, 0)
  )

# 2) Run interaction models
library(lmtest)
library(sandwich)
library(broom)

## (a) Age interaction
het_age_model <- lm(y_turnout ~ trt_intensity * age_group, data = social)
het_age_vcov  <- vcovCL(het_age_model, cluster = ~ hh_id)
het_age_tidy  <- tidy(coeftest(het_age_model, vcov = het_age_vcov))

## (b) Prior turnout interaction
het_prior_model <- lm(y_turnout ~ trt_intensity * prior_voter, data = social)
het_prior_vcov  <- vcovCL(het_prior_model, cluster = ~ hh_id)
het_prior_tidy  <- tidy(coeftest(het_prior_model, vcov = het_prior_vcov))

# 3) Get slope of intensity within each subgroup for quantitative look
library(emmeans)
library(dplyr)

## (a) Age
age_slopes <- emtrends(
  het_age_model,
  specs = ~ age_group,
  var   = "trt_intensity",
  vcov. = het_age_vcov
)

age_slopes_df <- summary(age_slopes) %>%
  as.data.frame() %>%
  mutate(
    slope_pp = trt_intensity.trend * 100,
    lower_pp = (trt_intensity.trend - 1.96 * SE) * 100,
    upper_pp = (trt_intensity.trend + 1.96 * SE) * 100
  )

age_slopes_df

## (b) Prior turnout
prior_slopes <- emtrends(
  het_prior_model,
  specs = ~ prior_voter,
  var   = "trt_intensity",
  vcov. = het_prior_vcov
)

prior_slopes_df <- summary(prior_slopes) %>%
  as.data.frame() %>%
  mutate(
    slope_pp   = trt_intensity.trend * 100,
    lower_pp   = (trt_intensity.trend - 1.96 * SE) * 100,
    upper_pp   = (trt_intensity.trend + 1.96 * SE) * 100,
    prior_label = ifelse(prior_voter == 0, "Non-voter 2004", "Voter 2004")
  )

prior_slopes_df

# 4) Compute marginal effects by subgroup (predicted values)
library(effects)
library(ggplot2)

age_effects  <- as.data.frame(effect("trt_intensity:age_group", het_age_model))
prior_effects <- as.data.frame(effect("trt_intensity:prior_voter", het_prior_model))

# 5) Visualize — slope of dose-response by subgroup

## (a) Age
ggplot(
  age_effects,
  aes(x = trt_intensity, y = fit * 100, color = age_group)
) +
  geom_line(linewidth = 1.1) +
  geom_point(size = 2.5) +
  geom_ribbon(
    aes(ymin = lower * 100, ymax = upper * 100, fill = age_group),
    alpha = 0.1, color = NA
  ) +
  labs(
    title    = "Heterogeneous Effects by Age Group",
    subtitle = "Predicted turnout across five message-intensity levels",
    x        = "Message Intensity (0 = Control ... 4 = Neighbors)",
    y        = "Predicted Turnout (%)",
    color    = "Age Group",
    fill     = "Age Group"
  ) +
  theme_minimal(base_size = 13) +
  theme(
    plot.title       = element_text(face = "bold"),
    legend.position  = "bottom",
    panel.grid.minor = element_blank()
  )

## (b) Prior Vote

# New prediction grid: just 2 prior-voter groups x 5 intensity levels = 10 rows
prior_effects_plot <- emmeans(
  het_prior_model,
  specs = ~ trt_intensity | prior_voter,
  at    = list(
    trt_intensity = 0:4,
    prior_voter   = c(0, 1)
  ),
  vcov. = het_prior_vcov
) %>%
  as.data.frame() %>%
  transmute(
    prior_voter,
    trt_intensity,
    fit   = emmean,
    lower = lower.CL,
    upper = upper.CL,
    prior_label = ifelse(prior_voter == 0, "Non-voter 2004", "Voter 2004")
  )

# Sanity check
prior_effects_plot
nrow(prior_effects_plot)  # should be 10 (2 groups x 5 intensities)

ggplot(
  prior_effects_plot,
  aes(
    x     = trt_intensity,
    y     = fit * 100,
    color = prior_label,
    fill  = prior_label,
    group = prior_label
  )
) +
  geom_line(linewidth = 1.1) +
  geom_point(size = 2.5) +
  geom_ribbon(
    aes(ymin = lower * 100, ymax = upper * 100),
    alpha = 0.1, color = NA
  ) +
  labs(
    title    = "Heterogeneous Treatment Effects by Prior Turnout",
    subtitle = "Predicted turnout by mailer intensity and 2004 primary voting history",
    x        = "Message Intensity (0 = Control ... 4 = Neighbors)",
    y        = "Predicted Turnout (%)",
    color    = "2004 Voting History",
    fill     = "2004 Voting History"
  ) +
  theme_minimal(base_size = 13) +
  theme(
    plot.title       = element_text(face = "bold"),
    legend.position  = "bottom",
    panel.grid.minor = element_blank()
  )

## ------------------------------------------------------------------
# Extension 3: Covariate-Adjusted Model (Pre-2006 Vote History)
## ------------------------------------------------------------------

library(lmtest)
library(sandwich)
library(broom)
library(ggplot2)
library(stringr)

# 1) Define pre-treatment covariates
covariates <- c("g2000", "g2002", "p2000", "p2002", "p2004", "age_2006")

# 2) Estimate ITT regression with covariate adjustment
cov_adj_model <- lm(
  y_turnout ~ treatment + g2000 + g2002 + p2000 + p2002 + p2004 + age_2006,
  data = social
)

# 3) Cluster-robust SEs at household level
cov_adj_vcov <- vcovCL(cov_adj_model, cluster = ~ hh_id)

# 4) Tidy table of results
cov_adj_tidy <- broom::tidy(coeftest(cov_adj_model, vcov = cov_adj_vcov)) %>%
  mutate(
    estimate_pp = estimate * 100,
    conf.low_pp = (estimate - 1.96 * std.error) * 100,
    conf.high_pp = (estimate + 1.96 * std.error) * 100
  )

# Print results
cov_adj_tidy

# 5) Extract treatment-only effects for plotting
cov_adj_treat <- cov_adj_tidy %>%
  filter(str_detect(term, "treatment")) %>%
  mutate(
    term = str_remove(term, "treatment"),
    term = factor(term, levels = c("Civic Duty", "Hawthorne", "Self", "Neighbors"))
  )

# 6) Visualize adjusted treatment effects
ggplot(
  cov_adj_treat,
  aes(x = term, y = estimate_pp)
) +
  geom_point(size = 3, color = "steelblue") +
  geom_errorbar(
    aes(ymin = conf.low_pp, ymax = conf.high_pp),
    width = 0.1, color = "gray40"
  ) +
  geom_hline(yintercept = 0, linetype = "dashed", color = "gray50") +
  labs(
    title    = "Covariate-Adjusted Treatment Effects on 2006 Primary Turnout",
    subtitle = "Controlling for pre-2006 general and primary turnout and age (HH-clustered SEs)",
    x        = "Treatment arm",
    y        = "Effect vs. Control (percentage points)"
  ) +
  theme_minimal(base_size = 13) +
  theme(
    plot.title       = element_text(face = "bold"),
    panel.grid.minor = element_blank(),
    axis.title.x     = element_text(margin = margin(t = 8)),
    axis.title.y     = element_text(margin = margin(r = 8))
  )