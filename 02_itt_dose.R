# ==============================================================================
# 02 - ITT estimates, dose–response, and aggregate impact
# Prerequisite: run 01_data_prep_diagnostics.R to create `social`
# ==============================================================================
library(lmtest)
library(sandwich)
library(broom)
library(ggplot2)
library(dplyr)

## ------------------------------------------------------------------
## Causal Estimation — ITT Analysis
## ------------------------------------------------------------------

# Model 1: Simple OLS (turnout ~ treatment dummies)
model_ols <- lm(y_turnout ~ treatment, data = social)

# Robust SEs (non-clustered)
robust_se <- coeftest(model_ols, vcov = vcovHC(model_ols, type = "HC1"))

# Clustered SEs at the household level (accounts for intra-HH correlation)
cluster_vcov  <- vcovCL(model_ols, cluster = ~ hh_id)
clustered_se  <- coeftest(model_ols, vcov = cluster_vcov)

# Clean coefficient table
results_tidy <- tidy(model_ols, conf.int = TRUE, vcov = cluster_vcov) %>%
  mutate(
    term = recode(
      term,
      "(Intercept)"          = "Control (baseline)",
      "treatmentCivic Duty"  = "Civic Duty",
      "treatmentHawthorne"   = "Hawthorne",
      "treatmentSelf"        = "Self",
      "treatmentNeighbors"   = "Neighbors"
    )
  )

# Print table
results_tidy

# Plot coefficient estimates (difference in turnout vs Control)
ggplot(
  results_tidy %>% filter(term != "Control (baseline)"),
  aes(x = reorder(term, estimate), y = estimate)
) +
  geom_point(size = 4, color = "#2C7BB6") +
  geom_errorbar(
    aes(ymin = conf.low, ymax = conf.high),
    width = 0.1, color = "#313131"
  ) +
  geom_hline(yintercept = 0, linetype = "dashed", color = "gray60") +
  coord_flip() +
  scale_y_continuous(labels = scales::percent_format(accuracy = 0.1)) +
  labs(
    title    = "Estimated Effect of Mailer Treatments on 2006 Primary Turnout",
    subtitle = "Intent-to-Treat estimates with Household-Clustered SEs",
    x        = "Treatment Condition",
    y        = "Turnout Effect (vs Control, % points)"
  ) +
  theme_minimal(base_size = 12) +
  theme(
    plot.title       = element_text(face = "bold"),
    panel.grid.minor = element_blank()
  )


## ------------------------------------------------------------------
## Dose–Response (Message Intensity)
## ------------------------------------------------------------------

library(lmtest)
library(sandwich)
library(broom)
library(ggplot2)
library(dplyr)

# 1) Linear probability model: turnout ~ intensity (0 = Control, 4 = Neighbors)
dose_lpm <- lm(y_turnout ~ trt_intensity, data = social)

# 2) Clustered SEs at household level
dose_vcov <- vcovCL(dose_lpm, cluster = ~ hh_id)
dose_tidy <- tidy(coeftest(dose_lpm, vcov = dose_vcov)) %>%
  mutate(
    estimate_pp  = estimate * 100,
    conf.low_pp  = (estimate - 1.96 * std.error) * 100,
    conf.high_pp = (estimate + 1.96 * std.error) * 100,
    std.error_pp = std.error * 100
  )

dose_tidy  # for inspection

# 3) Average turnout by each intensity level for a clean visual
dose_plot_data <- social %>%
  group_by(trt_intensity) %>%
  summarise(
    n            = n(),
    turnout_rate = mean(y_turnout, na.rm = TRUE),
    .groups      = "drop"
  ) %>%
  mutate(
    turnout_pp = turnout_rate * 100,
    intensity_label = factor(
      trt_intensity,
      levels = 0:4,
      labels = c(
        "Control",
        "Civic Duty",
        "Hawthorne",
        "Self",
        "Neighbors"
      )
    )
  )

# 4) Plot: dose–response curve with 5 distinct message levels
ggplot(
  dose_plot_data,
  aes(x = intensity_label, y = turnout_pp, group = 1)
) +
  geom_line(linewidth = 1.1, color = "#264653") +
  geom_point(size = 4, color = "#2a9d8f") +
  geom_text(
    aes(label = sprintf("%.1f%%", turnout_pp)),
    vjust = -0.8, size = 3.5, color = "black"
  ) +
  scale_y_continuous(
    limits = c(25, 40),
    breaks = seq(26, 40, by = 2),
    labels = function(x) sprintf("%d%%", x)
  ) +
  labs(
    title    = "Dose–Response: Message Intensity and Voter Turnout",
    subtitle = "Turnout rises steadily from neutral control to high-accountability mailers",
    x        = "Message Intensity",
    y        = "2006 Primary Turnout (%)"
  ) +
  theme_minimal(base_size = 12) +
  theme(
    panel.grid.minor = element_blank(),
    plot.title       = element_text(face = "bold"),
    axis.title.x     = element_text(margin = margin(t = 8)),
    axis.title.y     = element_text(margin = margin(r = 8))
  )

# 5) Portfolio-ready slope summary
slope_pp <- dose_tidy %>%
  filter(term == "trt_intensity") %>%
  pull(estimate_pp) %>%
  round(2)

slope_se_pp <- dose_tidy %>%
  filter(term == "trt_intensity") %>%
  pull(std.error_pp) %>%
  round(2)

cat(
  sprintf(
    "Dose–response slope: each step up in message intensity raises turnout by %.2f percentage points (SE = %.2f; HH-clustered SEs).",
    slope_pp, slope_se_pp
  )
)

