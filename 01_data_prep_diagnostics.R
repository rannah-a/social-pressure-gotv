# ==============================================================================
# Expansion of GOTV Social Pressure (Gerber, Green & Larimer 2008)
# 01 - Data preparation, diagnostics, and EDA
# ==============================================================================

###  Read, Clean, & Inspect Data ##############
library(tidyverse)
library(janitor)
library(lubridate)
library(arrow)
library(dplyr)
library(broom)

## Read
raw <- read_csv("/GerberGreenLarimer_APSR_2008_social_pressure.csv")

## Clean
social0 <- raw %>%
  janitor::clean_names() %>%    
  # Convert "yes"/"no" and "Yes"/"No" to 1/0 for turnout histories + outcome
  mutate(
    across(
      c(g2000, g2002, g2004, p2000, p2002, p2004, voted),  # p for primary, g for general
      ~ case_when(
        tolower(.) %in% c("yes", "y", "1") ~ 1L,
        tolower(.) %in% c("no", "n", "0")  ~ 0L,
        TRUE ~ NA_integer_
      )
    ),
    # Sex to factor
    sex = factor(stringr::str_to_lower(sex), levels = c("male", "female")),
    # Treatment as ordered factor with the 5 arms
    treatment = factor(
      treatment,
      levels = c("Control", "Civic Duty", "Hawthorne", "Self", "Neighbors")
    ),
    # IDs as integers (if read as character)
    hh_id   = as.integer(hh_id),
    cluster = as.integer(cluster),
    # Helpful derived: age at 2006 primary (approx)
    age_2006 = 2006 - as.integer(yob)
  )

## Inspect 
dim(social0)
skimr::skim(social0)   
summary(social0[, c("voted", "g2000", "g2002", "g2004",
                    "p2000", "p2002", "p2004", "age_2006")])

# Drop the constant = 1
social0 <- social0 %>% select(-g2004)

### Create Core Treatment Variables ##############

social <- social0 %>%
  mutate(
    # arm dummies 
    trt_civicduty = as.integer(treatment == "Civic Duty"),
    trt_hawthorne = as.integer(treatment == "Hawthorne"),
    trt_self      = as.integer(treatment == "Self"),
    trt_neighbors = as.integer(treatment == "Neighbors"),
    trt_control   = as.integer(treatment == "Control"),
    
    # any treatment vs control
    trt_any = 1L - trt_control,
    
    # intensity rank (following original paper’s hierarchy)
    # 0 = Control
    # 1 = Civic Duty   (moral duty reminder)
    # 2 = Hawthorne    (you are being studied)
    # 3 = Self         (your own voting record)
    # 4 = Neighbors    (public comparison with neighbors)
    trt_intensity = case_when(
      treatment == "Control"    ~ 0L,
      treatment == "Civic Duty" ~ 1L,
      treatment == "Hawthorne"  ~ 2L,
      treatment == "Self"       ~ 3L,
      treatment == "Neighbors"  ~ 4L
    ),
    
    # outcome numeric
    y_turnout = as.integer(voted)
  )

### Run Diagnostics & EDA  ##############

## Basic structure/quality checks
  # 1) counts by arm
counts_by_arm <- social %>% count(treatment, name = "n")
counts_by_arm

  # 2) turnout rate by arm (ITT-like descriptive)
turnout_by_arm <- social %>%
  group_by(treatment) %>%
  summarize(
    n            = n(),
    turnout_rate = mean(y_turnout, na.rm = TRUE)
  ) %>%
  arrange(desc(turnout_rate))
turnout_by_arm

  # 3) household cluster size sanity (for clustered SEs later)
hh_sizes <- social %>% count(hh_id, name = "hh_n")
summary(hh_sizes$hh_n)

## Balance Checks
library(purrr)

  # Define pre-treatment variables
pre_vars <- c("g2000", "g2002", "p2000", "p2002", "p2004", "age_2006")

  # 1) Randomization Balance — Pre-Treatment Means (by treatment arm)
balance_means <- social %>%
  group_by(treatment) %>%
  summarise(
    across(
      all_of(pre_vars),
      ~ mean(.x, na.rm = TRUE),
      .names = "{.col}"
    ),
    .groups = "drop"
  ) %>%
  arrange(match(treatment, c("Control", "Civic Duty", "Hawthorne", "Self", "Neighbors")))

balance_means

  # 2) Balance vs Control — Practical Differences
balance_vs_control <- balance_means %>%
  pivot_longer(-treatment, names_to = "variable", values_to = "mean") %>%
  group_by(variable) %>%
  mutate(
    control_mean   = mean[treatment == "Control"],
    diff_vs_control = mean - control_mean
  ) %>%
  ungroup() %>%
  filter(treatment != "Control") %>%
  arrange(variable, treatment)

balance_vs_control

  # 3) Balance — Omnibus Tests (ANOVA)
omnibus_tests <- map_dfr(pre_vars, function(v) {
  fit <- lm(social[[v]] ~ social$treatment)
  a   <- anova(fit)
  tibble(
    variable = v,
    F_stat   = a$`F value`[1],
    p_value  = a$`Pr(>F)`[1]
  )
})

omnibus_tests

  # 4) Standardized Mean Differences (SMD) vs Control
smd_results <- pre_vars %>%
  map_dfr(function(v) {
    ctrl_mean <- mean(social[[v]][social$treatment == "Control"], na.rm = TRUE)
    ctrl_sd   <- sd(social[[v]][social$treatment == "Control"], na.rm = TRUE)
    means <- social %>%
      group_by(treatment) %>%
      summarise(mean = mean(.data[[v]], na.rm = TRUE), .groups = "drop") %>%
      mutate(
        variable  = v,
        ctrl_mean = ctrl_mean,
        ctrl_sd   = ctrl_sd,
        SMD       = (mean - ctrl_mean) / ctrl_sd
      )
    means
  }) %>%
  filter(treatment != "Control")

smd_results

## Initial Visualizations 

# Plot : Overall past turnout rates
turnout_history <- social %>%
  summarise(
    g2000 = mean(g2000, na.rm = TRUE),
    g2002 = mean(g2002, na.rm = TRUE),
    p2000 = mean(p2000, na.rm = TRUE),
    p2002 = mean(p2002, na.rm = TRUE),
    p2004 = mean(p2004, na.rm = TRUE)
  ) %>%
  pivot_longer(
    cols      = everything(),
    names_to  = "election",
    values_to = "turnout_rate"
  ) %>%
  mutate(
    type = if_else(str_starts(election, "g"), "General", "Primary"),
    election_label = case_when(
      election == "g2000" ~ "2000 General",
      election == "g2002" ~ "2002 General",
      election == "p2000" ~ "2000 Primary",
      election == "p2002" ~ "2002 Primary",
      election == "p2004" ~ "2004 Primary"
    )
  )

ggplot(
  turnout_history,
  aes(x = election_label, y = turnout_rate, fill = type)
) +
  geom_col() +
  geom_text(
    aes(label = scales::percent(turnout_rate, accuracy = 0.1)),
    vjust = -0.2, size = 3
  ) +
  scale_y_continuous(
    labels = scales::percent_format(accuracy = 1),
    limits = c(0, 1.1 * max(turnout_history$turnout_rate))
  ) +
  scale_fill_manual(values = c("General" = "grey50", "Primary" = "grey20")) +
  labs(
    title    = "Pre-2006 Turnout History",
    subtitle = "Sample is highly active in general elections, less so in primaries",
    x        = "Election",
    y        = "Turnout rate",
    fill     = "Election type"
  ) +
  theme_minimal()

# Plot: Balance vs. Control
  
  # Pre-treatment variables: turnout history only
pre_vars <- c("g2000", "g2002", "p2000", "p2002", "p2004")

  # Means by treatment arm
balance_means <- social %>%
  group_by(treatment) %>%
  summarise(across(all_of(pre_vars), ~ mean(.x, na.rm = TRUE))) %>%
  pivot_longer(-treatment, names_to = "variable", values_to = "mean")

  # Differences from Control
balance_vs_control <- balance_means %>%
  group_by(variable) %>%
  mutate(
    control_mean    = mean[treatment == "Control"],
    diff_vs_control = mean - control_mean
  ) %>%
  filter(treatment != "Control") %>%
  mutate(
    variable_label = case_when(
      variable == "g2000" ~ "2000 General turnout",
      variable == "g2002" ~ "2002 General turnout",
      variable == "p2000" ~ "2000 Primary turnout",
      variable == "p2002" ~ "2002 Primary turnout",
      variable == "p2004" ~ "2004 Primary turnout"
    )
  )

ggplot(
  balance_vs_control,
  aes(x = diff_vs_control, y = fct_rev(variable_label), color = treatment)
) +
  geom_vline(xintercept = 0, color = "gray50",
             linetype = "dashed", linewidth = 0.6) +
  geom_point(size = 3, position = position_dodge(width = 0.5)) +
  scale_x_continuous(
    labels = scales::percent_format(accuracy = 0.1),
    limits = c(-0.01, 0.01)   # -1% to +1% around zero
  ) +
  labs(
    title    = "Balance Check: Difference from Control Group",
    subtitle = "All treatment arms are statistically indistinguishable from Control on pre-2006 turnout",
    x        = "Difference in Mean vs. Control (% points)",
    y        = "Baseline Variable",
    color    = "Treatment"
  ) +
  theme_minimal(base_size = 12) +
  theme(
    legend.position  = "bottom",
    panel.grid.minor = element_blank(),
    plot.title       = element_text(face = "bold"),
    plot.subtitle    = element_text(size = 10)
  )

# Plot: Turnout by Treatment Arm

  # Turnout by treatment arm (descriptive ITT)
turnout_by_arm <- social %>%
  group_by(treatment) %>%
  summarise(
    n            = n(),
    turnout_rate = mean(y_turnout, na.rm = TRUE),
    .groups      = "drop"
  ) %>%
  mutate(
    treatment = factor(
      treatment,
      levels = c("Control", "Civic Duty", "Hawthorne", "Self", "Neighbors")
    )
  )

ggplot(
  turnout_by_arm,
  aes(x = treatment, y = turnout_rate)
) +
  geom_col(width = 0.6, fill = "grey30") +
  geom_text(
    aes(label = scales::percent(turnout_rate, accuracy = 0.1)),
    vjust = -0.3, size = 3.3, color = "black"
  ) +
  scale_y_continuous(
    labels = scales::percent_format(accuracy = 1),
    limits = c(0, max(turnout_by_arm$turnout_rate) * 1.12)
  ) +
  labs(
    title    = "Turnout Rate by Assigned Mailer (ITT, Descriptive)",
    subtitle = "Raw turnout rates already increase with message intensity",
    x        = "Treatment assignment",
    y        = "Turnout rate"
  ) +
  theme_minimal(base_size = 12) +
  theme(
    panel.grid.minor = element_blank(),
    plot.title       = element_text(face = "bold"),
    axis.title.x     = element_text(margin = margin(t = 8)),
    axis.title.y     = element_text(margin = margin(r = 8))
  )

# Plot: Age Distribution Histogram
ggplot(social, aes(x = age_2006)) +
  geom_histogram(binwidth = 5, fill = "steelblue",
                 color = "white", alpha = 0.8) +
  labs(
    title    = "Age Distribution of Sample",
    subtitle = "Voters are mostly middle-aged, with a wide but centered spread",
    x        = "Age in 2006",
    y        = "Count"
  ) +
  theme_minimal(base_size = 12)

# Plot: Household Size Distribution
ggplot(hh_sizes, aes(x = hh_n)) +
  geom_bar(fill = "darkgray", color = "white", alpha = 0.9) +
  labs(
    title    = "Household Cluster Sizes",
    subtitle = "Most voter households contain one or two registered voters",
    x        = "Number of registered voters per household",
    y        = "Frequency"
  ) +
  theme_minimal(base_size = 12)

## Save
readr::write_rds(social, "data_social_pressure_clean.rds")