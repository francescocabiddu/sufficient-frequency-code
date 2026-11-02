
# fig4_analysis.r
# H1: Children's sufficient frequency thresholds decrease across stages within each language.
# H2: CLASSIC's sufficient frequency thresholds decrease across stages within each language.
# H3: The magnitude of the developmental reduction differs between Child and CLASSIC within each language.

library(tidyverse)
library(readxl)
library(brms)

#### ---- Import and validate data ---- ####

data <- read_excel("Fig 4 all data.xlsx")

required_cols <- c(
  "language", "child", "stage", "words_in_cds",
  "words_in_stage", "source", "sufficient_frequency"
)

stopifnot(
  all(required_cols %in% names(data)),
  !anyNA(data[setdiff(required_cols, "sufficient_frequency")]),
  setequal(unique(data$language), c("English", "German", "Mandarin", "Spanish")),
  setequal(unique(data$source), c("child_sufficient_frequency", "model_sufficient_frequency")),
  nrow(data) == 940,
  all(data$stage %in% 1:10),
  all(data$stage == floor(data$stage)),
  all(data$words_in_stage > 0),
  all(data$words_in_stage == floor(data$words_in_stage)),
  all(data$words_in_cds %in% c("< 30%", ">= 30%")),
  all(data$sufficient_frequency > 0, na.rm = TRUE),
  all(data$sufficient_frequency == floor(data$sufficient_frequency), na.rm = TRUE),
  !anyDuplicated(data[c("language", "child", "stage", "source")])
)

child_counts <- data %>%
  distinct(language, child) %>%
  count(language)

print(child_counts)
stopifnot(all(child_counts$n == c(21, 8, 11, 7)))

# Each child has 10 stages and a matched CLASSIC model with identical CDS counts.
stopifnot(
  all((data %>% count(language, child, source))$n == 10),
  all((data %>% count(language, child, stage))$n == 2),
  all((data %>%
         group_by(language, child, stage) %>%
         summarise(n = n_distinct(words_in_stage), .groups = "drop"))$n == 1),
  all((data %>%
         group_by(language, child) %>%
         summarise(n = n_distinct(words_in_cds), .groups = "drop"))$n == 1)
)

cat("Threshold range:", range(data$sufficient_frequency, na.rm = TRUE), "\n")
cat("Undefined thresholds:", sum(is.na(data$sufficient_frequency)), "\n")
stopifnot(
  sum(is.na(data$sufficient_frequency)) == 82,
  any(data$sufficient_frequency > 30, na.rm = TRUE)
)

#### ---- Missing thresholds ---- ####

# Missing thresholds may bias developmental trends if they become more common later.
diag_data <- data %>%
  mutate(
    source_label = recode(source,
                          child_sufficient_frequency = "Child",
                          model_sufficient_frequency = "CLASSIC"
    ),
    missing = is.na(sufficient_frequency),
    small_stage = words_in_stage < 300
  )

missing_by_source <- diag_data %>%
  group_by(source_label) %>%
  summarise(n_missing = sum(missing), pct_missing = 100 * mean(missing),
            .groups = "drop")
print(missing_by_source)

missing_by_stage <- diag_data %>%
  group_by(source_label, stage) %>%
  summarise(
    n_missing = sum(missing),
    pct_missing = 100 * mean(missing),
    .groups = "drop"
  )
print(missing_by_stage, n = Inf)

# Small stages and low CDS production are potential reliability concerns.
missing_by_size <- diag_data %>%
  group_by(source_label, small_stage) %>%
  summarise(n = n(), n_missing = sum(missing), pct_missing = 100 * mean(missing),
            .groups = "drop")
print(missing_by_size)

missing_by_cds <- diag_data %>%
  group_by(source_label, words_in_cds) %>%
  summarise(n = n(), n_missing = sum(missing), pct_missing = 100 * mean(missing),
            .groups = "drop")
print(missing_by_cds)

cat("Missing thresholds with <300 words:",
    sum(diag_data$missing & diag_data$small_stage), "of 82\n")

# Check how many child–CLASSIC pairs remain available for comparison.
pair_availability <- diag_data %>%
  select(language, child, stage, source_label, missing) %>%
  pivot_wider(names_from = source_label, values_from = missing) %>%
  mutate(status = case_when(
    !Child & !CLASSIC ~ "Both available",
    Child & CLASSIC ~ "Both missing",
    Child ~ "Child missing only",
    CLASSIC ~ "CLASSIC missing only"
  )) %>%
  count(status)
print(pair_availability)

p_missing <- diag_data %>%
  group_by(language, stage, source_label) %>%
  summarise(pct_missing = 100 * mean(missing), .groups = "drop") %>%
  ggplot(aes(stage, pct_missing, colour = source_label)) +
  geom_line() + geom_point() +
  facet_wrap(~ language) +
  scale_x_continuous(breaks = 1:10) +
  labs(x = "Exposure stage", y = "Undefined thresholds (%)", colour = "Source") +
  theme_bw()
print(p_missing)

#### ---- Sample-size reliability ---- ####

# Count each CDS sample once, not once for Child and again for CLASSIC.
stage_sizes <- data %>%
  distinct(language, child, stage, words_in_stage)
stopifnot(nrow(stage_sizes) == 470)

size_by_stage <- stage_sizes %>%
  group_by(stage) %>%
  summarise(
    median_words = median(words_in_stage),
    pct_below_300 = 100 * mean(words_in_stage < 300),
    .groups = "drop"
  )
print(size_by_stage, n = Inf)

size_by_language <- stage_sizes %>%
  group_by(language) %>%
  summarise(
    median_stage_1 = median(words_in_stage[stage == 1]),
    median_stage_10 = median(words_in_stage[stage == 10]),
    pct_below_300_stages_2_10 = 100 * mean(words_in_stage[stage >= 2] < 300),
    .groups = "drop"
  )
print(size_by_language)

p_stage_size <- stage_sizes %>%
  group_by(language, stage) %>%
  summarise(median_words = median(words_in_stage), .groups = "drop") %>%
  ggplot(aes(stage, median_words)) +
  geom_line() + geom_point() +
  geom_hline(yintercept = 300, linetype = "dashed") +
  facet_wrap(~ language) +
  scale_x_continuous(breaks = 1:10) +
  scale_y_log10() +
  labs(x = "Exposure stage", y = "Median CDS word types (log scale)") +
  theme_bw()
print(p_stage_size)

# Extreme thresholds are concentrated in lower-CDS-production children.
high_thresholds <- diag_data %>%
  filter(sufficient_frequency > 30) %>%
  group_by(source_label) %>%
  summarise(
    n_above_30 = n(),
    n_low_cds = sum(words_in_cds == "< 30%"),
    n_other_below_300 = sum(words_in_cds == ">= 30%" & small_stage),
    .groups = "drop"
  )
print(high_thresholds)

#### ---- Sample size versus threshold ---- ####

# The crude association may reflect that early stages have more words AND higher thresholds.
defined <- diag_data %>% filter(!missing)

crude_association <- defined %>%
  group_by(source_label) %>%
  summarise(
    spearman_rho = cor(words_in_stage, sufficient_frequency, method = "spearman"),
    .groups = "drop"
  )
print(crude_association)

# Adjust descriptively for stage and language (Note. this does NOT solve missingness)
adjusted_association <- defined %>%
  group_by(source_label) %>%
  group_modify(~ {
    fit <- lm(log(sufficient_frequency) ~ log(words_in_stage) +
                factor(stage) + language, data = .x)
    tibble(log_words_coefficient = unname(coef(fit)["log(words_in_stage)"]))
  })
print(adjusted_association)


#### ---- Prepare modelling dataset ---- ####

# Preserve all observations, including undefined thresholds.
fig4_data <- data %>%
  mutate(
    language = factor(language),
    source = factor(
      source,
      levels = c(
        "child_sufficient_frequency",
        "model_sufficient_frequency"
      ),
      labels = c("Child", "CLASSIC")
    ),
    
    # Account for repeated observations and matched child–model pairs.
    child_id = interaction(language, child, drop = TRUE),
    child_source_id = interaction(child_id, source, drop = TRUE),
    
    # Centre stage: a one-unit change represents stages 1 to 10.
    stage_c = (stage - 5.5) / 9,
    
    # Log-transform thresholds for exploratory visualisation only.
    log_sf = log(sufficient_frequency)
  )


# Use defined thresholds for the primary Bayesian regression.
fig4_model_data <- fig4_data %>%
  filter(!is.na(sufficient_frequency)) %>%
  droplevels()

# SF is a positive integer; a threshold of 1 is theoretically allowed.
stopifnot(
  all(fig4_model_data$sufficient_frequency >= 1),
  all(fig4_model_data$sufficient_frequency ==
        floor(fig4_model_data$sufficient_frequency))
)

#### ---- Validate modelling dataset ---- ####

stopifnot(
  nrow(fig4_data) == 940L,
  nrow(fig4_model_data) == 858L,
  n_distinct(fig4_data$child_id) == 47L,
  n_distinct(fig4_data$child_source_id) == 94L,
  identical(levels(fig4_model_data$source), c("Child", "CLASSIC")),
  isTRUE(all.equal(range(fig4_data$stage_c), c(-0.5, 0.5))),
  all(is.finite(fig4_model_data$log_sf))
)

# Inspect final data structure and observations by source.
glimpse(fig4_model_data)

print(fig4_model_data %>% count(language, source))

print(
  fig4_model_data %>%
    select(
      language, child, source, stage, stage_c,
      sufficient_frequency, log_sf, child_id, child_source_id
    ) %>%
    head(10)
)


#### ---- Exploratory developmental trajectories ---- ####

# Summarise observed thresholds by language, source and stage.
stage_summary <- fig4_model_data %>%
  group_by(language, source, stage) %>%
  summarise(
    n_valid = n(),
    median_sf = median(sufficient_frequency),
    q25_sf = unname(quantile(sufficient_frequency, 0.25)),
    q75_sf = unname(quantile(sufficient_frequency, 0.75)),
    median_log_sf = median(log_sf),
    .groups = "drop"
  )

# Compare the beginning and end of the developmental trajectories.
print(
  stage_summary %>%
    filter(stage %in% c(1, 10)) %>%
    select(language, source, stage, n_valid, median_sf, q25_sf, q75_sf),
  n = Inf
)

# Check how many observations contribute to each stage.
print(
  fig4_model_data %>%
    count(source, stage, name = "n_valid"),
  n = Inf
)


#### ---- Plot developmental trajectories ---- ####

# For each child, split individual lines at missing thresholds to avoid connecting gaps.
trajectory_data <- fig4_data %>%
  arrange(child_source_id, stage) %>%
  group_by(child_source_id) %>%
  mutate(segment = cumsum(is.na(sufficient_frequency))) %>%
  ungroup() %>%
  filter(!is.na(sufficient_frequency))

# Individual trajectories, stage medians and descriptive linear trends.
p_fig4_exploratory <- ggplot() +
  geom_line(
    data = trajectory_data,
    aes(
      x = stage,
      y = log_sf,
      group = interaction(child_source_id, segment)
    ),
    colour = "grey65",
    alpha = 0.3
  ) +
  geom_point(
    data = trajectory_data,
    aes(x = stage, y = log_sf),
    colour = "grey65",
    alpha = 0.3,
    size = 0.7
  ) +
  geom_line(
    data = stage_summary,
    aes(x = stage, y = median_log_sf),
    linewidth = 0.9
  ) +
  geom_point(
    data = stage_summary,
    aes(x = stage, y = median_log_sf),
    size = 1.5
  ) +
  geom_smooth(
    data = stage_summary,
    aes(x = stage, y = median_log_sf),
    method = "lm",
    formula = y ~ x,
    se = FALSE,
    linetype = "dashed",
    colour = "red"
  ) +
  facet_grid(source ~ language) +
  scale_x_continuous(breaks = 1:10) +
  labs(
    x = "Exposure stage",
    y = "Log sufficient frequency threshold"
  ) +
  theme_bw()

print(p_fig4_exploratory)

#### ---- Examine threshold dispersion ---- ####

dispersion_check <- fig4_model_data %>%
  mutate(sf_minus1 = sufficient_frequency - 1) %>%
  group_by(language, source, stage) %>%
  summarise(
    n = n(),
    mean_count = mean(sf_minus1),
    variance = var(sf_minus1),
    .groups = "drop"
  ) %>%
  mutate(dispersion_ratio = variance / mean_count)

print(
  dispersion_check %>%
    group_by(language, source) %>%
    summarise(
      median_dispersion = median(dispersion_ratio, na.rm = TRUE),
      .groups = "drop"
    ),
  n = Inf
)

#### ---- Negative Binomial model specification ---- ####

# Model integer thresholds shifted to start at zero.
fig4_nb_data <- fig4_model_data %>%
  mutate(sf_minus1 = as.integer(sufficient_frequency - 1))

# hierarchical structure and language-specific slopes.
fig4_nb_formula <- bf(
  sf_minus1 ~ stage_c * source * language +
    (1 | child_id) +
    (1 + stage_c | child_source_id)
)

fig4_nb_family <- negbinomial(link = "log")

# Inspect the parameters requiring prior distributions.
print(get_prior(
  formula = fig4_nb_formula,
  data = fig4_nb_data,
  family = fig4_nb_family
))

#### ---- Negative Binomial priors ---- ####

fig4_nb_priors <- c(
  prior(normal(log(7), 0.7), class = "Intercept"),
  prior(normal(0, 0.5), class = "b"),
  prior(exponential(2), class = "sd"),
  prior(lkj(2), class = "cor"),
  prior(lognormal(log(5), 1), class = "shape")
)

print(validate_prior(
  prior = fig4_nb_priors,
  formula = fig4_nb_formula,
  data = fig4_nb_data,
  family = fig4_nb_family,
  sample_prior = "only"
))


#### ---- Negative Binomial prior predictive checks ---- ####

fit_fig4_nb_prior <- brm(
  formula = fig4_nb_formula,
  data = fig4_nb_data,
  family = fig4_nb_family,
  prior = fig4_nb_priors,
  sample_prior = "only",
  backend = "cmdstanr",
  chains = 4,
  cores = 4,
  iter = 2000,
  warmup = 1000,
  seed = 1234
)

# Simulated counts represent SF - 1.
set.seed(1234)
nb_prior_yrep <- posterior_predict(fit_fig4_nb_prior, ndraws = 200)

cat("Non-finite predictions:",
    sum(!is.finite(nb_prior_yrep)), "\n")

cat("Invalid counts:",
    sum(nb_prior_yrep < 0 | nb_prior_yrep != floor(nb_prior_yrep), na.rm = TRUE),
    "\n")

cat("Predicted SF = 1:",
    mean(nb_prior_yrep == 0, na.rm = TRUE), "\n")

cat("Predicted SF > 100:",
    mean(nb_prior_yrep > 99, na.rm = TRUE), "\n")


# Compare observed and prior predictive thresholds on the original SF scale.
print(
  bayesplot::ppc_ecdf_overlay(
    y = fig4_nb_data$sufficient_frequency,
    yrep = nb_prior_yrep[1:30, ] + 1
  ) +
    coord_cartesian(xlim = c(1, 100))
)

#### ---- Negative Binomial prior developmental changes ---- ####

# Predict population-level means at stages 1 and 10.
nb_prior_grid <- expand_grid(
  language = levels(fig4_nb_data$language),
  source = levels(fig4_nb_data$source),
  stage_c = c(-0.5, 0.5)
)

# Linear predictor on the log(SF - 1) mean scale.
set.seed(1234)
nb_prior_eta <- posterior_linpred(
  fit_fig4_nb_prior,
  newdata = nb_prior_grid,
  re_formula = NA,
  ndraws = 500
)

first <- seq(1, ncol(nb_prior_eta), by = 2)
last <- first + 1

# Eight developmental slopes.
nb_prior_slopes <- nb_prior_eta[, last] - nb_prior_eta[, first]

# Expected SF at stages 1 and 10, with random effects set to zero.
nb_sf1 <- 1 + exp(nb_prior_eta[, first])
nb_sf10 <- 1 + exp(nb_prior_eta[, last])

# Percentage reductions in expected sufficient frequency.
nb_prior_reductions <- 100 * (1 - nb_sf10 / nb_sf1)

labels <- with(
  nb_prior_grid[first, ],
  paste(language, source, sep = " | ")
)

colnames(nb_prior_slopes) <- labels
colnames(nb_prior_reductions) <- labels

print(t(apply(
  nb_prior_slopes, 2, quantile,
  probs = c(0.025, 0.5, 0.975)
)))

print(t(apply(
  nb_prior_reductions, 2, quantile,
  probs = c(0.025, 0.5, 0.975)
)))

#### ---- Fit Negative Binomial model ---- ####

source("R/fit_cached_brms.R")

dir.create(
  "objects/fig4/model_fits",
  recursive = TRUE,
  showWarnings = FALSE
)

# Fit the hierarchical Negative Binomial model.
fit_fig4_nb <- fit_cached_brms(
  formula = fig4_nb_formula,
  data = fig4_nb_data,
  priors = fig4_nb_priors,
  file = "objects/fig4/model_fits/fig4_nb_primary_v1",
  family = fig4_nb_family,
  sample_prior = "no",
  backend = "cmdstanr",
  chains = 4,
  cores = 4,
  iter = 4000,
  warmup = 2000,
  seed = 1234,
  save_pars = save_pars(all = TRUE)
)

# Inspect the fitted model.
print(fit_fig4_nb)


#### ---- Negative Binomial MCMC diagnostics ---- ####

source("R/brms_diagnostics.R")

# Overall convergence and sampler diagnostics.
nb_diagnostics <- check_diagnostics(
  fit_fig4_nb,
  model_name = "Figure 4 - Negative Binomial",
  max_treedepth = 10
)

print(nb_diagnostics)

# Diagnostics for each MCMC chain.
nb_chains <- check_chains(
  fit_fig4_nb,
  model_name = "Figure 4 - Negative Binomial",
  max_treedepth = 10
)

print(nb_chains)


#### ---- Negative Binomial posterior predictive checks ---- ####

# Generate replicated datasets from the fitted model.
set.seed(1234)
nb_yrep <- posterior_predict(fit_fig4_nb, ndraws = 200)
nb_observed <- fig4_nb_data$sf_minus1

stopifnot(
  ncol(nb_yrep) == length(nb_observed),
  all(is.finite(nb_yrep))
)

# Overall distribution of sufficient frequency thresholds.
print(
  bayesplot::ppc_ecdf_overlay(
    y = nb_observed + 1,
    yrep = nb_yrep[1:30, ] + 1
  )
)

# Compare distributions within each language and source.
nb_groups <- interaction(
  fig4_nb_data$language,
  fig4_nb_data$source,
  sep = " | ",
  drop = TRUE
)

print(
  bayesplot::ppc_ecdf_overlay_grouped(
    y = nb_observed + 1,
    yrep = nb_yrep[1:30, ] + 1,
    group = nb_groups
  )
)

# Check whether the model overpredicts SF = 1.
cat("Observed proportion SF = 1:",
    mean(nb_observed == 0), "\n")

cat("Predicted proportion SF = 1 (95% interval):\n")
print(quantile(
  rowMeans(nb_yrep == 0),
  c(0.025, 0.5, 0.975)
))

# Check the upper tail (SF > 30).
cat("Observed proportion SF > 30:",
    mean(nb_observed > 29), "\n")

cat("Predicted proportion SF > 30 (95% interval):\n")
print(quantile(
  rowMeans(nb_yrep > 29),
  c(0.025, 0.5, 0.975)
))


#### ---- Posterior predictive developmental trajectories ---- ####

# Compare observed and replicated means within each stage.
nb_stage_checks <- fig4_nb_data %>%
  mutate(row_id = row_number()) %>%
  group_by(language, source, stage) %>%
  summarise(
    rows = list(row_id),
    observed_mean = mean(sufficient_frequency),
    n = n(),
    .groups = "drop"
  ) %>%
  mutate(
    # Each draw represents a replicated dataset.
    predicted_means = purrr::map(
      rows,
      ~ rowMeans(nb_yrep[, .x, drop = FALSE]) + 1
    ),
    predicted_median = purrr::map_dbl(predicted_means, median),
    predicted_lower = purrr::map_dbl(
      predicted_means,
      ~ unname(quantile(.x, 0.025))
    ),
    predicted_upper = purrr::map_dbl(
      predicted_means,
      ~ unname(quantile(.x, 0.975))
    )
  )

# Observed means and posterior predictive intervals.
p_nb_stage <- ggplot(nb_stage_checks, aes(x = stage)) +
  geom_ribbon(
    aes(ymin = predicted_lower, ymax = predicted_upper),
    fill = "lightblue",
    alpha = 0.4
  ) +
  geom_line(
    aes(y = predicted_median),
    colour = "steelblue4",
    linewidth = 0.8
  ) +
  geom_line(
    aes(y = observed_mean),
    colour = "black",
    linetype = "dashed"
  ) +
  geom_point(
    aes(y = observed_mean),
    colour = "black",
    size = 1.5
  ) +
  facet_grid(source ~ language) +
  scale_x_continuous(breaks = c(1, 3, 5, 7, 10)) +
  labs(
    x = "Exposure stage",
    y = "Mean sufficient frequency threshold"
  ) +
  theme_bw()

print(p_nb_stage)


#### ---- Posterior predictive dispersion checks ---- ####

# Pooled within-stage SD for each language and source.
pooled_stage_sd <- function(y, rows) {
  groups <- split(y[rows], fig4_nb_data$stage[rows])
  
  n <- lengths(groups)
  
  ss <- vapply(groups, function(x) {
    if (length(x) < 2) return(0)
    (length(x) - 1) * var(x)
  }, numeric(1))
  
  sqrt(sum(ss) / sum(pmax(n - 1, 0)))
}

# Indices of observations in each language-source group.
nb_group_indices <- split(
  seq_len(nrow(fig4_nb_data)),
  nb_groups
)

# Compare observed and replicated within-stage variability.
nb_dispersion_check <- purrr::imap_dfr(
  nb_group_indices,
  function(rows, group_name) {
    
    simulated_sd <- vapply(
      seq_len(nrow(nb_yrep)),
      function(i) pooled_stage_sd(nb_yrep[i, ], rows),
      numeric(1)
    )
    
    tibble(
      group = group_name,
      observed_sd = pooled_stage_sd(nb_observed, rows),
      predicted_sd = median(simulated_sd),
      lower = unname(quantile(simulated_sd, 0.025)),
      upper = unname(quantile(simulated_sd, 0.975))
    )
  }
)

print(nb_dispersion_check, n = Inf)

