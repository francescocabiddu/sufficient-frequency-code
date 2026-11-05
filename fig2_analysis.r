
# fig2_analysis.r
#
# H1: Word-production probability increases with CDS frequency
#     within each language.
#
# H2: A logistic model using log-transformed CDS frequency predicts
#     word production better than one using untransformed frequency.
#
# H3: Word-production probability increases more rapidly at lower
#     (1–10) than at higher (30–40) CDS frequencies within each language.

library(tidyverse)
library(readxl)
library(brms)
library(cmdstanr)
library(future)


#### ---- Load helper functions ---- ####

source("R/fit_cached_brms.R")
source("R/brms_diagnostics.R")
source("R/cache_helpers.R")

#### ---- Report output directory ---- ####

report_dir <- "objects/fig2/report"
dir.create(report_dir, recursive = TRUE, showWarnings = FALSE)

#### ---- Data preparation ---- ####

# Import and inspect data
data <- read_excel("Fig 2 data.xlsx")
glimpse(data)

# Validate observations
if (anyNA(data)) {
  print(colSums(is.na(data)))
  stop("Missing values detected. Check the data before proceeding.")
}

print(range(data$freq))

stopifnot(
  all(data$freq %in% 1:50),
  all(data$n_words > 0),
  all(data$n_produced >= 0),
  all(data$n_produced <= data$n_words),
  all(data$n_words == floor(data$n_words)),
  all(data$n_produced == floor(data$n_produced))
)

duplicates <- data %>%
  count(language, child, freq) %>%
  filter(n > 1)

stopifnot(nrow(duplicates) == 0)

# Transform predictors; centre both transformations using the observed data
data <- data %>%
  mutate(
    language = factor(language),
    child_id = interaction(language, child, drop = TRUE),
    log_freq = log(freq),
    log_freq_c = log_freq - mean(log_freq),
    freq_10_c = (freq - mean(freq)) / 10
  )

# Inspect children and transformations
print(data %>% distinct(language, child_id) %>% count(language))
print(data %>%
        select(language, child_id, freq, log_freq_c, freq_10_c) %>%
        head(10))

freq_summary <- data %>%
  group_by(language, freq) %>%
  summarise(
    n_children = n_distinct(child_id),
    total_words = sum(n_words),
    median_words = median(n_words),
    .groups = "drop"
  )

freq_summary %>%
  filter(freq %in% c(1, 5, 10, 20, 30, 40, 50)) %>%
  print(n = Inf)

p_freq_counts <- ggplot(freq_summary, aes(x = freq, y = total_words)) +
  geom_line(linewidth = 0.7) +
  geom_point(size = 1) +
  facet_wrap(~ language, scales = "free_y") +
  scale_y_log10() +
  labs(
    x = "Frequency of word in child-directed speech",
    y = "Total number of word types (log scale)"
  ) +
  theme_bw()

print(p_freq_counts)

#### ---- Bayesian model specification ---- ####

# Model 1: raw frequency, linear on the logit scale
fig2_formula_linear <- bf(
  n_produced | trials(n_words) ~
    language * freq_10_c +
    (1 + freq_10_c | child_id)
)

# Model 2: log frequency, linear on the logit scale
fig2_formula_log <- bf(
  n_produced | trials(n_words) ~
    language * log_freq_c +
    (1 + log_freq_c | child_id)
)

# Shared weakly informative priors for both models
fig2_priors <- c(
  prior(normal(0, 2), class = "Intercept"),
  prior(normal(0, 2), class = "b"),
  prior(student_t(3, 0, 2.5), class = "sd"),
  prior(lkj(2), class = "cor")
)

# Inspect and validate prior specifications
print(get_prior(
  formula = fig2_formula_linear,
  data = data,
  family = binomial(link = "logit")
))
print(get_prior(
  formula = fig2_formula_log,
  data = data,
  family = binomial(link = "logit")
))

validate_prior(
  prior = fig2_priors,
  formula = fig2_formula_linear,
  data = data,
  family = binomial(link = "logit"),
  sample_prior = "only"
)
validate_prior(
  prior = fig2_priors,
  formula = fig2_formula_log,
  data = data,
  family = binomial(link = "logit"),
  sample_prior = "only"
)

#### ---- Figure 2 model fitting settings ---- ####

fit_fig2_model <- function(formula, name, prior_only = FALSE) {
  
  fit_cached_brms(
    formula = formula,
    data = data,
    priors = fig2_priors,
    file = file.path("objects/fig2/model_fits", name),
    family = binomial(link = "logit"),
    sample_prior = if (prior_only) "only" else "no",
    backend = "cmdstanr",
    chains = 4,
    cores = 4,
    iter = if (prior_only) 2000 else 4000,
    warmup = if (prior_only) 1000 else 2000,
    seed = 1234,
    control = if (prior_only) list() else list(max_treedepth = 12),
    save_pars = if (prior_only) NULL else save_pars(all = TRUE)
  )
}

#### ---- Prior predictive checks ---- ####

# Fit or load prior-only models
fit_fig2_linear_prior <- fit_fig2_model(
  fig2_formula_linear, "fig2_linear_prior", prior_only = TRUE
)

fit_fig2_log_prior <- fit_fig2_model(
  fig2_formula_log, "fig2_log_prior", prior_only = TRUE
)

prior_check <- imap_dfr(
  list(Linear = fit_fig2_linear_prior, Logarithmic = fit_fig2_log_prior),
  function(fit, model_name) {
    set.seed(1234)
    yrep <- posterior_predict(fit, ndraws = 100)
    
    map_dfr(seq_len(nrow(yrep)), function(i) {
      data %>%
        mutate(n_sim = yrep[i, ]) %>%
        filter(freq %in% c(1, 10, 40)) %>%
        group_by(language, freq) %>%
        summarise(
          prop_sim = sum(n_sim) / sum(n_words),
          .groups = "drop"
        ) %>%
        mutate(draw = i, model = model_name)
    })
  }
)

observed_check <- data %>%
  filter(freq %in% c(1, 10, 40)) %>%
  group_by(language, freq) %>%
  summarise(
    prop_obs = sum(n_produced) / sum(n_words),
    .groups = "drop"
  )

p_prior <- ggplot(prior_check, aes(x = factor(freq), y = prop_sim)) +
  geom_boxplot() +
  geom_point(
    data = observed_check,
    aes(y = prop_obs),
    colour = "red",
    size = 2
  ) +
  facet_grid(model ~ language) +
  coord_cartesian(ylim = c(0, 1)) +
  labs(
    x = "Frequency of word in child-directed speech",
    y = "Proportion of words produced"
  ) +
  theme_bw()

print(p_prior)

#### ---- Bayesian model fitting ---- ####

# Fit or load posterior models
fit_fig2_linear <- fit_fig2_model(
  fig2_formula_linear, "fig2_linear"
)

fit_fig2_log <- fit_fig2_model(
  fig2_formula_log, "fig2_log"
)

# Inspect model summaries
print(summary(fit_fig2_linear))
print(summary(fit_fig2_log))




#### ---- Bayesian model diagnostics ---- ####

# Overall diagnostics
fig2_diagnostics <- bind_rows(
  check_diagnostics(fit_fig2_linear, "Linear", max_treedepth = 12),
  check_diagnostics(fit_fig2_log, "Logarithmic", max_treedepth = 12)
)

print(fig2_diagnostics, width = Inf)

saveRDS(
  fig2_diagnostics,
  file.path(report_dir, "fig2_diagnostics.rds")
)

# Chain-level diagnostics
fig2_chain_diagnostics <- bind_rows(
  check_chains(fit_fig2_linear, "Linear", max_treedepth = 12),
  check_chains(fit_fig2_log, "Logarithmic", max_treedepth = 12)
)

print(fig2_chain_diagnostics, n = Inf)

#### ---- Model comparison ---- ####

cv_dir <- "objects/fig2/model_fits"

#### ---- PSIS-LOO with moment matching ---- ####

loo_linear_mm <- load_or_compute(
  file.path(cv_dir, "fig2_loo_linear_mm.rds"),
  brms::loo(fit_fig2_linear, moment_match = TRUE)
)

loo_log_mm <- load_or_compute(
  file.path(cv_dir, "fig2_loo_log_mm.rds"),
  brms::loo(fit_fig2_log, moment_match = TRUE)
)

# Inspect corrected diagnostics
print(loo::pareto_k_table(loo_linear_mm))
print(loo::pareto_k_table(loo_log_mm))

# Generate or load identical folds for both models
fold_ids <- load_or_compute(
  file.path(cv_dir, "fig2_kfold5_folds.rds"),
  {
    set.seed(1234)
    loo::kfold_split_random(K = 5, N = nrow(data))
  }
)

# Validate fold assignments
stopifnot(
  length(fold_ids) == nrow(data),
  identical(sort(unique(as.integer(fold_ids))), 1:5)
)

# Inspect fold sizes
print(table(fold_ids))

# Configure parallel processing across folds
old_plan <- future::plan()
future::plan(future::multisession, workers = 4)

tryCatch({
  
  # Linear model
  kfold_linear <- load_or_compute(
    file.path(cv_dir, "fig2_kfold_linear.rds"),
    brms::kfold(
      fit_fig2_linear,
      folds = fold_ids,
      chains = 4,
      cores = 1,
      iter = 4000,
      warmup = 2000,
      seed = 1234,
      control = list(max_treedepth = 12)
    )
  )
  
  # Logarithmic model
  kfold_log <- load_or_compute(
    file.path(cv_dir, "fig2_kfold_log.rds"),
    brms::kfold(
      fit_fig2_log,
      folds = fold_ids,
      chains = 4,
      cores = 1,
      iter = 4000,
      warmup = 2000,
      seed = 1234,
      control = list(max_treedepth = 12)
    )
  )
  
}, finally = {
  future::plan(old_plan)
})


# Compare cross-validated predictive performance
fig2_kfold_comparison <- loo::loo_compare(
  list(
    Linear = kfold_linear,
    Logarithmic = kfold_log
  )
)

print(fig2_kfold_comparison)
print(fig2_kfold_comparison, simplify = FALSE)

saveRDS(
  fig2_kfold_comparison,
  file.path(report_dir, "fig2_kfold_comparison.rds")
)

#### ---- Inspect K-fold differences by frequency ---- ####

stopifnot(
  nrow(kfold_linear$pointwise) == nrow(data),
  nrow(kfold_log$pointwise) == nrow(data)
)

cv_contributions <- data %>%
  mutate(
    elpd_advantage =
      kfold_log$pointwise[, "elpd_kfold"] -
      kfold_linear$pointwise[, "elpd_kfold"],
    freq_group = if_else(
      freq == 1, "Frequency 1", "Frequency 2–50"
    )
  )

# Check that contributions reproduce the overall difference
print(sum(cv_contributions$elpd_advantage))

# Contributions from frequency 1 versus other frequencies
cv_by_frequency <- cv_contributions %>%
  group_by(freq_group) %>%
  summarise(
    n_observations = n(),
    total_elpd_advantage = sum(elpd_advantage),
    .groups = "drop"
  )

print(cv_by_frequency)

# Contributions by language
cv_by_language <- cv_contributions %>%
  group_by(language) %>%
  summarise(
    total_elpd_advantage = sum(elpd_advantage),
    .groups = "drop"
  )

print(cv_by_language)

# Save one compact robustness object
fig2_cv_sensitivity <- list(
  by_frequency = cv_by_frequency,
  by_language = cv_by_language
)

saveRDS(
  fig2_cv_sensitivity,
  file.path(report_dir, "fig2_cv_sensitivity.rds")
)


#### ---- Posterior predictive checks: logarithmic model ---- ####

set.seed(1234)
post_yrep <- posterior_predict(fit_fig2_log, ndraws = 1000)

post_check <- map_dfr(seq_len(nrow(post_yrep)), function(i) {
  data %>%
    mutate(n_sim = post_yrep[i, ]) %>%
    group_by(language, freq) %>%
    summarise(
      prop_sim = sum(n_sim) / sum(n_words),
      .groups = "drop"
    ) %>%
    mutate(draw = i)
})

post_summary <- post_check %>%
  group_by(language, freq) %>%
  summarise(
    median = median(prop_sim),
    lower = quantile(prop_sim, 0.025),
    upper = quantile(prop_sim, 0.975),
    .groups = "drop"
  )

observed_summary <- data %>%
  group_by(language, freq) %>%
  summarise(
    prop_obs = sum(n_produced) / sum(n_words),
    .groups = "drop"
  )

p_post_check <- ggplot(post_summary, aes(x = freq, y = median)) +
  geom_ribbon(aes(ymin = lower, ymax = upper), alpha = 0.2) +
  geom_line(linewidth = 0.8) +
  geom_point(
    data = observed_summary,
    aes(x = freq, y = prop_obs),
    inherit.aes = FALSE,
    colour = "red",
    size = 1
  ) +
  facet_wrap(~ language) +
  coord_cartesian(ylim = c(0, 1)) +
  labs(
    x = "Frequency of word in child-directed speech",
    y = "Proportion of words produced"
  ) +
  theme_bw()

print(p_post_check)

saveRDS(
  p_post_check,
  file.path(report_dir, "fig2_posterior_predictive.rds")
)


#### ---- Bayesian inference: logarithmic model ---- ####

# Same inferential targets as before, now using the logarithmic fit.
# Give equal weight to each observed child within each language.
pred_grid <- data %>%
  distinct(language, child_id) %>%
  crossing(freq = c(1, 10, 30, 40)) %>%
  mutate(
    log_freq_c = log(freq) - mean(data$log_freq),
    n_words = 1L
  )

post_prob <- posterior_epred(
  fit_fig2_log,
  newdata = pred_grid,
  re_formula = NULL
)

grid_keys <- pred_grid %>% distinct(language, freq)

mean_prob <- sapply(seq_len(nrow(grid_keys)), function(i) {
  idx <- which(
    pred_grid$language == grid_keys$language[i] &
      pred_grid$freq == grid_keys$freq[i]
  )
  rowMeans(post_prob[, idx, drop = FALSE])
})

fig2_results <- map_dfr(levels(data$language), function(lang) {
  get_p <- function(f) {
    mean_prob[, which(
      grid_keys$language == lang & grid_keys$freq == f
    )]
  }
  
  p1 <- get_p(1)
  p10 <- get_p(10)
  p30 <- get_p(30)
  p40 <- get_p(40)
  
  early <- (p10 - p1) / 9
  late <- (p40 - p30) / 10
  
  
  difference_draws <- early - late
  
  tibble(
    language = lang,
    
    early_increase = median(early),
    early_lower = unname(quantile(early, 0.025)),
    early_upper = unname(quantile(early, 0.975)),
    
    late_increase = median(late),
    late_lower = unname(quantile(late, 0.025)),
    late_upper = unname(quantile(late, 0.975)),
    
    difference = median(difference_draws),
    difference_lower = unname(quantile(difference_draws, 0.025)),
    difference_upper = unname(quantile(difference_draws, 0.975)),
    
    prob_diminishing = mean(difference_draws > 0),
    
    p40_median = median(p40),
    p40_lower = unname(quantile(p40, 0.025)),
    p40_upper = unname(quantile(p40, 0.975))
  )
  
})

print(fig2_results, width = Inf)

saveRDS(
  fig2_results,
  file.path(report_dir, "fig2_inference_results.rds")
)

# Observed proportions, giving equal weight to each child
observed_child_mean <- data %>%
  mutate(prop_child = n_produced / n_words) %>% 
  group_by(language, freq) %>%
  summarise(
    prop_obs = mean(prop_child),
    n_children = n_distinct(child_id),
    .groups = "drop"
  )


#### ---- Posterior probability curves ---- ####

plot_grid <- data %>%
  distinct(language, child_id) %>%
  crossing(freq = 1:50) %>%
  mutate(
    log_freq_c = log(freq) - mean(data$log_freq),
    freq_10_c = (freq - mean(data$freq)) / 10,
    n_words = 1L
  )

plot_keys <- plot_grid %>% distinct(language, freq)

# Average predicted probabilities across children for each posterior draw
summarise_probability_curves <- function(fit, ndraws = 2000) {
  set.seed(1234)
  draws <- posterior_epred(
    fit,
    newdata = plot_grid,
    re_formula = NULL,
    ndraws = ndraws
  )
  
  means <- sapply(seq_len(nrow(plot_keys)), function(i) {
    idx <- which(
      plot_grid$language == plot_keys$language[i] &
        plot_grid$freq == plot_keys$freq[i]
    )
    rowMeans(draws[, idx, drop = FALSE])
  })
  
  plot_keys %>%
    mutate(
      median = apply(means, 2, median),
      lower = apply(means, 2, quantile, probs = 0.025),
      upper = apply(means, 2, quantile, probs = 0.975)
    )
}

posterior_curves_log <- summarise_probability_curves(fit_fig2_log)
posterior_curves_linear <- summarise_probability_curves(fit_fig2_linear)

# Main figure: logarithmic model with 95% credible intervals
p_fig2_log <- ggplot(posterior_curves_log, aes(x = freq, y = median)) +
  geom_ribbon(aes(ymin = lower, ymax = upper), alpha = 0.2) +
  geom_line(linewidth = 0.9) +
  geom_point(
    data = observed_child_mean,
    aes(x = freq, y = prop_obs),
    inherit.aes = FALSE,
    colour = "red",
    size = 1,
    alpha = 0.7
  ) +
  facet_wrap(~ language) +
  scale_x_continuous(
    breaks = c(1, 10, 20, 30, 40, 50)
  ) +
  coord_cartesian(ylim = c(0, 1)) +
  labs(
    x = "Frequency of word in child-directed speech",
    y = "Probability of word production"
  ) +
  theme_bw()

print(p_fig2_log)

saveRDS(
  p_fig2_log,
  file.path(report_dir, "fig2_inference_plot.rds")
)

# Visual comparison of linear and logarithmic models
comparison_curves <- bind_rows(
  posterior_curves_linear %>% mutate(model = "Linear"),
  posterior_curves_log %>% mutate(model = "Logarithmic")
)

p_fig2_comparison <- ggplot(
  comparison_curves,
  aes(x = freq, y = median, colour = model)
) +
  geom_line(linewidth = 0.9) +
  geom_point(
    data = observed_child_mean,
    aes(x = freq, y = prop_obs),
    inherit.aes = FALSE,
    colour = "grey40",
    size = 0.8,
    alpha = 0.6
  ) +
  facet_wrap(~ language) +
  scale_x_continuous(
    breaks = c(1, 10, 20, 30, 40, 50)
  ) +
  coord_cartesian(ylim = c(0, 1)) +
  labs(
    x = "Frequency of word in child-directed speech",
    y = "Probability of word production",
    colour = "Model"
  ) +
  theme_bw()

print(p_fig2_comparison)
