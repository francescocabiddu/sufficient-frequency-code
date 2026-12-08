# semantic_analysis.R
#
# H1: CLASSIC's repetitions account for variation in children's repetitions,
#     with a positive association expected.
# H2a: Semantic properties account for variation in children's repetitions.
# H2b: Semantic properties account for additional variation in children's
#      repetitions beyond that accounted for by CLASSIC.
# H2c: CLASSIC's repetitions account for additional variation in children's
#      repetitions beyond that accounted for by semantic properties.
# H3a: Children's repetitions decrease as concreteness increases,
#      controlling for CLASSIC's repetitions and the other semantic properties.
# H3b: Children's repetitions vary with arousal,
#      controlling for CLASSIC's repetitions and the other semantic properties.
# H3c: Children's repetitions vary with valence,
#      controlling for CLASSIC's repetitions and the other semantic properties.

library(tidyverse)
library(readxl)
library(brms)
library(cmdstanr)
library(flextable)


#### ---- 1. Import and validate data ---- ####

data <- read_excel("Semantic analysis data.xlsx")

key_cols <- c("language", "child", "word")
count_vars <- c("child_repetitions", "model_repetitions")
semantic_vars <- c("concreteness", "arousal", "valence")
required_cols <- c(key_cols, count_vars, semantic_vars)
expected_languages <- c("English", "German", "Mandarin", "Spanish")

# Check the structure, completeness and validity of the input.
stopifnot(
  nrow(data) == 12741L,
  ncol(data) == length(required_cols),
  setequal(names(data), required_cols),
  setequal(unique(data$language), expected_languages),
  !anyNA(data),
  all(map_lgl(data[key_cols], ~ is.character(.x) && all(nzchar(trimws(.x))))),
  all(map_lgl(data[c(count_vars, semantic_vars)], ~ is.numeric(.x) && all(is.finite(.x)))),
  all(map_lgl(data[count_vars], ~ all(.x >= 1 & .x == floor(.x)))),
  anyDuplicated(data[key_cols]) == 0L
)

# Confirm the sample composition.
sample_summary <- data %>%
  group_by(language) %>%
  summarise(
    n_observations = n(),
    n_children = n_distinct(child),
    n_words = n_distinct(word),
    .groups = "drop"
  ) %>%
  arrange(match(language, expected_languages))

print(sample_summary)

stopifnot(
  all(sample_summary$n_children == c(21L, 8L, 11L, 7L)),
  sum(sample_summary$n_words) == 4118L
)


# Semantic ratings must be constant within each language-specific word form.
semantic_consistency <- data %>%
  group_by(language, word) %>%
  summarise(across(all_of(semantic_vars), ~ diff(range(.x))), .groups = "drop")

stopifnot(all(as.matrix(semantic_consistency[semantic_vars]) <= 1e-8))


#### ---- 2. Exploratory data analysis ---- ####

## ---- 2A. Repetition distributions and CLASSIC functional form ---- ##

# Positive counts, lower-bound mass, overdispersion and upper tails.
repetition_long <- data %>%
  pivot_longer(all_of(count_vars), names_to = "source", values_to = "repetitions")

repetition_summary <- bind_rows(
  repetition_long %>% mutate(sample = "Pooled"),
  repetition_long %>% mutate(sample = language)
) %>%
  group_by(sample, source) %>%
  summarise(
    mean = mean(repetitions),
    median = median(repetitions),
    pct_one = 100 * mean(repetitions == 1),
    variance_mean_ratio = var(repetitions) / mean(repetitions),
    shifted_variance_mean_ratio = if (first(source) == "child_repetitions") {
      var(repetitions) / mean(repetitions - 1)
    } else {
      NA_real_
    },
    q95 = quantile(repetitions, 0.95),
    q99 = quantile(repetitions, 0.99),
    max = max(repetitions),
    .groups = "drop"
  ) %>%
  arrange(match(sample, c("Pooled", expected_languages)), source)

#> Child repetitions show substantial marginal overdispersion. Probably better to consider 
#> a Negative Binomial distribution.
#> The model will need to account for both very small and large child repetitions. 
#> Marginal dispersion differs across languages, so will need to assess
#> whether a single shape parameter is appropriate.
print(repetition_summary, n = Inf, width = Inf)

# Compare raw and log CLASSIC on the proposed link scale.
# Note. Binning and filtering are for descriptive purposes only. All observations are retained for modelling.
classic_binned_data <- data %>%
  mutate(classic_bin = cut(
    model_repetitions,
    breaks = c(0, 1, 2, 3, 4, 5, 10, 20, 40, 80, Inf),
    labels = c("1", "2", "3", "4", "5", "6-10", "11-20", "21-40", "41-80", "81+"),
    include.lowest = TRUE
  ))

classic_binned_summary <- bind_rows(
  classic_binned_data %>% mutate(sample = "Pooled"),
  classic_binned_data %>% mutate(sample = language)
) %>%
  group_by(sample, classic_bin) %>%
  summarise(
    n_observations = n(),
    classic_raw = mean(model_repetitions),
    classic_log = mean(log(model_repetitions)),
    log_mean_shifted_child = log(mean(child_repetitions - 1)),
    .groups = "drop"
  )

classic_link_data <- classic_binned_summary %>%
  filter(n_observations >= 30, is.finite(log_mean_shifted_child)) %>%
  pivot_longer(c(classic_raw, classic_log), names_to = "scale", values_to = "predictor") %>%
  mutate(sample = factor(sample, levels = c("Pooled", expected_languages)))

p_classic_link <- ggplot(classic_link_data, aes(predictor, log_mean_shifted_child)) +
  geom_line(colour = "steelblue") +
  geom_point(aes(size = n_observations), colour = "steelblue") +
  facet_grid(sample ~ scale, scales = "free_x") +
  labs(x = "Mean CLASSIC predictor", y = "Log mean shifted child repetitions",
       size = "Observations", subtitle = "Bins with at least 30 observations") +
  theme_bw()

#> Broadly positive relationship between CLASSIC and child repetitions.
#> Log CLASSIC produces a more approximately linear relationship on
#> the proposed link scale. This supports its use as the initial predictor.
print(p_classic_link)

## ---- 2B. Semantic distributions and predictor correlations ---- ##

# Equal weight per word form for semantic summaries and later scaling.
semantic_word_data <- data %>%
  group_by(language, word) %>%
  summarise(
    across(all_of(semantic_vars), first),
    classic_log = mean(log(model_repetitions)),
    .groups = "drop"
  )

semantic_word_summary <- semantic_word_data %>%
  pivot_longer(all_of(semantic_vars), names_to = "measure", values_to = "score") %>%
  group_by(language, measure) %>%
  summarise(
    min = min(score), median = median(score), max = max(score),
    mean = mean(score), sd = sd(score), .groups = "drop"
  )

#> Checking whether standardisation is possible
stopifnot(all(is.finite(semantic_word_summary$sd) & semantic_word_summary$sd > 0))

#> Semantic variables are broadly similar across languages and show some variability within each language.
#> Will standardise semantic variables within language to express associations in comparable SD units. 
#> Also, standardisation will use mean and SDs from list of unique words to
#> avoid weighting words by the number of children producing them
print(semantic_word_summary, n = Inf, width = Inf)


#> Check associations between predictors, both to assess potential multicollinearity and
#>  to understand whether CLASSIC may indirectly capture some information about semantic properties.
semantic_observation_data <- data %>%
  mutate(classic_raw = model_repetitions, classic_log = log(model_repetitions))

classic_vars <- c("classic_raw", "classic_log")
all_predictor_vars <- c(classic_vars, semantic_vars)

#> All pairwise correlations are weak.
#> Something interesting: CLASSIC repetitions is consistently negatively 
#> correlated with concreteness. CLASSIC may indirectly capture some information 
#> related to concreteness through non-semantic properties, potentially word frequency?
#> 
#> Going from child–word level to the word level does not change the correlation scores substantially.
#> So the pattern is not simply a consequence of some words being represented by more children.
for (lang in expected_languages) {
  cat("\n", lang, "- child-word correlations\n")
  observation_predictors <- semantic_observation_data %>%
    filter(language == lang) %>%
    select(classic_log, all_of(semantic_vars))
  print(round(cor(observation_predictors), 2))
  
  cat(lang, "- word-level correlations\n")
  word_predictors <- semantic_word_data %>%
    filter(language == lang) %>%
    select(classic_log, all_of(semantic_vars))
  print(round(cor(word_predictors), 2))
}


## ---- 2C. Support for varying slopes ---- ##

#> Check if there's enough variability within each child to justify child-level 
#> slopes for CLASSIC predictor, concreteness, arousal, and valence.

classic_reference_sd <- semantic_observation_data %>%
  summarise(across(all_of(classic_vars), sd)) %>%
  pivot_longer(everything(), names_to = "predictor", values_to = "reference_sd") %>%
  crossing(language = expected_languages)

predictor_reference_sd <- bind_rows(
  classic_reference_sd,
  semantic_word_summary %>% transmute(language, predictor = measure, reference_sd = sd)
)

#> The more a predictor varies within a child, the more potential information we have 
#> for estimating its child-specific association with repetitions.
child_variation_summary <- semantic_observation_data %>%
  pivot_longer(all_of(all_predictor_vars), names_to = "predictor", values_to = "value") %>%
  group_by(language, child, predictor) %>%
  summarise(within_sd = sd(value), .groups = "drop") %>%
  left_join(predictor_reference_sd, by = c("language", "predictor"), relationship = "many-to-one") %>%
  mutate(relative_sd = within_sd / reference_sd) %>%
  group_by(predictor) %>%
  summarise(
    n_children = n(),
    n_constant = sum(within_sd == 0),
    min_relative_sd = min(relative_sd),
    median_relative_sd = median(relative_sd),
    .groups = "drop"
  )

#> Every predictor varies within every child. So we can attempt child-level slopes.
print(child_variation_summary, n = Inf, width = Inf)


#> Check whether there is sufficient within-word variability in CLASSIC repetitions 
#> to justify a word-level slope for CLASSIC.
pooled_log_sd <- sd(log(data$model_repetitions))

word_classic_variation <- data %>%
  group_by(language, word) %>%
  summarise(
    n_children = n(),
    classic_varies = n_distinct(model_repetitions) > 1,
    relative_sd_log = sd(log(model_repetitions)) / pooled_log_sd,
    .groups = "drop"
  )

word_variation_summary <- word_classic_variation %>%
  summarise(
    n_words = n(),
    n_singletons = sum(n_children == 1),
    n_repeated_constant = sum(n_children > 1 & !classic_varies),
    n_varying = sum(classic_varies),
    n_observations_varying = sum(n_children[classic_varies])
  )

#> Although only 49.7% (2047/4118) of the word forms show within-word CLASSIC repetition variability, 
#> these words account for 82.2% (10469/12741) of the modelling dataset.
print(word_variation_summary, width = Inf)

#> Now check whether within-word variability in CLASSIC repetitions is present in words 
#> represented by several children, rather than predominantly in words represented by only two children. 
#> And also check if it's substantial in magnitude, rather than simply greater than zero.
word_variation_by_replication <- map_dfr(c(2L, 5L), function(threshold) {
  word_classic_variation %>%
    filter(n_children >= threshold) %>%
    summarise(
      min_children = threshold,
      n_words = n(),
      n_varying = sum(classic_varies),
      n_observations_varying = sum(n_children[classic_varies]),
      median_relative_sd_log = median(relative_sd_log)
    )
})

#> Almost all well-replicated words show within-word CLASSIC variability.
#> Well-replicated words account for a substantial portion of the dataset
#> Within-word CLASSIC variability is substantial
print(word_variation_by_replication, width = Inf)


#### ---- 3. Prepare modelling variables ---- ####

## ---- 3A. Identifiers and outcome ---- ##

modelling_data <- semantic_observation_data %>%
  mutate(
    language = factor(language, levels = expected_languages),
    child_id = interaction(language, child, drop = TRUE),
    word_id = interaction(language, word, drop = TRUE),
    child_repetitions_minus1 = as.integer(child_repetitions - 1)
  )

## ---- 3B. Standardise semantic predictors ---- ##

# Use language-specific means and SDs across unique word forms.
semantic_scaling <- semantic_word_summary %>%
  select(language, measure, mean, sd)

print(semantic_scaling, n = Inf)

semantic_scaled <- semantic_word_data %>%
  pivot_longer(
    all_of(semantic_vars),
    names_to = "measure",
    values_to = "score"
  ) %>%
  left_join(
    semantic_scaling,
    by = c("language", "measure"),
    relationship = "many-to-one"
  ) %>%
  mutate(score_c = (score - mean) / sd) %>%
  select(language, word, measure, score_c) %>%
  pivot_wider(
    names_from = measure,
    values_from = score_c,
    names_glue = "{measure}_c"
  )

# Assign standardised semantic ratings to every child-word observation.
modelling_data <- modelling_data %>%
  left_join(
    semantic_scaled,
    by = c("language", "word"),
    relationship = "many-to-one"
  ) %>%
  mutate(language = factor(language, levels = expected_languages))

## ---- 3C. Standardise CLASSIC predictors ---- ##

# Use pooled observation-weighted means and SDs.
classic_scaling <- list(
  raw_mean = mean(modelling_data$classic_raw),
  raw_sd = sd(modelling_data$classic_raw),
  log_mean = mean(modelling_data$classic_log),
  log_sd = sd(modelling_data$classic_log)
)

print(classic_scaling)

modelling_data <- modelling_data %>%
  mutate(
    classic_raw_c = (classic_raw - classic_scaling$raw_mean) /
      classic_scaling$raw_sd,
    classic_log_c = (classic_log - classic_scaling$log_mean) /
      classic_scaling$log_sd
  )

summary(modelling_data[c("classic_raw_c", "classic_log_c")])

## ---- 3D. Validate modelling variables ---- ##

semantic_c_vars <- paste0(semantic_vars, "_c")
classic_c_vars <- c("classic_raw_c", "classic_log_c")
predictor_c_vars <- c(classic_c_vars, semantic_c_vars)

# Check sample size, identifiers, outcome and predictor validity.
stopifnot(
  nrow(modelling_data) == nrow(data),
  !anyNA(modelling_data),
  is.factor(modelling_data$language),
  nlevels(modelling_data$child_id) == 47L,
  nlevels(modelling_data$word_id) == 4118L,
  is.integer(modelling_data$child_repetitions_minus1),
  min(modelling_data$child_repetitions_minus1) == 0,
  sum(modelling_data$child_repetitions_minus1 == 0) == 2506L,
  all(is.finite(as.matrix(modelling_data[predictor_c_vars])))
)

semantic_scale_check <- modelling_data %>%
  select(language, word, all_of(semantic_c_vars)) %>%
  distinct()

stopifnot(nrow(semantic_scale_check) == 4118L)

semantic_scale_check <- semantic_scale_check %>%
  group_by(language) %>%
  summarise(
    across(all_of(semantic_c_vars), list(mean = mean, sd = sd)),
    .groups = "drop"
  )

print(semantic_scale_check, width = Inf)

stopifnot(
  all(abs(as.matrix(select(semantic_scale_check, ends_with("_mean")))) < 1e-8),
  all(abs(as.matrix(select(semantic_scale_check, ends_with("_sd"))) - 1) < 1e-8)
)

classic_scale_check <- modelling_data %>%
  summarise(
    across(all_of(classic_c_vars), list(mean = mean, sd = sd))
  )

print(classic_scale_check, width = Inf)

stopifnot(
  all(abs(as.matrix(select(classic_scale_check, ends_with("_mean")))) < 1e-8),
  all(abs(as.matrix(select(classic_scale_check, ends_with("_sd"))) - 1) < 1e-8)
)

## ---- 3E. Check population-level design matrices ---- ##

design_summary <- map_dfr(classic_c_vars, function(predictor) {
  
  X <- model.matrix(
    reformulate(c("language", predictor, semantic_c_vars)),
    data = modelling_data
  )
  
  # Standardise non-intercept columns for the collinearity diagnostic only.
  X_scaled <- cbind(1, scale(X[, -1, drop = FALSE]))
  
  tibble(
    classic_predictor = predictor,
    n_columns = ncol(X),
    rank = qr(X)$rank,
    full_rank = qr(X)$rank == ncol(X),
    condition_number = kappa(X_scaled, exact = TRUE)
  )
})

#> Both population-level design matrices are full rank and show very
#> low collinearity, supporting the simultaneous inclusion of language,
#> CLASSIC and all three semantic predictors.
print(design_summary, width = Inf)

stopifnot(all(design_summary$full_rank))

#### ---- 4. Develop model specification ---- ####

## ---- 4A. Likelihood ---- ##

# Initial likelihood: shifted Negative Binomial with a log link
# and a common shape parameter across languages.
semantic_family <- negbinomial(link = "log")

## ---- 4B. Candidate CLASSIC specifications ---- ##

# Prepare separate datasets with a common CLASSIC predictor name.
modelling_data_log <- modelling_data %>%
  mutate(classic_c = classic_log_c)

modelling_data_raw <- modelling_data %>%
  mutate(classic_c = classic_raw_c)

## ---- 4C. Candidate full model ---- ##

formula_m3 <- bf(
  child_repetitions_minus1 ~
    language +
    classic_c +
    concreteness_c +
    arousal_c +
    valence_c +
    (1 + classic_c + concreteness_c + arousal_c + valence_c || child_id) +
    (1 + classic_c || word_id)
)

#### ---- 5. Develop priors ---- ####

## ---- 5A. Examine available priors ---- ##

get_prior(
  formula = formula_m3,
  data = modelling_data_log,
  family = semantic_family
)

## ---- 5B. Initial priors for log CLASSIC model ---- ##

priors_m3_log <- c(
  # Population-level intercept
  prior(normal(1.6, 1), class = Intercept),
  
  # Population-level regression coefficients
  prior(normal(0, 0.5), class = b),
  
  # Group-level slope SDs
  prior(normal(0, 0.15), class = sd),
  
  # Group-level intercept SDs
  prior(normal(0, 0.5), class = sd,
        group = child_id, coef = Intercept),
  
  prior(normal(0, 0.5), class = sd,
        group = word_id, coef = Intercept),
  
  # Negative Binomial shape parameter
  prior(lognormal(0, 1), class = shape)
)

## ---- 5C. Validate prior specification ---- ##

validated_priors_m3_log <- validate_prior(
  prior = priors_m3_log,
  formula = formula_m3,
  data = modelling_data_log,
  family = semantic_family,
  sample_prior = "only"
)

print(validated_priors_m3_log)

## ---- 5D. Initial priors for raw CLASSIC model ---- ##

# Stronger regularisation of CLASSIC-specific coefficients due to
# the extreme upper tail of standardised raw CLASSIC repetitions.

priors_m3_raw <- c(
  priors_m3_log,
  
  prior(normal(0, 0.15), class = b,
        coef = classic_c),
  
  prior(normal(0, 0.04), class = sd,
        group = child_id, coef = classic_c),
  
  prior(normal(0, 0.04), class = sd,
        group = word_id, coef = classic_c)
)

validated_priors_m3_raw <- validate_prior(
  prior = priors_m3_raw,
  formula = formula_m3,
  data = modelling_data_raw,
  family = semantic_family,
  sample_prior = "only"
)

print(validated_priors_m3_raw)


#### ---- 6. Prior predictive checks ---- ####

## ---- 6A. Log CLASSIC prior predictive model ---- ##

prior_fit_m3_log <- brm(
  formula = formula_m3,
  data = modelling_data_log,
  family = semantic_family,
  prior = priors_m3_log,
  sample_prior = "only",
  backend = "cmdstanr",
  chains = 4,
  cores = 4,
  seed = 123
)

## ---- 6B. Generate prior predictive repetitions ---- ##

set.seed(123)

prior_yrep_log <- posterior_predict(
  prior_fit_m3_log,
  ndraws = 400
) + 1

dim(prior_yrep_log)

stopifnot(all(is.finite(prior_yrep_log)))

## ---- 6C. Visual prior predictive check ---- ##

p_prior_log <- bayesplot::ppc_ecdf_overlay(
  y = modelling_data$child_repetitions,
  yrep = prior_yrep_log[1:50, ],
  pad = FALSE
) +
  scale_x_log10() +
  labs(
    x = "Child repetitions",
    title = "Prior predictive check: log CLASSIC"
  ) +
  theme_bw()

print(p_prior_log)

## ---- 6D. Numerical prior predictive check ---- ##

# Summarise repetitions on the original count scale.
repetition_stats <- function(y) {
  c(
    mean = mean(y),
    median = median(y),
    pct_one = 100 * mean(y == 1),
    q95 = unname(quantile(y, 0.95)),
    q99 = unname(quantile(y, 0.99)),
    max = max(y)
  )
}

prior_stats_log <- t(apply(
  prior_yrep_log, 1, repetition_stats
))

prior_summary_log <- cbind(
  observed = repetition_stats(modelling_data$child_repetitions),
  t(apply(
    prior_stats_log, 2, quantile,
    probs = c(0.025, 0.5, 0.975)
  ))
)

print(round(prior_summary_log, 2))

## ---- 6E. Raw CLASSIC prior predictive model ---- ##

prior_fit_m3_raw <- brm(
  formula = formula_m3,
  data = modelling_data_raw,
  family = semantic_family,
  prior = priors_m3_raw,
  sample_prior = "only",
  backend = "cmdstanr",
  chains = 4,
  cores = 4,
  seed = 123
)

## ---- 6F. Generate raw CLASSIC prior predictive repetitions ---- ##

set.seed(123)

prior_yrep_raw <- posterior_predict(
  prior_fit_m3_raw,
  ndraws = 400
) + 1

dim(prior_yrep_raw)

stopifnot(
  all(is.finite(prior_yrep_raw)),
  all(prior_yrep_raw >= 1)
)

## ---- 6G. Visual prior predictive check: raw CLASSIC ---- ##

p_prior_raw <- bayesplot::ppc_ecdf_overlay(
  y = modelling_data$child_repetitions,
  yrep = prior_yrep_raw[1:50, ],
  pad = FALSE
) +
  scale_x_log10() +
  labs(
    x = "Child repetitions",
    title = "Prior predictive check: raw CLASSIC"
  ) +
  theme_bw()

print(p_prior_raw)

## ---- 6H. Numerical prior predictive check: raw CLASSIC ---- ##

prior_stats_raw <- t(apply(
  prior_yrep_raw, 1, repetition_stats
))

prior_summary_raw <- cbind(
  observed = repetition_stats(modelling_data$child_repetitions),
  t(apply(
    prior_stats_raw, 2, quantile,
    probs = c(0.025, 0.5, 0.975)
  ))
)

print(round(prior_summary_raw, 2))

#### ---- 7. Fit and compare candidate full models ---- ####

## ---- 7A. Model fitting settings ---- ##

semantic_fit_dir <- "objects/semantic/model_fits"

dir.create(
  semantic_fit_dir,
  recursive = TRUE,
  showWarnings = FALSE
)

# Start with default Stan control parameters.
# Increase only if required by sampling diagnostics.
semantic_fit_settings <- list(
  backend = "cmdstanr",
  chains = 4,
  cores = 4,
  iter = 4000,
  warmup = 2000,
  control = list(
    adapt_delta = 0.8,
    max_treedepth = 10
  ),
  seed = 123
)

# Include sampling settings in the cache filename.
fit_suffix <- with(
  semantic_fit_settings,
  paste0(
    backend,
    "_chains", chains,
    "_iter", iter,
    "_warmup", warmup,
    "_seed", seed,
    "_ad", control$adapt_delta,
    "_td", control$max_treedepth
  )
)


## ---- 7B. Fit full model: log CLASSIC ---- ##

fit_m3_log <- do.call(
  brms::brm,
  c(
    list(
      formula = formula_m3,
      data = modelling_data_log,
      family = semantic_family,
      prior = priors_m3_log,
      sample_prior = "no",
      file = file.path(
        semantic_fit_dir,
        paste0("m3_log_", fit_suffix)
      ),
      file_refit = "on_change"
    ),
    semantic_fit_settings
  )
)

summary(fit_m3_log)


## ---- 7C. MCMC diagnostics ---- ##

source("R/brms_diagnostics.R")

diagnostics_m3_log <- check_diagnostics(
  fit = fit_m3_log,
  model_name = "M3_log",
  max_treedepth = semantic_fit_settings$control$max_treedepth
)

print(diagnostics_m3_log, width = Inf)


## ---- 7D. Initial posterior predictive checks ---- ##

set.seed(123)

posterior_yrep_log <- posterior_predict(
  fit_m3_log,
  re_formula = NULL,
  ndraws = 400
) + 1

stopifnot(
  all(is.finite(posterior_yrep_log)),
  all(posterior_yrep_log >= 1)
)

# Visual posterior predictive check.
p_posterior_log <- bayesplot::ppc_ecdf_overlay(
  y = modelling_data$child_repetitions,
  yrep = posterior_yrep_log[1:50, ],
  pad = FALSE
) +
  scale_x_log10() +
  labs(
    x = "Child repetitions",
    title = "Posterior predictive check: log CLASSIC"
  ) +
  theme_bw()

print(p_posterior_log)

# Numerical posterior predictive check.
posterior_stats_log <- t(apply(
  posterior_yrep_log, 1, repetition_stats
))

posterior_summary_log <- cbind(
  observed = repetition_stats(
    modelling_data$child_repetitions
  ),
  t(apply(
    posterior_stats_log, 2, quantile,
    probs = c(0.025, 0.5, 0.975)
  ))
)

print(round(posterior_summary_log, 2))

## ---- 7E. Grouped posterior predictive checks ---- ##

grouped_ppc <- function(
    y, yrep, group, stats_fun = repetition_stats) {
  
  map_dfr(
    split(seq_along(y), group, drop = TRUE),
    function(idx) {
      
      # Observed statistics within the group.
      observed <- stats_fun(y[idx])
      
      # Corresponding statistics for each replicated dataset.
      replicated <- t(apply(
        yrep[, idx, drop = FALSE],
        1,
        stats_fun
      ))
      
      intervals <- t(apply(
        replicated,
        2,
        quantile,
        probs = c(0.025, 0.5, 0.975)
      ))
      
      tibble(
        group = as.character(group[idx[1]]),
        n = length(idx),
        statistic = names(observed),
        observed = as.numeric(observed),
        predicted = intervals[, 2],
        lower = intervals[, 1],
        upper = intervals[, 3]
      )
    }
  )
}

# Assess predictive adequacy within each language.
ppc_language_log <- grouped_ppc(
  y = modelling_data_log$child_repetitions,
  yrep = posterior_yrep_log,
  group = modelling_data_log$language
)

print(ppc_language_log, n = Inf, width = Inf)

# Assess predictive adequacy across CLASSIC repetition counts.
ppc_classic_log <- grouped_ppc(
  y = modelling_data_log$child_repetitions,
  yrep = posterior_yrep_log,
  group = classic_binned_data$classic_bin
)

print(ppc_classic_log, n = Inf, width = Inf)

#> Language-specific PPCs indicate generally adequate predictive fit,
#> supporting retention of a common shape parameter.

#> CLASSIC-specific PPCs show generally adequate fit, although the
#> model underestimates mean repetitions and upper-tail quantiles
#> at some low CLASSIC repetition bins.

#> Predictive uncertainty is substantial at the highest CLASSIC
#> repetition bins (where empirical support is generally limited).


# Now define semantic quintiles within language using unique word forms.
# Preserve tied semantic ratings in the same bin.
semantic_bins <- semantic_scaled %>%
  group_by(language) %>%
  mutate(
    across(
      all_of(semantic_c_vars),
      ~ ceiling(
        5 * (rank(.x, ties.method = "average") - 0.5) / n()
      ),
      .names = "{.col}_bin"
    )
  ) %>%
  ungroup() %>%
  select(language, word, ends_with("_bin"))

# Assign semantic bins to child-word observations.
semantic_ppc_data <- modelling_data_log %>%
  left_join(
    semantic_bins,
    by = c("language", "word"),
    relationship = "many-to-one"
  )

# Assess predictive adequacy across semantic quintiles.
ppc_semantic_log <- map_dfr(
  semantic_c_vars,
  function(predictor) {
    
    grouped_ppc(
      y = semantic_ppc_data$child_repetitions,
      yrep = posterior_yrep_log,
      group = semantic_ppc_data[[paste0(predictor, "_bin")]]
    ) %>%
      mutate(measure = predictor, .before = 1)
  }
)

print(ppc_semantic_log, n = Inf, width = Inf)

#> Semantic PPCs show good predictive fit across all three measures.
#> There is a slight tendency to overestimate the proportion of
#> repetitions equal to one and underestimate upper-tail quantiles.
#> We retain the current additive linear semantic specification,
#> common shape parameter and hierarchical structure.

## ---- 7F. Fit full model: raw CLASSIC ---- ##

fit_m3_raw <- do.call(
  brms::brm,
  c(
    list(
      formula = formula_m3,
      data = modelling_data_raw,
      family = semantic_family,
      prior = priors_m3_raw,
      sample_prior = "no",
      file = file.path(
        semantic_fit_dir,
        paste0("m3_raw_", fit_suffix)
      ),
      file_refit = "on_change"
    ),
    semantic_fit_settings
  )
)

summary(fit_m3_raw)

## ---- 7G. MCMC diagnostics: raw CLASSIC ---- ##

diagnostics_m3_raw <- check_diagnostics(
  fit = fit_m3_raw,
  model_name = "M3_raw",
  max_treedepth = semantic_fit_settings$control$max_treedepth
)

print(diagnostics_m3_raw, width = Inf)

## ---- 7H. Initial posterior predictive checks: raw CLASSIC ---- ##

set.seed(123)

posterior_yrep_raw <- posterior_predict(
  fit_m3_raw,
  re_formula = NULL,
  ndraws = 400
) + 1

stopifnot(
  all(is.finite(posterior_yrep_raw)),
  all(posterior_yrep_raw >= 1)
)

# Visual posterior predictive check.
p_posterior_raw <- bayesplot::ppc_ecdf_overlay(
  y = modelling_data_raw$child_repetitions,
  yrep = posterior_yrep_raw[1:50, ],
  pad = FALSE
) +
  scale_x_log10() +
  labs(
    x = "Child repetitions",
    title = "Posterior predictive check: raw CLASSIC"
  ) +
  theme_bw()

print(p_posterior_raw)

# Numerical posterior predictive check.
posterior_stats_raw <- t(apply(
  posterior_yrep_raw, 1, repetition_stats
))

posterior_summary_raw <- cbind(
  observed = repetition_stats(
    modelling_data_raw$child_repetitions
  ),
  t(apply(
    posterior_stats_raw, 2, quantile,
    probs = c(0.025, 0.5, 0.975)
  ))
)

print(round(posterior_summary_raw, 2))

## ---- 7I. Grouped posterior predictive checks: raw CLASSIC ---- ##

# Assess predictive adequacy within each language.
ppc_language_raw <- grouped_ppc(
  y = modelling_data_raw$child_repetitions,
  yrep = posterior_yrep_raw,
  group = modelling_data_raw$language
)

print(ppc_language_raw, n = Inf, width = Inf)


# Assess predictive adequacy across CLASSIC repetition counts.
ppc_classic_raw <- grouped_ppc(
  y = modelling_data_raw$child_repetitions,
  yrep = posterior_yrep_raw,
  group = classic_binned_data$classic_bin
)

print(ppc_classic_raw, n = Inf, width = Inf)


# Assess predictive adequacy across semantic quintiles.
ppc_semantic_raw <- map_dfr(
  semantic_c_vars,
  function(predictor) {
    
    grouped_ppc(
      y = modelling_data_raw$child_repetitions,
      yrep = posterior_yrep_raw,
      group = semantic_ppc_data[[paste0(predictor, "_bin")]]
    ) %>%
      mutate(measure = predictor, .before = 1)
  }
)

#> Select log CLASSIC based on its better posterior predictive
#> fit, particularly at higher CLASSIC repetition counts.
#> Raw CLASSIC generates excessively large upper-tail predictions.
#> Retain the shifted Negative Binomial likelihood, common shape
#> parameter and current hierarchical structure.
print(ppc_semantic_raw, n = Inf, width = Inf)

#### ---- 8. Fit the four mandatory models ---- ####

## ---- 8A. Define reduced model formulas ---- ##

# M0: Baseline model.
formula_m0 <- bf(
  child_repetitions_minus1 ~
    language +
    (1 | child_id) +
    (1 | word_id)
)

# M1: CLASSIC only.
formula_m1 <- bf(
  child_repetitions_minus1 ~
    language +
    classic_c +
    (1 + classic_c || child_id) +
    (1 + classic_c || word_id)
)

# M2: Semantics only.
formula_m2 <- bf(
  child_repetitions_minus1 ~
    language +
    concreteness_c +
    arousal_c +
    valence_c +
    (1 + concreteness_c + arousal_c + valence_c || child_id) +
    (1 | word_id)
)

## ---- 8B. Specify comparable priors ---- ##

# M0 contains random intercepts but no varying slopes.
priors_m0 <- c(
  prior(normal(1.6, 1), class = Intercept),
  prior(normal(0, 0.5), class = b),
  prior(normal(0, 0.5), class = sd),
  prior(lognormal(0, 1), class = shape)
)

# Retain the calibrated priors for all included parameters.
priors_m1 <- priors_m3_log
priors_m2 <- priors_m3_log

## ---- 8C. Fit reduced models ---- ##

reduced_formulas <- list(
  M0 = formula_m0,
  M1 = formula_m1,
  M2 = formula_m2
)

reduced_priors <- list(
  M0 = priors_m0,
  M1 = priors_m1,
  M2 = priors_m2
)

reduced_fits <- imap(
  reduced_formulas,
  function(model_formula, model_name) {
    
    model_settings <- semantic_fit_settings
    model_suffix <- fit_suffix
    
    #> The initial M0 fits showed severe sampling difficulties.
    #> Use a narrower initialisation range, a smaller initial
    #> step size and a higher target acceptance probability.
    
    if (model_name == "M0") {
      model_settings$seed <- 456
      model_settings$init <- 0.1
      model_settings$step_size <- 0.01
      model_settings$control$adapt_delta <- 0.9
      
      model_suffix <- sub("_seed123_", "_seed456_", fit_suffix)
      model_suffix <- sub("_ad0.8_", "_ad0.9_", model_suffix, fixed = TRUE)
      model_suffix <- paste0(model_suffix, "_init0.1_stepsize0.01")
    }
    
    do.call(
      brms::brm,
      c(
        list(
          formula = model_formula,
          data = modelling_data_log,
          family = semantic_family,
          prior = reduced_priors[[model_name]],
          sample_prior = "no",
          file = file.path(
            semantic_fit_dir,
            paste0(tolower(model_name), "_", model_suffix)
          ),
          file_refit = "on_change"
        ),
        model_settings
      )
    )
  }
)

## ---- 8D. Collect the four fitted models ---- ##

semantic_fits <- c(
  reduced_fits,
  list(M3 = fit_m3_log)
)

# Inspect model summaries.
summary(semantic_fits$M0)
summary(semantic_fits$M1)
summary(semantic_fits$M2)

## ---- 8E. MCMC diagnostics ---- ##

semantic_diagnostics <- imap_dfr(
  semantic_fits,
  function(fit, model_name) {
    
    check_diagnostics(
      fit = fit,
      model_name = model_name,
      max_treedepth =
        semantic_fit_settings$control$max_treedepth
    )
  }
)

print(semantic_diagnostics, n = Inf, width = Inf)

#### ---- 9. Final posterior predictive checks ---- ####

## ---- 9A. Pooled posterior predictive checks ---- ##

set.seed(123)

posterior_yrep <- map(
  reduced_fits,
  function(fit) {
    
    posterior_predict(
      fit,
      re_formula = NULL,
      ndraws = 400
    ) + 1
  }
)

# Reuse posterior predictive replications from M3.
posterior_yrep$M3 <- posterior_yrep_log

observed_repetitions <- modelling_data_log$child_repetitions

# Check dimensions and validity of replicated counts.
stopifnot(
  all(map_lgl(posterior_yrep, function(yrep) {
    nrow(yrep) == 400 &&
      ncol(yrep) == length(observed_repetitions) &&
      all(is.finite(yrep) & yrep >= 1 & yrep == floor(yrep))
  }))
)

# Compare observed and replicated distributions across models.
ppc_pooled <- imap_dfr(
  posterior_yrep,
  function(yrep, model_name) {
    
    grouped_ppc(
      y = observed_repetitions,
      yrep = yrep,
      group = rep("Pooled", length(observed_repetitions))
    ) %>%
      mutate(model = model_name, .before = 1)
  }
)

#> All four models reproduce the overall distribution of child
#> repetitions reasonably well.

#> There is a slight tendency to overestimate the proportion
#> of counts equal to one and underestimate upper-tail quantiles.

#> Models containing CLASSIC reproduce the Q99 more closely,
#> although they occasionally generate very large counts.
print(ppc_pooled, n = Inf, width = Inf)

## ---- 9B. Predictive fit by word replication ---- ##

# Distinguish word forms by replication and within-word CLASSIC variation.
word_replication_groups <- word_classic_variation %>%
  mutate(
    replication_group = case_when(
      n_children == 1 ~ "Singleton",
      !classic_varies ~ "Repeated: constant CLASSIC",
      TRUE ~ "Repeated: varying CLASSIC"
    )
  ) %>%
  select(language, word, replication_group)

replication_ppc_data <- modelling_data_log %>%
  left_join(
    word_replication_groups,
    by = c("language", "word"),
    relationship = "many-to-one"
  )

ppc_replication_m3 <- grouped_ppc(
  y = observed_repetitions,
  yrep = posterior_yrep$M3,
  group = replication_ppc_data$replication_group,
  stats_fun = function(y) {
    c(
      mean = mean(y),
      n_above_100 = sum(y > 100)
    )
  }
)

#> M3 reproduces mean repetitions reasonably well for repeated
#> word forms but underestimates upper-tail frequencies among
#> words with varying CLASSIC repetitions.

#> M3 substantially overestimates mean child repetitions
#> and the number of child repetition counts above 100
#> for singleton word forms.
#> This is OK as it likely reflects stronger partial pooling of word-level
#> random effects for singleton word forms, for which only
#> one observation is available.
print(ppc_replication_m3, n = Inf, width = Inf)

#> Overall, conditional PPCs support retaining the current
#> model specifications and all observations.

#### ---- 10. Nakagawa's marginal and conditional R2 ---- ####

## ---- 10A. Define variance decomposition function ---- ##

# We use Nakagawa's marginal and conditional R2 rather than
# Gelman's Bayesian R2 implemented in brms because our aim is
# to explicitly decompose variance into fixed-effects,
# random-effects and observation-level components.
#
# Unlike calculating Bayesian R2 with and without group-level
# effects, Nakagawa's approach uses a common denominator for
# marginal and conditional R2 within each model.
#
# This allows us to quantify the relative contribution of each
# variance component and examine how these contributions change
# when CLASSIC and semantic predictors are included.
#
# The decomposition is performed on the log-link scale for
# each posterior draw, thereby accounting for parameter uncertainty.

# Nakagawa & Schielzeth (2013), eqs. 27, 29 and 30:
# DOI: 10.1111/j.2041-210x.2012.00261.x
# Johnson (2014), eqs. 7-11: random-effect variance with varying slopes.
# DOI: 10.1111/2041-210X.12225
# Nakagawa et al. (2017), Table 1 and Sections 4-5:
# DOI: 10.1098/rsif.2017.0213
#
# Apply the published variance formulas to each posterior draw.
# Variance components are calculated on the log-link scale.
# Specific to M0-M3: shifted NB2 with constant shape, additive fixed
# effects and independent Gaussian child and word intercepts/slopes.
# Each observed child-word profile receives equal weight.

calculate_nakagawa_r2 <- function(fit, data, fixed_predictors) {
  
  stopifnot(
    family(fit)$family == "negbinomial",
    family(fit)$link == "log",
    nrow(data) == nobs(fit),
    !anyNA(data[fixed_predictors])
  )
  
  # 1. Extract the negative binomial shape for each posterior draw.
  shape <- as.matrix(fit, variable = "shape")[, "shape"]
  n_draws <- length(shape)
  
  # 2. Obtain the fixed-effects linear predictions directly from brms.
  # Rows are posterior draws; columns are child-word observations.
  # re_formula = NA excludes all random effects.
  # transform = FALSE keeps predictions on the log-link scale.
  eta <- posterior_linpred(
    fit,
    newdata = data,
    re_formula = NA,
    transform = FALSE,
    draw_ids = seq_len(n_draws)
  )
  
  # 3. Extract the random-effect standard deviations for every draw.
  vc <- VarCorr(fit, summary = FALSE)
  child_sd <- vc$child_id$sd
  word_sd <- vc$word_id$sd
  
  # Identify the varying slopes in each of our four models.
  child_slopes <- setdiff(fixed_predictors, "language")
  word_slopes <- intersect(fixed_predictors, "classic_c")
  
  # Check that the fitted random-effects structure matches our assumptions.
  stopifnot(
    setequal(names(vc), c("child_id", "word_id")),
    setequal(colnames(child_sd), c("Intercept", child_slopes)),
    setequal(colnames(word_sd), c("Intercept", word_slopes)),
    is.null(vc$child_id$cor),
    is.null(vc$word_id$cor),
    nrow(child_sd) == n_draws,
    nrow(word_sd) == n_draws,
    nrow(eta) == n_draws,
    ncol(eta) == nrow(data),
    all(is.finite(shape) & shape > 0)
  )
  
  # 4. Create one empty vector per quantity to be calculated.
  V_fixed <- numeric(n_draws)
  V_random <- numeric(n_draws)
  mu <- numeric(n_draws)
  
  # 5. Repeat the same calculations for every posterior draw.
  for (i in seq_len(n_draws)) {
    
    # 5a. Fixed-effects variance: variance of the linear predictions.
    # Nakagawa & Schielzeth (2013), eq. 27.
    V_fixed[i] <- var(eta[i, ])
    
    # 5b. Random-intercept variance is the same for every observation.
    child_variance <- rep(child_sd[i, "Intercept"]^2, nrow(data))
    word_variance <- rep(word_sd[i, "Intercept"]^2, nrow(data))
    
    # Add each child-level random slope's contribution: SD^2 * x^2.
    # Johnson (2014), eqs 7-9, with zero covariance terms.
    for (predictor in child_slopes) {
      child_variance <- child_variance +
        child_sd[i, predictor]^2 * data[[predictor]]^2
    }
    
    # Add each word-level random slope's contribution in the same way.
    # If a model has no varying slopes, the corresponding loop does nothing.
    for (predictor in word_slopes) {
      word_variance <- word_variance +
        word_sd[i, predictor]^2 * data[[predictor]]^2
    }
    
    # Combine the independent child and word variance contributions.
    # Johnson (2014), eq 10, with zero covariance terms.
    random_variance <- child_variance + word_variance
    V_random[i] <- mean(random_variance)
    
    # 5c. Expected response after integrating over the Gaussian effects.
    # Generalise Nakagawa et al. (2017), eq. 5.8, to each observed profile.
    expected_response <- exp(eta[i, ] + random_variance / 2)
    mu[i] <- mean(expected_response)
    # No +1: the negative binomial models the shifted repetitions.
  }
  
  stopifnot(all(is.finite(mu) & mu > 0))
  
  # 6. Observation-level variance: trigamma approximation.
  # Nakagawa et al. (2017), Table 1 and Section 4.
  V_observation <- trigamma(1 / (1 / mu + 1 / shape))
  
  # 7. Total variance and marginal/conditional R2 for each draw.
  V_total <- V_fixed + V_random + V_observation
  R2_marginal <- V_fixed / V_total
  R2_conditional <- (V_fixed + V_random) / V_total
  
  # Return the same columns as the previous implementation.
  tibble(
    draw = seq_len(n_draws),
    mu = mu,
    shape = shape,
    V_fixed = V_fixed,
    V_random = V_random,
    V_observation = V_observation,
    V_total = V_total,
    R2_marginal = R2_marginal,
    R2_conditional = R2_conditional
  )
}

## ---- 10B. Calculate Nakagawa's R2 ---- ##

nakagawa_predictors <- list(
  M0 = "language",
  
  M1 = c(
    "language",
    "classic_c"
  ),
  
  M2 = c(
    "language",
    semantic_c_vars
  ),
  
  M3 = c(
    "language",
    "classic_c",
    semantic_c_vars
  )
)

nakagawa_draws <- imap_dfr(
  semantic_fits,
  function(fit, model_name) {
    
    result <- calculate_nakagawa_r2(
      fit = fit,
      data = modelling_data_log,
      fixed_predictors = nakagawa_predictors[[model_name]]
    ) %>%
      mutate(model = model_name, .before = 1)
    
    message("Variance calculations completed: ", model_name)
    result
  }
)

# Validate the variance decomposition and R2 estimates.
stopifnot(
  setequal(unique(nakagawa_draws$model), names(nakagawa_predictors)),
  nrow(nakagawa_draws) == 4L * 8000L,
  all(table(nakagawa_draws$model) == 8000L),
  all(is.finite(nakagawa_draws$V_total)),
  all(nakagawa_draws$V_observation > 0),
  all(nakagawa_draws$V_random >= 0),
  all(nakagawa_draws$V_total > 0),
  all(nakagawa_draws$R2_marginal >= 0),
  all(nakagawa_draws$R2_conditional <= 1),
  all(
    nakagawa_draws$R2_marginal <=
      nakagawa_draws$R2_conditional
  )
)

## ---- 10C. Summarise Nakagawa's R2 ---- ##

nakagawa_summary <- nakagawa_draws %>%
  select(model, R2_marginal, R2_conditional) %>%
  pivot_longer(
    -model,
    names_to = "measure",
    values_to = "R2"
  ) %>%
  group_by(model, measure) %>%
  summarise(
    median = 100 * median(R2),
    lower = 100 * quantile(R2, 0.025),
    upper = 100 * quantile(R2, 0.975),
    .groups = "drop"
  )

print(nakagawa_summary, n = Inf, width = Inf)

## ---- 10D. Summarise variance components ---- ##

nakagawa_variance_summary <- nakagawa_draws %>%
  select(
    model,
    V_fixed,
    V_random,
    V_observation,
    V_total
  ) %>%
  pivot_longer(
    -model,
    names_to = "component",
    values_to = "variance"
  ) %>%
  group_by(model, component) %>%
  summarise(
    median = median(variance),
    lower = quantile(variance, 0.025),
    upper = quantile(variance, 0.975),
    .groups = "drop"
  )

print(nakagawa_variance_summary, n = Inf, width = Inf)

# Use posterior means of variance proportions so that the stacked
# components sum to one. The tables above report posterior medians.
nakagawa_variance_proportions <- nakagawa_draws %>%
  transmute(
    model,
    Fixed = V_fixed / V_total,
    Random = V_random / V_total,
    Observation = V_observation / V_total
  ) %>%
  pivot_longer(
    -model,
    names_to = "component",
    values_to = "proportion"
  ) %>%
  group_by(model, component) %>%
  summarise(
    proportion = mean(proportion),
    .groups = "drop"
  ) %>%
  mutate(
    component = factor(
      component,
      levels = c("Fixed", "Random", "Observation")
    )
  )

p_nakagawa_variance <- ggplot(
  nakagawa_variance_proportions,
  aes(x = model, y = proportion, fill = component)
) +
  geom_col(
    position = position_stack(reverse = TRUE),
    width = 0.65
  ) +
  scale_y_continuous(
    labels = scales::label_percent()
  ) +
  scale_fill_manual(
    values = c(
      Fixed = "steelblue",
      Random = "darkseagreen3",
      Observation = "grey75"
    ),
    labels = c("Fixed effects", "Random effects", "Observation-level")
  ) +
  labs(
    x = "Model",
    y = "Proportion of link-scale variance",
    fill = "Variance component"
  ) +
  theme_bw()

print(p_nakagawa_variance)

## ---- 10E. Incremental marginal R2 contributions ---- ##

# Independently pair draws from separately fitted models (product of
# their marginal posteriors). Use a fixed seed for reproducibility.
# Differences are changes in R2 between model specifications, not an
# exact partition of unique/shared variance or a formal model test.
# Random-effect structures, dispersion and total variances may differ
# across the four model specifications.
set.seed(123)

nakagawa_paired <- nakagawa_draws %>%
  group_by(model) %>%
  transmute(
    draw = row_number(),
    R2 = sample(R2_marginal)
  ) %>%
  ungroup() %>%
  pivot_wider(
    names_from = model,
    values_from = R2
  )

# Calculate incremental marginal R2 in percentage points.
nakagawa_contrast_draws <- nakagawa_paired %>%
  transmute(
    draw,
    H1  = 100 * (M1 - M0),
    H2a = 100 * (M2 - M0),
    H2b = 100 * (M3 - M1),
    H2c = 100 * (M3 - M2)
  ) %>%
  pivot_longer(
    -draw,
    names_to = "hypothesis",
    values_to = "delta_R2"
  )

nakagawa_contrast_summary <- nakagawa_contrast_draws %>%
  group_by(hypothesis) %>%
  summarise(
    median = median(delta_R2),
    lower = quantile(delta_R2, 0.025),
    upper = quantile(delta_R2, 0.975),
    prob_positive = mean(delta_R2 > 0),
    .groups = "drop"
  )

print(nakagawa_contrast_summary, n = Inf, width = Inf)


#### ---- 11. Population-level coefficient estimates ---- ####

## ---- 11A. Regression coefficients ---- ##

coefficient_summary <- fixef(
  semantic_fits$M3,
  robust = TRUE,
  probs = c(0.025, 0.975)
) %>%
  as.data.frame() %>%
  rownames_to_column("predictor") %>%
  as_tibble() %>%
  filter(predictor != "Intercept")


## ---- 11B. Associations on the original response scale ---- ##

# Use all posterior draws for the prediction contrasts.
draw_ids <- seq_len(
  nrow(fixef(semantic_fits$M3, summary = FALSE))
)

original_scale_summary <- map_dfr(
  coefficient_summary$predictor,
  function(predictor) {
    
    low_data <- high_data <- modelling_data_log
    
    if (startsWith(predictor, "language")) {
      
      # Compare each language with English.
      low_data$language[] <- "English"
      high_data$language[] <- sub("^language", "", predictor)
      
    } else {
      
      # Compare predictor values one SD apart.
      low_data[[predictor]] <- -0.5
      high_data[[predictor]] <- 0.5
    }
    
    # Average expected repetitions over observed predictor profiles.
    expected_low <- rowMeans(
      posterior_epred(
        semantic_fits$M3,
        newdata = low_data,
        re_formula = NA,
        draw_ids = draw_ids
      )
    ) + 1
    
    expected_high <- rowMeans(
      posterior_epred(
        semantic_fits$M3,
        newdata = high_data,
        re_formula = NA,
        draw_ids = draw_ids
      )
    ) + 1
    
    # Percentage change in total expected repetitions for each draw.
    pct_change_draws <- 100 * (expected_high / expected_low - 1)
    
    tibble(
      predictor = predictor,
      expected_low = median(expected_low),
      expected_high = median(expected_high),
      pct_change = median(pct_change_draws),
      pct_lower = quantile(pct_change_draws, 0.025),
      pct_upper = quantile(pct_change_draws, 0.975)
    )
  }
)

# Combine regression coefficients and original-scale associations.
coefficient_summary <- coefficient_summary %>%
  left_join(original_scale_summary, by = "predictor")

print(coefficient_summary, n = Inf, width = Inf)


#### ---- 12. Save final results ---- ####

semantic_results_dir <- "objects/semantic/report"

dir.create(
  semantic_results_dir,
  recursive = TRUE,
  showWarnings = FALSE
)

# Collect final result tables.
semantic_results <- list(
  nakagawa_summary = nakagawa_summary,
  nakagawa_contrast_summary = nakagawa_contrast_summary,
  nakagawa_variance_summary = nakagawa_variance_summary,
  nakagawa_variance_proportions = nakagawa_variance_proportions,
  coefficient_summary = coefficient_summary
)

# Save result tables as CSV files.
# Existing exploratory CSV files are not removed automatically.
iwalk(
  semantic_results,
  ~ write_csv(
    .x,
    file.path(semantic_results_dir, paste0(.y, ".csv"))
  )
)

# Save tables and posterior R2 distributions for reproducibility.
saveRDS(
  c(
    semantic_results,
    list(
      nakagawa_draws = nakagawa_draws,
      nakagawa_contrast_draws = nakagawa_contrast_draws
    )
  ),
  file.path(semantic_results_dir, "semantic_results.rds")
)

# Save sample composition for the Supplementary Materials.
saveRDS(
  sample_summary,
  file.path(semantic_results_dir, "semantic_sample.rds")
)

#### ---- 12. Format specific objects for paper ---- ####

nakagawa_table <- nakagawa_summary %>%
  mutate(
    model = recode(
      model,
      M0 = "Language",
      M1 = "Language + Model repetitions",
      M2 = "Language + Semantics",
      M3 = "Language + Model repetitions + Semantics"
    ),
    measure = recode(
      measure,
      R2_marginal = "Marginal R² (%)",
      R2_conditional = "Conditional R² (%)"
    ),
    estimate = sprintf(
      "%.2f [%.2f, %.2f]",
      median, lower, upper
    )
  ) %>%
  select(model, measure, estimate) %>%
  pivot_wider(
    names_from = measure,
    values_from = estimate
  ) %>%
  rename(`Fixed effects` = model) %>%
  select(
    `Fixed effects`,
    `Marginal R² (%)`,
    `Conditional R² (%)`
  )

print(nakagawa_table, width = Inf)

nakagawa_word_table <- flextable(nakagawa_table) %>%
  theme_booktabs() %>%
  font(fontname = "Times New Roman", part = "all") %>%
  fontsize(size = 12, part = "all") %>%
  bold(part = "header") %>%
  align(j = 1, align = "left", part = "all") %>%
  align(j = 2:3, align = "center", part = "all") %>%
  fontsize(size = 10, part = "footer") %>%
  autofit()

nakagawa_word_table

coefficient_table <- coefficient_summary %>%
  filter(!startsWith(predictor, "language")) %>%
  mutate(
    predictor = recode(
      predictor,
      classic_c = "Model repetitions",
      concreteness_c = "Concreteness",
      arousal_c = "Arousal",
      valence_c = "Valence"
    ),
    coefficient = sprintf(
      "%.3f [%.3f, %.3f]",
      Estimate, Q2.5, Q97.5
    ),
    expected_repetitions = sprintf(
      "%.2f, %.2f",
      expected_low, expected_high
    ),
    percentage = sprintf(
      "%.2f [%.2f, %.2f]",
      pct_change, pct_lower, pct_upper
    )
  ) %>%
  select(
    Predictor = predictor,
    `β [95% CrI]` = coefficient,
    `Expected repetitions\n(−0.5, +0.5 SD)` = expected_repetitions,
    `Change (%) [95% CrI]` = percentage
  )

print(coefficient_table, width = Inf)

coefficient_word_table <- flextable(coefficient_table) %>%
  theme_booktabs() %>%
  font(fontname = "Times New Roman", part = "all") %>%
  fontsize(size = 12, part = "all") %>%
  bold(part = "header") %>%
  align(j = 1, align = "left", part = "all") %>%
  align(j = 2:4, align = "center", part = "all") %>%
  line_spacing(space = 1, part = "all") %>%
  autofit()

coefficient_word_table
