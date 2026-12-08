# fig7_analysis.R
#
# H1a: Mean utterance length in words increases across
#      developmental stages within each language.
#
# H1b: Mean word length in phones increases across
#      developmental stages within each language.
#
# H2a: Mean utterance length in chunks decreases across
#      developmental stages within each language.
#
# H2b: Mean word length in chunks decreases across
#      developmental stages within each language.

library(tidyverse)
library(readxl)
library(brms)
library(cmdstanr)


#### ---- Helper functions ---- ####

source("R/cache_helpers.R")


#### ---- 1. Import data ---- ####

data <- read_excel(
  "Fig 7 data.xlsx"
)

glimpse(data)

stopifnot(
  nrow(data) == 1880L,
  ncol(data) == 5L
)


#### ---- 2. Validate data ---- ####

## ---- Validate variables ---- ##

required_cols <- c(
  "language", "child", "stage", "measure", "value"
)

expected_measures <- c(
  "MLU (in words)",
  "MLU (in chunks)",
  "Word length (in phones)",
  "Word length (in chunks)"
)

expected_languages <- c(
  "English", "German", "Mandarin", "Spanish"
)

expected_stages <- 1:10

stopifnot(
  all(required_cols %in% names(data)),
  !anyNA(data[setdiff(required_cols, "value")]),
  is.character(data$child),
  is.character(data$language),
  is.character(data$measure),
  is.numeric(data$stage),
  is.numeric(data$value),
  setequal(unique(data$stage), expected_stages),
  setequal(unique(data$measure), expected_measures),
  setequal(unique(data$language), expected_languages),
  all(nzchar(trimws(data$child)))
)


## ---- Define hypotheses ---- ##

fig7_hypotheses <- tibble(
  hypothesis = c("H1a", "H1b", "H2a", "H2b"),
  measure = c(
    "MLU (in words)",
    "Word length (in phones)",
    "MLU (in chunks)",
    "Word length (in chunks)"
  ),
  predicted_direction = c(
    "increase", "increase", "decrease", "decrease"
  )
)

print(fig7_hypotheses)


## ---- Validate dataset structure ---- ##

key_cols <- c("language", "child", "stage", "measure")
children <- data %>% distinct(language, child)

child_counts <- children %>% count(language, name = "n_children")
expected_children <- tibble(
  language = expected_languages,
  expected = c(21, 8, 11, 7)
)
child_check <- left_join(expected_children, child_counts, by = "language")
print(child_check)

expected_grid <- tidyr::crossing(
  children, stage = expected_stages, measure = expected_measures
)

# Each child contributes exactly 10 stages x 4 measures.
stopifnot(
  anyDuplicated(data[key_cols]) == 0L,
  all(child_check$n_children == child_check$expected),
  nrow(children) == 47L,
  nrow(expected_grid) == 1880L,
  nrow(anti_join(expected_grid, data, by = key_cols)) == 0L
)

## ---- Check likelihood support ---- ##

# The shifted lognormal likelihood requires values strictly above 1.
stopifnot(all(is.finite(data$value)), all(data$value > 1))


#### ---- 3. Explore data ---- ####

## ---- Summary of observed values ---- ##

trajectory_data <- data %>%
  mutate(
    measure = factor(measure, levels = expected_measures),
    language = factor(language, levels = expected_languages)
  ) %>%
  arrange(language, child, measure, stage)

value_summary <- data %>%
  group_by(measure, language) %>%
  summarise(
    n_observations = n(),
    mean_value = mean(value),
    sd_value = sd(value),
    min_value = min(value),
    max_value = max(value),
    .groups = "drop"
  ) %>%
  mutate(
    measure = factor(measure, levels = expected_measures),
    language = factor(language, levels = expected_languages)
  ) %>%
  arrange(measure, language)

print(value_summary, n = Inf, width = Inf)


## ---- Plot observed distributions ---- ##

p_fig7_distributions <- trajectory_data %>%
  ggplot(aes(x = value)) +
  geom_histogram(
    aes(y = after_stat(density)),
    bins = 20,
    fill = "steelblue",
    colour = "white"
  ) +
  facet_grid(
    language ~ measure,
    scales = "free_x"
  ) +
  labs(
    x = "Observed value",
    y = "Density"
  ) +
  theme_bw()

print(p_fig7_distributions)


## ---- Summary of observed developmental trajectories ---- ##

stage_summary <- data %>%
  group_by(measure, language, stage) %>%
  summarise(
    n_children = n_distinct(child),
    mean_value = mean(value),
    sd_value = sd(value),
    .groups = "drop"
  ) %>%
  mutate(
    measure = factor(measure, levels = expected_measures),
    language = factor(language, levels = expected_languages)
  ) %>%
  arrange(measure, language, stage)

stopifnot(nrow(stage_summary) == 160L)

# First and final developmental stages.
stage_summary %>%
  filter(stage %in% c(1, 10)) %>%
  print(n = Inf, width = Inf)


## ---- Plot individual developmental trajectories ---- ##

p_fig7_exploratory <- ggplot() +
  geom_line(
    data = trajectory_data,
    aes(
      x = stage,
      y = value,
      group = interaction(language, child)
    ),
    colour = "grey65",
    alpha = 0.5,
    linewidth = 0.5
  ) +
  geom_line(
    data = stage_summary,
    aes(
      x = stage,
      y = mean_value
    ),
    colour = "steelblue",
    linewidth = 0.9
  ) +
  geom_point(
    data = stage_summary,
    aes(
      x = stage,
      y = mean_value
    ),
    colour = "steelblue",
    size = 1.5
  ) +
  facet_grid(
    measure ~ language,
    scales = "free_y"
  ) +
  scale_x_continuous(breaks = 1:10) +
  labs(
    x = "Stage",
    y = "Observed value"
  ) +
  theme_bw()

print(p_fig7_exploratory)


## ---- Inspect variability across developmental stages ---- ##

p_fig7_variability <- ggplot(
  stage_summary,
  aes(
    x = stage,
    y = sd_value,
    colour = language,
    group = language
  )
) +
  geom_line(linewidth = 0.8) +
  geom_point(size = 1.5) +
  facet_wrap(
    ~ measure,
    scales = "free_y",
    ncol = 2
  ) +
  scale_x_continuous(breaks = 1:10) +
  labs(
    x = "Stage",
    y = "Between-child standard deviation",
    colour = "Language"
  ) +
  theme_bw() +
  theme(
    legend.position = "bottom"
  )

print(p_fig7_variability)


#### ---- 4. Prepare data for modelling ---- ####

## ---- Create variables for statistical models ---- ##

fig7_data <- data %>%
  mutate(
    language = factor(language, levels = expected_languages),
    measure = factor(measure, levels = expected_measures),
    
    # Unique child identifiers across languages.
    child_id = interaction(language, child, drop = TRUE),
    
    # Percentage of caregiver input received.
    input_pct = stage * 10,
    
    # Standardised linear developmental predictor.
    stage_c = (stage - mean(expected_stages)) /
      stats::sd(expected_stages),
    
    # Standardised logarithmic developmental predictor.
    log_stage_c = (log(stage) - mean(log(expected_stages))) /
      stats::sd(log(expected_stages)),
    
    # Standardised reciprocal developmental predictor.
    # Note. The negative reciprocal preserves the direction
    # of increasing developmental stage.
    reciprocal_stage_c =
      (-1 / stage - mean(-1 / expected_stages)) /
      stats::sd(-1 / expected_stages)
  )


## ---- Inspect and validate developmental predictors ---- ##

stage_check <- fig7_data %>%
  distinct(stage, input_pct, stage_c, log_stage_c, reciprocal_stage_c) %>%
  arrange(stage)

print(stage_check, n = Inf)

# Standardisation is defined over the ten distinct planned stages.
stopifnot(
  n_distinct(fig7_data$child_id) == 47L,
  nrow(stage_check) == 10L
)

predictor_names <- c("stage_c", "log_stage_c", "reciprocal_stage_c")

walk(predictor_names, function(predictor) {
  x <- stage_check[[predictor]]
  stopifnot(
    all(is.finite(fig7_data[[predictor]])),
    abs(mean(x)) < 1e-10,
    abs(stats::sd(x) - 1) < 1e-10,
    all(diff(x) > 0)
  )
})

## ---- Create a separate dataset for each measure ---- ##

fig7_datasets <- split(fig7_data, fig7_data$measure, drop = TRUE) %>%
  map(droplevels)

stopifnot(
  setequal(names(fig7_datasets), expected_measures),
  length(fig7_datasets) == 4L,
  all(map_int(fig7_datasets, nrow) == 470L)
)


#### ---- 5. Specify statistical models ---- ####

## ---- Define candidate models ---- ##

# The shifted lognormal likelihood respects the theoretical
# lower bound of 1 by fixing the shift parameter (ndt) to 1.

# Developmental effects are modelled on the log(value - 1) scale.

# The reciprocal candidate was introduced following posterior
# predictive checks of the linear and logarithmic models.

fig7_formulas <- list(
  
  linear = bf(
    value ~ stage_c * language +
      (1 + stage_c | child_id),
    ndt = 1
  ),
  
  logarithmic = bf(
    value ~ log_stage_c * language +
      (1 + log_stage_c | child_id),
    ndt = 1
  ),
  
  reciprocal = bf(
    value ~ reciprocal_stage_c * language +
      (1 + reciprocal_stage_c | child_id),
    ndt = 1
  )
)

fig7_family <- shifted_lognormal(link = "identity")

print(fig7_formulas)
print(fig7_family)


## ---- Define measure-specific priors ---- ##

# Priors are calibrated on the log(value - 1) scale.

# Half-normal priors regularise the dispersion parameters.

# Separate priors are specified for random intercept and
# random slope standard deviations.

# The same measure-specific priors are used
# across all three standardised developmental predictors.

fig7_priors <- list(
  
  "MLU (in words)" = c(
    set_prior("normal(1.20, 0.25)", class = "Intercept"),
    set_prior("normal(0, 0.12)", class = "b"),
    set_prior("normal(0, 0.10)", class = "sd"),
    set_prior(
      "normal(0, 0.22)",
      class = "sd",
      group = "child_id",
      coef = "Intercept"
    ),
    set_prior("normal(0, 0.15)", class = "sigma"),
    set_prior("lkj(2)", class = "cor")
  ),
  
  "MLU (in chunks)" = c(
    set_prior("normal(1.25, 0.35)", class = "Intercept"),
    set_prior("normal(0, 0.18)", class = "b"),
    set_prior("normal(0, 0.15)", class = "sd"),
    set_prior(
      "normal(0, 0.30)",
      class = "sd",
      group = "child_id",
      coef = "Intercept"
    ),
    set_prior("normal(0, 0.22)", class = "sigma"),
    set_prior("lkj(2)", class = "cor")
  ),
  
  "Word length (in phones)" = c(
    set_prior("normal(1.45, 0.25)", class = "Intercept"),
    set_prior("normal(0, 0.18)", class = "b"),
    set_prior("normal(0, 0.08)", class = "sd"),
    set_prior(
      "normal(0, 0.17)",
      class = "sd",
      group = "child_id",
      coef = "Intercept"
    ),
    set_prior("normal(0, 0.12)", class = "sigma"),
    set_prior("lkj(2)", class = "cor")
  ),
  
  "Word length (in chunks)" = c(
    set_prior("normal(0.40, 0.20)", class = "Intercept"),
    set_prior("normal(0, 0.12)", class = "b"),
    set_prior("normal(0, 0.08)", class = "sd"),
    set_prior(
      "normal(0, 0.14)",
      class = "sd",
      group = "child_id",
      coef = "Intercept"
    ),
    set_prior("normal(0, 0.10)", class = "sigma"),
    set_prior("lkj(2)", class = "cor")
  )
)

stopifnot(
  setequal(names(fig7_priors), expected_measures)
)


## ---- Fit prior-only models ---- ##

fig7_fit_dir <- "objects/fig7/model_fits"

dir.create(
  fig7_fit_dir,
  recursive = TRUE,
  showWarnings = FALSE
)


fig7_prior_models <- imap(
  fig7_datasets,
  function(df, measure_name) {
    
    model_name <- gsub(
      "[^a-z0-9]+", "_",
      tolower(measure_name)
    )
    
    imap(
      fig7_formulas,
      function(formula, time_function) {
        
        brm(
          formula = formula,
          data = df,
          family = fig7_family,
          prior = fig7_priors[[measure_name]],
          sample_prior = "only",
          backend = "cmdstanr",
          chains = 4,
          cores = 4,
          seed = 1234,
          refresh = 0,
          file = file.path(
            fig7_fit_dir,
            paste0(
              model_name, "_",
              time_function, "_prior_only"
            )
          ),
          file_refit = "on_change"
        )
      }
    )
  }
)

stopifnot(
  length(fig7_prior_models) == 4L,
  all(map_int(fig7_prior_models, length) == 3L),
  all(map_lgl(
    fig7_prior_models,
    ~ setequal(names(.x), names(fig7_formulas))
  ))
)


## ---- Summarise prior predictive checks ---- ##

set.seed(1234)

fig7_prior_checks <- imap_dfr(fig7_prior_models, function(models, measure_name) {
  observed <- fig7_datasets[[measure_name]]$value
  
  imap_dfr(models, function(fit, time_function) {
    simulated <- posterior_predict(fit, ndraws = 400)
    stopifnot(all(is.finite(simulated)), all(simulated > 1))
    
    simulated_means <- rowMeans(simulated)
    simulated_minima <- apply(simulated, 1, min)
    simulated_maxima <- apply(simulated, 1, max)
    
    tibble(
      measure = measure_name,
      time_function = time_function,
      observed_mean = mean(observed),
      prior_mean = median(simulated_means),
      prior_mean_q025 = unname(quantile(simulated_means, 0.025)),
      prior_mean_q975 = unname(quantile(simulated_means, 0.975)),
      observed_min = min(observed),
      prior_min_q05 = unname(quantile(simulated_minima, 0.05)),
      observed_max = max(observed),
      prior_max_q95 = unname(quantile(simulated_maxima, 0.95)),
      # Proportion of prior predictive datasets with a maximum
      # equal to or greater than the observed maximum.
      prior_pr_max_ge_observed = mean(simulated_maxima >= max(observed))
    )
  })
})

print(fig7_prior_checks, n = Inf, width = Inf)
stopifnot(nrow(fig7_prior_checks) == 12L)

## ---- Inspect prior developmental contrasts ---- ##

# Reuse the observed grid so prediction uses identical standardisation.
prior_prediction_grid <- fig7_data %>%
  distinct(language, stage, input_pct, stage_c, log_stage_c, reciprocal_stage_c) %>%
  arrange(language, stage)

stopifnot(nrow(prior_prediction_grid) == 40L)

# Expected responses for zero child-level random effects.
set.seed(1234)

fig7_prior_contrast_checks <- imap_dfr(fig7_prior_models, function(models, measure_name) {
  imap_dfr(models, function(fit, time_function) {
    expected_values <- posterior_epred(
      fit, newdata = prior_prediction_grid, re_formula = NA, ndraws = 1000
    )
    stopifnot(all(is.finite(expected_values)), all(expected_values > 1))
    
    map_dfr(expected_languages, function(language_name) {
      idx1 <- which(prior_prediction_grid$language == language_name &
                      prior_prediction_grid$stage == 1)
      idx10 <- which(prior_prediction_grid$language == language_name &
                       prior_prediction_grid$stage == 10)
      delta <- expected_values[, idx10] - expected_values[, idx1]
      
      tibble(
        measure = measure_name,
        time_function = time_function,
        language = language_name,
        prior_delta = median(delta),
        prior_delta_lower = unname(quantile(delta, 0.025)),
        prior_delta_upper = unname(quantile(delta, 0.975)),
        prior_p_increase = mean(delta > 0)
      )
    })
  })
})

print(fig7_prior_contrast_checks, n = Inf, width = Inf)
stopifnot(nrow(fig7_prior_contrast_checks) == 48L)


## ---- Visualise prior predictive distributions ---- ##

fig7_prior_plots <- imap(
  fig7_prior_models,
  function(models, measure_name) {
    
    imap(
      models,
      function(fit, time_function) {
        
        pp_check(
          fit,
          type = "dens_overlay",
          ndraws = 30
        ) +
          geom_vline(
            xintercept = 1,
            linetype = "dashed",
            colour = "grey50"
          ) +
          labs(
            title = paste0(
              measure_name,
              ": Prior predictive check"
            ),
            subtitle = paste(
              "Developmental function:",
              time_function
            ),
            x = "Measure value"
          ) +
          theme_bw()
      }
    )
  }
)

stopifnot(
  length(fig7_prior_plots) == 4L,
  all(map_int(fig7_prior_plots, length) == 3L)
)

walk(fig7_prior_plots, ~ walk(.x, print))


#### ---- 6. Fit and diagnose Bayesian models ---- ####

## ---- Fit all twelve candidate models ---- ##

fig7_fits <- imap(
  fig7_datasets,
  function(df, measure_name) {
    
    model_name <- gsub(
      "[^a-z0-9]+", "_",
      tolower(measure_name)
    )
    
    imap(
      fig7_formulas,
      function(formula, time_function) {
        
        cat(
          "\nFitting posterior model:",
          measure_name, "-", time_function, "\n"
        )
        
        brm(
          formula = formula,
          data = df,
          family = fig7_family,
          prior = fig7_priors[[measure_name]],
          sample_prior = "no",
          backend = "cmdstanr",
          chains = 4,
          cores = 4,
          iter = 4000,
          warmup = 2000,
          seed = 1234,
          save_pars = save_pars(all = TRUE),
          refresh = 200,
          file = file.path(
            fig7_fit_dir,
            paste0(
              model_name, "_",
              time_function, "_posterior"
            )
          ),
          file_refit = "on_change"
        )
      }
    )
  }
)

stopifnot(
  length(fig7_fits) == 4L,
  setequal(names(fig7_fits), expected_measures),
  all(map_int(fig7_fits, length) == 3L),
  all(map_lgl(
    fig7_fits,
    ~ setequal(names(.x), names(fig7_formulas))
  ))
)


## ---- Validate fitted models ---- ##

# Confirm cached fits use the same likelihood, observations and predictor.
fit_checks <- imap_dfr(fig7_fits, function(models, measure_name) {
  df <- fig7_datasets[[measure_name]]
  
  imap_dfr(models, function(fit, time_function) {
    # Identify the predictor variable used by the current model.
    predictor <- switch(
      time_function,
      linear = "stage_c",
      logarithmic = "log_stage_c",
      reciprocal = "reciprocal_stage_c",
      stop("Unknown developmental function.")
    )
    
    tibble(
      measure = measure_name,
      time_function = time_function,
      family = family(fit)$family,
      link = family(fit)$link,
      shift = as.numeric(fit$formula$pfix$ndt),
      n_observations = stats::nobs(fit),
      n_draws = posterior::ndraws(posterior::as_draws_array(fit)),
      same_response = identical(as.numeric(fit$data$value), as.numeric(df$value)),
      same_children = identical(as.character(fit$data$child_id), as.character(df$child_id)),
      same_languages = identical(as.character(fit$data$language), as.character(df$language)),
      same_predictor = identical(as.numeric(fit$data[[predictor]]), as.numeric(df[[predictor]]))
    )
  })
})

stopifnot(
  nrow(fit_checks) == 12L,
  all(fit_checks$family == "shifted_lognormal"),
  all(fit_checks$link == "identity"),
  all(fit_checks$shift == 1),
  all(fit_checks$n_observations == 470L),
  all(fit_checks$n_draws == 8000L),
  all(fit_checks$same_response & fit_checks$same_children &
        fit_checks$same_languages & fit_checks$same_predictor)
)


## ---- Check sampling diagnostics ---- ##

fig7_parameter_diagnostics <- imap_dfr(fig7_fits, function(models, measure_name) {
  imap_dfr(models, function(fit, time_function) {
    draws <- posterior::subset_draws(
      posterior::as_draws_array(fit),
      variable = "^(b_|sd_|cor_|r_|sigma$|lp__$)", regex = TRUE
    )
    
    posterior::summarise_draws(
      draws, rhat = posterior::rhat,
      ess_bulk = posterior::ess_bulk, ess_tail = posterior::ess_tail
    ) %>%
      mutate(measure = measure_name, time_function = time_function, .before = 1)
  })
}) %>%
  mutate(problematic = !is.finite(rhat) | !is.finite(ess_bulk) |
           !is.finite(ess_tail) | rhat >= 1.01 | ess_bulk < 400 | ess_tail < 400)

fig7_parameter_checks <- fig7_parameter_diagnostics %>% filter(problematic)

fig7_sampler_diagnostics <- imap_dfr(fig7_fits, function(models, measure_name) {
  imap_dfr(models, function(fit, time_function) {
    nuts <- brms::nuts_params(fit)
    stopifnot(
      all(c("Chain", "Parameter", "Value") %in% names(nuts)),
      all(c("divergent__", "treedepth__", "energy__") %in% nuts$Parameter),
      all(is.finite(nuts$Value))
    )
    
    # Preserve chronological order within chains for E-BFMI.
    if ("Iteration" %in% names(nuts)) {
      nuts <- nuts %>% arrange(Chain, Parameter, Iteration)
    }
    
    nuts %>%
      group_by(Chain) %>%
      summarise(
        divergences = sum(Value[Parameter == "divergent__"]),
        treedepth_hits = sum(Value[Parameter == "treedepth__"] >= 10),
        ebfmi = {
          energy <- Value[Parameter == "energy__"]
          stopifnot(length(energy) > 1L, stats::var(energy) > 0)
          mean(diff(energy)^2) / stats::var(energy)
        },
        .groups = "drop"
      ) %>%
      mutate(measure = measure_name, time_function = time_function, .before = 1)
  })
})

stopifnot(nrow(fig7_sampler_diagnostics) == 48L)

fig7_diagnostics <- fig7_parameter_diagnostics %>%
  group_by(measure, time_function) %>%
  summarise(
    n_parameters = n(),
    max_rhat = max(rhat, na.rm = TRUE),
    min_bulk_ess = min(ess_bulk, na.rm = TRUE),
    min_tail_ess = min(ess_tail, na.rm = TRUE),
    n_problematic_parameters = sum(problematic),
    .groups = "drop"
  ) %>%
  left_join(
    fig7_sampler_diagnostics %>%
      group_by(measure, time_function) %>%
      summarise(
        divergences = sum(divergences),
        treedepth_hits = sum(treedepth_hits),
        min_ebfmi = min(ebfmi),
        .groups = "drop"
      ),
    by = c("measure", "time_function")
  ) %>%
  mutate(
    diagnostics_ok = n_problematic_parameters == 0L &
      divergences == 0L & treedepth_hits == 0L & min_ebfmi >= 0.3
  )

print(fig7_diagnostics, n = Inf, width = Inf)
if (nrow(fig7_parameter_checks) > 0L) {
  print(fig7_parameter_checks, n = Inf, width = Inf)
}

# Inspect problematic fits before proceeding to predictive checks or LOO.
stopifnot(nrow(fig7_diagnostics) == 12L, all(fig7_diagnostics$diagnostics_ok))


## ---- Generate posterior predictive simulations ---- ##

set.seed(1234)

fig7_yrep <- imap(fig7_fits, function(models, measure_name) {
  map(models, function(fit) {
    yrep <- posterior_predict(fit, re_formula = NULL, ndraws = 400)
    stopifnot(
      is.matrix(yrep), nrow(yrep) == 400L,
      ncol(yrep) == nrow(fig7_datasets[[measure_name]]),
      all(is.finite(yrep)), all(yrep > 1)
    )
    yrep
  })
})

## ---- Summarise overall posterior predictive checks ---- ##

fig7_ppc_summary <- imap_dfr(fig7_yrep, function(models, measure_name) {
  observed <- fig7_datasets[[measure_name]]$value
  
  imap_dfr(models, function(yrep, time_function) {
    simulated_minima <- apply(yrep, 1, min)
    simulated_maxima <- apply(yrep, 1, max)
    
    tibble(
      measure = measure_name,
      time_function = time_function,
      observed_mean = mean(observed),
      predicted_mean = median(rowMeans(yrep)),
      observed_sd = sd(observed),
      predicted_sd = median(apply(yrep, 1, sd)),
      observed_min = min(observed),
      predicted_min = median(simulated_minima),
      observed_max = max(observed),
      predicted_max = median(simulated_maxima),
      predicted_max_q95 = unname(quantile(simulated_maxima, 0.95)),
      # Proportion of posterior predictive datasets with a minimum
      # equal to or lower than the observed minimum.
      pr_min_le_observed = mean(simulated_minima <= min(observed)),
      # Proportion of posterior predictive datasets with a maximum
      # equal to or greater than the observed maximum.
      pr_max_ge_observed = mean(simulated_maxima >= max(observed))
    )
  })
})

print(fig7_ppc_summary, n = Inf, width = Inf)
stopifnot(nrow(fig7_ppc_summary) == 12L)


## ---- Visualise posterior predictive distributions ---- ##

fig7_ppc_distribution_plots <- imap(
  fig7_yrep,
  function(models, measure_name) {
    
    observed <- fig7_datasets[[measure_name]]$value
    
    imap(
      models,
      function(yrep, time_function) {
        
        bayesplot::ppc_dens_overlay(
          y = observed,
          yrep = yrep[1:30, , drop = FALSE]
        ) +
          geom_vline(
            xintercept = 1,
            linetype = "dashed",
            colour = "grey50"
          ) +
          labs(
            title = paste0(
              measure_name,
              ": Posterior predictive check"
            ),
            subtitle = paste(
              "Developmental function:", time_function
            ),
            x = "Measure value"
          ) +
          theme_bw()
      }
    )
  }
)

walk(fig7_ppc_distribution_plots, ~ walk(.x, print))


## ---- Check posterior predictions by language and stage ---- ##

fig7_language_ppc <- imap_dfr(
  fig7_datasets,
  function(df, measure_name) {
    
    imap_dfr(
      fig7_yrep[[measure_name]],
      function(yrep, time_function) {
        
        df %>%
          mutate(row_id = row_number()) %>%
          group_by(language, stage) %>%
          group_modify(
            ~ {
              
              simulated <- yrep[
                , .x$row_id, drop = FALSE
              ]
              
              simulated_means <- rowMeans(simulated)
              
              simulated_sds <- apply(
                simulated, 1, sd
              )
              
              tibble(
                statistic = c("Mean", "SD"),
                
                n_children = n_distinct(
                  .x$child_id
                ),
                
                observed = c(
                  mean(.x$value),
                  sd(.x$value)
                ),
                
                predicted = c(
                  median(simulated_means),
                  median(simulated_sds)
                ),
                
                predicted_q05 = c(
                  unname(quantile(simulated_means, 0.05)),
                  unname(quantile(simulated_sds, 0.05))
                ),
                
                predicted_q95 = c(
                  unname(quantile(simulated_means, 0.95)),
                  unname(quantile(simulated_sds, 0.95))
                )
              )
            }
          ) %>%
          ungroup() %>%
          mutate(
            measure = measure_name,
            time_function = time_function,
            outside_90 =
              observed < predicted_q05 |
              observed > predicted_q95,
            .before = 1
          )
      }
    )
  }
)

stopifnot(
  nrow(fig7_language_ppc) == 960L,
  all(is.finite(fig7_language_ppc$observed)),
  all(is.finite(fig7_language_ppc$predicted)),
  all(is.finite(fig7_language_ppc$predicted_q05)),
  all(is.finite(fig7_language_ppc$predicted_q95))
)


## ---- Summarise posterior predictive coverage ---- ##

fig7_ppc_coverage <- fig7_language_ppc %>%
  group_by(measure, time_function, statistic) %>%
  summarise(
    n_cells = n(),
    
    n_outside_90 = sum(outside_90),
    
    pct_outside_90 = 100 * mean(outside_90),
    
    pct_inside_90 = 100 * mean(!outside_90),
    
    .groups = "drop"
  )

print(fig7_ppc_coverage, n = Inf, width = Inf)

stopifnot(
  nrow(fig7_ppc_coverage) == 24L,
  all(fig7_ppc_coverage$n_cells == 40L)
)


## ---- Visualise posterior predictive means and variability ---- ##

plot_fig7_ppc <- function(measure_name, statistic_name, subtitle, y_label) {
  fig7_language_ppc %>%
    filter(measure == measure_name, statistic == statistic_name) %>%
    ggplot(aes(x = stage)) +
    geom_ribbon(aes(ymin = predicted_q05, ymax = predicted_q95),
                fill = "steelblue", alpha = 0.20) +
    geom_line(aes(y = predicted), colour = "steelblue", linewidth = 0.9) +
    geom_line(aes(y = observed), colour = "black", linewidth = 0.7) +
    geom_point(aes(y = observed), colour = "black", size = 1.5) +
    facet_grid(language ~ time_function) +
    scale_x_continuous(breaks = 1:10) +
    labs(
      title = measure_name, subtitle = subtitle,
      x = "Stage", y = y_label,
      caption = paste(
        "Black: observed; blue: posterior predictive median;",
        "shaded area: 90% predictive interval."
      )
    ) +
    theme_bw()
}

fig7_ppc_trajectory_plots <- map(
  expected_measures, plot_fig7_ppc,
  statistic_name = "Mean", subtitle = "Posterior predictive check: means",
  y_label = "Mean value"
) %>% set_names(expected_measures)

fig7_ppc_variability_plots <- map(
  expected_measures, plot_fig7_ppc,
  statistic_name = "SD", subtitle = "Posterior predictive check: variability",
  y_label = "Between-child standard deviation"
) %>% set_names(expected_measures)

walk(fig7_ppc_trajectory_plots, print)
walk(fig7_ppc_variability_plots, print)


## ---- Calculate conditional residuals ---- ##

fig7_residuals <- imap_dfr(
  fig7_fits,
  function(models, measure_name) {
    
    df <- fig7_datasets[[measure_name]]
    
    imap_dfr(
      models,
      function(fit, time_function) {
        
        mu <- posterior_linpred(
          fit,
          re_formula = NULL,
          transform = FALSE
        )
        
        stopifnot(
          is.matrix(mu),
          ncol(mu) == nrow(df),
          all(is.finite(mu))
        )
        
        df %>%
          mutate(
            time_function = time_function,
            
            observed_log_value = log(value - 1),
            
            fitted_log_value = colMeans(mu),
            
            residual =
              observed_log_value - fitted_log_value
          )
      }
    )
  }
)

stopifnot(
  nrow(fig7_residuals) == 5640L,
  all(is.finite(fig7_residuals$residual))
)


## ---- Visualise conditional residuals by stage ---- ##

fig7_residual_plots <- map(
  expected_measures,
  function(measure_name) {
    
    fig7_residuals %>%
      filter(measure == measure_name) %>%
      ggplot(
        aes(
          x = factor(stage),
          y = residual
        )
      ) +
      
      geom_hline(
        yintercept = 0,
        linetype = "dashed",
        colour = "grey50"
      ) +
      
      geom_boxplot(
        fill = "steelblue",
        alpha = 0.35,
        outlier.size = 1
      ) +
      
      facet_grid(
        language ~ time_function
      ) +
      
      labs(
        title = measure_name,
        subtitle = "Conditional residuals by developmental stage",
        x = "Stage",
        y = "Residual on log(value - 1) scale"
      ) +
      
      theme_bw()
  }
) %>%
  set_names(expected_measures)

walk(fig7_residual_plots, print)

## ---- Visualise conditional residuals against fitted values ---- ##

fig7_residual_fitted_plots <- map(
  expected_measures,
  function(measure_name) {
    
    fig7_residuals %>%
      filter(measure == measure_name) %>%
      ggplot(
        aes(
          x = fitted_log_value,
          y = residual
        )
      ) +
      
      geom_hline(
        yintercept = 0,
        linetype = "dashed",
        colour = "grey50"
      ) +
      
      geom_point(
        colour = "steelblue",
        alpha = 0.5,
        size = 1.3
      ) +
      
      facet_grid(
        language ~ time_function
      ) +
      
      labs(
        title = measure_name,
        subtitle = "Conditional residuals against fitted values",
        x = "Fitted location on log(value - 1) scale",
        y = "Residual on log(value - 1) scale"
      ) +
      
      theme_bw()
  }
) %>%
  set_names(expected_measures)

walk(fig7_residual_fitted_plots, print)


## ---- Inspect lag-1 residual correlations ---- ##

fig7_residual_lag1 <- fig7_residuals %>%
  arrange(
    measure,
    time_function,
    child_id,
    stage
  ) %>%
  group_by(
    measure,
    time_function,
    child_id
  ) %>%
  mutate(
    lagged_residual = lag(residual),
    lagged_stage = lag(stage)
  ) %>%
  ungroup() %>%
  filter(
    !is.na(lagged_residual),
    stage - lagged_stage == 1
  ) %>%
  group_by(
    measure,
    time_function,
    language
  ) %>%
  summarise(
    n_pairs = n(),
    
    lag1_correlation = cor(
      residual,
      lagged_residual
    ),
    
    .groups = "drop"
  )

print(fig7_residual_lag1, n = Inf, width = Inf)

stopifnot(
  nrow(fig7_residual_lag1) == 48L
)

#### ---- 7. Compare developmental predictors ---- ####

## ---- Compute or load initial PSIS-LOO ---- ##

fig7_loo_initial <- load_or_compute(
  file.path(fig7_fit_dir, "fig7_loo_initial.rds"),
  {
    set.seed(1234)
    
    map(fig7_fits, function(models) {
      map(models, ~ loo::loo(.x, cores = 4))
    })
  }
)

# Sample-size-dependent Pareto-k threshold.
stopifnot(n_distinct(fit_checks$n_draws) == 1L)

loo_k_threshold <- min(
  1 - 1 / log10(unique(fit_checks$n_draws)),
  0.7
)


## ---- Compute or load targeted exact LOO ---- ##

# Moment matching was evaluated during model development but
# did not resolve the problematic Pareto-k diagnostics.
# Use exact LOO directly for unreliable PSIS estimates.

fig7_loo <- load_or_compute(
  file.path(fig7_fit_dir, "fig7_loo.rds"),
  {
    set.seed(1234)
    
    imap(fig7_loo_initial, function(models, measure_name) {
      imap(models, function(loo_fit, time_function) {
        
        ids <- loo::pareto_k_ids(
          loo_fit,
          threshold = loo_k_threshold
        )
        
        if (length(ids) == 0L) return(loo_fit)
        
        cat(
          "\nExact LOO:", measure_name, "-", time_function,
          "\nNumber of targeted refits:", length(ids), "\n"
        )
        
        brms::reloo(
          fig7_fits[[measure_name]][[time_function]],
          loo = loo_fit,
          k_threshold = loo_k_threshold,
          chains = 4, cores = 4,
          iter = 4000, warmup = 2000,
          seed = 1234,
          file = NULL
        )
      })
    })
  }
)

## ---- Verify LOO diagnostics ---- ##

fig7_pareto_k <- imap_dfr(fig7_loo, function(models, measure_name) {
  df <- fig7_datasets[[measure_name]]
  
  imap_dfr(models, function(loo_fit, time_function) {
    initial <- fig7_loo_initial[[measure_name]][[time_function]]
    k_initial <- loo::pareto_k_values(initial)
    k <- loo::pareto_k_values(loo_fit)
    exact_ids <- loo::pareto_k_ids(initial, threshold = loo_k_threshold)
    
    stopifnot(
      length(k_initial) == nrow(df), length(k) == nrow(df),
      nrow(loo_fit$pointwise) == nrow(df),
      all(is.finite(loo_fit$pointwise[, "elpd_loo"])),
      all(k[exact_ids] == 0)
    )
    
    df %>%
      select(language, child, child_id, stage, value) %>%
      mutate(
        measure = measure_name,
        time_function = time_function,
        row_id = row_number(),
        pareto_k_initial = k_initial,
        exact_reloo = row_id %in% exact_ids,
        pareto_k = if_else(exact_reloo, NA_real_, k),
        problematic = !exact_reloo &
          (!is.finite(k) | k >= loo_k_threshold),
        .before = 1
      )
  })
})

fig7_loo_diagnostics <- fig7_pareto_k %>%
  group_by(measure, time_function) %>%
  summarise(
    n_observations = n(),
    k_threshold = loo_k_threshold,
    max_pareto_k_initial = max(pareto_k_initial),
    n_problematic_initial = sum(!is.finite(pareto_k_initial) |
                                  pareto_k_initial >= loo_k_threshold),
    n_exact_reloo = sum(exact_reloo),
    max_pareto_k = max(pareto_k, na.rm = TRUE),
    n_problematic = sum(problematic),
    loo_ok = !any(problematic),
    .groups = "drop"
  ) %>%
  mutate(correction = if_else(n_exact_reloo > 0L, "reloo", "none"),
         .after = time_function)

print(fig7_loo_diagnostics, n = Inf, width = Inf)

if (any(fig7_pareto_k$problematic)) {
  fig7_pareto_k %>% filter(problematic) %>% print(n = Inf, width = Inf)
}

stopifnot(
  nrow(fig7_pareto_k) == 5640L,
  nrow(fig7_loo_diagnostics) == 12L,
  all(fig7_loo_diagnostics$n_observations == 470L),
  all(fig7_loo_diagnostics$n_exact_reloo == fig7_loo_diagnostics$n_problematic_initial),
  all(fig7_loo_diagnostics$loo_ok)
)


## ---- Compare developmental predictors ---- ##

fig7_model_comparison <- imap_dfr(fig7_loo, function(models, measure_name) {
  comparison <- loo::loo_compare(models) %>% as.data.frame() %>% as_tibble()
  
  stopifnot(setequal(comparison$model, names(models)))
  
  comparison %>%
    transmute(
      measure = measure_name, time_function = model,
      loo_rank = row_number(), elpd_loo, se_elpd_loo,
      elpd_diff, se_diff, p_loo
    )
}) %>%
  left_join(
    fig7_loo_diagnostics %>%
      select(measure, time_function, correction, n_exact_reloo,
             max_pareto_k, n_problematic, loo_ok),
    by = c("measure", "time_function")
  ) %>%
  left_join(
    fig7_ppc_coverage %>%
      select(measure, time_function, statistic, pct_inside_90) %>%
      pivot_wider(names_from = statistic, values_from = pct_inside_90,
                  names_prefix = "ppc_coverage_"),
    by = c("measure", "time_function")
  ) %>%
  mutate(measure = factor(measure, levels = expected_measures)) %>%
  arrange(measure, loo_rank)

stopifnot(
  nrow(fig7_model_comparison) == 12L,
  !anyNA(fig7_model_comparison),
  all(fig7_model_comparison$loo_ok),
  all(is.finite(fig7_model_comparison$elpd_loo)),
  all(is.finite(fig7_model_comparison$elpd_diff)),
  all(is.finite(fig7_model_comparison$se_diff))
)

## ---- Select developmental models ---- ## 

# NOTE. This selection is done manually by looking at the LOO ranks
fig7_model_selection <- tribble(
  ~measure, ~selected_time_function,
  "MLU (in words)", "linear",
  "MLU (in chunks)", "reciprocal",
  "Word length (in phones)", "logarithmic",
  "Word length (in chunks)", "reciprocal"
)

fig7_model_comparison <- fig7_model_comparison %>%
  left_join(fig7_model_selection, by = "measure") %>%
  mutate(
    measure = factor(measure, levels = expected_measures),
    selected = time_function == selected_time_function
  ) %>%
  arrange(measure, loo_rank)

fig7_selected_models <- map2(
  fig7_model_selection$measure,
  fig7_model_selection$selected_time_function,
  ~ fig7_fits[[.x]][[.y]]
) %>% set_names(fig7_model_selection$measure)

stopifnot(
  setequal(names(fig7_selected_models), expected_measures),
  all(map_lgl(fig7_selected_models, ~ inherits(.x, "brmsfit"))),
  !anyNA(fig7_model_comparison$selected),
  sum(fig7_model_comparison$selected) == 4L,
  all(fig7_model_comparison$loo_rank[fig7_model_comparison$selected] == 1L)
)

print(fig7_model_comparison, n = Inf, width = Inf)
print(fig7_model_selection, n = Inf, width = Inf)


#### ---- 8. Estimate posterior developmental contrasts ---- ####

## ---- Generate posterior expected responses ---- ##

# Population-level expected responses with child-level
# random effects set to zero.

fig7_prediction_grid <- prior_prediction_grid

fig7_prediction_draws <- imap_dfr(
  fig7_selected_models,
  function(fit, measure_name) {
    
    draws <- posterior::as_draws_df(fit)
    
    expected_values <- posterior_epred(
      fit,
      newdata = fig7_prediction_grid,
      re_formula = NA,
      draw_ids = draws$.draw
    )
    
    stopifnot(
      identical(dim(expected_values), c(8000L, 40L)),
      all(is.finite(expected_values)),
      all(expected_values > 1),
      all(draws$.draw == seq_len(8000L))
    )
    
    expand_grid(
      fig7_prediction_grid %>%
        select(language, stage, input_pct),
      
      draws %>%
        as_tibble() %>%
        select(.chain, .iteration, .draw)
    ) %>%
      mutate(
        expected_value = as.vector(expected_values)
      ) %>%
      mutate(
        measure = measure_name,
        .before = 1
      )
  }
) %>%
  left_join(
    fig7_model_selection %>%
      select(measure, selected_time_function),
    by = "measure"
  )

stopifnot(
  nrow(fig7_prediction_grid) == 40L,
  nrow(fig7_prediction_draws) == 1280000L,
  !anyNA(fig7_prediction_draws)
)


## ---- Compute developmental contrasts ---- ##

# Compare the first and final developmental stages
# within each language and posterior draw.
# Positive differences indicate increases;
# negative differences indicate decreases.

fig7_contrast_draws <- fig7_prediction_draws %>%
  filter(stage %in% c(1, 10)) %>%
  select(-input_pct) %>%
  pivot_wider(
    names_from = stage,
    values_from = expected_value,
    names_prefix = "stage"
  ) %>%
  left_join(fig7_hypotheses, by = "measure") %>%
  mutate(
    delta = stage10 - stage1,
    pct_change = 100 * delta / stage1,
    direction_supported = if_else(
      predicted_direction == "increase",
      delta > 0,
      delta < 0
    )
  )

stopifnot(
  nrow(fig7_contrast_draws) == 128000L,
  !anyNA(fig7_contrast_draws),
  all(is.finite(fig7_contrast_draws$delta)),
  all(is.finite(fig7_contrast_draws$pct_change))
)


## ---- Summarise developmental contrasts ---- ##

fig7_language_contrasts <- fig7_contrast_draws %>%
  group_by(
    hypothesis,
    measure,
    language,
    selected_time_function,
    predicted_direction
  ) %>%
  summarise(
    n_draws = n(),
    
    across(
      c(stage1, stage10, delta, pct_change),
      list(
        median = median,
        l95 = ~ unname(quantile(.x, 0.025)),
        u95 = ~ unname(quantile(.x, 0.975))
      ),
      .names = "{.col}_{.fn}"
    ),
    
    p_predicted_direction = mean(direction_supported),
    
    .groups = "drop"
  ) %>%
  left_join(
    fig7_data %>%
      group_by(measure, language) %>%
      summarise(
        n_dyads = n_distinct(child_id),
        n_obs = n(),
        .groups = "drop"
      ),
    by = c("measure", "language")
  ) %>%
  relocate(n_dyads, n_obs, .after = language) %>%
  arrange(hypothesis, language)

print(fig7_language_contrasts, n = Inf, width = Inf)

stopifnot(
  nrow(fig7_language_contrasts) == 16L,
  !anyNA(fig7_language_contrasts),
  all(fig7_language_contrasts$n_draws == 8000L),
  all(fig7_language_contrasts$n_obs ==
        fig7_language_contrasts$n_dyads * 10),
  all(between(
    fig7_language_contrasts$p_predicted_direction,
    0, 1
  ))
)

#### ---- 9. Visualise posterior trajectories ---- ####

## ---- Summarise posterior expected responses ---- ##

fig7_prediction_summary <- fig7_prediction_draws %>%
  group_by(
    measure,
    language,
    stage,
    input_pct,
    selected_time_function
  ) %>%
  summarise(
    n_draws = n(),
    median = median(expected_value),
    lower = unname(quantile(expected_value, 0.025)),
    upper = unname(quantile(expected_value, 0.975)),
    .groups = "drop"
  ) %>%
  mutate(
    measure = factor(measure, levels = expected_measures),
    language = factor(language, levels = expected_languages)
  ) %>%
  arrange(measure, language, stage)

stopifnot(
  nrow(fig7_prediction_summary) == 160L,
  !anyNA(fig7_prediction_summary),
  all(fig7_prediction_summary$n_draws == 8000L),
  all(is.finite(fig7_prediction_summary$median)),
  all(is.finite(fig7_prediction_summary$lower)),
  all(is.finite(fig7_prediction_summary$upper)),
  all(fig7_prediction_summary$lower > 1),
  all(fig7_prediction_summary$lower <=
        fig7_prediction_summary$median),
  all(fig7_prediction_summary$median <=
        fig7_prediction_summary$upper)
)

print(fig7_prediction_summary, n = 20, width = Inf)


## ---- Plot posterior developmental trajectories ---- ##

fig7_language_colours <- c(
  English = "#0072B2",
  German = "#D55E00",
  Mandarin = "#009E73",
  Spanish = "#CC79A7"
)

fig7_language_linetypes <- c(
  English = "solid",
  German = "dashed",
  Mandarin = "dotdash",
  Spanish = "longdash"
)

p_fig7_trajectories <- ggplot(
  fig7_prediction_summary,
  aes(
    x = stage,
    y = median,
    colour = language,
    fill = language,
    linetype = language,
    group = language
  )
) +
  geom_ribbon(
    aes(ymin = lower, ymax = upper),
    alpha = 0.15,
    colour = NA
  ) +
  geom_line(linewidth = 0.9) +
  facet_wrap(
    ~ measure,
    scales = "free_y",
    ncol = 2
  ) +
  scale_colour_manual(
    values = fig7_language_colours
  ) +
  scale_fill_manual(
    values = fig7_language_colours
  ) +
  scale_linetype_manual(
    values = fig7_language_linetypes
  ) +
  scale_x_continuous(
    breaks = expected_stages
  ) +
  labs(
    x = "Stage",
    y = "Expected length",
    colour = "Language",
    fill = "Language",
    linetype = "Language"
  ) +
  guides(fill = "none") +
  theme_bw(base_size = 12) +
  theme(
    legend.position = "bottom",
    legend.key.width = grid::unit(2.2, "cm"),
    legend.key.height = grid::unit(0.5, "cm"),
    panel.grid.minor = element_blank(),
    strip.text = element_text(face = "bold")
  )

print(p_fig7_trajectories)


#### ---- 10. Save results and figures ---- ####

## ---- Create report directory ---- ##

fig7_report_dir <- "objects/fig7/report"

dir.create(
  fig7_report_dir,
  recursive = TRUE,
  showWarnings = FALSE
)


## ---- H1a-H2b: Language-specific developmental contrasts table ---- ##

table_fig7 <- fig7_language_contrasts %>%
  transmute(
    Hypothesis = hypothesis,
    Measure = measure,
    Language = language,
    `N dyads` = n_dyads,
    
    `Expected length: Stage 1` = round(stage1_median, 2),
    `Expected length: Stage 10` = round(stage10_median, 2),
    
    `Change [95% CrI]` = sprintf(
      "%+.3f [%.3f, %.3f]",
      delta_median, delta_l95, delta_u95
    ),
    
    `Percentage change [95% CrI]` = sprintf(
      "%+.1f%% [%.1f%%, %.1f%%]",
      pct_change_median, pct_change_l95, pct_change_u95
    ),
    
    `Predicted direction` = predicted_direction,
    
    `P(predicted direction)` = sprintf("%.3f", p_predicted_direction)
  )

print(table_fig7, n = Inf, width = Inf)

write_csv(
  table_fig7,
  file.path(fig7_report_dir, "fig7_developmental_contrasts.csv")
)


## ---- Save model comparison table ---- ##

write_csv(
  fig7_model_comparison,
  file.path(fig7_report_dir, "fig7_model_comparison.csv")
)


## ---- Main Figure 7: Developmental trajectories ---- ##

ggsave(
  file.path(fig7_report_dir, "fig7_trajectories.png"),
  plot = p_fig7_trajectories,
  width = 10,
  height = 8,
  dpi = 600
)

# Save the figure and its underlying posterior summary data.

saveRDS(
  p_fig7_trajectories,
  file.path(fig7_report_dir, "fig7_trajectories_plot.rds")
)

saveRDS(
  fig7_prediction_summary,
  file.path(fig7_report_dir, "fig7_trajectories_data.rds")
)

## ---- Save additional reporting objects for supplementary materials ---- ##

fig7_reporting_results <- list(
  counts = list(
    n_observations = nrow(fig7_data),
    n_dyads = n_distinct(fig7_data$child_id),
    n_languages = n_distinct(fig7_data$language),
    n_stages = n_distinct(fig7_data$stage),
    n_measures = n_distinct(fig7_data$measure)
  ),
  contrasts = fig7_language_contrasts,
  diagnostics = fig7_diagnostics
)

saveRDS(
  fig7_reporting_results,
  file.path(fig7_report_dir, "fig7_reporting_results.rds")
)
