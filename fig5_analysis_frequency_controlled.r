
# fig5_analysis_frequency_controlled.R
#
# Replication of fig5_analysis.R results, but using a dataset with 
# frequency-controlled bins, and recalculated SF values.
#
# H1: Sufficient frequency thresholds decrease across developmental
#     stages at each bin of each CDS measure, pooling across languages.
#
# H2: Developmental reductions are also observed within each language,
#     across the bins of each CDS measure.
#
# H3: The magnitude of developmental reductions differs between bins
#     of each CDS measure, pooling across languages.

library(tidyverse)
library(readxl)
library(brms)
library(cmdstanr)

#### ---- 1. Import data ---- ####

data <- read_excel(
  "objects/fig5/residualisation/Fig 5 WL paper data frequency controlled.xlsx"
)

glimpse(data)

stopifnot(
  nrow(data) == 4230L,
  ncol(data) == 7L,
  sum(!is.na(data$child_sufficient_frequency)) == 3557L,
  sum(is.na(data$child_sufficient_frequency)) == 673L
)


#### ---- 2. Validate frequency-controlled data ---- ####

# Inspect sample size and sufficient frequency.
cat("Range of n_sample:", range(data$n_sample), "\n")
cat("Zero-size samples:", sum(data$n_sample == 0), "\n")
cat("Range of defined SF:",
    range(data$child_sufficient_frequency, na.rm = TRUE), "\n")

## ---- Validate variables ---- ##

required_cols <- c(
  "child", "stage", "measure", "bin", "language",
  "n_sample", "child_sufficient_frequency"
)

expected_measures <- c(
  "MLU", "Word length", "Neighbourhood",
  "Concreteness", "Valence", "Arousal"
)

expected_languages <- c(
  "English", "German", "Mandarin", "Spanish"
)

expected_bins <- c("Low", "Medium", "High")

stopifnot(
  all(required_cols %in% names(data)),
  !anyNA(data[setdiff(required_cols, "child_sufficient_frequency")]),
  is.numeric(data$stage),
  all(data$stage %in% 1:5),
  setequal(unique(data$measure), expected_measures),
  setequal(unique(data$bin), expected_bins),
  setequal(unique(data$language), expected_languages),
  all(nzchar(trimws(as.character(data$child)))),
  is.numeric(data$n_sample),
  all(is.finite(data$n_sample)),
  all(data$n_sample >= 0),
  all(data$n_sample == floor(data$n_sample)),
  is.numeric(data$child_sufficient_frequency),
  all(is.finite(data$child_sufficient_frequency) |
        is.na(data$child_sufficient_frequency)),
  all(data$child_sufficient_frequency > 0, na.rm = TRUE),
  all(data$child_sufficient_frequency ==
        floor(data$child_sufficient_frequency), na.rm = TRUE)
)

stopifnot(
  !any(data$n_sample == 0 &
         !is.na(data$child_sufficient_frequency))
)


## ---- Check duplicates ---- ##

key_cols <- c(
  "language", "child", "stage", "measure", "bin"
)

duplicates <- data %>%
  count(across(all_of(key_cols))) %>%
  filter(n > 1)

print(duplicates)

stopifnot(nrow(duplicates) == 0)


## ---- Check number of children per language ---- ##

child_counts <- data %>%
  distinct(language, child) %>%
  count(language, name = "n_children")

print(child_counts)

expected_children <- tibble(
  language = expected_languages,
  expected = c(21, 8, 11, 7)
)

child_check <- expected_children %>%
  left_join(child_counts, by = "language")

stopifnot(
  all(child_check$n_children == child_check$expected)
)


## ---- Check observations and SF coverage ---- ##

dataset_summary <- tibble(
  metric = c(
    "Total observations",
    "Defined SF thresholds",
    "Undefined SF thresholds"
  ),
  expected = c(4230, 3557, 673),
  observed = c(
    nrow(data),
    sum(!is.na(data$child_sufficient_frequency)),
    sum(is.na(data$child_sufficient_frequency))
  )
) %>%
  mutate(matches = expected == observed)

print(dataset_summary, n = Inf)

stopifnot(all(dataset_summary$matches))


## ---- Check expected combinations ---- ##

# Each child contributes 5 stages x 6 measures x 3 bins.
children <- data %>%
  distinct(language, child)

expected_grid <- tidyr::crossing(
  children,
  stage = 1:5,
  measure = expected_measures,
  bin = expected_bins
)

missing_combinations <- expected_grid %>%
  anti_join(data, by = key_cols)

stopifnot(nrow(missing_combinations) == 0)

cat("Expected combinations:", nrow(expected_grid), "\n")
cat("Observed combinations:", nrow(data), "\n")
cat("Absent combinations:", nrow(missing_combinations), "\n")


## ---- Check SF coverage by language, measure and bin ---- ##

coverage <- data %>%
  group_by(language, measure, bin) %>%
  summarise(
    n_children = n_distinct(child),
    n_observations = n(),
    n_defined = sum(!is.na(child_sufficient_frequency)),
    .groups = "drop"
  )

print(coverage, n = Inf)

stopifnot(nrow(coverage) == 72L)



#### ---- 3. Explore data and NAs ---- ####

## ---- Check number of defined SF values in each stage ---- ##

availability_by_stage <- data %>%
  group_by(language, measure, bin, stage) %>%
  summarise(
    n_observations = n(),
    n_defined = sum(!is.na(child_sufficient_frequency)),
    pct_defined = 100 * mean(!is.na(child_sufficient_frequency)),
    median_n_sample = median(n_sample),
    .groups = "drop"
  )

# Print cases with fewer than 50% of SF values defined.
availability_by_stage %>%
  filter(pct_defined < 50) %>%
  arrange(pct_defined) %>%
  print(n = Inf)


## ---- Missing SF values at each measure, bin and stage ---- ##

missing_by_stage <- data %>%
  group_by(measure, bin, stage) %>%
  summarise(
    n = n(),
    n_missing = sum(is.na(child_sufficient_frequency)),
    pct_missing = 100 * mean(is.na(child_sufficient_frequency)),
    median_n_sample = median(n_sample),
    .groups = "drop"
  )

print(missing_by_stage, n = Inf)

p_missing <- ggplot(
  missing_by_stage,
  aes(x = stage, y = pct_missing, colour = bin)
) +
  geom_line(linewidth = 0.8) +
  geom_point(size = 1.5) +
  facet_wrap(~ measure) +
  scale_x_continuous(breaks = 1:5) +
  labs(
    x = "Stage",
    y = "Undefined SF (%)",
    colour = "Bin"
  ) +
  theme_bw()

print(p_missing)


## ---- Relation between sample size and NAs ---- ##

sample_summary <- data %>%
  mutate(missing = is.na(child_sufficient_frequency)) %>%
  group_by(missing) %>%
  summarise(
    n = n(),
    median_n_sample = median(n_sample),
    q25 = unname(quantile(n_sample, 0.25)),
    q75 = unname(quantile(n_sample, 0.75)),
    .groups = "drop"
  )

print(sample_summary)

p_sample_missing <- data %>%
  mutate(
    missing = if_else(
      is.na(child_sufficient_frequency),
      "Undefined SF", "Defined SF"
    )
  ) %>%
  ggplot(aes(x = missing, y = n_sample)) +
  geom_boxplot() +
  scale_y_log10() +
  labs(
    x = NULL,
    y = "Word types (log scale)"
  ) +
  theme_bw()

print(p_sample_missing)


## ---- Check extreme SF values ---- ##

high_sf <- data %>%
  filter(
    !is.na(child_sufficient_frequency),
    child_sufficient_frequency > 30
  ) %>%
  group_by(measure, bin) %>%
  summarise(
    n_above_30 = n(),
    median_n_sample = median(n_sample),
    max_sf = max(child_sufficient_frequency),
    .groups = "drop"
  )

print(high_sf, n = Inf)


## ---- Summary of observed SF trajectories ---- ##

stage_summary <- data %>%
  group_by(measure, bin, stage) %>%
  summarise(
    n_defined = sum(!is.na(child_sufficient_frequency)),
    median_sf = median(child_sufficient_frequency, na.rm = TRUE),
    q25_sf = unname(quantile(
      child_sufficient_frequency, 0.25, na.rm = TRUE
    )),
    q75_sf = unname(quantile(
      child_sufficient_frequency, 0.75, na.rm = TRUE
    )),
    .groups = "drop"
  ) %>%
  mutate(
    measure = factor(measure, levels = expected_measures),
    bin = factor(bin, levels = expected_bins)
  )

# First and final developmental stages.
stage_summary %>%
  filter(stage %in% c(1, 5)) %>%
  select(measure, bin, stage, n_defined, median_sf, q25_sf, q75_sf) %>%
  print(n = Inf)


## ---- Plot observed SF trajectories ---- ##

# Split individual trajectories at undefined thresholds.
trajectory_data <- data %>%
  arrange(language, child, measure, bin, stage) %>%
  group_by(language, child, measure, bin) %>%
  mutate(
    segment = cumsum(is.na(child_sufficient_frequency))
  ) %>%
  ungroup() %>%
  filter(!is.na(child_sufficient_frequency)) %>%
  mutate(
    measure = factor(measure, levels = expected_measures),
    bin = factor(bin, levels = expected_bins)
  )

p_fig5_exploratory <- ggplot() +
  geom_line(
    data = trajectory_data,
    aes(
      x = stage,
      y = child_sufficient_frequency,
      group = interaction(language, child, segment)
    ),
    colour = "grey65",
    alpha = 0.3
  ) +
  geom_line(
    data = stage_summary,
    aes(x = stage, y = median_sf),
    linewidth = 0.9
  ) +
  geom_point(
    data = stage_summary,
    aes(x = stage, y = median_sf),
    size = 1.5
  ) +
  facet_grid(bin ~ measure) +
  scale_x_continuous(breaks = 1:5) +
  scale_y_log10() +
  labs(
    x = "Stage",
    y = "Sufficient frequency (log scale)"
  ) +
  theme_bw()

print(p_fig5_exploratory)

## ---- Inspect largest SF values ---- ##

data %>%
  filter(!is.na(child_sufficient_frequency)) %>%
  slice_max(
    child_sufficient_frequency,
    n = 10,
    with_ties = FALSE
  ) %>%
  select(
    language, child, stage, measure, bin,
    n_sample, child_sufficient_frequency
  ) %>%
  print(n = Inf)



#### ---- 4. Prepare data for modelling ---- ####

## ---- Create variables for statistical model ---- ##

fig5_data <- data %>%
  mutate(
    language = factor(language, levels = expected_languages),
    measure = factor(measure, levels = expected_measures),
    bin = factor(bin, levels = expected_bins),
    
    # Unique child identifiers across languages.
    child_id = interaction(language, child, drop = TRUE),
    
    # Unique child-by-bin identifiers within each measure.
    child_bin_id = interaction(child_id, bin, drop = TRUE),
    
    # Stage 1 = -0.5; stage 3 = 0; stage 5 = 0.5.
    stage_c = (stage - 3) / 4
  )


## ---- Exclude entries with undefined SF values ---- ##

fig5_model_data <- fig5_data %>%
  filter(!is.na(child_sufficient_frequency)) %>%
  mutate(
    # Recode SF to be zero-indexed.
    sf_minus1 = as.integer(child_sufficient_frequency - 1)
  ) %>%
  droplevels()


## ---- Dataset validation ---- ##

stopifnot(
  nrow(fig5_data) == 4230L,
  nrow(fig5_model_data) == 3557L,
  n_distinct(fig5_data$child_id) == 47L,
  setequal(
    unique(fig5_data$stage_c),
    c(-0.5, -0.25, 0, 0.25, 0.5)
  ),
  all(fig5_model_data$sf_minus1 >= 0),
  all(fig5_model_data$sf_minus1 ==
        floor(fig5_model_data$sf_minus1))
)

glimpse(fig5_model_data)


## ---- Create a separate dataset for each measure ---- ##

fig5_datasets <- split(
  fig5_model_data,
  fig5_model_data$measure,
  drop = TRUE
) %>%
  map(droplevels)

stopifnot(
  length(fig5_datasets) == 6L,
  setequal(names(fig5_datasets), expected_measures),
  sum(map_int(fig5_datasets, nrow)) == 3557L
)

# Number of defined SF values in each dataset.
map_int(fig5_datasets, nrow)

# Check child numbers in each dataset.
map_int(
  fig5_datasets,
  ~ n_distinct(.x$child_id)
)


## ---- Recheck SF, child, and stage coverage ---- ##

model_coverage <- fig5_model_data %>%
  group_by(measure, language, bin) %>%
  summarise(
    n_defined = n(),
    n_children = n_distinct(child_id),
    n_stages = n_distinct(stage),
    .groups = "drop"
  )

print(model_coverage, n = Inf)

# All levels should have at least one SF value.
stopifnot(nrow(model_coverage) == 72L)

# Identify any levels without defined SF values across all stages.
model_coverage %>%
  filter(n_stages < 5) %>%
  print(n = Inf)



#### ---- 5. Specify statistical models ---- ####

## ---- Define model ---- ##

fig5_formula <- bf(
  sf_minus1 ~ stage_c * bin * language +
    (1 | child_id) +
    (1 + stage_c | child_bin_id)
)

fig5_family <- negbinomial(link = "log")


## ---- Inspect fixed-effect design matrices ---- ##

design_checks <- imap_dfr(
  fig5_datasets,
  function(df, measure_name) {
    
    X <- model.matrix(
      ~ stage_c * bin * language,
      data = df
    )
    
    tibble(
      measure = measure_name,
      n_observations = nrow(df),
      n_coefficients = ncol(X),
      matrix_rank = qr(X)$rank,
      n_children = n_distinct(df$child_id),
      n_child_bins = n_distinct(df$child_bin_id)
    )
  }
)

print(design_checks, n = Inf)

# Matrices must have full rank.
stopifnot(
  all(design_checks$n_coefficients == 24L),
  all(design_checks$matrix_rank ==
        design_checks$n_coefficients),
  all(design_checks$n_children == 47L)
)


## ---- Check number of stages per child bin ---- ##

child_bin_coverage <- imap_dfr(
  fig5_datasets,
  function(df, measure_name) {
    
    df %>%
      count(child_bin_id, name = "n_stages") %>%
      summarise(
        n_child_bins = n(),
        min_stages = min(n_stages),
        median_stages = median(n_stages),
        n_one_stage = sum(n_stages == 1),
        n_one_or_two_stage = sum(n_stages <= 2)
      ) %>%
      mutate(measure = measure_name, .before = 1)
  }
)

print(child_bin_coverage, n = Inf)


## ---- Define priors ---- ##

# Weakly informative priors.
fig5_priors <- c(
  set_prior("normal(log(7), 0.7)", class = "Intercept"),
  set_prior("normal(0, 0.5)", class = "b"),
  set_prior("exponential(4)", class = "sd"),
  set_prior("lkj(2)", class = "cor"),
  set_prior("lognormal(log(5), 1)", class = "shape")
)


## ---- Validate priors ---- ##

iwalk(fig5_datasets, function(df, measure_name) {
  
  validate_prior(
    prior = fig5_priors,
    formula = fig5_formula,
    data = df,
    family = fig5_family
  )
  
  cat("Priors validated:", measure_name, "\n")
})


## ---- Define model cache directory ---- ##

fig5_fit_dir <- "objects/fig5/model_fits/frequency_controlled"

dir.create(
  fig5_fit_dir,
  recursive = TRUE,
  showWarnings = FALSE
)


## ---- Fit prior-only models ---- ##

fig5_prior_models <- imap(
  fig5_datasets,
  function(df, measure_name) {
    
    model_name <- gsub(
      "[^a-z0-9]+", "_",
      tolower(measure_name)
    )
    
    brm(
      formula = fig5_formula,
      data = df,
      family = fig5_family,
      prior = fig5_priors,
      sample_prior = "only",
      backend = "cmdstanr",
      chains = 4,
      cores = 4,
      seed = 1234,
      refresh = 0,
      file = file.path(
        fig5_fit_dir,
        paste0(model_name, "_prior_only")
      ),
      file_refit = "on_change"
    )
  }
)


## ---- Summarise prior predictive checks ---- ##

set.seed(1234)

fig5_prior_checks <- imap_dfr(
  fig5_prior_models,
  function(fit, measure_name) {
    
    simulated_sf <- posterior_predict(
      fit, ndraws = 400
    ) + 1
    
    observed_sf <- fig5_datasets[[measure_name]]$
      child_sufficient_frequency
    
    simulated_medians <- apply(simulated_sf, 1, median)
    simulated_maxima <- apply(simulated_sf, 1, max)
    
    tibble(
      measure = measure_name,
      
      observed_median = median(observed_sf),
      prior_median = median(simulated_medians),
      
      observed_max = max(observed_sf),
      
      # 95th percentile of simulated dataset maxima.
      prior_max_q95 = unname(
        quantile(simulated_maxima, 0.95)
      ),
      
      # Proportion of simulated datasets with a maximum SF
      # at least as large as the observed maximum.
      prior_pr_max_ge_observed = mean(
        simulated_maxima >= max(observed_sf)
      ),
      
      # Percentage of observed SF values equal to 1.
      observed_pct_sf1 = 100 * mean(observed_sf == 1),
      
      # Median percentage of SF = 1 across simulated datasets.
      prior_median_pct_sf1 = 100 * median(
        rowMeans(simulated_sf == 1)
      )
    )
  }
)

print(fig5_prior_checks, n = Inf, width = Inf)


## ---- Visualise prior predictive distributions ---- ##

fig5_prior_plots <- imap(
  fig5_prior_models,
  function(fit, measure_name) {
    
    pp_check(
      fit,
      type = "dens_overlay",
      ndraws = 30
    ) +
      scale_x_continuous(trans = "log1p") +
      labs(
        title = paste0(
          measure_name, ": Prior predictive check"
        ),
        x = "SF minus 1 (log1p scale)"
      ) +
      theme_bw()
  }
)

walk(fig5_prior_plots, print)



#### ---- 6. Fit and diagnose Bayesian models ---- ####

## ---- Fit all six models ---- ##

fig5_fits <- imap(
  fig5_datasets,
  function(df, measure_name) {
    
    model_name <- gsub(
      "[^a-z0-9]+", "_",
      tolower(measure_name)
    )
    
    brm(
      formula = fig5_formula,
      data = df,
      family = fig5_family,
      prior = fig5_priors,
      sample_prior = "no",
      backend = "cmdstanr",
      chains = 4,
      cores = 4,
      iter = 6000,
      warmup = 2000,
      seed = 1234,
      init = if (measure_name == "MLU") 0 else "random",
      control = list(adapt_delta = 0.95),
      refresh = 200,
      file = file.path(
        fig5_fit_dir,
        paste0(model_name, "_posterior")
      ),
      file_refit = "on_change"
    )
  }
)


## ---- Model summaries ---- ##

iwalk(fig5_fits, function(fit, measure) {
  
  cat("\n\n==========", measure, "==========\n")
  
  print(summary(fit))
})


## ---- Sampler and convergence diagnostics ---- ##

fig5_diagnostics <- imap_dfr(
  fig5_fits,
  function(fit, measure) {
    
    nuts <- brms::nuts_params(fit) %>%
      arrange(Chain, Parameter, Iteration) %>%
      group_by(Chain) %>%
      summarise(
        divergences = sum(
          Value[Parameter == "divergent__"]
        ),
        
        treedepth_hits = sum(
          Value[Parameter == "treedepth__"] >= 10
        ),
        
        ebfmi = {
          energy <- Value[Parameter == "energy__"]
          mean(diff(energy)^2) / var(energy)
        },
        
        .groups = "drop"
      )
    
    pars <- posterior::summarise_draws(
      posterior::as_draws_array(fit),
      rhat = posterior::rhat,
      ess_bulk = posterior::ess_bulk,
      ess_tail = posterior::ess_tail
    )
    
    tibble(
      measure = measure,
      max_rhat = max(pars$rhat, na.rm = TRUE),
      min_bulk_ess = min(pars$ess_bulk, na.rm = TRUE),
      min_tail_ess = min(pars$ess_tail, na.rm = TRUE),
      divergences = sum(nuts$divergences),
      treedepth_hits = sum(nuts$treedepth_hits),
      min_ebfmi = min(nuts$ebfmi)
    )
  }
)

print(fig5_diagnostics, n = Inf, width = Inf)



## ---- Posterior predictive simulations ---- ##

set.seed(1234)

fig5_yrep <- map(
  fig5_fits,
  ~ posterior_predict(.x, ndraws = 400) + 1
)


## ---- Overall posterior predictive checks ---- ##

fig5_ppc_summary <- imap_dfr(
  fig5_yrep,
  function(yrep, measure) {
    
    observed <- fig5_datasets[[measure]]$
      child_sufficient_frequency
    
    maxima <- apply(yrep, 1, max)
    
    tibble(
      measure = measure,
      
      observed_median = median(observed),
      
      predicted_median = median(
        apply(yrep, 1, median)
      ),
      
      observed_p95 = unname(
        quantile(observed, 0.95)
      ),
      
      predicted_p95 = median(
        apply(yrep, 1, quantile, probs = 0.95)
      ),
      
      observed_max = max(observed),
      
      predicted_max = median(maxima),
      
      pr_max_ge_observed = mean(
        maxima >= max(observed)
      ),
      
      observed_pct_sf1 = 100 * mean(observed == 1),
      
      # Median percentage of SF = 1 across simulated datasets.
      predicted_pct_sf1 = 100 * median(
        rowMeans(yrep == 1)
      ),
      
      # Proportion of simulated datasets containing no SF = 1 values.
      pr_no_sf1 = mean(
        rowSums(yrep == 1) == 0
      )
    )
  }
)

print(fig5_ppc_summary, n = Inf, width = Inf)


## ---- Language-specific developmental checks ---- ##

fig5_language_ppc <- imap_dfr(
  fig5_datasets,
  function(df, measure) {
    
    yrep <- fig5_yrep[[measure]]
    
    df %>%
      mutate(row_id = row_number()) %>%
      group_by(language, bin, stage) %>%
      summarise(
        n_defined = n(),
        observed_median = median(
          child_sufficient_frequency
        ),
        row_ids = list(row_id),
        .groups = "drop"
      ) %>%
      mutate(
        intervals = map(row_ids, function(idx) {
          
          simulated <- apply(
            yrep[, idx, drop = FALSE],
            1,
            median
          )
          
          unname(
            quantile(simulated, c(0.05, 0.5, 0.95))
          )
        }),
        
        predicted_q05 = map_dbl(
          intervals, ~ .x[1]
        ),
        
        predicted_median = map_dbl(
          intervals, ~ .x[2]
        ),
        
        predicted_q95 = map_dbl(
          intervals, ~ .x[3]
        ),
        
        outside_90 =
          observed_median < predicted_q05 |
          observed_median > predicted_q95
      ) %>%
      select(-row_ids, -intervals) %>%
      mutate(measure = measure, .before = 1)
  }
)

## ---- Summarise developmental PPC coverage ---- ##

fig5_language_ppc %>%
  group_by(measure) %>%
  summarise(
    n_cells = n(),
    n_outside_90 = sum(outside_90),
    min_n_defined = min(n_defined),
    .groups = "drop"
  ) %>%
  print(n = Inf)

stopifnot(nrow(fig5_language_ppc) == 360L)

fig5_language_ppc %>%
  filter(outside_90) %>%
  select(
    measure, language, bin, stage,
    n_defined, observed_median,
    predicted_q05, predicted_median, predicted_q95
  ) %>%
  print(n = Inf, width = Inf)


## ---- Posterior predictive plots ---- ##

walk(names(fig5_fits), function(measure) {
  
  # Overall distribution.
  print(
    pp_check(
      fig5_fits[[measure]],
      type = "dens_overlay",
      ndraws = 30
    ) +
      scale_x_continuous(trans = "log1p") +
      labs(
        title = paste(
          measure, ": Posterior predictive check"
        ),
        x = "SF minus 1 (log1p scale)"
      ) +
      theme_bw()
  )
  
  # Language-specific developmental trajectories.
  print(
    fig5_language_ppc %>%
      filter(.data$measure == .env$measure) %>%
      ggplot(aes(x = stage)) +
      
      geom_ribbon(
        aes(
          ymin = predicted_q05,
          ymax = predicted_q95,
          fill = "90% predictive interval"
        ),
        alpha = 0.4
      ) +
      
      geom_line(
        aes(
          y = predicted_median,
          colour = "Predicted median"
        ),
        linewidth = 0.8
      ) +
      
      geom_line(
        aes(
          y = observed_median,
          colour = "Observed median"
        ),
        linewidth = 0.8
      ) +
      
      geom_point(
        aes(
          y = observed_median,
          colour = "Observed median"
        ),
        size = 1.2
      ) +
      
      facet_grid(language ~ bin) +
      
      scale_x_continuous(breaks = 1:5) +
      
      scale_colour_manual(
        name = NULL,
        values = c(
          "Observed median" = "black",
          "Predicted median" = "steelblue"
        )
      ) +
      
      scale_fill_manual(
        name = NULL,
        values = c(
          "90% predictive interval" = "lightblue"
        )
      ) +
      
      guides(
        fill = guide_legend(order = 1),
        colour = guide_legend(order = 2)
      ) +
      
      labs(
        title = paste0(
          measure,
          ": Posterior predictive check of SF trajectories"
        ),
        x = "Stage",
        y = "Median sufficient frequency"
      ) +
      
      theme_bw() +
      
      theme(
        legend.position = "bottom"
      )
  )
})


#### ---- 7. Evaluate H1: Pooled developmental slopes ---- ####

## ---- Create prediction grid ---- ##

fig5_prediction_grid <- tidyr::expand_grid(
  language = factor(
    expected_languages, levels = expected_languages
  ),
  bin = factor(expected_bins, levels = expected_bins),
  stage = c(1L, 5L)
) %>%
  mutate(stage_c = (stage - 3) / 4)


## ---- Extract population-level posterior draws ---- ##

fig5_eta_draws <- map(
  fig5_fits,
  ~ posterior_linpred(
    .x,
    newdata = fig5_prediction_grid,
    re_formula = NA,
    transform = FALSE
  )
)


## ---- Compute draw-wise pooled effects ---- ##

fig5_h1_draws <- imap_dfr(
  fig5_eta_draws,
  function(eta, measure_name) {
    
    map_dfr(expected_bins, function(bin_name) {
      
      idx1 <- which(
        fig5_prediction_grid$bin == bin_name &
          fig5_prediction_grid$stage == 1
      )
      
      idx5 <- which(
        fig5_prediction_grid$bin == bin_name &
          fig5_prediction_grid$stage == 5
      )
      
      # Equal-weighted slope across the four languages.
      pooled_slope <- rowMeans(
        eta[, idx5, drop = FALSE] -
          eta[, idx1, drop = FALSE]
      )
      
      # Equal-weighted expected SF at stages 1 and 5.
      pooled_sf1 <- 1 + rowMeans(
        exp(eta[, idx1, drop = FALSE])
      )
      
      pooled_sf5 <- 1 + rowMeans(
        exp(eta[, idx5, drop = FALSE])
      )
      
      tibble(
        measure = measure_name,
        bin = bin_name,
        slope_draws = list(pooled_slope),
        sf1_draws = list(pooled_sf1),
        sf5_draws = list(pooled_sf5),
        reduction_draws = list(
          100 * (1 - pooled_sf5 / pooled_sf1)
        )
      )
    })
  }
)

stopifnot(nrow(fig5_h1_draws) == 18L)


## ---- Summarise H1 posterior distributions ---- ##

q025 <- function(x) unname(quantile(x, 0.025))
q975 <- function(x) unname(quantile(x, 0.975))

fig5_h1_results <- fig5_h1_draws %>%
  transmute(
    measure,
    bin,
    
    slope = map_dbl(slope_draws, median),
    slope_lower = map_dbl(slope_draws, q025),
    slope_upper = map_dbl(slope_draws, q975),
    
    p_decrease = map_dbl(
      slope_draws, ~ mean(.x < 0)
    ),
    
    sf_stage1 = map_dbl(sf1_draws, median),
    sf_stage5 = map_dbl(sf5_draws, median),
    
    pct_reduction = map_dbl(reduction_draws, median),
    reduction_lower = map_dbl(reduction_draws, q025),
    reduction_upper = map_dbl(reduction_draws, q975)
  )

print(
  fig5_h1_results,
  n = Inf,
  width = Inf
)


#### ---- 8. Evaluate H2: Language-specific developmental slopes ---- ####

## ---- Compute language-specific posterior effects ---- ##

idx1 <- which(fig5_prediction_grid$stage == 1)
idx5 <- which(fig5_prediction_grid$stage == 5)

fig5_h2_draws <- imap_dfr(
  fig5_eta_draws,
  function(eta, measure_name) {
    
    map_dfr(seq_along(idx1), function(i) {
      
      sf1 <- 1 + exp(eta[, idx1[i]])
      sf5 <- 1 + exp(eta[, idx5[i]])
      
      tibble(
        measure = measure_name,
        
        language = as.character(
          fig5_prediction_grid$language[idx1[i]]
        ),
        
        bin = as.character(
          fig5_prediction_grid$bin[idx1[i]]
        ),
        
        slope_draws = list(
          eta[, idx5[i]] - eta[, idx1[i]]
        ),
        
        sf1_draws = list(sf1),
        sf5_draws = list(sf5),
        
        reduction_draws = list(
          100 * (1 - sf5 / sf1)
        )
      )
    })
  }
)

stopifnot(nrow(fig5_h2_draws) == 72L)


## ---- Summarise H2 posterior distributions ---- ##

fig5_h2_results <- fig5_h2_draws %>%
  transmute(
    measure,
    language,
    bin,
    
    slope = map_dbl(slope_draws, median),
    slope_lower = map_dbl(slope_draws, q025),
    slope_upper = map_dbl(slope_draws, q975),
    
    p_decrease = map_dbl(
      slope_draws, ~ mean(.x < 0)
    ),
    
    sf_stage1 = map_dbl(sf1_draws, median),
    sf_stage5 = map_dbl(sf5_draws, median),
    
    pct_reduction = map_dbl(reduction_draws, median),
    reduction_lower = map_dbl(reduction_draws, q025),
    reduction_upper = map_dbl(reduction_draws, q975)
  ) %>%
  left_join(
    availability_by_stage %>%
      filter(stage == 5) %>%
      select(
        measure,
        language,
        bin,
        n_defined_stage5 = n_defined,
        pct_defined_stage5 = pct_defined
      ),
    by = c("measure", "language", "bin")
  )

print(fig5_h2_results, n = Inf, width = Inf)


#### ---- 9. Evaluate H3: Pooled between-bin slope contrasts ---- ####

## ---- Compute draw-wise slope contrasts ---- ##

fig5_h3_draws <- map_dfr(
  expected_measures,
  function(measure_name) {
    
    df <- fig5_h1_draws %>%
      filter(measure == measure_name)
    
    stopifnot(setequal(df$bin, expected_bins))
    
    slopes <- setNames(df$slope_draws, df$bin)
    
    tibble(
      measure = measure_name,
      
      contrast = c(
        "Low - Medium",
        "Low - High",
        "Medium - High"
      ),
      
      contrast_draws = list(
        slopes[["Low"]] - slopes[["Medium"]],
        slopes[["Low"]] - slopes[["High"]],
        slopes[["Medium"]] - slopes[["High"]]
      )
    )
  }
)

stopifnot(nrow(fig5_h3_draws) == 18L)


## ---- Summarise H3 posterior distributions ---- ##

fig5_h3_results <- fig5_h3_draws %>%
  transmute(
    measure,
    contrast,
    
    estimate = map_dbl(contrast_draws, median),
    lower = map_dbl(contrast_draws, q025),
    upper = map_dbl(contrast_draws, q975),
    
    p_negative = map_dbl(
      contrast_draws, ~ mean(.x < 0)
    ),
    
    p_positive = map_dbl(
      contrast_draws, ~ mean(.x > 0)
    )
  )

print(fig5_h3_results, n = Inf, width = Inf)


#### ---- 10. Visualise Figure 5 developmental trajectories ---- ####

## ---- Create five-stage prediction grid ---- ##

fig5_trajectory_grid <- tidyr::expand_grid(
  language = factor(
    expected_languages, levels = expected_languages
  ),
  bin = factor(expected_bins, levels = expected_bins),
  stage = 1:5
) %>%
  mutate(stage_c = (stage - 3) / 4)


## ---- Extract posterior expected SF ---- ##

fig5_trajectory_draws <- map(
  fig5_fits,
  ~ 1 + posterior_epred(
    .x,
    newdata = fig5_trajectory_grid,
    re_formula = NA
  )
)


## ---- Summarise pooled trajectories ---- ##

fig5_trajectory_pooled <- imap_dfr(
  fig5_trajectory_draws,
  function(sf, measure_name) {
    
    map_dfr(expected_bins, function(bin_name) {
      
      map_dfr(1:5, function(stage_i) {
        
        idx <- which(
          fig5_trajectory_grid$bin == bin_name &
            fig5_trajectory_grid$stage == stage_i
        )
        
        stopifnot(length(idx) == 4L)
        
        # Equal-weighted expected SF across languages.
        pooled_sf <- rowMeans(sf[, idx, drop = FALSE])
        
        tibble(
          measure = measure_name,
          bin = bin_name,
          stage = stage_i,
          median_sf = median(pooled_sf),
          lower = q025(pooled_sf),
          upper = q975(pooled_sf)
        )
      })
    })
  }
) %>%
  mutate(
    measure = factor(measure, levels = expected_measures),
    bin = factor(bin, levels = expected_bins)
  )


## ---- Summarise language-specific trajectories ---- ##

fig5_trajectory_language <- imap_dfr(
  fig5_trajectory_draws,
  function(sf, measure_name) {
    
    fig5_trajectory_grid %>%
      mutate(
        measure = factor(
          measure_name, levels = expected_measures
        ),
        median_sf = apply(sf, 2, median),
        lower = apply(sf, 2, q025),
        upper = apply(sf, 2, q975)
      )
  }
)


stopifnot(
  nrow(fig5_trajectory_pooled) == 90L,
  nrow(fig5_trajectory_language) == 360L
)


## ---- Check consistency with H1 endpoint estimates ---- ##

stopifnot(
  isTRUE(all.equal(
    fig5_trajectory_pooled$median_sf[
      fig5_trajectory_pooled$stage == 1
    ],
    fig5_h1_results$sf_stage1,
    tolerance = 1e-6
  )),
  
  isTRUE(all.equal(
    fig5_trajectory_pooled$median_sf[
      fig5_trajectory_pooled$stage == 5
    ],
    fig5_h1_results$sf_stage5,
    tolerance = 1e-6
  ))
)


## ---- Define consistent bin colours and line types ---- ##

fig5_bin_colours <- c(
  Low = "#0072B2",
  Medium = "#E69F00",
  High = "#009E73"
)

fig5_bin_linetypes <- c(
  Low = "solid",
  Medium = "dashed",
  High = "dotdash"
)


## ---- Main Figure 5: pooled developmental trajectories ---- ##

p_fig5_pooled <- ggplot(
  fig5_trajectory_pooled,
  aes(x = stage, y = median_sf, colour = bin, group = bin)
) +
  geom_ribbon(
    aes(ymin = lower, ymax = upper, fill = bin),
    alpha = 0.18,
    colour = NA,
    show.legend = FALSE
  ) +
  geom_line(aes(linetype = bin), linewidth = 0.9) +
  geom_point(size = 1.5, show.legend = FALSE) +
  facet_wrap(~ measure, ncol = 3) +
  scale_x_continuous(breaks = 1:5) +
  scale_colour_manual(
    name = "Bin",
    values = fig5_bin_colours
  ) +
  scale_linetype_manual(
    name = "Bin",
    values = fig5_bin_linetypes
  ) +
  scale_fill_manual(
    values = fig5_bin_colours,
    guide = "none"
  ) +
  labs(
    x = "Stage",
    y = "Expected sufficient frequency"
  ) +
  theme_bw(base_size = 14) +
  theme(
    strip.text = element_text(size = 16),
    axis.title = element_text(size = 16),
    axis.text = element_text(size = 13),
    legend.title = element_text(size = 14),
    legend.text = element_text(size = 13),
    legend.position = "bottom",
    legend.key.width = grid::unit(2.2, "cm"),
    legend.key.height = grid::unit(0.5, "cm")
  )

print(p_fig5_pooled)


## ---- Supplementary language-specific trajectories ---- ##

fig5_language_plots <- set_names(
  map(expected_measures, function(measure_name) {
    
    fig5_trajectory_language %>%
      filter(measure == measure_name) %>%
      ggplot(
        aes(
          x = stage,
          y = median_sf,
          colour = bin,
          group = bin
        )
      ) +
      geom_ribbon(
        aes(ymin = lower, ymax = upper, fill = bin),
        alpha = 0.18,
        colour = NA,
        show.legend = FALSE
      ) +
      geom_line(
        aes(linetype = bin),
        linewidth = 0.9
      ) +
      geom_point(
        size = 1.5,
        show.legend = FALSE
      ) +
      facet_wrap(~ language, ncol = 2) +
      scale_x_continuous(breaks = 1:5) +
      scale_colour_manual(
        name = "Bin",
        values = fig5_bin_colours
      ) +
      scale_fill_manual(
        values = fig5_bin_colours,
        guide = "none"
      ) +
      scale_linetype_manual(
        name = "Bin",
        values = fig5_bin_linetypes
      ) +
      labs(
        title = measure_name,
        x = "Stage",
        y = "Expected sufficient frequency"
      ) +
      theme_bw(base_size = 12) +
      theme(
        legend.position = "bottom",
        legend.key.width = grid::unit(2.2, "cm"),
        legend.key.height = grid::unit(0.5, "cm")
      )
  }),
  expected_measures
)

walk(fig5_language_plots, print)


#### ---- 11. Save results and figures ---- ####

## ---- Create report directory ---- ##

fig5_report_dir <- "objects/fig5/report/frequency_controlled"

dir.create(
  fig5_report_dir,
  recursive = TRUE,
  showWarnings = FALSE
)

fig5_report_prefix <- "fig5_frequency_controlled_85"

stopifnot(
  dir.exists(fig5_report_dir),
  basename(fig5_report_dir) == "frequency_controlled"
)


## ---- H1: Pooled developmental slopes table ---- ##

table_fig5_h1 <- fig5_h1_results %>%
  transmute(
    Measure = measure,
    Bin = bin,
    
    `Slope [95% CrI]` = sprintf(
      "%.3f [%.3f, %.3f]",
      slope, slope_lower, slope_upper
    ),
    
    `P(decrease)` = sprintf("%.3f", p_decrease),
    
    `Expected SF: Stage 1` = round(sf_stage1, 1),
    `Expected SF: Stage 5` = round(sf_stage5, 1),
    
    `Reduction [95% CrI]` = sprintf(
      "%.1f%% [%.1f%%, %.1f%%]",
      pct_reduction, reduction_lower, reduction_upper
    )
  )

print(table_fig5_h1, n = Inf, width = Inf)

write_csv(
  table_fig5_h1,
  file.path(
    fig5_report_dir,
    paste0(fig5_report_prefix, "_h1.csv")
  )
)


## ---- H2: Language-specific developmental slopes table ---- ##

table_fig5_h2 <- fig5_h2_results %>%
  transmute(
    Measure = measure,
    Language = language,
    Bin = bin,
    
    `Slope [95% CrI]` = sprintf(
      "%.3f [%.3f, %.3f]",
      slope, slope_lower, slope_upper
    ),
    
    `P(decrease)` = sprintf("%.3f", p_decrease),
    
    `Expected SF: Stage 1` = round(sf_stage1, 1),
    `Expected SF: Stage 5` = round(sf_stage5, 1),
    
    `Reduction [95% CrI]` = sprintf(
      "%.1f%% [%.1f%%, %.1f%%]",
      pct_reduction, reduction_lower, reduction_upper
    ),
    
    `N defined: Stage 5` = n_defined_stage5,
    
    `Defined at Stage 5 (%)` = round(
      pct_defined_stage5, 1
    )
  )

print(table_fig5_h2, n = Inf, width = Inf)

write_csv(
  table_fig5_h2,
  file.path(
    fig5_report_dir,
    paste0(fig5_report_prefix, "_h2.csv")
  )
)


## ---- H3: Pooled between-bin slope contrasts table ---- ##

table_fig5_h3 <- fig5_h3_results %>%
  transmute(
    Measure = measure,
    Contrast = contrast,
    
    `Slope contrast [95% CrI]` = sprintf(
      "%+.3f [%.3f, %.3f]",
      estimate, lower, upper
    ),
    
    `P(contrast < 0)` = sprintf("%.3f", p_negative),
    `P(contrast > 0)` = sprintf("%.3f", p_positive)
  )

print(table_fig5_h3, n = Inf, width = Inf)

write_csv(
  table_fig5_h3,
  file.path(
    fig5_report_dir,
    paste0(fig5_report_prefix, "_h3.csv")
  )
)


## ---- Main Figure 5: Pooled developmental trajectories ---- ##

ggsave(
  file.path(
    fig5_report_dir,
    paste0(fig5_report_prefix, "_pooled.png")
  ),
  plot = p_fig5_pooled,
  width = 12,
  height = 7,
  dpi = 600
)


## ---- Save pooled plot and posterior summary data ---- ##

saveRDS(
  p_fig5_pooled,
  file.path(
    fig5_report_dir,
    paste0(fig5_report_prefix, "_pooled_plot.rds")
  )
)

saveRDS(
  fig5_trajectory_pooled,
  file.path(
    fig5_report_dir,
    paste0(fig5_report_prefix, "_pooled_data.rds")
  )
)


## ---- Supplementary language-specific trajectory figures ---- ##

iwalk(fig5_language_plots, function(p, measure_name) {
  
  measure_id <- gsub(
    "[^a-z0-9]+", "_", tolower(measure_name)
  )
  
  file_prefix <- file.path(
    fig5_report_dir,
    paste0(
      fig5_report_prefix, "_",
      measure_id, "_languages"
    )
  )
  
  ggsave(
    paste0(file_prefix, ".png"),
    plot = p,
    width = 9,
    height = 7,
    dpi = 600
  )
  
  saveRDS(
    p,
    paste0(file_prefix, "_plot.rds")
  )
})


## ---- Save language-specific posterior summary data ---- ##

saveRDS(
  fig5_trajectory_language,
  file.path(
    fig5_report_dir,
    paste0(fig5_report_prefix, "_languages_data.rds")
  )
)


## ---- Verify report outputs ---- ##

fig5_measure_ids <- gsub(
  "[^a-z0-9]+", "_", tolower(expected_measures)
)

fig5_expected_files <- c(
  paste0(
    fig5_report_prefix,
    c(
      "_h1.csv",
      "_h2.csv",
      "_h3.csv",
      "_pooled.png",
      "_pooled_plot.rds",
      "_pooled_data.rds",
      "_languages_data.rds"
    )
  ),
  
  unlist(map(fig5_measure_ids, function(measure_id) {
    paste0(
      fig5_report_prefix, "_",
      measure_id, "_languages",
      c(".png", "_plot.rds")
    )
  }))
)

fig5_saved_files <- file.path(
  fig5_report_dir, fig5_expected_files
)

stopifnot(
  length(fig5_saved_files) == 19L,
  all(file.exists(fig5_saved_files)),
  all(file.info(fig5_saved_files)$size > 0)
)

fig5_output_check <- tibble(
  file = basename(fig5_saved_files),
  size_mb = round(
    file.info(fig5_saved_files)$size / 1024^2,
    3
  )
)

print(fig5_output_check, n = Inf)
