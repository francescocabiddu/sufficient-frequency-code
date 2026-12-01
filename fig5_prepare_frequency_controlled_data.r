
# fig5_prepare_frequency_controlled_data.R
#
# Prepare frequency-controlled Figure 5 datasets:
# (1) residualise six linguistic measures against log word frequency,
#     separately by language, controlling for child;
# (2) recalculate low/medium/high bins from the residuals;
# (3) recalculate sufficient frequency (SF) using the new bins;
# (4) aggregate word-level data for Figure 5 statistical analyses.
#
# Validate the original binning, SF calculation and Figure 5
# aggregation against the original datasets.
#
# Inputs:
#   by_word_data Fig5 SF=85.xlsx
#   Fig 5 WL paper data.xlsx
#
# Outputs (objects/fig5/residualisation/):
#   by_word_data Fig5 SF=85 residual_scores_recalculated_SF.xlsx
#   Fig 5 WL paper data frequency controlled.xlsx


library(readxl)
library(dplyr)
library(tidyr)
library(purrr)


#### ---- 1. Import and prepare word-level data ---- ####

raw_data <- read_excel("by_word_data Fig5 SF=85.xlsx")

measure_vars <- c(
  "MLU_words", "word_len", "nd",
  "concreteness", "valence", "arousal"
)

keys <- c("language", "child", "word")

residual_vars <- paste0(measure_vars, "_resid")

word_vars <- c(
  "stage", "raw_freq", "freq_fpm", measure_vars
)

# Retain one record per child-word.
word_data <- raw_data %>%
  select(all_of(c(keys, word_vars))) %>% 
  distinct()

# Check that repeated child-word records have
# identical frequency and linguistic measure values.
conflicts <- word_data %>%
  count(language, child, word, name = "n_versions") %>%
  filter(n_versions > 1)

if (nrow(conflicts) > 0) {
  print(head(conflicts, 20))
  stop("Conflicting child-word records detected.")
}

# Validate dataset dimensions.
stopifnot(
  nrow(raw_data) == 733015L,
  nrow(word_data) == 160134L
)

cat("Original rows:", nrow(raw_data), "\n")
cat("Unique child-word records:", nrow(word_data), "\n")
cat("Conflicting records:", nrow(conflicts), "\n")



#### ---- 2. Verify frequency scaling equivalence ---- ####

#> Check whether frequency per million (FPM) is calculated by child.
#> If so, FPM is simply raw frequency multiplied by the same factor
#> for all of that child's words. This means that log(FPM) and
#> log(raw frequency) differ only by a child-specific constant,
#> which is absorbed by factor(child) in our regressions.
#> Consequently, we can use raw frequency to residualise the
#> linguistic measures, as using FPM would produce equivalent residuals.

# Both frequencies must be positive and finite.
invalid_freq <- word_data %>%
  filter(
    !is.finite(raw_freq) | raw_freq <= 0 |
      !is.finite(freq_fpm) | freq_fpm <= 0
  )

if (nrow(invalid_freq) > 0) {
  stop("Invalid frequency values detected.")
}

# Calculate the FPM/raw-frequency ratio.
word_data <- word_data %>%
  mutate(
    fpm_ratio = freq_fpm / raw_freq
  )

# Check that the ratio is constant within each child.
fpm_audit <- word_data %>%
  group_by(language, child) %>%
  summarise(
    pass = isTRUE(all.equal(
      fpm_ratio,
      rep(first(fpm_ratio), n()),
      tolerance = 1e-10
    )),
    .groups = "drop"
  )

# Summarise results by language.
fpm_summary <- fpm_audit %>%
  group_by(language) %>%
  summarise(
    n_children = n(),
    n_pass = sum(pass),
    .groups = "drop"
  )

print(fpm_summary, n = Inf)

stopifnot(
  nrow(fpm_audit) == 47L,
  all(fpm_audit$pass)
)



#### ---- 3. Residualise linguistic measures ---- ####


# Prepare data and fit one model per language and measure.
fit_results <- word_data %>%
  mutate(log_raw_freq = log(raw_freq)) %>%
  select(all_of(keys), log_raw_freq, all_of(measure_vars)) %>%
  pivot_longer(
    cols = all_of(measure_vars),
    names_to = "measure",
    values_to = "score"
  ) %>%
  filter(is.finite(score)) %>%
  arrange(language, measure, child, word) %>%
  group_by(language, measure) %>%
  nest() %>%
  ungroup() %>%
  mutate(
    model = map(data, ~ lm(
      score ~ log_raw_freq + factor(child),
      data = .x,
      na.action = na.fail
    )),
    full_rank = map_lgl(model, ~ .x$rank == length(coef(.x))),
    data = map2(data, model, ~ mutate(
      .x, residual = unname(residuals(.y))
    ))
  )

stopifnot(nrow(fit_results) == 24L, all(fit_results$full_rank))

# Create six residual columns, preserving missing scores.
word_residuals <- word_data %>%
  select(all_of(keys)) %>%
  left_join(
    fit_results %>%
      select(language, measure, data) %>%
      unnest(data) %>%
      transmute(
        language, child, word,
        measure = paste0(measure, "_resid"),
        residual
      ) %>%
      pivot_wider(
        names_from = measure,
        values_from = residual
      ),
    by = keys,
    relationship = "one-to-one"
  )

# Summarise the 24 models.
model_summary <- fit_results %>%
  transmute(
    language,
    measure,
    n_words = map_int(data, nrow),
    n_children = map_int(data, ~ n_distinct(.x$child)),
    frequency_slope = map_dbl(
      model, ~ unname(coef(.x)[["log_raw_freq"]])
    ),
    r_squared = map_dbl(
      model, ~ summary(.x)$r.squared
    )
  )

stopifnot(
  nrow(word_residuals) == nrow(word_data),
  ncol(word_residuals) == length(keys) + length(measure_vars)
)

cat("Models fitted:", nrow(model_summary), "\n")
cat("Words with residuals:", nrow(word_residuals), "\n")
cat("Residual variables:", length(measure_vars), "\n")


#### ---- 4. Validate residuals and join to original data ---- ####

# Verify that residuals preserve the original score coverage.
coverage <- tibble(
  measure = measure_vars,
  original = sapply(
    word_data[measure_vars],
    function(x) sum(is.finite(x))
  ),
  residualised = sapply(
    word_residuals[residual_vars],
    function(x) sum(is.finite(x))
  )
)

print(coverage)

stopifnot(all(coverage$original == coverage$residualised))

# Add residuals to the original long-format dataset.
raw_residualised <- raw_data %>%
  left_join(
    word_residuals %>%
      select(all_of(keys), all_of(residual_vars)),
    by = keys,
    relationship = "many-to-one"
  )

# Verify that all original rows and columns are preserved.
stopifnot(
  nrow(raw_residualised) == 733015L,
  ncol(raw_residualised) == 34L,
  identical(raw_residualised[names(raw_data)], raw_data)
)

#### ---- 5. Calculate residualised bins ---- ####

# Match each linguistic measure to its original
# and frequency-residualised numerical scores.
bin_raw_residualised <- raw_residualised %>%
  transmute(
    language,
    child,
    word,
    measure,
    bin_original = as.integer(bin),
    score = case_when(
      measure == "MLU_bin" ~ MLU_words,
      measure == "length_bin" ~ word_len,
      measure == "nd_bin" ~ nd,
      measure == "concreteness_bin" ~ concreteness,
      measure == "valence_bin" ~ valence,
      measure == "arousal_bin" ~ arousal
    ),
    score_residualised = case_when(
      measure == "MLU_bin" ~ MLU_words_resid,
      measure == "length_bin" ~ word_len_resid,
      measure == "nd_bin" ~ nd_resid,
      measure == "concreteness_bin" ~ concreteness_resid,
      measure == "valence_bin" ~ valence_resid,
      measure == "arousal_bin" ~ arousal_resid
    )
  )

# Validate scores, original bins and unique observations.
stopifnot(
  all(is.finite(bin_raw_residualised$score)),
  all(is.finite(bin_raw_residualised$score_residualised)),
  all(bin_raw_residualised$bin_original %in% 1:3),
  !anyDuplicated(bin_raw_residualised[c("language", "child", "word", "measure")])
)

# Reconstruct original bins and calculate residualised bins
# using the same within-child procedure.
bin_raw_residualised <- bin_raw_residualised %>%
  group_by(language, child, measure) %>%
  mutate(
    bin_reconstructed = ntile(score, 3L),
    bin_residualised = ntile(score_residualised, 3L)
  ) %>%
  ungroup()

# Verify that original binning is reproduced exactly.
stopifnot(
  nrow(bin_raw_residualised) == 733015L,
  all(bin_raw_residualised$bin_original == bin_raw_residualised$bin_reconstructed)
)

cat("Original bins reproduced:",
    sum(bin_raw_residualised$bin_original == bin_raw_residualised$bin_reconstructed),
    "/", nrow(bin_raw_residualised), "\n")

cat("Residualised bins calculated:",
    sum(!is.na(bin_raw_residualised$bin_residualised)), "\n")


#### ---- 6. Compare original and residualised bins ---- #### 

# Identify words whose bin changes after residualisation.
bin_raw_residualised <- bin_raw_residualised %>%
  mutate(bin_changed = bin_original != bin_residualised)

# Summarise changes by language and linguistic measure.
bin_summary <- bin_raw_residualised %>%
  group_by(language, measure) %>%
  summarise(
    n_words = n(),
    n_changed = sum(bin_changed),
    changed_pct = round(100 * mean(bin_changed), 2),
    .groups = "drop"
  )

print(bin_summary, n = Inf)

# Examine transitions between the original and residualised bins.
bin_transitions <- bin_raw_residualised %>%
  count(
    language, measure,
    bin_original, bin_residualised,
    name = "n_words"
  ) %>%
  group_by(language, measure) %>%
  complete(
    bin_original = 1:3,
    bin_residualised = 1:3,
    fill = list(n_words = 0)
  ) %>%
  group_by(language, measure, bin_original) %>%
  mutate(
    pct_within_original = round(
      100 * n_words / sum(n_words), 2
    )
  ) %>%
  ungroup()

# Validate the comparisons.
stopifnot(
  sum(bin_summary$n_words) == nrow(bin_raw_residualised),
  sum(bin_transitions$n_words) == nrow(bin_raw_residualised),
  sum(bin_summary$n_changed) == sum(bin_raw_residualised$bin_changed)
)

cat("Total observations:", nrow(bin_raw_residualised), "\n")
cat("Changed bins:", sum(bin_raw_residualised$bin_changed), "\n")
cat("Overall change percentage:",
    round(100 * mean(bin_raw_residualised$bin_changed), 2), "%\n")


#### ---- 7. Add residualised bins to raw dataset ---- ####

# Add residualised bins while preserving all original variables.
raw_residualised <- raw_residualised %>%
  left_join(
    bin_raw_residualised %>%
      select(language, child, word, measure, bin_residualised),
    by = c("language", "child", "word", "measure"),
    relationship = "one-to-one"
  )

# Verify that all original observations and variables are preserved.
stopifnot(
  nrow(raw_residualised) == 733015L,
  ncol(raw_residualised) == 35L,
  all(raw_residualised$bin_residualised %in% 1:3),
  identical(
    raw_residualised$bin_residualised,
    bin_raw_residualised$bin_residualised
  )
)

#### ---- 8. Reproduce original sufficient frequency ---- ####

get_sufficient_frequency <- function(freq_data, learned_data,
                                     threshold, min_sample = 1) {
  
  df <- data.frame(
    word_frequency = freq_data,
    learned_col = learned_data
  )
  
  df <- df %>%
    group_by(word_frequency) %>%
    reframe(
      num_words = n(),
      num_learned = sum(learned_col, na.rm = TRUE),
      propn_learned_this_freq = num_learned / num_words
    ) %>%
    ungroup %>%
    arrange(desc(word_frequency)) %>%
    mutate(
      cumulative_words = cumsum(num_words),
      cumulative_learned = cumsum(num_learned),
      proportion_learned = cumulative_learned / cumulative_words
    ) %>%
    filter(
      num_words >= min_sample,
      round(propn_learned_this_freq, 2) >= threshold,
      round(proportion_learned, 2) >= threshold
    )
  
  return(ifelse(
    nrow(df) > 0,
    min(df$word_frequency, na.rm = TRUE),
    NA
  ))
}


# Recalculate SF using the original bins.
sf_check <- raw_residualised %>% 
  filter(!is.na(bin)) %>%
  group_by(child, stage, measure, bin) %>%
  summarise(
    language = first(language),
    sf_original = first(child_sufficient_frequency),
    sf_recomputed = get_sufficient_frequency(
      freq, produced, 0.85, 1
    ),
    .groups = "drop"
  ) %>%
  mutate(
    match = (is.na(sf_original) & is.na(sf_recomputed)) |
      (!is.na(sf_original) & !is.na(sf_recomputed) &
         sf_original == sf_recomputed)
  )

stopifnot(
  nrow(sf_check) == 4230L,
  all(sf_check$match)
)

# Summarise agreement with the original SF values.
sf_check %>%
  summarise(
    n_groups = n(),
    n_matches = sum(match),
    n_mismatches = sum(!match)
  )


#### ---- 9. Calculate SF using residualised bins ---- ####

sf_residualised <- raw_residualised %>%
  group_by(language, child, stage, measure, bin_residualised) %>%
  summarise(
    n_sample = n(),
    child_sufficient_frequency = get_sufficient_frequency(
      freq, produced, 0.85, 1
    ),
    .groups = "drop"
  )

# Check the structure and coverage.
stopifnot(
  nrow(sf_residualised) == 4230L,
  !anyDuplicated(
    sf_residualised[c(
      "language", "child", "stage",
      "measure", "bin_residualised"
    )]
  )
)

sf_residualised %>%
  summarise(
    n_groups = n(),
    n_defined = sum(!is.na(child_sufficient_frequency)),
    n_undefined = sum(is.na(child_sufficient_frequency))
  )


#### ---- 10. Prepare, validate and export final dataset ---- ####

# Replace original linguistic scores and bins with
# their frequency-residualised counterparts, 
# and add SF values
raw_residualised_final <- raw_residualised %>%
  mutate(
    MLU_words = MLU_words_resid,
    word_len = word_len_resid,
    nd = nd_resid,
    concreteness = concreteness_resid,
    valence = valence_resid,
    arousal = arousal_resid,
    bin = bin_residualised
  ) %>%
  select(
    -all_of(c(
      residual_vars,
      "bin_residualised",
      "child_sufficient_frequency"
    ))
  ) %>%
  left_join(
    sf_residualised %>%
      select(
        language, child, stage, measure,
        bin_residualised, child_sufficient_frequency
      ),
    by = c(
      "language", "child", "stage", "measure",
      "bin" = "bin_residualised"
    ),
    relationship = "many-to-one"
  )


# Verify dataset dimensions, column order and preserved variables.
unchanged_vars <- setdiff(
  names(raw_data),
  c(measure_vars, "bin", "child_sufficient_frequency")
)

stopifnot(
  nrow(raw_residualised_final) == 733015L,
  ncol(raw_residualised_final) == 28L,
  identical(names(raw_residualised_final), names(raw_data)),
  identical(
    raw_residualised_final[unchanged_vars],
    raw_data[unchanged_vars]
  ),
  all(vapply(
    measure_vars,
    function(x) identical(
      raw_residualised_final[[x]],
      raw_residualised[[paste0(x, "_resid")]]
    ),
    logical(1)
  )),
  identical(
    raw_residualised_final$bin,
    raw_residualised$bin_residualised
  )
)

output_dir <- "objects/fig5/residualisation"
dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)

# Export the completed dataset.
writexl::write_xlsx(
  raw_residualised_final,
  "objects/fig5/residualisation/by_word_data Fig5 SF=85 residual_scores_recalculated_SF.xlsx"
)

cat("Final dataset exported:",
    nrow(raw_residualised_final), "rows and",
    ncol(raw_residualised_final), "columns\n")


#### ---- 11. Aggregate and validate Figure 5 data ---- ####

# Function reproducing the original Figure 5 aggregation.
aggregate_fig5 <- function(data) {
  
  data %>%
    mutate(
      measure = recode(
        measure,
        MLU_bin = "MLU",
        length_bin = "Word length",
        nd_bin = "Neighbourhood",
        concreteness_bin = "Concreteness",
        valence_bin = "Valence",
        arousal_bin = "Arousal"
      ),
      bin = c("Low", "Medium", "High")[as.integer(bin)]
    ) %>%
    group_by(language, child, stage, measure, bin) %>%
    summarise(
      n_sample = as.numeric(n()),
      child_sufficient_frequency = first(child_sufficient_frequency),
      .groups = "drop"
    ) %>%
    select(
      child, stage, measure, bin, language,
      n_sample, child_sufficient_frequency
    ) %>%
    arrange(language, child, stage, measure, bin)
}

# Reconstruct original Figure 5 analysis dataset.
fig5_original <- aggregate_fig5(raw_data)

# Import original reference dataset.
fig5_reference <- read_excel(
  "Fig 5 WL paper data.xlsx"
) %>%
  arrange(language, child, stage, measure, bin)

# Verify that aggregation reproduces the original dataset.
stopifnot(
  nrow(fig5_original) == 4230L,
  identical(fig5_original, fig5_reference)
)

cat("Original Figure 5 aggregation reproduced:",
    nrow(fig5_original), "/", nrow(fig5_reference), "\n")


#### ---- 12. Aggregate frequency-controlled Figure 5 data ---- ####

# Check that SF is constant within each aggregation group.
sf_consistency <- raw_residualised_final %>%
  group_by(language, child, stage, measure, bin) %>%
  summarise(
    n_sf_values = n_distinct(
      child_sufficient_frequency, na.rm = FALSE
    ),
    .groups = "drop"
  )

stopifnot(
  nrow(sf_consistency) == 4230L,
  all(sf_consistency$n_sf_values == 1L)
)

# Apply the validated aggregation to frequency-controlled data.
fig5_frequency_controlled <- aggregate_fig5(raw_residualised_final)

# Validate structure and SF coverage.
stopifnot(
  nrow(fig5_frequency_controlled) == 4230L,
  identical(names(fig5_frequency_controlled),
            names(fig5_reference)),
  sum(!is.na(fig5_frequency_controlled$child_sufficient_frequency)) == 3557L,
  sum(is.na(fig5_frequency_controlled$child_sufficient_frequency)) == 673L
)

# Export the aggregated dataset for statistical analysis.
writexl::write_xlsx(
  fig5_frequency_controlled,
  "objects/fig5/residualisation/Fig 5 WL paper data frequency controlled.xlsx"
)

cat("Frequency-controlled Figure 5 dataset exported:",
    nrow(fig5_frequency_controlled), "rows and",
    ncol(fig5_frequency_controlled), "columns\n")








