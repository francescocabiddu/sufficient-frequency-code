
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
    
    # Log-transform thresholds to model proportional developmental changes.
    log_sf = log(sufficient_frequency)
  )


# Use defined thresholds for the primary Bayesian regression.
fig4_model_data <- fig4_data %>%
  filter(!is.na(log_sf)) %>%
  droplevels()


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



#### ---- Bayesian model specification ---- ####

# Estimate language-specific developmental slopes for Child and CLASSIC,
# accounting for repeated observations and matched child–model pairs.
fig4_formula <- bf(
  log_sf ~ stage_c * source * language +
    (1 | child_id) +
    (1 + stage_c | child_source_id)
)

# Robust likelihood for extreme threshold values.
fig4_family <- student(link = "identity")

print(fig4_formula)
