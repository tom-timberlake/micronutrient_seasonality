# Script 7 | Determinants of micronutrient seasonality in Jumla, Nepal
#
# I examine how food sources and household characteristics relate to seasonal
# variation in calcium, vitamin A, vitamin C and folate intake. I fit separate
# models for each nutrient, then examine shared and nutrient-specific
# associations in a pooled analysis.
#
# The response is relative seasonal amplitude from Script 4, calculated as
# (fitted maximum - fitted minimum) / mean fitted intake. Script 5 uses a
# different measure, the peak-to-trough ratio.
#
# Run in a fresh R session from the project root after Scripts 1, 4 and 6.
# Use UTF-8 for nutrient names. Tables and models go to output_data/Script07
# and figures to plots/Script07. SVG export requires svglite.

# 1. Set up the analysis -------------------------------------------------------

library(tidyverse)
library(lme4)
library(lmerTest)

# I also use broom.mixed, performance and ggtext with explicit namespaces.

ingredient_file  <- "output_data/Script01/diet_ingred_intake_data.csv"
seasonality_file <- "output_data/Script04/individual_nutrient_seasonality_scores_ALL.csv"
household_file   <- "output_data/Script06/household_predictor_metrics.csv"

output_dir <- "output_data/Script07"
plot_dir   <- "plots/Script07"

dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(plot_dir, recursive = TRUE, showWarnings = FALSE)

for (f in c(ingredient_file, seasonality_file, household_file)) {
  if (!file.exists(f)) stop("Cannot find required input file: ", f)
}

save_csv <- function(x, filename) {
  readr::write_csv(x, file.path(output_dir, filename), na = "")
}

save_plot <- function(p, filename, width, height, dpi = 600) {
  ggsave(
    filename = file.path(plot_dir, filename),
    plot = p,
    width = width,
    height = height,
    dpi = dpi,
    bg = "white"
  )
}

save_plot_pair <- function(p, stem, width, height, dpi = 600) {
  save_plot(p, paste0(stem, ".png"), width, height, dpi)
  save_plot(p, paste0(stem, ".svg"), width, height, dpi)
}

z_scale <- function(x) {
  if (all(is.na(x)) || sd(x, na.rm = TRUE) == 0) return(rep(0, length(x)))
  as.numeric((x - mean(x, na.rm = TRUE)) / sd(x, na.rm = TRUE))
}

skewness_simple <- function(x) {
  x <- x[is.finite(x)]
  if (length(x) < 3 || sd(x) == 0) return(NA_real_)
  mean((x - mean(x))^3) / sd(x)^3
}

# 2. Link the four nutrients to the input files --------------------------------

diet_ingred <- read_csv(ingredient_file, show_col_types = FALSE)
seasonality <- read_csv(seasonality_file, show_col_types = FALSE)
household   <- read_csv(household_file, show_col_types = FALSE)

nutrient_map <- tibble::tribble(
  ~nutrient,          ~ingredient_nutrient_column, ~display_name,
  "Calcium_mg",       "int_Calcium_mg",             "Calcium",
  "VitARE_µg",        "int_VitARE_µg",               "Vitamin A",
  "VitaminC_mg",      "int_VitaminC_mg",             "Vitamin C",
  "FolateTotal_µg",   "int_FolateTotal_µg",          "Folate (B9)"
)

analysis_nutrients <- nutrient_map$display_name

required_ingredient_cols <- c(
  "resp_id", "eng_name", "local_imported", "perishability",
  nutrient_map$ingredient_nutrient_column
)
missing_ingredients <- setdiff(required_ingredient_cols, names(diet_ingred))
if (length(missing_ingredients)) {
  stop("Missing ingredient columns: ", paste(missing_ingredients, collapse = ", "))
}

required_seasonality_cols <- c(
  "resp_id", "hh_barcode", "resp_cat", "population_group", "village_code", "mean_age_y",
  "nutrient", "display_name", "relative_seasonal_amplitude"
)

required_household_cols <- c(
  "hh_barcode", "SEP_score", "hh_highest_education_years_approx",
  "crop_richness"
)

missing_seasonality <- setdiff(required_seasonality_cols, names(seasonality))
missing_household <- setdiff(required_household_cols, names(household))

if (length(missing_seasonality) > 0) {
  stop("Missing columns in seasonality file: ", paste(missing_seasonality, collapse = ", "))
}

if (length(missing_household) > 0) {
  stop("Missing columns in household file: ", paste(missing_household, collapse = ", "))
}

# Retain non-negative scores from all four population groups. Use the same
# participants to calculate food-source characteristics from their recalls.
seasonality_primary <- seasonality %>%
  filter(
    display_name %in% analysis_nutrients,
    !is.na(relative_seasonal_amplitude),
    relative_seasonal_amplitude >= 0
  ) %>%
  mutate(
    resp_id = as.character(resp_id),
    hh_barcode = as.character(hh_barcode),
    population_group = factor(
      population_group,
      levels = c("Children", "Adolescent girls", "Adult women", "Adult men")
    )
  )

eligible_people <- seasonality_primary %>% distinct(resp_id)

diet_ingred <- diet_ingred %>%
  mutate(resp_id = as.character(resp_id)) %>%
  semi_join(eligible_people, by = "resp_id")

if (anyDuplicated(seasonality_primary[c("resp_id", "nutrient")])) {
  stop("Check Script 4 for repeated participant and nutrient combinations.")
}
if (anyDuplicated(household$hh_barcode)) {
  stop("Check Script 6 for repeated household barcodes.")
}

# 3. Identify positive nutrient contributions from individual ingredients ------

# I pool each participant's recalls across the year. The missingness table
# counts positive ingredient contributions, without weighting by nutrient
# amount.
nutrient_long <- diet_ingred %>%
  select(
    resp_id,
    eng_name,
    local_imported,
    perishability,
    all_of(nutrient_map$ingredient_nutrient_column)
  ) %>%
  pivot_longer(
    cols = all_of(nutrient_map$ingredient_nutrient_column),
    names_to = "ingredient_nutrient_column",
    values_to = "nutrient_amount"
  ) %>%
  left_join(nutrient_map, by = "ingredient_nutrient_column") %>%
  mutate(nutrient_amount = replace_na(nutrient_amount, 0)) %>%
  filter(nutrient_amount > 0)

supply_metadata_missingness <- nutrient_long %>%
  summarise(
    n_positive_nutrient_records = n(),
    pct_missing_food_name =
      100 * mean(is.na(eng_name) | trimws(as.character(eng_name)) == ""),
    pct_missing_local_imported =
      100 * mean(is.na(local_imported) | trimws(as.character(local_imported)) == ""),
    pct_missing_perishability =
      100 * mean(is.na(perishability) | trimws(as.character(perishability)) == "")
  )

save_csv(supply_metadata_missingness, "supply_metadata_missingness.csv")

# Classify each record before summarising. An ingredient can appear in more
# than one perishability class. I flag these cases in the classification table.
nutrient_long <- nutrient_long %>%
  mutate(
    code = tolower(trimws(as.character(perishability))),
    perishability_class = case_when(
      code %in% c("low", "l") ~ "Low",
      code %in% c("med", "medium", "m") ~ "Medium",
      code %in% c("high", "h") ~ "High",
      TRUE ~ "Unknown"
    ),
    score = case_when(
      perishability_class == "Low" ~ 0,
      perishability_class == "Medium" ~ 0.5,
      perishability_class == "High" ~ 1,
      TRUE ~ NA_real_
    )
  )

perishability_table <- nutrient_long %>%
  transmute(
    ingredient = trimws(as.character(eng_name)),
    perishability_class, score
  ) %>%
  distinct(ingredient, perishability_class, score) %>%
  group_by(ingredient) %>%
  mutate(multiple_classes = n() > 1) %>%
  ungroup() %>%
  arrange(ingredient, perishability_class)

save_csv(perishability_table, "ingredient_perishability_classifications.csv")

# 4. Calculate diversity, imported share and perishability ---------------------

# For each participant and nutrient, I calculate Shannon diversity from the
# shares supplied by named foods. Its exponential gives the effective number of
# food sources.
food_diversity <- nutrient_long %>%
  filter(!is.na(eng_name), trimws(as.character(eng_name)) != "") %>%
  group_by(resp_id, nutrient, display_name, eng_name) %>%
  summarise(
    nutrient_from_food = sum(nutrient_amount, na.rm = TRUE),
    .groups = "drop"
  ) %>%
  group_by(resp_id, nutrient, display_name) %>%
  mutate(
    total_named_nutrient = sum(nutrient_from_food, na.rm = TRUE),
    food_proportion = nutrient_from_food / total_named_nutrient
  ) %>%
  summarise(
    shannon_diversity = -sum(food_proportion * log(food_proportion), na.rm = TRUE),
    effective_food_sources = exp(shannon_diversity),
    food_source_richness = n_distinct(eng_name),
    .groups = "drop"
  )

# The imported share uses total intake of the nutrient as its denominator,
# including contributions of unknown origin. I report the unknown share
# separately.
source_summary <- nutrient_long %>%
  mutate(
    local_imported_clean = tolower(trimws(as.character(local_imported))),
    source = case_when(
      local_imported_clean %in% c("local", "locally produced") ~ "Locally produced",
      local_imported_clean %in% c("import", "imported") ~ "Imported",
      TRUE ~ "Unknown"
    )
  ) %>%
  group_by(resp_id, nutrient, display_name, source) %>%
  summarise(
    nutrient_amount = sum(nutrient_amount, na.rm = TRUE),
    .groups = "drop"
  ) %>%
  group_by(resp_id, nutrient, display_name) %>%
  mutate(
    total_nutrient = sum(nutrient_amount, na.rm = TRUE),
    proportion = nutrient_amount / total_nutrient
  ) %>%
  ungroup() %>%
  select(resp_id, nutrient, display_name, source, proportion) %>%
  pivot_wider(names_from = source, values_from = proportion, values_fill = 0)

for (nm in c("Locally produced", "Imported", "Unknown")) {
  if (!nm %in% names(source_summary)) source_summary[[nm]] <- 0
}

source_summary <- source_summary %>%
  transmute(
    resp_id,
    nutrient,
    display_name,
    proportion_local = `Locally produced`,
    proportion_imported = Imported,
    proportion_source_unknown = Unknown
  )

# For perishability, I weight the scores 0, 0.5 and 1 by nutrient contribution.
# Only foods with a known score enter this weighted mean.
perishability_summary <- nutrient_long %>%
  group_by(resp_id, nutrient, display_name) %>%
  summarise(
    total_nutrient = sum(nutrient_amount, na.rm = TRUE),
    known_perishability_nutrient =
      sum(nutrient_amount[!is.na(score)], na.rm = TRUE),
    weighted_perishable_numerator =
      sum(nutrient_amount * score, na.rm = TRUE),
    unknown_perishability_nutrient =
      sum(nutrient_amount[perishability_class == "Unknown"], na.rm = TRUE),
    .groups = "drop"
  ) %>%
  mutate(
    perishability_score = if_else(
      known_perishability_nutrient > 0,
      weighted_perishable_numerator / known_perishability_nutrient,
      NA_real_
    ),
    proportion_perishability_unknown = if_else(
      total_nutrient > 0,
      unknown_perishability_nutrient / total_nutrient,
      NA_real_
    )
  ) %>%
  select(
    resp_id, nutrient, display_name,
    perishability_score, proportion_perishability_unknown
  )

# 5. Link individual scores to food sources and household predictors -----------

# The three household predictors are material socioeconomic position (SEP),
# highest recorded education in approximate years and crop richness.
hh_predictors <- household %>%
  select(
    hh_barcode,
    SEP_score,
    hh_highest_education_years_approx,
    crop_richness
  )

analysis_data <- seasonality_primary %>%
  left_join(
    food_diversity %>%
      select(resp_id, nutrient, shannon_diversity, effective_food_sources, food_source_richness),
    by = c("resp_id", "nutrient")
  ) %>%
  left_join(
    source_summary %>%
      select(resp_id, nutrient, proportion_imported, proportion_local, proportion_source_unknown),
    by = c("resp_id", "nutrient")
  ) %>%
  left_join(
    perishability_summary %>%
      select(resp_id, nutrient, perishability_score, proportion_perishability_unknown),
    by = c("resp_id", "nutrient")
  ) %>%
  left_join(hh_predictors, by = "hh_barcode") %>%
  mutate(
    resp_cat = factor(resp_cat),
    village_code = factor(village_code),
    resp_id = factor(resp_id),
    hh_barcode = factor(hh_barcode),
    display_name = factor(display_name, levels = analysis_nutrients)
  )

merge_check <- analysis_data %>%
  summarise(
    n_rows = n(),
    n_participants = n_distinct(resp_id),
    n_households = n_distinct(hh_barcode),
    missing_food_diversity = sum(is.na(shannon_diversity)),
    missing_imported = sum(is.na(proportion_imported)),
    missing_perishability = sum(is.na(perishability_score)),
    missing_SEP = sum(is.na(SEP_score)),
    missing_education = sum(is.na(hh_highest_education_years_approx)),
    missing_crop_richness = sum(is.na(crop_richness))
  )

save_csv(merge_check, "determinants_merge_check.csv")

# 6. Define the analysis sample and standardise variables ----------------------

# Within each nutrient, all models use observations with complete data for the
# full set of predictors. A participant can contribute to some nutrients and be
# missing from others.
required_model_vars <- c(
  "relative_seasonal_amplitude",
  "shannon_diversity",
  "proportion_imported",
  "perishability_score",
  "SEP_score",
  "hh_highest_education_years_approx",
  "crop_richness",
  "population_group",
  "village_code",
  "hh_barcode"
)

analysis_complete <- analysis_data %>%
  drop_na(all_of(required_model_vars))

sample_summary <- analysis_complete %>%
  group_by(display_name) %>%
  summarise(
    n_participants = n_distinct(resp_id),
    n_households = n_distinct(hh_barcode),
    .groups = "drop"
  )

save_csv(sample_summary, "analysis_sample_by_nutrient.csv")

population_group_sample <- analysis_complete %>%
  group_by(population_group) %>%
  summarise(
    n_participants = n_distinct(resp_id),
    n_households = n_distinct(hh_barcode),
    .groups = "drop"
  )

save_csv(
  population_group_sample,
  "primary_analysis_sample_by_population_group.csv"
)

# I calculate household means and standard deviations once per distinct
# household so households with more participants have no additional weight in
# the scaling.
hh_scaling_data <- analysis_complete %>%
  distinct(
    hh_barcode,
    SEP_score,
    hh_highest_education_years_approx,
    crop_richness
  )

household_scaling <- tibble(
  variable = c(
    "SEP_score",
    "hh_highest_education_years_approx",
    "crop_richness"
  ),
  mean = c(
    mean(hh_scaling_data$SEP_score),
    mean(hh_scaling_data$hh_highest_education_years_approx),
    mean(hh_scaling_data$crop_richness)
  ),
  sd = c(
    sd(hh_scaling_data$SEP_score),
    sd(hh_scaling_data$hh_highest_education_years_approx),
    sd(hh_scaling_data$crop_richness)
  )
)

save_csv(household_scaling, "household_predictor_scaling_values.csv")

scale_household_variable <- function(x, variable_name) {
  m <- household_scaling$mean[household_scaling$variable == variable_name]
  s <- household_scaling$sd[household_scaling$variable == variable_name]
  (x - m) / s
}

# I standardise the food-source predictors and both responses within nutrient.
# The primary response is log(1 + relative seasonal amplitude). The sensitivity
# analysis uses amplitude without the log transformation.
analysis_complete <- analysis_complete %>%
  mutate(
    SEP_z = scale_household_variable(SEP_score, "SEP_score"),
    education_z = scale_household_variable(
      hh_highest_education_years_approx,
      "hh_highest_education_years_approx"
    ),
    crop_richness_z = scale_household_variable(crop_richness, "crop_richness")
  ) %>%
  group_by(display_name) %>%
  mutate(
    supply_diversity_z = z_scale(shannon_diversity),
    imported_reliance_z = z_scale(proportion_imported),
    perishability_z = z_scale(perishability_score),

    seasonality_log = log1p(relative_seasonal_amplitude),
    seasonality_log_z = z_scale(seasonality_log),
    seasonality_raw_z = z_scale(relative_seasonal_amplitude)
  ) %>%
  ungroup()

save_csv(analysis_complete, "analysis_dataset_determinants_of_seasonality.csv")

# 7. Check response distributions and predictor correlations -------------------

seasonality_distribution_checks <- analysis_complete %>%
  group_by(display_name) %>%
  summarise(
    n = n(),
    raw_min = min(relative_seasonal_amplitude),
    raw_median = median(relative_seasonal_amplitude),
    raw_mean = mean(relative_seasonal_amplitude),
    raw_max = max(relative_seasonal_amplitude),
    raw_skewness = skewness_simple(relative_seasonal_amplitude),
    log1p_skewness = skewness_simple(log1p(relative_seasonal_amplitude)),
    .groups = "drop"
  )

save_csv(seasonality_distribution_checks, "seasonality_distribution_checks.csv")

# I calculate Spearman correlations once across households for the household
# predictors and separately for each nutrient for the food-source predictors.
household_correlations <- hh_scaling_data %>%
  select(SEP_score, hh_highest_education_years_approx, crop_richness) %>%
  cor(use = "pairwise.complete.obs", method = "spearman") %>%
  as.data.frame() %>%
  rownames_to_column("predictor")

save_csv(household_correlations, "household_predictor_correlations.csv")

supply_correlations <- analysis_complete %>%
  group_by(display_name) %>%
  group_modify(~{
    cor(
      .x %>% select(supply_diversity_z, imported_reliance_z, perishability_z),
      use = "pairwise.complete.obs",
      method = "spearman"
    ) %>%
      as.data.frame() %>%
      rownames_to_column("predictor")
  }) %>%
  ungroup()

save_csv(supply_correlations, "supply_predictor_correlations_by_nutrient.csv")

# 8. Fit nutrient-specific mixed models ----------------------------------------

# I estimate the six associations jointly, adjusting for population group and
# village. A household random intercept accounts for clustering. The raw-
# amplitude models retain the same predictors and random effect.
primary_formula <- as.formula(
  "seasonality_log_z ~
   supply_diversity_z + imported_reliance_z + perishability_z +
   SEP_z + education_z + crop_richness_z +
   population_group + village_code +
   (1 | hh_barcode)"
)

raw_formula <- update(primary_formula, seasonality_raw_z ~ .)

fit_primary_model <- function(nutrient_name, response = c("log", "raw")) {

  response <- match.arg(response)
  dat <- analysis_complete %>% filter(display_name == nutrient_name)

  form <- if (response == "log") primary_formula else raw_formula

  lmer(
    form,
    data = dat,
    REML = FALSE,
    control = lmerControl(
      optimizer = "bobyqa",
      optCtrl = list(maxfun = 200000)
    )
  )
}

primary_models <- setNames(
  map(analysis_nutrients, fit_primary_model, response = "log"),
  analysis_nutrients
)

raw_models <- setNames(
  map(analysis_nutrients, fit_primary_model, response = "raw"),
  analysis_nutrients
)

# 9. Summarise coefficients and adjust for multiple testing --------------------

continuous_labels <- c(
  supply_diversity_z = "Food-source diversity",
  imported_reliance_z = "Imported-food reliance",
  perishability_z = "Perishability",
  SEP_z = "Household SEP",
  education_z = "Household education",
  crop_richness_z = "Crop richness"
)

continuous_domain <- c(
  supply_diversity_z = "Food-source characteristics",
  imported_reliance_z = "Food-source characteristics",
  perishability_z = "Food-source characteristics",
  SEP_z = "Household buffering",
  education_z = "Household buffering",
  crop_richness_z = "Household buffering"
)

continuous_terms <- names(continuous_labels)

# I report fixed effects with 95% Wald confidence intervals. Positive
# coefficients indicate greater seasonal variation at higher predictor values.
tidy_primary <- function(model, nutrient_name, response_scale) {

  broom.mixed::tidy(
    model,
    effects = "fixed",
    conf.int = TRUE,
    conf.method = "Wald"
  ) %>%
    mutate(
      nutrient = nutrient_name,
      response_scale = response_scale
    )
}

primary_results_all <- map2_dfr(
  primary_models,
  names(primary_models),
  ~tidy_primary(.x, .y, "log1p standardized amplitude")
)

raw_results_all <- map2_dfr(
  raw_models,
  names(raw_models),
  ~tidy_primary(.x, .y, "raw standardized amplitude")
)

# Apply the Benjamini–Hochberg correction across the four nutrients separately
# for each predictor and response scale.
summarise_continuous <- function(results) {
  results %>%
    filter(term %in% continuous_terms) %>%
    mutate(
      predictor = recode(term, !!!continuous_labels),
      domain = recode(term, !!!continuous_domain)
    ) %>%
    group_by(term) %>%
    mutate(p_FDR = p.adjust(p.value, method = "BH")) %>%
    ungroup()
}

continuous_results <- summarise_continuous(primary_results_all)
raw_continuous_results <- summarise_continuous(raw_results_all)

save_csv(primary_results_all, "primary_integrated_model_all_coefficients.csv")
save_csv(continuous_results, "primary_continuous_determinants.csv")
save_csv(raw_results_all, "sensitivity_raw_model_all_coefficients.csv")
save_csv(raw_continuous_results, "sensitivity_raw_continuous_determinants.csv")

# 10. Fit each food-source predictor separately as a sensitivity analysis ------

# I check how the estimated associations change when the other two food-source
# predictors are omitted. The household predictors, adjustment variables and
# analysis sample remain the same.
food_source_terms <- c(
  "supply_diversity_z",
  "imported_reliance_z",
  "perishability_z"
)

food_source_labels <- continuous_labels[food_source_terms]

fit_separate_food_source_model <- function(nutrient_name, food_term) {

  dat <- analysis_complete %>%
    filter(display_name == nutrient_name)

  formula_text <- paste0(
    "seasonality_log_z ~ ",
    food_term,
    " + SEP_z + education_z + crop_richness_z",
    " + population_group + village_code",
    " + (1 | hh_barcode)"
  )

  lmer(
    as.formula(formula_text),
    data = dat,
    REML = FALSE,
    control = lmerControl(
      optimizer = "bobyqa",
      optCtrl = list(maxfun = 200000)
    )
  )
}

separate_food_source_models <- list()

for (nut in analysis_nutrients) {

  for (pred in food_source_terms) {

    model_name <- paste(nut, pred, sep = "__")

    separate_food_source_models[[model_name]] <-
      fit_separate_food_source_model(
        nutrient_name = nut,
        food_term = pred
      )
  }
}

separate_food_source_results <- map_dfr(
  analysis_nutrients,
  function(nut) {

    map_dfr(
      food_source_terms,
      function(pred) {

        model_name <- paste(nut, pred, sep = "__")
        model <- separate_food_source_models[[model_name]]

        broom.mixed::tidy(
          model,
          effects = "fixed",
          conf.int = TRUE,
          conf.method = "Wald"
        ) %>%
          filter(term == pred) %>%
          transmute(
            nutrient = nut,
            term = pred,
            predictor = recode(pred, !!!food_source_labels),
            estimate_separate = estimate,
            std_error_separate = std.error,
            conf_low_separate = conf.low,
            conf_high_separate = conf.high,
            p_value_separate = p.value
          )
      }
    )
  }
)

separate_food_source_results <- separate_food_source_results %>%
  group_by(term) %>%
  mutate(
    p_FDR_separate = p.adjust(
      p_value_separate,
      method = "BH"
    )
  ) %>%
  ungroup()

# The signed difference subtracts the joint estimate from the separate
# estimate. The magnitude ratio compares their absolute values.
full_food_source_results <- continuous_results %>%
  filter(term %in% food_source_terms) %>%
  transmute(
    nutrient,
    term,
    predictor,
    estimate_full = estimate,
    std_error_full = std.error,
    conf_low_full = conf.low,
    conf_high_full = conf.high,
    p_value_full = p.value,
    p_FDR_full = p_FDR
  )

food_source_sensitivity_comparison <- full_food_source_results %>%
  left_join(
    separate_food_source_results,
    by = c("nutrient", "term", "predictor")
  ) %>%
  mutate(

    same_direction =
      sign(estimate_full) == sign(estimate_separate),

    estimate_difference =
      estimate_separate - estimate_full,

    magnitude_ratio =
      abs(estimate_separate) / abs(estimate_full)
  ) %>%
  arrange(
    factor(nutrient, levels = analysis_nutrients),
    factor(term, levels = food_source_terms)
  )

save_csv(
  separate_food_source_results,
  "sensitivity_food_source_predictors_fitted_separately.csv"
)

save_csv(
  food_source_sensitivity_comparison,
  "sensitivity_food_source_full_vs_separate_models.csv"
)

# 11. Check nutrient-specific model fit and collinearity -----------------------

model_diagnostics <- map_dfr(names(primary_models), function(nut) {

  model <- primary_models[[nut]]
  r <- resid(model)
  f <- fitted(model)
  re_var <- as.data.frame(VarCorr(model))

  tibble(
    nutrient = nut,
    n_observations = nobs(model),
    n_households = n_distinct(model@frame$hh_barcode),
    singular_fit = isSingular(model, tol = 1e-4),
    residual_mean = mean(r),
    residual_sd = sd(r),
    residual_skewness = skewness_simple(r),
    residual_fitted_correlation = cor(r, f, use = "complete.obs"),
    household_random_intercept_variance =
      re_var$vcov[re_var$grp == "hh_barcode"][1],
    residual_variance =
      re_var$vcov[re_var$grp == "Residual"][1]
  )
})

save_csv(model_diagnostics, "primary_model_diagnostics.csv")

model_collinearity <- map_dfr(names(primary_models), function(nut) {
  as.data.frame(performance::check_collinearity(primary_models[[nut]])) %>%
    as_tibble() %>%
    mutate(nutrient = nut, .before = 1)
})

save_csv(model_collinearity, "primary_model_collinearity.csv")

# 12. Plot nutrient-specific associations and residuals ------------------------

# The dashed line marks zero association. The horizontal line separates food-
# source characteristics from household predictors.
domain_colours <- c(
  "Food-source characteristics" = "#C85A17",
  "Household buffering" = "#2F5D9B"
)

plot_order <- unname(continuous_labels)

predictor_labels <- c(
  "Food-source diversity" =
    "<span style='color:#C85A17'>Food-source diversity</span>",
  "Imported-food reliance" =
    "<span style='color:#C85A17'>Imported-food reliance</span>",
  "Perishability" =
    "<span style='color:#C85A17'>Perishability</span>",
  "Household SEP" =
    "<span style='color:#2F5D9B'>Household SEP</span>",
  "Household education" =
    "<span style='color:#2F5D9B'>Household education</span>",
  "Crop richness" =
    "<span style='color:#2F5D9B'>Crop richness</span>"
)

main_plot_data <- continuous_results %>%
  mutate(
    nutrient = factor(nutrient, levels = analysis_nutrients),
    predictor = factor(predictor, levels = rev(plot_order)),
    domain = factor(
      domain,
      levels = c("Food-source characteristics", "Household buffering")
    )
  )

main_figure <- ggplot(
  main_plot_data,
  aes(x = estimate, y = predictor, colour = domain)
) +
  geom_vline(
    xintercept = 0,
    linetype = "dashed",
    linewidth = 0.45,
    colour = "grey30"
  ) +
  geom_hline(
    yintercept = 3.5,
    linewidth = 0.4,
    colour = "grey75"
  ) +
  geom_errorbar(
    aes(xmin = conf.low, xmax = conf.high),
    orientation = "y", width = 0,
    linewidth = 0.75
  ) +
  geom_point(size = 2.5) +
  facet_wrap(~nutrient, ncol = 2) +
  scale_colour_manual(values = domain_colours, guide = "none") +
  scale_y_discrete(labels = predictor_labels) +
  labs(
    x = "Standardized association with seasonal amplitude (95% CI)",
    y = NULL
  ) +
  theme_bw(base_size = 11) +
  theme(
    strip.background = element_rect(fill = "grey95", colour = "grey80"),
    strip.text = element_text(face = "bold", size = 11),
    panel.grid.major.y = element_blank(),
    panel.grid.minor = element_blank(),
    panel.grid.major.x = element_line(colour = "grey90", linewidth = 0.3),
    panel.spacing = grid::unit(1.1, "lines"),
    axis.text.y = ggtext::element_markdown(size = 10),
    axis.title.x = element_text(size = 11)
  )

save_plot_pair(
  main_figure,
  "determinants_of_micronutrient_seasonality_MAIN",
  width = 6,
  height = 6
)

# Compare residuals with fitted values and standardised residuals with
# theoretical normal quantiles within each nutrient.
diagnostic_points <- map_dfr(names(primary_models), function(nut) {

  model <- primary_models[[nut]]

  tibble(
    nutrient = nut,
    fitted = fitted(model),
    residual = resid(model),
    standardised_residual = as.numeric(scale(resid(model)))
  )
})

resid_plot <- ggplot(diagnostic_points, aes(x = fitted, y = residual)) +
  geom_hline(yintercept = 0, linetype = "dashed", linewidth = 0.4) +
  geom_point(alpha = 0.25, size = 0.8) +
  facet_wrap(
    ~factor(nutrient, levels = analysis_nutrients),
    scales = "free",
    ncol = 2
  ) +
  labs(x = "Fitted value", y = "Residual") +
  theme_classic(base_size = 10)

qq_data <- diagnostic_points %>%
  group_by(nutrient) %>%
  arrange(standardised_residual, .by_group = TRUE) %>%
  mutate(theoretical = qnorm(ppoints(n()))) %>%
  ungroup()

qq_plot <- ggplot(
  qq_data,
  aes(x = theoretical, y = standardised_residual)
) +
  geom_abline(
    intercept = 0,
    slope = 1,
    linetype = "dashed",
    linewidth = 0.4
  ) +
  geom_point(alpha = 0.30, size = 0.8) +
  facet_wrap(
    ~factor(nutrient, levels = analysis_nutrients),
    scales = "free",
    ncol = 2
  ) +
  labs(
    x = "Theoretical normal quantile",
    y = "Standardized residual"
  ) +
  theme_classic(base_size = 10)

save_plot_pair(
  resid_plot,
  "primary_model_residuals_vs_fitted_SI",
  width = 8,
  height = 6
)

save_plot_pair(
  qq_plot,
  "primary_model_residual_QQ_SI",
  width = 8,
  height = 6
)

saveRDS(
  list(
    primary_integrated_models = primary_models,
    raw_amplitude_sensitivity_models = raw_models
  ),
  file.path(output_dir, "determinants_of_seasonality_models.rds")
)

# 13. Check correlations in seasonal amplitude across nutrients ----------------

# Each participant contributes up to four scores. I use pairwise complete
# observations for each Spearman correlation.
pooled_data <- analysis_complete %>%
  mutate(
    nutrient = factor(
      as.character(display_name),
      levels = analysis_nutrients
    ),
    resp_id = factor(resp_id),
    hh_barcode = factor(hh_barcode)
  )

seasonality_wide <- pooled_data %>%
  select(resp_id, nutrient, seasonality_log_z) %>%
  distinct() %>%
  pivot_wider(
    names_from = nutrient,
    values_from = seasonality_log_z
  )

cross_nutrient_correlations <- seasonality_wide %>%
  select(-resp_id) %>%
  cor(
    use = "pairwise.complete.obs",
    method = "spearman"
  )

cross_nutrient_correlations_long <- cross_nutrient_correlations %>%
  as.data.frame() %>%
  rownames_to_column("nutrient_1") %>%
  pivot_longer(
    -nutrient_1,
    names_to = "nutrient_2",
    values_to = "spearman_rho"
  )

save_csv(
  cross_nutrient_correlations_long,
  "pooled_cross_nutrient_seasonality_correlations.csv"
)

# 14. Estimate shared associations across nutrients ----------------------------

# The pooled model estimates a common slope for each predictor and includes
# nutrient as a fixed effect. Participant and household random intercepts
# account for repeated observations within people and clustering within
# households.
pooled_formula <- as.formula(
  "seasonality_log_z ~
   nutrient +
   supply_diversity_z +
   imported_reliance_z +
   perishability_z +
   SEP_z +
   education_z +
   crop_richness_z +
   population_group +
   village_code +
   (1 | hh_barcode) +
   (1 | resp_id)"
)

pooled_model <- lmer(
  pooled_formula,
  data = pooled_data,
  REML = FALSE,
  control = lmerControl(
    optimizer = "bobyqa",
    optCtrl = list(maxfun = 200000)
  )
)

# The pooled coefficient tables report unadjusted p-values.
pooled_results_all <- broom.mixed::tidy(
  pooled_model,
  effects = "fixed",
  conf.int = TRUE,
  conf.method = "Wald"
)

pooled_continuous_results <- pooled_results_all %>%
  filter(term %in% continuous_terms) %>%
  mutate(
    predictor = recode(term, !!!continuous_labels),
    domain = recode(term, !!!continuous_domain)
  ) %>%
  select(
    predictor,
    domain,
    term,
    estimate,
    std.error,
    conf.low,
    conf.high,
    statistic,
    p.value
  )

save_csv(
  pooled_results_all,
  "pooled_model_all_coefficients.csv"
)

save_csv(
  pooled_continuous_results,
  "pooled_model_continuous_determinants.csv"
)

# 15. Check pooled model fit and collinearity ----------------------------------

pooled_collinearity <- performance::check_collinearity(
  pooled_model
) %>%
  as.data.frame() %>%
  as_tibble()

save_csv(
  pooled_collinearity,
  "pooled_model_collinearity.csv"
)

pooled_residuals <- resid(pooled_model)
pooled_fitted <- fitted(pooled_model)

pooled_re_var <- as.data.frame(
  VarCorr(pooled_model)
)

pooled_model_diagnostics <- tibble(
  n_observations = nobs(pooled_model),
  n_participants = n_distinct(pooled_data$resp_id),
  n_households = n_distinct(pooled_data$hh_barcode),

  singular_fit = isSingular(
    pooled_model,
    tol = 1e-4
  ),

  residual_mean = mean(pooled_residuals),
  residual_sd = sd(pooled_residuals),
  residual_skewness = skewness_simple(pooled_residuals),

  residual_fitted_correlation = cor(
    pooled_residuals,
    pooled_fitted,
    use = "complete.obs"
  ),

  participant_random_intercept_variance =
    pooled_re_var$vcov[
      pooled_re_var$grp == "resp_id"
    ][1],

  household_random_intercept_variance =
    pooled_re_var$vcov[
      pooled_re_var$grp == "hh_barcode"
    ][1],

  residual_variance =
    pooled_re_var$vcov[
      pooled_re_var$grp == "Residual"
    ][1]
)

save_csv(
  pooled_model_diagnostics,
  "pooled_model_diagnostics.csv"
)

pooled_diagnostic_data <- tibble(
  fitted = pooled_fitted,
  residual = pooled_residuals,
  standardized_residual =
    as.numeric(scale(pooled_residuals))
)

pooled_residual_plot <- ggplot(
  pooled_diagnostic_data,
  aes(x = fitted, y = residual)
) +
  geom_hline(
    yintercept = 0,
    linetype = "dashed",
    linewidth = 0.4
  ) +
  geom_point(
    alpha = 0.25,
    size = 0.8
  ) +
  labs(
    x = "Fitted value",
    y = "Residual"
  ) +
  theme_classic(base_size = 10)

pooled_qq_data <- pooled_diagnostic_data %>%
  arrange(standardized_residual) %>%
  mutate(
    theoretical = qnorm(
      ppoints(n())
    )
  )

pooled_qq_plot <- ggplot(
  pooled_qq_data,
  aes(
    x = theoretical,
    y = standardized_residual
  )
) +
  geom_abline(
    intercept = 0,
    slope = 1,
    linetype = "dashed",
    linewidth = 0.4
  ) +
  geom_point(
    alpha = 0.30,
    size = 0.8
  ) +
  labs(
    x = "Theoretical normal quantile",
    y = "Standardized residual"
  ) +
  theme_classic(base_size = 10)

save_plot_pair(
  pooled_residual_plot,
  "pooled_model_residuals_vs_fitted_SI",
  width = 6,
  height = 5
)

save_plot_pair(
  pooled_qq_plot,
  "pooled_model_residual_QQ_SI",
  width = 6,
  height = 5
)

# 16. Test whether associations differ among nutrients -------------------------

# First compare the common-slope model with a model allowing all six slopes to
# vary by nutrient. Both models use maximum likelihood.
pooled_interaction_formula <- as.formula(
  "seasonality_log_z ~
   nutrient *
     (supply_diversity_z +
      imported_reliance_z +
      perishability_z +
      SEP_z +
      education_z +
      crop_richness_z) +
   population_group +
   village_code +
   (1 | hh_barcode) +
   (1 | resp_id)"
)

pooled_interaction_model <- lmer(
  pooled_interaction_formula,
  data = pooled_data,
  REML = FALSE,
  control = lmerControl(
    optimizer = "bobyqa",
    optCtrl = list(maxfun = 200000)
  )
)

global_heterogeneity_cmp <- anova(
  pooled_model,
  pooled_interaction_model
)

pooled_global_heterogeneity_test <- tibble(
  test = "All continuous determinant × nutrient interactions",
  df = global_heterogeneity_cmp$Df[2],
  likelihood_ratio_chisq =
    global_heterogeneity_cmp$Chisq[2],
  p_value =
    global_heterogeneity_cmp$`Pr(>Chisq)`[2]
)

save_csv(
  pooled_global_heterogeneity_test,
  "pooled_global_nutrient_heterogeneity_test.csv"
)

# I then add one nutrient-by-predictor interaction at a time to the common-
# slope model and adjust the six likelihood-ratio tests together.
pooled_predictor_heterogeneity <- map_dfr(
  continuous_terms,
  function(pred) {

    interaction_formula <- update(
      pooled_formula,
      paste0(". ~ . + nutrient:", pred)
    )

    interaction_model <- lmer(
      interaction_formula,
      data = pooled_data,
      REML = FALSE,
      control = lmerControl(
        optimizer = "bobyqa",
        optCtrl = list(maxfun = 200000)
      )
    )

    cmp <- anova(
      pooled_model,
      interaction_model
    )

    tibble(
      term = pred,
      predictor = recode(
        pred,
        !!!continuous_labels
      ),
      df = cmp$Df[2],
      likelihood_ratio_chisq = cmp$Chisq[2],
      p_value = cmp$`Pr(>Chisq)`[2]
    )
  }
) %>%
  mutate(
    p_FDR = p.adjust(
      p_value,
      method = "BH"
    )
  )

save_csv(
  pooled_predictor_heterogeneity,
  "pooled_predictor_nutrient_heterogeneity_tests.csv"
)

# 17. Plot pooled estimates and save the fitted model --------------------------

pooled_plot_data <- pooled_continuous_results %>%
  mutate(
    predictor = factor(
      predictor,
      levels = rev(plot_order)
    ),
    domain = factor(
      domain,
      levels = c(
        "Food-source characteristics",
        "Household buffering"
      )
    )
  )

pooled_coefficient_plot <- ggplot(
  pooled_plot_data,
  aes(
    x = estimate,
    y = predictor,
    colour = domain
  )
) +
  geom_vline(
    xintercept = 0,
    linetype = "dashed",
    linewidth = 0.45,
    colour = "grey30"
  ) +
  geom_errorbar(
    aes(
      xmin = conf.low,
      xmax = conf.high
    ),
    orientation = "y", width = 0,
    linewidth = 0.8
  ) +
  geom_point(
    size = 2.7
  ) +
  scale_colour_manual(
    values = domain_colours,
    guide = "none"
  ) +
  labs(
    x = "Standardized association with micronutrient seasonality (95% CI)",
    y = NULL
  ) +
  theme_classic(base_size = 11)

save_plot_pair(
  pooled_coefficient_plot,
  "pooled_determinants_of_micronutrient_seasonality",
  width = 6,
  height = 4.5
)

saveRDS(
  pooled_model,
  file.path(
    output_dir,
    "pooled_determinants_of_seasonality_model.rds"
  )
)
