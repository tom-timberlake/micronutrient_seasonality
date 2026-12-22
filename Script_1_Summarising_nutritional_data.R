# Script 1 | Dietary intake and population-level seasonality in Jumla, Nepal
#
# Run from the project root in a fresh R session. Save this script as UTF-8
# to preserve the microgram symbol in the food composition data.
#
# Input:   input_data/Dietary_data_condensed.csv (one row per ingredient)
# Outputs: output_data/Script01/ (intakes, model diagnostics and fitted curves)
#          plots/Script01/ (seasonal intake figure in PNG and SVG formats)
#
# I calculate ingredient and recall totals for all participants. For the
# population curves I use adults and adolescent girls only. Script 4 estimates
# individual trajectories separately, including those of children under five.

# 1. Set up the analysis --------------------------------------------------------

library(tidyverse)
library(lubridate)
library(mgcv)
library(patchwork)
library(svglite)

input_file <- "input_data/Dietary_data_condensed.csv"
output_dir <- "output_data/Script01"
plot_dir <- "plots/Script01"

if (!file.exists(input_file)) stop("Cannot find ", input_file, ". Run from the project root.")
dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(plot_dir, recursive = TRUE, showWarnings = FALSE)

save_csv <- function(data, filename) {
  write.csv(data, file.path(output_dir, filename), row.names = FALSE)
}

dietary_data <- read.csv(input_file)

# 2. Calculate the contribution of each ingredient ------------------------------

# Remove questionnaire fields that are unnecessary for the intake analyses.
# Keep the food, household and participant identifiers for subsequent scripts.
dietary_data_subset <- dietary_data %>%
  dplyr::select(
    -food_time, -food_place, -food_item_label, -methods, -intv_barcode,
    -preg_outcome, -preg_enddate, -edd_avail, -edd,
    -vomit, -vomit_days, -diarrhoea, -diarrhoea_days,
    -measles, -measles_diagnose, -fever, -fever_days,
    -breathing, -breathing_problem_1, -breathing_problem_2, -breathing_problem_3,
    -breathing_problem_4, -breathing_problem_5, -breathing_problem_6,
    -breathing_problem_7, -breathing_problem_0, -breathing_diagnose,
    -ill_yesterday, -seek_care, -where_care,
    -who_care_1, -who_care_2, -who_care_3, -who_care_4, -who_care_5,
    -who_care_6, -who_care_7, -who_care_8, -who_care_9, -who_care_10,
    -act, -child_activity, -fast, -feast, -child_fluids, -solids_child,
    -nepmonth, -season_npmth, -name_eng_inFCT, -Rfood_measure_methods,
    -marriage, -children_yes_no, -attended_school, -recall_nr
  )

# Cooking losses are based on the USDA Table of Nutrient Retention Factors
# (Release 6, 2007). I assume full retention where the factor is missing.
# The spelling of the carotene fields follows the input file.
retention_columns <- c(
  "Calcium_retention", "Iron_retention", "Zinc_retention", "VitC_retention",
  "Thiamin_retention", "Riboflavin_retention", "Niacin_retention", "VitB6_retention",
  "Folate_retention", "VitB12_retention", "VitA_RE_retention",
  "Beta_catotene_retention", "Alpha_catotene_retention"
)

dietary_data_subset <- dietary_data_subset %>%
  dplyr::mutate(across(all_of(retention_columns), ~replace_na(., 1)))

# Multiply the amount eaten (g) by nutrient content per 100 g, divide by 100
# and apply the nutrient-specific retention factor where available.
diet_ingred_intake_data <- dietary_data_subset %>%
  dplyr::mutate(
    int_Energy_Kcal = ingredient_grams_consumed * Energy_Kcal_per100g / 100,
    int_Fat_g = ingredient_grams_consumed * Fat_g_per100g / 100,
    int_Protein_g = ingredient_grams_consumed * Protein_g_per100g / 100,
    int_Carbohydrate_g = ingredient_grams_consumed * Carbohydrate_g_per100g / 100,
    int_TotalFibre_g = ingredient_grams_consumed * TotalFibre_g_per100g / 100,
    int_Insolublefibre_g = ingredient_grams_consumed * Insolublefibre_g_per100g / 100,
    int_Solublefibre_g = ingredient_grams_consumed * Solublefibre_g_per100g / 100,
    int_Calcium_mg = (ingredient_grams_consumed * Calcium_mg_per100g / 100) * Calcium_retention,
    int_Iron_mg = (ingredient_grams_consumed * Iron_mg_per100g / 100) * Iron_retention,
    int_Zinc_mg = (ingredient_grams_consumed * Zinc_mg_per100g / 100) * Zinc_retention,
    int_VitaminC_mg = (ingredient_grams_consumed * VitaminC_mg_per100g / 100) * VitC_retention,
    int_ThiaminB1_mg = (ingredient_grams_consumed * ThiaminB1_mg_per100g / 100) * Thiamin_retention,
    int_RiboflavinB2_mg = (ingredient_grams_consumed * RiboflavinB2_mg_per100g / 100) * Riboflavin_retention,
    int_NiacinB3_mg = (ingredient_grams_consumed * NiacinB3_mg_per100g / 100) * Niacin_retention,
    int_VitaminB6pyridoxine_mg = (ingredient_grams_consumed * VitaminB6pyridoxine_mg_per100g / 100) * VitB6_retention,
    int_FolateTotal_µg = (ingredient_grams_consumed * FolateTotal_µg_per100g / 100) * Folate_retention,
    int_VitARE_µg = (ingredient_grams_consumed * VitARE_µg_per100g / 100) * VitA_RE_retention,
    int_Retinol_µg = ingredient_grams_consumed * Retinol_µg_per100g / 100,
    int_AlphaCarotene_µg = (ingredient_grams_consumed * AlphaCarotene_µg_per100g / 100) * Alpha_catotene_retention,
    int_BetaCarotene_µg = (ingredient_grams_consumed * BetaCarotene_µg_per100g / 100) * Beta_catotene_retention,
    int_VitaminE_mg = ingredient_grams_consumed * VitaminE_mg_per100g / 100,
    int_VitaminB12_µg = (ingredient_grams_consumed * VitaminB12_µg_per100g / 100) * VitB12_retention,
    int_Phytate_mg = ingredient_grams_consumed * Phytate_mg_per100g / 100
  )

# Missing ingredient weights and calculated contributions count as zero
# when summing intake within each 24-hour recall.
intake_columns <- c(
  "ingredient_grams_consumed", "int_Energy_Kcal", "int_Fat_g", "int_Protein_g",
  "int_Carbohydrate_g", "int_TotalFibre_g", "int_Insolublefibre_g", "int_Solublefibre_g",
  "int_Calcium_mg", "int_Iron_mg", "int_Zinc_mg", "int_VitaminC_mg", "int_ThiaminB1_mg",
  "int_RiboflavinB2_mg", "int_NiacinB3_mg", "int_VitaminB6pyridoxine_mg",
  "int_FolateTotal_µg", "int_VitARE_µg", "int_Retinol_µg", "int_AlphaCarotene_µg",
  "int_BetaCarotene_µg", "int_VitaminE_mg", "int_VitaminB12_µg", "int_Phytate_mg"
)

diet_ingred_intake_data <- diet_ingred_intake_data %>%
  dplyr::mutate(across(all_of(intake_columns), ~replace_na(., 0)))

# Pair consecutive ISO weeks (1 and 2, 3 and 4, etc.) to define fortnights.
# Day of year places recalls from both calendar years on one seasonal cycle.
diet_ingred_intake_data <- diet_ingred_intake_data %>%
  dplyr::mutate(
    date = as.Date(date),
    yr_day = yday(date),
    yr_week = isoweek(date),
    fortnight = (yr_week + 1) %/% 2
  )

save_csv(diet_ingred_intake_data, "diet_ingred_intake_data.csv")

# 3. Sum daily intakes for all participants -------------------------------------

# Retain demographic and physiological information for the adequacy analysis
# in Script 3. Remove the ingredient-level prefix from the nutrient totals.
nutrient_columns <- setdiff(intake_columns, "ingredient_grams_consumed")

daily_intakes <- diet_ingred_intake_data %>%
  dplyr::group_by(
    formid, resp_id, resp_cat, village_code, hh_barcode, date, recall_round, recall_month,
    month, season, sex, age_y_at_recall, currently_pregnant, mother_breastfeeding_2wks, periods_yet
  ) %>%
  dplyr::summarise(
    across(all_of(nutrient_columns), ~ sum(.x, na.rm = TRUE)),
    .groups = "drop"
  ) %>%
  dplyr::rename_with(~ sub("^int_", "", .x), all_of(nutrient_columns))

save_csv(daily_intakes, "Nutrient_intake_data.csv")

# 4. Calculate fortnightly means for adults and adolescent girls ----------------

# Children under five consume smaller quantities of food. I exclude them
# from these population means while retaining them in the all-age exports.
# Sum ingredients within each recall before averaging across recalls.
daily_intakes_no_child <- diet_ingred_intake_data %>%
  dplyr::filter(resp_cat != "u5_child") %>%
  dplyr::group_by(
    formid, resp_id, resp_cat, village_code, hh_barcode, date, yr_day, yr_week, fortnight
  ) %>%
  dplyr::summarise(
    int_Grams = sum(ingredient_grams_consumed, na.rm = TRUE),
    across(all_of(nutrient_columns), ~ sum(.x, na.rm = TRUE)),
    .groups = "drop"
  )

save_csv(daily_intakes_no_child, "Nutrient_intake_data_no_child.csv")

# Each recall contributes equally to its fortnightly mean. The mean day of
# year gives the position of each fortnight on the time axis.
fortnight_intakes <- daily_intakes_no_child %>%
  dplyr::group_by(fortnight) %>%
  dplyr::summarise(
    season_day = mean(yr_day, na.rm = TRUE),
    n_recalls = n(),
    Grams = mean(int_Grams, na.rm = TRUE),
    Energy = mean(int_Energy_Kcal, na.rm = TRUE),
    Fat = mean(int_Fat_g, na.rm = TRUE),
    Protein = mean(int_Protein_g, na.rm = TRUE),
    Calcium = mean(int_Calcium_mg, na.rm = TRUE),
    Iron = mean(int_Iron_mg, na.rm = TRUE),
    Zinc = mean(int_Zinc_mg, na.rm = TRUE),
    VitC = mean(int_VitaminC_mg, na.rm = TRUE),
    VitB1 = mean(int_ThiaminB1_mg, na.rm = TRUE),
    VitB2 = mean(int_RiboflavinB2_mg, na.rm = TRUE),
    VitB3 = mean(int_NiacinB3_mg, na.rm = TRUE),
    VitB6 = mean(int_VitaminB6pyridoxine_mg, na.rm = TRUE),
    Folate = mean(int_FolateTotal_µg, na.rm = TRUE),
    VitA = mean(int_VitARE_µg, na.rm = TRUE),
    VitE = mean(int_VitaminE_mg, na.rm = TRUE),
    VitB12 = mean(int_VitaminB12_µg, na.rm = TRUE),
    .groups = "drop"
  ) %>%
  dplyr::arrange(season_day)

save_csv(fortnight_intakes, "fortnight_intakes_no_child.csv")

# 5. Fit cyclic generalised additive models to fortnightly means ----------------

# I fit a separate Gamma model with a log link to each response. The cyclic
# cubic spline joins smoothly across the December-January boundary. All
# responses use the same basis dimension and gamma setting. REML estimates
# smoothness separately for each response. Each fortnight has equal weight.
GAM_k <- 14
GAM_knots <- list(season_day = c(0.5, 365.5))

# Total food mass is modelled alongside the nutrients but omitted from the
# figure. The remaining rows define the panel labels, units and order.
nutrient_metadata <- tibble::tribble(
  ~nutrient,  ~plot_title,              ~unit_label, ~figure_order,
  "Grams",    "All food intake",        "grams",     NA,
  "Energy",   "Energy",                 "kcal",       1,
  "Fat",      "Fat",                    "g",          2,
  "Protein",  "Protein",                "g",          3,
  "Calcium",  "Calcium",                "mg",         4,
  "Iron",     "Iron",                   "mg",         5,
  "Zinc",     "Zinc",                   "mg",         6,
  "VitA",     "Vitamin A",              "µg",         7,
  "VitC",     "Vitamin C",              "mg",         8,
  "VitE",     "Vitamin E",              "mg",         9,
  "VitB1",    "Thiamin (B1)",           "mg",        10,
  "VitB2",    "Riboflavin (B2)",        "mg",        11,
  "VitB3",    "Niacin (B3)",            "mg",        12,
  "VitB6",    "Vitamin B6",             "mg",        13,
  "Folate",   "Folate (B9)",            "µg",        14,
  "VitB12",   "Vitamin B12",            "µg",        15
)

# Gamma models require strictly positive responses.
non_positive_values <- nutrient_metadata$nutrient %>%
  purrr::map_dfr(function(x) {
    tibble(
      nutrient = x,
      n_non_positive = sum(fortnight_intakes[[x]] <= 0 | is.na(fortnight_intakes[[x]]))
    )
  }) %>%
  dplyr::filter(n_non_positive > 0)

if (nrow(non_positive_values) > 0) {
  print(non_positive_values)
  stop("Check the missing or non-positive fortnightly means listed above.")
}

fit_cyclic_gam <- function(response_name, data) {
  model_formula <- as.formula(
    paste0(response_name, " ~ s(season_day, bs = 'cc', k = ", GAM_k, ")")
  )

  mgcv::gam(
    formula = model_formula,
    family = Gamma(link = "log"),
    data = data,
    method = "REML",
    gamma = 0.8,
    knots = GAM_knots
  )
}

gam_models <- nutrient_metadata$nutrient %>%
  set_names() %>%
  purrr::map(~fit_cyclic_gam(.x, fortnight_intakes))

# 6. Check model fit and spline basis dimension ---------------------------------

# The k-check uses random permutations. A fixed seed makes the diagnostic
# reproducible. The smooth P values in both CSV exports are unadjusted.
set.seed(1)
gam_diagnostics <- purrr::imap_dfr(gam_models, function(model, nutrient_name) {
  model_summary <- summary(model)
  smooth_table <- model_summary$s.table
  k_table <- mgcv::k.check(model)

  tibble(
    nutrient = nutrient_name,
    n_fortnights = nobs(model),
    edf = unname(smooth_table[1, "edf"]),
    reference_df = unname(smooth_table[1, "Ref.df"]),
    smooth_p_value = unname(smooth_table[1, ncol(smooth_table)]),
    deviance_explained = model_summary$dev.expl,
    adjusted_r_squared = model_summary$r.sq,
    AIC = AIC(model),
    k_prime = unname(k_table[1, 1]),
    k_index = unname(k_table[1, 3]),
    k_check_p_value = unname(k_table[1, 4])
  )
})

save_csv(gam_diagnostics, "Nutrient_GAM_diagnostics.csv")

# A low k-index and small P value flag residual structure for inspection.
# Compare the effective degrees of freedom (edf) with the upper limit (k_prime).
problematic_k <- gam_diagnostics %>%
  dplyr::filter(!is.na(k_index), !is.na(k_check_p_value), k_index < 1, k_check_p_value < 0.05)

if (nrow(problematic_k) > 0) {
  warning("Inspect the spline diagnostics for ", paste(problematic_k$nutrient, collapse = ", "))
}

# 7. Predict mean intake over the annual cycle ----------------------------------

# Evaluate each fitted curve on a daily grid to locate peaks and troughs
# between sampling rounds. The dates are model estimates.
prediction_grid <- tibble(season_day = 1:365)

# Construct pointwise 95% confidence intervals on the log scale and
# back-transform to the original intake units.
predict_cyclic_gam <- function(model, nutrient_name) {
  pred <- predict(model, newdata = prediction_grid, type = "link", se.fit = TRUE)

  tibble(
    season_day = prediction_grid$season_day,
    nutrient = nutrient_name,
    fit = exp(pred$fit),
    lower_95 = exp(pred$fit - 1.96 * pred$se.fit),
    upper_95 = exp(pred$fit + 1.96 * pred$se.fit)
  )
}

all_predictions_long <- purrr::imap_dfr(gam_models, predict_cyclic_gam)

# Save fitted means in wide format and retain interval bounds in long format.
combined_GAM_nutrients <- all_predictions_long %>%
  dplyr::select(season_day, nutrient, fit) %>%
  tidyr::pivot_wider(names_from = nutrient, values_from = fit, names_prefix = "pred_")

save_csv(combined_GAM_nutrients, "Nutrient_intakes_GAM_preds.csv")
save_csv(all_predictions_long, "Nutrient_intakes_GAM_predictions_long.csv")

# 8. Plot fortnightly observations and fitted seasonal curves -------------------

month_breaks <- c(1, 32, 60, 91, 121, 152, 182, 213, 244, 274, 305, 335)
month_labels <- c("J", "F", "M", "A", "M", "J", "J", "A", "S", "O", "N", "D")

make_seasonality_plot <- function(nutrient, plot_title, unit_label) {

  nutrient_name <- nutrient

  observed_data <- fortnight_intakes %>%
    dplyr::select(season_day, observed = all_of(nutrient_name))

  prediction_data <- all_predictions_long %>%
    dplyr::filter(.data$nutrient == .env$nutrient_name)

  ggplot() +
    geom_ribbon(
      data = prediction_data,
      aes(x = season_day, ymin = lower_95, ymax = upper_95),
      alpha = 0.15
    ) +
    geom_line(
      data = prediction_data,
      aes(x = season_day, y = fit),
      linewidth = 1.1
    ) +
    geom_point(
      data = observed_data,
      aes(x = season_day, y = observed),
      size = 2
    ) +
    scale_x_continuous(
      name = "",
      breaks = month_breaks,
      labels = month_labels,
      limits = c(1, 365),
      expand = expansion(mult = c(0.005, 0.005))
    ) +
    scale_y_continuous(
      limits = c(0, NA),
      expand = expansion(mult = c(0, 0.05))
    ) +
    labs(
      title = plot_title,
      y = paste0("Mean daily intake (", unit_label, ")")
    ) +
    theme_classic(base_size = 14) +
    theme(
      axis.text.x = element_text(color = "black"),
      axis.text.y = element_text(color = "black"),
      plot.title = element_text(size = rel(1)),
      axis.title = element_text(size = rel(0.9))
    )
}

plot_metadata <- nutrient_metadata %>%
  dplyr::filter(!is.na(figure_order)) %>%
  dplyr::arrange(figure_order)

seasonality_plots <- purrr::pmap(
  plot_metadata %>%
    dplyr::select(nutrient, plot_title, unit_label),
  make_seasonality_plot
) %>%
  set_names(plot_metadata$nutrient)

all_nutrients_seasonal_plot <- patchwork::wrap_plots(seasonality_plots, ncol = 3)

for (extension in c("png", "svg")) {
  filename <- paste0("nutrients_seasonality_cyclic_GAM_all_nutrients.", extension)
  ggsave(
    filename = file.path(plot_dir, filename),
    plot = all_nutrients_seasonal_plot,
    width = 10, height = 12, units = "in", dpi = 600, bg = "white"
  )
}

# 9. Summarise the magnitude and timing of seasonality --------------------------

# The peak-to-trough ratio is the fitted annual maximum divided by the
# minimum. A ratio of 2 indicates that peak intake is twice the minimum.
# Script 2 also uses normalised amplitude, the proportional fall from peak
# to trough. The annual mean gives equal weight to each fitted day.
#
# peak_length_weeks records the shorter interval between the two extrema
# around the annual cycle. It does not measure the duration of the peak.
circular_day_difference <- function(day_1, day_2, cycle_length = 365) {
  raw_difference <- abs(day_1 - day_2)
  pmin(raw_difference, cycle_length - raw_difference)
}

# Use a non-leap year to label days 1-365 with calendar dates.
reference_year_start <- as.Date("2022-01-01")

nutrient_seasonality_summary <- all_predictions_long %>%
  dplyr::group_by(nutrient) %>%
  dplyr::summarise(
    min_value = min(fit),
    max_value = max(fit),
    mean_value = mean(fit),
    peak_trough_ratio = if_else(min_value > 0, max_value / min_value, NA_real_),
    normalised_amplitude = 1 - (min_value / max_value),
    fitted_curve_cv = sd(fit) / mean_value,
    fitted_curve_relative_range = (max_value - min_value) / mean_value,
    min_day_of_year = season_day[which.min(fit)],
    max_day_of_year = season_day[which.max(fit)],
    .groups = "drop"
  ) %>%
  dplyr::mutate(
    min_week = min_day_of_year / 7,
    max_week = max_day_of_year / 7,
    peak_length_weeks = circular_day_difference(min_day_of_year, max_day_of_year) / 7,
    min_date = format(reference_year_start + min_day_of_year - 1, "%d %b"),
    max_date = format(reference_year_start + max_day_of_year - 1, "%d %b")
  ) %>%
  dplyr::left_join(
    gam_diagnostics %>%
      dplyr::select(nutrient, edf, smooth_p_value, deviance_explained, k_index, k_check_p_value),
    by = "nutrient"
  ) %>%
  dplyr::mutate(percent_increase_from_trough = 100 * (peak_trough_ratio - 1)) %>%
  dplyr::arrange(desc(peak_trough_ratio))

save_csv(nutrient_seasonality_summary, "Nutrient_seasonality_summary.csv")
