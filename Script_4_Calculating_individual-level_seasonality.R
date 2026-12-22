# Script 4 | Individual seasonality in micronutrient intake in Jumla, Nepal
#
# I estimate annual intake curves for 11 micronutrients from repeated 24-hour
# recalls. Each participant's score is the ratio of their highest to lowest
# fitted daily intake over the year. Scripts 5 and 7 use the resulting scores.
#
# Run from the project root after Script 1 in a fresh R session using UTF-8.
# Tables and fitted curves go to output_data/Script04 and plots to plots/Script04.
# SVG export requires svglite. Section 11 also requires lme4 and emmeans.
# To repeat the breastfeeding analysis from saved scores, run sections 1 and 11.

# 1. Set up the analysis -------------------------------------------------------

library(tidyverse)
library(lubridate)
library(mgcv)

input_file <- "output_data/Script01/Nutrient_intake_data.csv"
output_dir <- "output_data/Script04"
plot_dir   <- "plots/Script04"

dietary_file <- "input_data/Dietary_data_condensed.csv"
score_file <- "individual_nutrient_seasonality_scores_ALL.csv"

dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(plot_dir, recursive = TRUE, showWarnings = FALSE)

save_csv <- function(data, filename) {
  path <- file.path(output_dir, filename)
  readr::write_csv(data, path, na = "")
}

save_plot <- function(plot, filename, width, height, dpi = 600) {
  path <- file.path(plot_dir, filename)
  ggsave(path, plot = plot, width = width, height = height, dpi = dpi, bg = "white")
}

save_plot_pair <- function(plot, stem, width, height, dpi = 600) {
  save_plot(plot, paste0(stem, ".png"), width, height, dpi)
  save_plot(plot, paste0(stem, ".svg"), width, height, dpi)
}

# 2. Prepare daily intakes and define the micronutrients -----------------------

if (!file.exists(input_file)) stop("Run Script 1 first. Missing file: ", input_file)

intake_data <- read.csv(input_file) %>%
  mutate(
    date = as.Date(date),
    season_day = yday(date),
    resp_id = factor(resp_id),
    annual_sin = sin(2 * pi * season_day / 365.25),
    annual_cos = cos(2 * pi * season_day / 365.25),
    population_group = recode(
      resp_cat,
      "adol_fem" = "Adolescent girls",
      "adult_fem" = "Adult women",
      "adult_male" = "Adult men",
      "u5_child" = "Children"
    )
  )

# I exclude vitamin B12 because many recalls recorded zero intake. Its episodic
# consumption would require a separate two-part model, as in Script 3.
nutrient_metadata <- tribble(
  ~nutrient,                    ~display_name,       ~unit,     ~model_type, ~plot_order,
  "Calcium_mg",                 "Calcium",           "mg/day",  "one_part",   1,
  "Iron_mg",                    "Iron",              "mg/day",  "one_part",   2,
  "Zinc_mg",                    "Zinc",              "mg/day",  "one_part",   3,
  "VitaminC_mg",                "Vitamin C",         "mg/day",  "one_part",   4,
  "VitARE_µg",                  "Vitamin A",         "µg/day",  "one_part",  5,
  "VitaminE_mg",                "Vitamin E",         "mg/day",  "one_part",  6,
  "ThiaminB1_mg",               "Thiamin (B1)",      "mg/day",  "one_part",   7,
  "RiboflavinB2_mg",            "Riboflavin (B2)",   "mg/day",  "one_part",   8,
  "NiacinB3_mg",                "Niacin (B3)",       "mg/day",  "one_part",   9,
  "VitaminB6pyridoxine_mg",     "Vitamin B6",        "mg/day",  "one_part",   10,
  "FolateTotal_µg",             "Folate (B9)",       "µg/day",  "one_part",   11
)

one_part_nutrients <- nutrient_metadata$nutrient

# 3. Identify participants with sufficient longitudinal coverage ---------------

# I count distinct recall dates and survey months within each participant and
# population group. Eligibility requires at least 18 dates across at least 10
# months.
participant_coverage <- intake_data %>%
  group_by(resp_id, resp_cat, population_group) %>%
  summarise(
    n_recalls = n_distinct(date),
    n_months = n_distinct(recall_month),
    mean_age_y = mean(age_y_at_recall, na.rm = TRUE),
    .groups = "drop"
  )

# Keep the most frequently recorded village and household combination for each
# participant. Taking one row in a tie prevents duplicate scores when joining
# these identifiers.
participant_metadata <- intake_data %>%
  count(resp_id, village_code, hh_barcode, name = "n_records") %>%
  group_by(resp_id) %>%
  slice_max(n_records, n = 1, with_ties = FALSE) %>%
  ungroup() %>%
  select(resp_id, village_code, hh_barcode)

save_csv(participant_coverage, "participant_longitudinal_coverage.csv")

eligible_participants <- participant_coverage %>%
  filter(n_recalls >= 18, n_months >= 10)

cat("Participants retained:", nrow(eligible_participants), "of", nrow(participant_coverage), "\n")

save_csv(eligible_participants, "eligible_participants.csv")

intake_data_seasonality <- intake_data %>%
  semi_join(eligible_participants %>% select(resp_id), by = "resp_id")

# 4. Fit a hierarchical seasonal model for each nutrient -----------------------

# A cyclic smooth describes the shared seasonal pattern. A random intercept
# allows average intake to vary among participants. Random coefficients for the
# annual sine and cosine terms allow individual peaks to differ in timing and
# magnitude.
fit_one_part_seasonality <- function(data, nutrient, display_name) {

  message("Fitting one-part seasonal model for ", display_name)

  model_data <- data %>%
    select(
      resp_id, resp_cat, population_group,
      date, season_day, annual_sin, annual_cos, all_of(nutrient)
    ) %>%
    drop_na()

  y <- model_data[[nutrient]]

  # When intake includes zeros, add half the smallest positive intake
  # for this nutrient before taking logarithms.
  offset <- if (any(y <= 0)) 0.5 * min(y[y > 0], na.rm = TRUE) else 0

  model_data <- model_data %>%
    mutate(
      intake_original = .data[[nutrient]],
      intake_log = log(intake_original + offset)
    )

  model <- bam(
    intake_log ~
      s(season_day, bs = "cc", k = 12) +
      s(resp_id, bs = "re") +
      s(resp_id, annual_sin, bs = "re") +
      s(resp_id, annual_cos, bs = "re"),
    data = model_data,
    method = "fREML",
    discrete = TRUE,
    knots = list(season_day = c(0.5, 365.5))
  )

  list(
    model = model,
    data = model_data,
    nutrient = nutrient,
    display_name = display_name,
    offset = offset
  )
}

one_part_fits <- vector("list", length(one_part_nutrients))
names(one_part_fits) <- one_part_nutrients

for (nutrient_i in one_part_nutrients) {

  display_i <- nutrient_metadata %>%
    filter(nutrient == nutrient_i) %>%
    pull(display_name)

  one_part_fits[[nutrient_i]] <- fit_one_part_seasonality(
    intake_data_seasonality,
    nutrient = nutrient_i,
    display_name = display_i
  )
}

# 5. Predict daily intake across a full year for each participant --------------

# I predict on the same 365 days for everyone. On returning to the intake
# scale, I include the lognormal variance correction, subtract any offset and
# truncate negative values at zero.
predict_one_part_curves <- function(fit_object) {

  participant_info <- fit_object$data %>%
    distinct(resp_id, resp_cat, population_group)

  prediction_grid <- crossing(
    participant_info,
    season_day = 1:365
  ) %>%
    mutate(
      annual_sin = sin(2 * pi * season_day / 365.25),
      annual_cos = cos(2 * pi * season_day / 365.25)
    )

  predicted_log <- predict(
    fit_object$model,
    newdata = prediction_grid,
    type = "response"
  )

  residual_variance <- fit_object$model$sig2

  prediction_grid %>%
    mutate(
      fitted_intake = exp(predicted_log + 0.5 * residual_variance) - fit_object$offset,
      fitted_intake = pmax(fitted_intake, 0),
      nutrient = fit_object$nutrient,
      display_name = fit_object$display_name
    )
}

individual_curves <- map_dfr(one_part_fits, predict_one_part_curves)

curve_path <- file.path(output_dir, "individual_fitted_seasonal_curves_all_nutrients.rds")
saveRDS(individual_curves, curve_path)

# 6. Calculate and check individual seasonality scores -------------------------

# The peak-to-trough ratio and percentage increase are undefined when the
# fitted trough is zero. I also report the fitted range relative to the annual
# mean and relative to the peak.
individual_seasonality_scores <- individual_curves %>%
  group_by(
    resp_id, resp_cat, population_group,
    nutrient, display_name
  ) %>%
  summarise(
    mean_fitted_intake = mean(fitted_intake, na.rm = TRUE),
    min_fitted_intake = min(fitted_intake, na.rm = TRUE),
    max_fitted_intake = max(fitted_intake, na.rm = TRUE),
    min_day = season_day[which.min(fitted_intake)],
    max_day = season_day[which.max(fitted_intake)],

    relative_seasonal_amplitude =
      (max_fitted_intake - min_fitted_intake) / mean_fitted_intake,

    normalised_amplitude = 1 - (min_fitted_intake / max_fitted_intake),
    .groups = "drop"
  ) %>%
  left_join(
    eligible_participants %>%
      select(resp_id, n_recalls, n_months, mean_age_y),
    by = "resp_id"
  ) %>%
  left_join(
    participant_metadata,
    by = "resp_id"
  ) %>%
  left_join(
    nutrient_metadata %>%
      select(nutrient, unit, model_type, plot_order),
    by = "nutrient"
  ) %>%
  arrange(resp_id, plot_order) %>%
  mutate(
    peak_to_trough_ratio = if_else(
      is.finite(min_fitted_intake) & min_fitted_intake > 0 & is.finite(max_fitted_intake),
      max_fitted_intake / min_fitted_intake,
      NA_real_
    ),
    peak_to_trough_ratio = replace(peak_to_trough_ratio, !is.finite(peak_to_trough_ratio), NA_real_),
    percent_increase_from_trough = 100 * (peak_to_trough_ratio - 1)
  )

# Check for duplicate participant and nutrient combinations before export.
duplicate_check <- individual_seasonality_scores %>%
  count(resp_id, nutrient) %>%
  filter(n > 1)

if (nrow(duplicate_check) > 0) {
  warning("Duplicate participant x nutrient rows remain in the seasonality output.")
}

cat("Seasonality rows:", nrow(individual_seasonality_scores), "\n")
cat("Unique participants:", n_distinct(individual_seasonality_scores$resp_id), "\n")

save_csv(individual_seasonality_scores, score_file)

# 7. Check model fit and associations with recall coverage ---------------------

one_part_diagnostics <- map_dfr(one_part_fits, function(x) {

  s <- summary(x$model)

  tibble(
    nutrient = x$nutrient,
    display_name = x$display_name,
    model_component = "one_part",
    n_recalls = nrow(x$data),
    n_people = n_distinct(x$data$resp_id),
    population_smooth_edf = s$s.table["s(season_day)", "edf"],
    population_smooth_p = s$s.table["s(season_day)", "p-value"],
    deviance_explained = s$dev.expl,
    adjusted_r_squared = s$r.sq,
    AIC = AIC(x$model),
    residual_sd = sqrt(x$model$sig2),
    offset_used = x$offset
  )
})

save_csv(
  one_part_diagnostics,
  "individual_seasonality_model_diagnostics_ALL.csv"
)

# Use Spearman correlations to assess whether scores vary with the number of
# recall dates or months observed.
coverage_diagnostics <- individual_seasonality_scores %>%
  group_by(nutrient, display_name) %>%
  summarise(
    n_people = n(),
    n_with_ratio = sum(!is.na(peak_to_trough_ratio)),
    spearman_n_recalls = cor(
      peak_to_trough_ratio,
      n_recalls,
      use = "pairwise.complete.obs",
      method = "spearman"
    ),
    spearman_n_months = cor(
      peak_to_trough_ratio,
      n_months,
      use = "pairwise.complete.obs",
      method = "spearman"
    ),
    .groups = "drop"
  )

save_csv(
  coverage_diagnostics,
  "seasonality_score_coverage_diagnostics_ALL.csv"
)

# 8. Summarise scores by nutrient, population group and village ----------------

# Count all participants and report how many have a defined ratio. Only defined
# ratios contribute to the summary statistics.
summarise_scores <- function(data) {
  data %>%
    summarise(
      n_people = n(),
      n_with_ratio = sum(!is.na(peak_to_trough_ratio)),
      median_peak_to_trough_ratio = median(peak_to_trough_ratio, na.rm = TRUE),
      mean_peak_to_trough_ratio = if (n_with_ratio > 0) {
        mean(peak_to_trough_ratio, na.rm = TRUE)
      } else {
        NA_real_
      },
      lower_quartile = quantile(peak_to_trough_ratio, 0.25, na.rm = TRUE),
      upper_quartile = quantile(peak_to_trough_ratio, 0.75, na.rm = TRUE),
      .groups = "drop"
    )
}

seasonality_by_nutrient <- individual_seasonality_scores %>%
  group_by(nutrient, display_name, plot_order) %>%
  summarise_scores() %>%
  arrange(desc(median_peak_to_trough_ratio))

save_csv(seasonality_by_nutrient, "individual_seasonality_summary_by_nutrient.csv")

seasonality_by_group <- individual_seasonality_scores %>%
  group_by(nutrient, display_name, plot_order, resp_cat, population_group) %>%
  summarise_scores()

save_csv(seasonality_by_group, "individual_seasonality_summary_by_population_group.csv")

seasonality_by_village <- individual_seasonality_scores %>%
  group_by(nutrient, display_name, plot_order, village_code) %>%
  summarise_scores()

save_csv(seasonality_by_village, "individual_seasonality_summary_by_village.csv")

# 9. Plot the distribution of scores and check the fitted curves ---------------

nutrient_order <- nutrient_metadata %>%
  arrange(plot_order) %>%
  pull(display_name)

plot_score_data <- individual_seasonality_scores %>%
  filter(!is.na(peak_to_trough_ratio)) %>%
  mutate(display_name = factor(display_name, levels = nutrient_order))

seasonality_all_nutrients_plot <- ggplot(
  plot_score_data,
  aes(x = display_name, y = peak_to_trough_ratio)
) +
  geom_boxplot(outlier.shape = NA, width = 0.6) +
  geom_point(position = position_jitter(width = 0.12, seed = 123), alpha = 0.10, size = 0.6) +
  coord_flip() +
  labs(x = "", y = "Peak-to-trough ratio (fold)") +
  theme_classic(base_size = 11)

save_plot_pair(
  seasonality_all_nutrients_plot,
  "individual_seasonality_all_nutrients",
  width = 5,
  height = 6
)

seasonality_population_plot <- ggplot(
  plot_score_data,
  aes(x = population_group, y = peak_to_trough_ratio)
) +
  geom_boxplot(outlier.shape = NA, width = 0.6) +
  facet_wrap(~display_name, scales = "free_y", ncol = 3) +
  labs(x = "", y = "Peak-to-trough ratio (fold)") +
  theme_classic(base_size = 10) +
  theme(axis.text.x = element_text(angle = 35, hjust = 1))

save_plot_pair(
  seasonality_population_plot,
  "individual_seasonality_by_population_group_ALL",
  width = 6,
  height = 6
)

seasonality_village_plot <- ggplot(
  plot_score_data,
  aes(x = village_code, y = peak_to_trough_ratio)
) +
  geom_boxplot(outlier.shape = NA, width = 0.6) +
  facet_wrap(~display_name, scales = "free_y", ncol = 3) +
  labs(x = "Village", y = "Peak-to-trough ratio (fold)") +
  theme_classic(base_size = 10) +
  theme(axis.text.x = element_text(angle = 45, hjust = 1))

save_plot_pair(
  seasonality_village_plot,
  "individual_seasonality_by_village_ALL",
  width = 9,
  height = 9
)

# Average the individual curves across all eligible participants for a visual
# check. Script 1 estimates population curves separately for adults and
# adolescent girls.
population_curve_summary <- individual_curves %>%
  group_by(nutrient, display_name, season_day) %>%
  summarise(
    mean_fitted_intake = mean(fitted_intake, na.rm = TRUE),
    .groups = "drop"
  ) %>%
  mutate(display_name = factor(display_name, levels = nutrient_order))

population_curve_plot <- ggplot(
  population_curve_summary,
  aes(x = season_day, y = mean_fitted_intake)
) +
  geom_line(linewidth = 0.8) +
  facet_wrap(~display_name, scales = "free_y", ncol = 3) +
  scale_x_continuous(
    breaks = c(15, 46, 74, 105, 135, 166, 196, 227, 258, 288, 319, 349),
    labels = c("J", "F", "M", "A", "M", "J", "J", "A", "S", "O", "N", "D")
  ) +
  labs(x = "Month", y = "Mean fitted intake") +
  theme_classic(base_size = 10)

save_plot_pair(
  population_curve_plot,
  "population_fitted_curves_ALL_nutrients",
  width = 12,
  height = 12
)

# 10. Compare vitamin C peaks and troughs across population groups -------------

# Express each fitted extreme as a percentage of the participant's annual mean,
# then calculate the geometric mean of each percentage within groups.
individual_seasonality_scores %>%
  filter(
    display_name == "Vitamin C",
    is.finite(min_fitted_intake), min_fitted_intake > 0,
    is.finite(max_fitted_intake),
    is.finite(mean_fitted_intake), mean_fitted_intake > 0
  ) %>%
  group_by(population_group) %>%
  summarise(
    n = n(),
    trough_pct = 100 * exp(mean(log(min_fitted_intake / mean_fitted_intake))),
    peak_pct = 100 * exp(mean(log(max_fitted_intake / mean_fitted_intake))),
    peak_to_trough = peak_pct / trough_pct,
    .groups = "drop"
  ) %>%
  print()

# 11. Breastfeeding sensitivity analysis ---------------------------------------

# I repeat the population group comparisons using the saved scores. Exclusion
# applies to the comparisons only. The seasonal curves are fitted once using
# the full eligible sample.
scores_bf <- readr::read_csv(
  file.path(output_dir, score_file),
  show_col_types = FALSE
)

# Earlier score files contain only the fitted extrema.
if (!"peak_to_trough_ratio" %in% names(scores_bf)) {
  scores_bf <- scores_bf %>%
    mutate(peak_to_trough_ratio = if_else(
      min_fitted_intake > 0, max_fitted_intake / min_fitted_intake, NA_real_
    ))
}

dietary_data <- readr::read_csv(
  dietary_file,
  col_select = c(resp_id, child_breastfeeding_24h),
  show_col_types = FALSE
)

# Any report of breastfeeding in the previous 24 hours takes precedence. A
# child with no positive report needs at least one recorded zero to be
# classified as not breastfeeding. Otherwise status is unknown.
breastfeeding_status <- dietary_data %>%
  mutate(resp_id = as.character(resp_id)) %>%
  group_by(resp_id) %>%
  summarise(
    breastfeeding = case_when(
      any(child_breastfeeding_24h == 1, na.rm = TRUE) ~ "Breastfeeding",
      any(child_breastfeeding_24h == 0, na.rm = TRUE) ~ "Not breastfeeding",
      TRUE ~ "Unknown"
    ),
    .groups = "drop"
  )

seasonality_bf <- scores_bf %>%
  mutate(resp_id = as.character(resp_id)) %>%
  left_join(breastfeeding_status, by = "resp_id") %>%
  mutate(breastfeeding = replace_na(breastfeeding, "Unknown"))

# Count children once across all nutrients before applying exclusions.
breastfeeding_counts <- seasonality_bf %>%
  filter(population_group == "Children") %>%
  distinct(resp_id, breastfeeding) %>%
  count(breastfeeding)

print(breastfeeding_counts)

# Exclude children with positive or unknown status. Keep all older groups and
# require a valid ratio and both village and household identifiers.
seasonality_no_bf <- seasonality_bf %>%
  filter(
    population_group != "Children" |
      breastfeeding == "Not breastfeeding",
    !str_detect(display_name, regex("grams|total food|energy|protein|^fat$",
                                    ignore_case = TRUE)),
    is.finite(peak_to_trough_ratio),
    peak_to_trough_ratio >= 1,
    min_fitted_intake > 0,
    !is.na(village_code),
    !is.na(hh_barcode)
  ) %>%
  mutate(
    population_group = factor(
      population_group,
      levels = c("Children", "Adolescent girls",
                 "Adult women", "Adult men")
    ),
    village_code = factor(village_code),
    hh_barcode = factor(hh_barcode),
    seasonality_log = log(peak_to_trough_ratio)
  )

# Report the number of distinct participants with at least one valid score.
seasonality_no_bf %>%
  group_by(population_group) %>%
  summarise(n_participants = n_distinct(resp_id)) %>%
  print()

# Fit a separate model for each nutrient, adjusting for village and allowing
# for clustering within households. Apply the Tukey adjustment to all pairwise
# comparisons within the nutrient before retaining the three child contrasts.
breastfeeding_results <- map_dfr(
  unique(seasonality_no_bf$display_name),
  function(nut) {

    model <- lme4::lmer(
      seasonality_log ~ population_group +
        village_code + (1 | hh_barcode),
      data = filter(seasonality_no_bf, display_name == nut),
      REML = FALSE
    )

    # Compare non-breastfeeding children with other population groups
    emm <- emmeans::emmeans(model, ~ population_group)

    pairs(emm, adjust = "tukey") %>%
      as.data.frame() %>%
      as_tibble() %>%
      filter(str_starts(contrast, "Children")) %>%
      mutate(
        nutrient = nut,
        ratio_of_seasonality = exp(estimate),
        .before = 1
      )
  }
)

# Exponentiating the contrast gives the ratio of geometric mean seasonality
# scores. Values above one indicate greater seasonality in children.
breastfeeding_results %>%
  select(nutrient, contrast, ratio_of_seasonality, p.value) %>%
  print(n = Inf)

# Count nutrients with greater seasonality in children for each comparison.
breastfeeding_results %>%
  group_by(contrast) %>%
  summarise(
    n_nutrients = n(),
    n_higher = sum(estimate > 0),
    n_significantly_higher = sum(estimate > 0 & p.value < 0.05)
  ) %>%
  print()
