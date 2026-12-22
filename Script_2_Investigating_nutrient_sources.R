# Script 2 | Food sources and seasonal variation in intake in Jumla, Nepal
#
# I estimate the contribution of different foods and their origins to nutrient
# intake, then model seasonal changes in the amounts of food consumed.
#
# Run from the project root in a fresh R session after Script 1. Use UTF-8
# to preserve the units in the nutrient names. Tables go to output_data/Script02
# and figures to plots/Script02. SVG export requires svglite.

# 1. Set up the analysis -------------------------------------------------------

library(tidyverse)
library(lubridate)
library(mgcv)
library(patchwork)
library(ggrepel)

diet_input_file <- "output_data/Script01/diet_ingred_intake_data.csv"
fortnight_input_file <- "output_data/Script01/fortnight_intakes_no_child.csv"
seasonality_input_file <- "output_data/Script01/Nutrient_seasonality_summary.csv"

output_dir <- "output_data/Script02"
plot_dir <- "plots/Script02"

for (path in c(diet_input_file, fortnight_input_file, seasonality_input_file)) {
  if (!file.exists(path)) stop("Cannot find ", path, ". Run Script 1 first.")
}

dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(plot_dir, recursive = TRUE, showWarnings = FALSE)

save_csv <- function(data, filename) {
  path <- file.path(output_dir, filename)
  readr::write_csv(data, path, na = "")
}

save_plot <- function(plot, filename, width, height, dpi = 600) {
  path <- file.path(plot_dir, filename)
  ggsave(
    filename = path,
    plot = plot,
    width = width,
    height = height,
    dpi = dpi,
    bg = "white"
  )
}

save_plot_pair <- function(plot, stem, width, height, dpi = 600) {
  save_plot(plot, paste0(stem, ".png"), width, height, dpi)
  save_plot(plot, paste0(stem, ".svg"), width, height, dpi)
}

# Rank foods separately within each nutrient panel and remove the nutrient
# suffix from the axis labels.
reorder_within <- function(x, by, within, fun = mean, sep = "___", ...) {
  new_x <- paste(x, within, sep = sep)
  stats::reorder(new_x, by, FUN = fun)
}

scale_x_reordered <- function(..., sep = "___") {
  scale_x_discrete(
    labels = function(x) gsub(paste0(sep, ".+$"), "", x),
    ...
  )
}

# 2. Prepare the dietary data and classify foods -------------------------------

diet_ingred_intake_data <- read.csv(diet_input_file)
fortnight_intakes <- read.csv(fortnight_input_file)
seasonality_summary <- read.csv(seasonality_input_file)

diet_ingred_intake_data <- diet_ingred_intake_data %>%
  mutate(date = as.Date(date))

diet_data <- diet_ingred_intake_data %>%
  mutate(
    Grams = ingredient_grams_consumed,
    Energy = int_Energy_Kcal,
    Fat = int_Fat_g,
    Protein = int_Protein_g,
    Calcium = int_Calcium_mg,
    Iron = int_Iron_mg,
    Zinc = int_Zinc_mg,
    VitA = int_VitARE_µg,
    VitC = int_VitaminC_mg,
    VitE = int_VitaminE_mg,
    VitB1 = int_ThiaminB1_mg,
    VitB2 = int_RiboflavinB2_mg,
    VitB3 = int_NiacinB3_mg,
    VitB6 = int_VitaminB6pyridoxine_mg,
    Folate = int_FolateTotal_µg,
    VitB12 = int_VitaminB12_µg
  )

nutrient_metadata <- tibble::tribble(
  ~nutrient, ~display_name,       ~unit_label, ~plot_order,
  "Energy",  "Energy",            "kcal",       1,
  "Fat",     "Fat",               "g",          2,
  "Protein", "Protein",           "g",          3,
  "Calcium", "Calcium",           "mg",         4,
  "Iron",    "Iron",              "mg",         5,
  "Zinc",    "Zinc",              "mg",         6,
  "VitA",    "Vitamin A",         "µg",         7,
  "VitC",    "Vitamin C",         "mg",         8,
  "VitE",    "Vitamin E",         "mg",         9,
  "VitB1",   "Thiamin (B1)",      "mg",        10,
  "VitB2",   "Riboflavin (B2)",   "mg",        11,
  "VitB3",   "Niacin (B3)",       "mg",        12,
  "VitB6",   "Vitamin B6",        "mg",        13,
  "Folate",  "Folate (B9)",       "µg",        14,
  "VitB12",  "Vitamin B12",       "µg",        15,
  "Grams",   "All food intake",   "g",         NA
)

nutrient_names <- nutrient_metadata$nutrient

# I adapted the FAO dietary diversity groups (Kennedy et al., 2011) to the
# foods recorded in Jumla. Unmatched categories are grouped under Other.
diet_data <- diet_data %>%
  mutate(
    broader_grouping = case_when(
      food_grouping == "other" ~ "Other",
      food_grouping == "oils" ~ "Oils",
      food_grouping == "herbs_spices" ~ "Other",
      food_grouping == "modern_grains" ~ "Cereal crops",
      food_grouping == "pulses" ~ "Pulses",
      food_grouping == "tubers" ~ "Tubers",
      food_grouping == "leafy_greens" ~ "Leafy greens",
      food_grouping == "traditional_grains" ~ "Cereal crops",
      food_grouping == "other_veg" ~ "Vegetables",
      food_grouping == "dairy" ~ "Animal products",
      food_grouping == "orange_veg" ~ "Vegetables",
      food_grouping == "market_foods" ~ "Other",
      food_grouping == "fruit" ~ "Fruits",
      food_grouping == "meat_fish" ~ "Animal products",
      food_grouping == "fortified_food" ~ "Fortified food",
      food_grouping == "eggs" ~ "Animal products",
      food_grouping == "nuts" ~ "Other",
      TRUE ~ "Other"
    )
  )

food_group_levels <- c(
  "Animal products",
  "Cereal crops",
  "Fortified food",
  "Fruits",
  "Leafy greens",
  "Oils",
  "Pulses",
  "Tubers",
  "Vegetables",
  "Other"
)

food_group_colors <- c(
  "Vegetables" = "#CAE0AC",
  "Tubers" = "#68312D",
  "Pulses" = "#b8c9dc",
  "Other" = "#7BAFDD",
  "Oils" = "#1A66AB",
  "Leafy greens" = "#4CB364",
  "Fruits" = "#F3EC5A",
  "Fortified food" = "#DC3439",
  "Cereal crops" = "#EE8238",
  "Animal products" = "#863771"
)

source_colors <- c(
  "Imported" = "#EE8238",
  "Locally produced" = "#CAE0AC",
  "Wild harvested" = "#8fa33f",
  "Unknown" = "grey70"
)

month_breaks <- c(1, 32, 60, 91, 121, 152, 182, 213, 244, 274, 305, 335)
month_labels <- c("J", "F", "M", "A", "M", "J", "J", "A", "S", "O", "N", "D")

# 3. Estimate annual and fortnightly contributions by food origin --------------

# I pool recalls from all age groups. Wild harvesting takes precedence over the
# local or imported classification. Only foods of known origin contribute to
# the denominators in this section.
classify_source <- function(cultivated_wild, local_imported) {
  case_when(
    cultivated_wild == "W" ~ "Wild harvested",
    local_imported == "local" ~ "Locally produced",
    local_imported == "import" ~ "Imported",
    TRUE ~ "Unknown"
  )
}

source_data <- diet_data %>%
  mutate(source = classify_source(cultivated_wild, local_imported)) %>%
  filter(source != "Unknown") %>%
  mutate(
    source = factor(
      source,
      levels = c("Imported", "Wild harvested", "Locally produced")
    )
  )

nutrient_source_annual <- source_data %>%
  group_by(source) %>%
  summarise(
    across(all_of(nutrient_names), ~ sum(.x, na.rm = TRUE)),
    .groups = "drop"
  )

annual_source_long <- nutrient_source_annual %>%
  pivot_longer(
    cols = all_of(nutrient_names),
    names_to = "nutrient",
    values_to = "amount"
  ) %>%
  group_by(nutrient) %>%
  mutate(proportion = amount / sum(amount, na.rm = TRUE)) %>%
  ungroup() %>%
  left_join(nutrient_metadata, by = "nutrient")

# Order nutrients and total food mass by the share produced locally.
local_order <- annual_source_long %>%
  filter(source == "Locally produced") %>%
  arrange(desc(proportion)) %>%
  pull(nutrient)

annual_source_long <- annual_source_long %>%
  mutate(nutrient = factor(nutrient, levels = local_order))

save_csv(annual_source_long, "nutrient_source_annual.csv")

nutrient_source_plot <- ggplot(
  annual_source_long,
  aes(x = nutrient, y = proportion, fill = source)
) +
  geom_col() +
  scale_fill_manual(
    values = source_colors[c("Imported", "Locally produced", "Wild harvested")],
    name = "Source"
  ) +
  scale_y_continuous(labels = scales::percent_format()) +
  labs(
    title = "A",
    x = "",
    y = "Source of nutrient"
  ) +
  theme_minimal(base_size = 12) +
  theme(
    axis.text.x = element_text(angle = 45, hjust = 1),
    legend.position = "right"
  )

# Calculate shares within each fortnight. The seasonal panel shows the share of
# total food mass from each source.
nutrient_source_fortnight <- source_data %>%
  group_by(fortnight, source) %>%
  summarise(
    across(all_of(nutrient_names), ~ sum(.x, na.rm = TRUE)),
    .groups = "drop"
  ) %>%
  pivot_longer(
    cols = all_of(nutrient_names),
    names_to = "nutrient",
    values_to = "amount"
  ) %>%
  group_by(fortnight, nutrient) %>%
  mutate(proportion = amount / sum(amount, na.rm = TRUE)) %>%
  ungroup()

save_csv(nutrient_source_fortnight, "nutrient_source_fortnightly.csv")

diet_mass_source <- nutrient_source_fortnight %>%
  filter(nutrient == "Grams")

source_seasonality_plot <- ggplot(
  diet_mass_source,
  aes(x = fortnight, y = proportion, fill = source)
) +
  geom_col() +
  scale_fill_manual(
    values = source_colors[c("Imported", "Locally produced", "Wild harvested")],
    name = "Source"
  ) +
  scale_y_continuous(labels = scales::percent_format()) +
  scale_x_continuous(
    breaks = seq(1, 26, length.out = 12),
    labels = month_labels,
    expand = expansion(mult = c(0.01, 0.01))
  ) +
  labs(
    title = "B",
    x = "Month",
    y = "Percentage of diet by mass"
  ) +
  theme_minimal(base_size = 12) +
  theme(legend.position = "none")

nutrient_origin_and_seasonality_plot <- nutrient_source_plot / source_seasonality_plot +
  plot_layout(heights = c(1, 1))

save_plot_pair(
  nutrient_origin_and_seasonality_plot,
  "nutrient_origin_and_seasonality",
  width = 6,
  height = 8,
  dpi = 500
)

# 4. Compare local sourcing and seasonal amplitude across nutrients ------------

# Each observation is a nutrient. I compare the local share across all
# participants with the proportional decline from peak to trough (1 −
# minimum/maximum) for adults and adolescent girls from Script 1.
proportions_local <- annual_source_long %>%
  filter(source == "Locally produced") %>%
  transmute(
    nutrient = as.character(nutrient),
    proportion_local = proportion
  )

seasonality_source_data <- seasonality_summary %>%
  left_join(proportions_local, by = "nutrient") %>%
  filter(nutrient != "Grams")

seasonality_local_model <- lm(
  normalised_amplitude ~ proportion_local,
  data = seasonality_source_data
)

model_summary <- summary(seasonality_local_model)

local_model_stats <- tibble(
  r_squared = model_summary$r.squared,
  adjusted_r_squared = model_summary$adj.r.squared,
  p_value = coef(model_summary)[2, 4],
  estimate = coef(model_summary)[2, 1],
  standard_error = coef(model_summary)[2, 2]
)

save_csv(seasonality_source_data, "seasonality_vs_local_source_data.csv")
save_csv(local_model_stats, "seasonality_vs_local_source_model.csv")

model_label <- paste0(
  "R² = ", sprintf("%.2f", local_model_stats$r_squared),
  "\np = ", format.pval(local_model_stats$p_value, digits = 2, eps = 0.001)
)

seasonality_local_source_plot <- ggplot(
  seasonality_source_data,
  aes(x = proportion_local, y = normalised_amplitude, label = nutrient)
) +
  geom_point(size = 3) +
  geom_smooth(method = "lm", se = TRUE, colour = "black") +
  geom_label_repel(
    size = 3.5,
    seed = 123,
    box.padding = 0.25,
    fill = "white",
    label.size = 0,
    max.overlaps = Inf
  ) +
  annotate(
    "text",
    x = min(seasonality_source_data$proportion_local, na.rm = TRUE),
    y = max(seasonality_source_data$normalised_amplitude, na.rm = TRUE),
    label = model_label,
    hjust = 0,
    vjust = 1,
    size = 4
  ) +
  labs(
    x = "Proportion of nutrient sourced locally",
    y = "Seasonality of nutrient intake"
  ) +
  theme_classic(base_size = 12)

save_plot_pair(
  seasonality_local_source_plot,
  "nutrient_seasonality_vs_local_source",
  width = 6,
  height = 6
)

# 5. Calculate annual contributions by food group ------------------------------

# These totals include all participants and foods of unknown origin.
food_group_annual <- diet_data %>%
  group_by(broader_grouping) %>%
  summarise(
    across(all_of(nutrient_names), ~ sum(.x, na.rm = TRUE)),
    .groups = "drop"
  ) %>%
  pivot_longer(
    cols = all_of(nutrient_names),
    names_to = "nutrient",
    values_to = "amount"
  ) %>%
  group_by(nutrient) %>%
  mutate(proportion = amount / sum(amount, na.rm = TRUE)) %>%
  ungroup() %>%
  left_join(nutrient_metadata, by = "nutrient") %>%
  mutate(
    nutrient = factor(
      nutrient,
      levels = nutrient_metadata %>%
        arrange(plot_order) %>%
        pull(nutrient)
    ),
    broader_grouping = factor(broader_grouping, levels = food_group_levels)
  )

save_csv(food_group_annual, "food_group_annual_nutrient_contributions.csv")

food_groups_contribution_plot <- ggplot(
  food_group_annual,
  aes(x = nutrient, y = proportion, fill = broader_grouping)
) +
  geom_col() +
  scale_fill_manual(values = food_group_colors, name = "Food group", drop = FALSE) +
  scale_y_continuous(labels = scales::percent_format()) +
  scale_x_discrete(
    labels = setNames(nutrient_metadata$display_name, nutrient_metadata$nutrient)
  ) +
  labs(
    x = "",
    y = "Proportional contribution"
  ) +
  theme_minimal(base_size = 11) +
  theme(
    axis.text.x = element_text(angle = 45, hjust = 1)
  )

save_plot_pair(
  food_groups_contribution_plot,
  "food_group_annual_nutrient_contributions",
  width = 8,
  height = 6
)

# 6. Calculate fortnightly mean intakes by food group --------------------------

# I restrict this analysis to adults and adolescent girls, as in Script 1. Each
# completed recall contributes once per food group. A group absent from a
# completed recall contributes zero. Missed interviews contribute no rows.
diet_no_child <- diet_data %>%
  filter(resp_cat != "u5_child")

interviews_no_child <- diet_no_child %>%
  distinct(formid, resp_id, date, fortnight, yr_day)

food_group_daily_consumed <- diet_no_child %>%
  group_by(formid, resp_id, date, fortnight, yr_day, broader_grouping) %>%
  summarise(
    across(all_of(nutrient_names), ~ sum(.x, na.rm = TRUE)),
    .groups = "drop"
  )

food_group_daily_complete <- interviews_no_child %>%
  tidyr::crossing(broader_grouping = food_group_levels) %>%
  left_join(
    food_group_daily_consumed,
    by = c("formid", "resp_id", "date", "fortnight", "yr_day", "broader_grouping")
  ) %>%
  mutate(
    across(all_of(nutrient_names), ~ replace_na(.x, 0))
  )

# Use the mean day of year for each sampling round from Script 1.
fortnight_day_lookup <- fortnight_intakes %>%
  select(fortnight, season_day) %>%
  distinct()

food_group_fortnight_means <- food_group_daily_complete %>%
  group_by(fortnight, broader_grouping) %>%
  summarise(
    n_interviews = n(),
    across(all_of(nutrient_names), ~ mean(.x, na.rm = TRUE)),
    .groups = "drop"
  ) %>%
  left_join(fortnight_day_lookup, by = "fortnight") %>%
  arrange(broader_grouping, season_day)

save_csv(food_group_daily_complete, "food_group_daily_intakes_complete.csv")
save_csv(food_group_fortnight_means, "food_group_fortnightly_mean_intakes.csv")

# Each group has the same denominator within a round, so the stacked means give
# the mean daily intake of each nutrient.
food_group_fortnight_long <- food_group_fortnight_means %>%
  pivot_longer(
    cols = all_of(nutrient_names),
    names_to = "nutrient",
    values_to = "mean_contribution"
  ) %>%
  left_join(nutrient_metadata, by = "nutrient") %>%
  mutate(
    nutrient = factor(
      nutrient,
      levels = nutrient_metadata %>%
        arrange(plot_order) %>%
        pull(nutrient)
    ),
    broader_grouping = factor(broader_grouping, levels = food_group_levels)
  )

save_csv(food_group_fortnight_long, "food_group_fortnightly_nutrient_contributions_long.csv")

food_groups_seasonality_plot <- ggplot(
  food_group_fortnight_long %>%
    filter(nutrient != "Grams"),
  aes(x = season_day, y = mean_contribution, fill = broader_grouping)
) +
  geom_col(width = 12) +
  facet_wrap(
    ~nutrient,
    scales = "free_y",
    ncol = 3,
    labeller = as_labeller(
      setNames(
        paste0(nutrient_metadata$display_name, " (", nutrient_metadata$unit_label, ")"),
        nutrient_metadata$nutrient
      )
    )
  ) +
  scale_fill_manual(values = food_group_colors, name = "Food group", drop = FALSE) +
  scale_x_continuous(
    breaks = month_breaks,
    labels = month_labels,
    limits = c(1, 365),
    expand = expansion(mult = c(0.005, 0.005))
  ) +
  labs(
    x = "Month",
    y = "Mean daily intake"
  ) +
  theme_minimal(base_size = 10) +
  theme(
    strip.text = element_text(size = 9),
    axis.text.x = element_text(size = 8)
  )

save_plot_pair(
  food_groups_seasonality_plot,
  "food_group_contributions_through_year",
  width = 8,
  height = 8
)

# 7. Define the seasonal models and daily predictions --------------------------

# I fit a cyclic cubic spline to fortnightly mean intake, giving each round
# equal weight. The curve joins across the end of December. REML estimates
# smoothness with the default gamma of 1 here. Script 1 uses 0.8.
# I use Gamma errors for strictly positive means and Tweedie errors if any
# fortnight has zero intake. Both models use a log link.
GAM_k <- 14
GAM_knots <- list(season_day = c(0.5, 365.5))

fit_seasonal_gam <- function(data, response = "mean_grams") {
  response_values <- data[[response]]

  if (any(response_values < 0, na.rm = TRUE)) {
    stop("Negative response values were found. Intake GAMs require non-negative values.")
  }

  use_tweedie <- any(response_values == 0, na.rm = TRUE)

  model_formula <- as.formula(
    paste0(response, " ~ s(season_day, bs = 'cc', k = ", GAM_k, ")")
  )

  model_family <- if (use_tweedie) {
    mgcv::tw(link = "log")
  } else {
    Gamma(link = "log")
  }

  model <- mgcv::gam(
    formula = model_formula,
    family = model_family,
    data = data,
    method = "REML",
    knots = GAM_knots
  )

  attr(model, "analysis_family") <- if (use_tweedie) "Tweedie(log)" else "Gamma(log)"
  model
}

# Back-transform the fitted values and pointwise 95% confidence limits from the
# log scale to grams per day.
prediction_grid <- tibble(season_day = 1:365)

predict_seasonal_gam <- function(model, group_name) {
  pred <- predict(
    model,
    newdata = prediction_grid,
    type = "link",
    se.fit = TRUE
  )

  fit_link <- as.numeric(pred$fit)
  se_link <- as.numeric(pred$se.fit)

  tibble(
    season_day = prediction_grid$season_day,
    group = group_name,
    fit = exp(fit_link),
    lower_95 = exp(fit_link - 1.96 * se_link),
    upper_95 = exp(fit_link + 1.96 * se_link)
  )
}

extract_gam_diagnostics <- function(model, group_name) {
  model_summary <- summary(model)
  smooth_table <- model_summary$s.table
  k_table <- mgcv::k.check(model)

  tibble(
    group = group_name,
    family = attr(model, "analysis_family"),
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
}

# 8. Fit models for food groups and total food intake --------------------------

# I refit total intake from the Script 1 fortnightly means using the same
# settings as the food groups.
food_group_gam_data <- food_group_fortnight_means %>%
  select(fortnight, season_day, broader_grouping, n_interviews, Grams) %>%
  rename(mean_grams = Grams)

total_food_gam_data <- fortnight_intakes %>%
  transmute(
    fortnight = fortnight,
    season_day = season_day,
    broader_grouping = "Total food intake",
    n_interviews = n_recalls,
    mean_grams = Grams
  )

food_group_gam_data <- bind_rows(
  food_group_gam_data,
  total_food_gam_data
)

# Exclude groups with no recorded intake throughout the year.
food_group_totals <- food_group_gam_data %>%
  group_by(broader_grouping) %>%
  summarise(total_mean_grams = sum(mean_grams, na.rm = TRUE), .groups = "drop")

empty_food_groups <- food_group_totals %>%
  filter(total_mean_grams <= 0)

if (nrow(empty_food_groups) > 0) {
  warning(
    paste0(
      "No intake was recorded across the year for: ",
      paste(empty_food_groups$broader_grouping, collapse = ", "),
      ". These groups will be excluded from the GAM analysis."
    )
  )
}

food_group_names <- food_group_totals %>%
  filter(total_mean_grams > 0) %>%
  pull(broader_grouping)

food_group_gam_models <- food_group_names %>%
  set_names() %>%
  purrr::map(function(group_name) {
    group_data <- food_group_gam_data %>%
      filter(broader_grouping == group_name) %>%
      arrange(season_day)

    fit_seasonal_gam(group_data)
  })

food_group_gam_predictions <- purrr::imap_dfr(
  food_group_gam_models,
  predict_seasonal_gam
)

# Set the seed for the permutation tests in k.check().
set.seed(123)
food_group_gam_diagnostics <- purrr::imap_dfr(
  food_group_gam_models,
  extract_gam_diagnostics
)

save_csv(food_group_gam_data, "food_group_GAM_input_data.csv")
save_csv(food_group_gam_predictions, "food_group_GAM_predictions_long.csv")
save_csv(food_group_gam_diagnostics, "food_group_GAM_diagnostics.csv")

# Flag possible residual structure for inspection without changing k.
problematic_food_group_k <- food_group_gam_diagnostics %>%
  filter(
    !is.na(k_index),
    !is.na(k_check_p_value),
    k_index < 1,
    k_check_p_value < 0.05
  )

if (nrow(problematic_food_group_k) > 0) {
  warning(
    paste0(
      "The k-check suggests possible remaining structure for: ",
      paste(problematic_food_group_k$group, collapse = ", "),
      ". Inspect food_group_GAM_diagnostics.csv before changing the common GAM specification."
    )
  )
}

# Use 2022 as a non-leap reference year for the fitted peak and trough dates.
reference_year_start <- as.Date("2022-01-01")

food_group_seasonality_summary <- food_group_gam_predictions %>%
  group_by(group) %>%
  summarise(
    min_value = min(fit),
    max_value = max(fit),
    mean_value = mean(fit),
    min_day_of_year = season_day[which.min(fit)],
    max_day_of_year = season_day[which.max(fit)],
    normalised_amplitude = 1 - (min_value / max_value),
    fitted_cv = sd(fit) / mean(fit),
    .groups = "drop"
  ) %>%
  mutate(
    min_date = reference_year_start + days(min_day_of_year - 1),
    max_date = reference_year_start + days(max_day_of_year - 1),
    min_date_label = format(min_date, "%d %b"),
    max_date_label = format(max_date, "%d %b")
  ) %>%
  left_join(
    food_group_gam_diagnostics %>%
      select(group, family, edf, smooth_p_value, deviance_explained),
    by = "group"
  )

save_csv(food_group_seasonality_summary, "food_group_seasonality_summary.csv")

# 9. Plot seasonal intake of food groups ---------------------------------------

food_group_plot_metadata <- tibble::tribble(
  ~group,               ~plot_title,              ~main_plot_order,
  "Vegetables",         "Vegetable consumption",           2,
  "Leafy greens",       "Leafy green consumption",         1,
  "Animal products",    "Animal product consumption",      7,
  "Fruits",             "Fruit consumption",               3,
  "Tubers",             "Tuber consumption",               5,
  "Pulses",             "Pulse consumption",               4,
  "Cereal crops",       "Cereal consumption",              6,
  "Oils",               "Oil consumption",                 8,
  "Total food intake",  "All food intake",                 9,
  "Fortified food",     "Fortified food consumption",     NA,
  "Other",              "Other food consumption",         NA
)

# Use the same axes and confidence bands for food groups and individual foods.
make_intake_plot <- function(observed_data, prediction_data, plot_title) {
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
      aes(x = season_day, y = mean_grams),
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
      y = "Mean daily intake (g)"
    ) +
    theme_classic(base_size = 14) +
    theme(
      axis.text.x = element_text(colour = "black"),
      axis.text.y = element_text(colour = "black"),
      plot.title = element_text(size = rel(1)),
      axis.title = element_text(size = rel(0.9))
    )
}

make_food_group_plot <- function(group_name, plot_title) {

  observed_data <- food_group_gam_data %>%
    filter(broader_grouping == group_name)

  prediction_data <- food_group_gam_predictions %>%
    filter(group == group_name)

  make_intake_plot(observed_data, prediction_data, plot_title)
}

food_group_plot_metadata_available <- food_group_plot_metadata %>%
  filter(group %in% food_group_names)

food_group_plots <- purrr::map2(
  food_group_plot_metadata_available$group,
  food_group_plot_metadata_available$plot_title,
  make_food_group_plot
) %>%
  set_names(food_group_plot_metadata_available$group)

# The main figure shows eight food groups and total intake. The full figure
# also includes fortified foods and Other.
main_food_group_order <- food_group_plot_metadata_available %>%
  filter(!is.na(main_plot_order)) %>%
  arrange(main_plot_order) %>%
  pull(group)

food_categories_seasonal_plot <- wrap_plots(
  food_group_plots[main_food_group_order],
  ncol = 3
)

save_plot_pair(
  food_categories_seasonal_plot,
  "food_group_seasonality_GAM",
  width = 10,
  height = 8
)

all_food_group_order <- food_group_plot_metadata_available$group

all_food_categories_seasonal_plot <- wrap_plots(
  food_group_plots[all_food_group_order],
  ncol = 3
)

save_plot_pair(
  all_food_categories_seasonal_plot,
  "food_group_seasonality_GAM_all_groups",
  width = 10,
  height = 11
)

# 10. Rank individual foods by their annual nutrient contributions -------------

# I use all participants and retain foods of unknown origin. First calculate
# contributions separately by origin, then rank foods across origins.
food_item_summary_wide <- diet_data %>%
  group_by(local_imported, cultivated_wild, eng_name) %>%
  summarise(
    across(all_of(nutrient_names), ~ sum(.x, na.rm = TRUE)),
    .groups = "drop"
  ) %>%

  mutate(food_source = classify_source(cultivated_wild, local_imported))

food_item_contributions_long <- food_item_summary_wide %>%
  pivot_longer(
    cols = all_of(nutrient_names),
    names_to = "nutrient",
    values_to = "amount"
  ) %>%
  group_by(nutrient) %>%
  mutate(proportion = amount / sum(amount, na.rm = TRUE)) %>%
  ungroup() %>%
  left_join(nutrient_metadata, by = "nutrient")

food_item_proportions_wide <- food_item_contributions_long %>%
  select(local_imported, cultivated_wild, eng_name, food_source, nutrient, amount, proportion) %>%
  pivot_wider(
    names_from = nutrient,
    values_from = c(amount, proportion),
    names_glue = "{.value}_{nutrient}"
  )

save_csv(food_item_contributions_long, "crop_nutrient_contributions.csv")
save_csv(food_item_proportions_wide, "crop_nutrient_contributions_wide.csv")

# Select ten foods per nutrient and show the breakdown by origin for each.
top_ingredients <- food_item_contributions_long %>%
  filter(nutrient != "Grams") %>%
  group_by(nutrient, eng_name) %>%
  summarise(
    total_proportion = sum(proportion, na.rm = TRUE),
    .groups = "drop"
  ) %>%
  group_by(nutrient) %>%
  slice_max(order_by = total_proportion, n = 10, with_ties = FALSE) %>%
  ungroup()

top_food_sources <- food_item_contributions_long %>%
  inner_join(top_ingredients, by = c("nutrient", "eng_name")) %>%
  mutate(
    nutrient = factor(
      nutrient,
      levels = nutrient_metadata %>%
        filter(nutrient != "Grams") %>%
        arrange(plot_order) %>%
        pull(nutrient)
    )
  )

save_csv(top_food_sources, "top_10_food_sources_by_nutrient.csv")

top_food_sources_plot <- ggplot(
  top_food_sources,
  aes(
    x = reorder_within(eng_name, total_proportion, nutrient),
    y = proportion,
    fill = food_source
  )
) +
  geom_col() +
  coord_flip() +
  facet_wrap(
    ~nutrient,
    scales = "free_y",
    ncol = 3,
    labeller = as_labeller(
      setNames(nutrient_metadata$display_name, nutrient_metadata$nutrient)
    )
  ) +
  scale_x_reordered() +
  scale_y_continuous(labels = scales::percent_format()) +
  scale_fill_manual(values = source_colors, name = "Food source") +
  labs(
    x = "",
    y = "Contribution to nutrient intake"
  ) +
  theme_minimal(base_size = 10) +
  theme(
    strip.text = element_text(size = 9),
    legend.position = "bottom"
  )

save_plot_pair(
  top_food_sources_plot,
  "top_food_sources_by_nutrient",
  width = 8,
  height = 10,
  dpi = 500
)

# 11. Model seasonal intake of four individual foods ---------------------------

# I use the same completed recalls and zero-filling rule as for the food
# groups.
key_food_names <- c("Jumli bean", "Broad leaf mustard", "Potato", "Rice")

key_food_daily_consumed <- diet_no_child %>%
  filter(eng_name %in% key_food_names) %>%
  group_by(formid, resp_id, date, fortnight, yr_day, eng_name) %>%
  summarise(
    grams = sum(Grams, na.rm = TRUE),
    .groups = "drop"
  )

key_food_daily_complete <- interviews_no_child %>%
  tidyr::crossing(eng_name = key_food_names) %>%
  left_join(
    key_food_daily_consumed,
    by = c("formid", "resp_id", "date", "fortnight", "yr_day", "eng_name")
  ) %>%
  mutate(grams = replace_na(grams, 0))

key_food_fortnight_means <- key_food_daily_complete %>%
  group_by(fortnight, eng_name) %>%
  summarise(
    n_interviews = n(),
    mean_grams = mean(grams, na.rm = TRUE),
    .groups = "drop"
  ) %>%
  left_join(fortnight_day_lookup, by = "fortnight") %>%
  arrange(eng_name, season_day)

key_food_totals <- key_food_daily_complete %>%
  group_by(eng_name) %>%
  summarise(total_grams = sum(grams, na.rm = TRUE), .groups = "drop")

missing_key_foods <- key_food_totals %>%
  filter(total_grams <= 0)

if (nrow(missing_key_foods) > 0) {
  warning(
    paste0(
      "No consumption was recorded for: ",
      paste(missing_key_foods$eng_name, collapse = ", "),
      ". These foods will be excluded from the GAM analysis."
    )
  )
}

available_key_foods <- key_food_totals %>%
  filter(total_grams > 0) %>%
  pull(eng_name)

key_food_gam_models <- available_key_foods %>%
  set_names() %>%
  purrr::map(function(food_name) {
    food_data <- key_food_fortnight_means %>%
      filter(eng_name == food_name) %>%
      arrange(season_day)

    fit_seasonal_gam(food_data)
  })

key_food_gam_predictions <- purrr::imap_dfr(
  key_food_gam_models,
  predict_seasonal_gam
) %>%
  rename(eng_name = group)

make_key_food_plot <- function(food_name, plot_title = food_name) {

  observed_data <- key_food_fortnight_means %>%
    filter(eng_name == food_name)

  prediction_data <- key_food_gam_predictions %>%
    filter(eng_name == food_name)

  make_intake_plot(observed_data, prediction_data, plot_title)
}

plot_foods <- intersect(key_food_names, available_key_foods)
key_food_plots <- purrr::map(plot_foods, make_key_food_plot) %>%
  set_names(plot_foods)

key_crops_seasonal_plot <- wrap_plots(
  key_food_plots,
  ncol = 2
)

save_plot_pair(
  key_crops_seasonal_plot,
  "key_foods_seasonality_GAM",
  width = 8,
  height = 6
)

# 12. Combine the food group and origin panels ---------------------------------

# Panel A shows fortnightly mean intakes among adults and adolescent girls.
# Panels B and C show annual nutrient shares and fortnightly food mass shares
# by origin for all participants.
panel_A <- food_groups_seasonality_plot +
  labs(tag = "A")

panel_B <- nutrient_source_plot +
  labs(title = NULL, tag = "B") +
  theme(legend.position = "none")

panel_C <- source_seasonality_plot +
  labs(title = NULL, tag = "C") +
  theme(legend.position = "right")

combined_figure <- (
  panel_A / (panel_B | panel_C)
) +
  plot_layout(heights = c(3, 1)) &
  theme(
    plot.tag = element_text(size = 14, face = "bold")
  )

save_plot_pair(
  combined_figure,
  "combined_nutrient_sources_and_seasonality",
  width = 10,
  height = 12,
  dpi = 600
)
