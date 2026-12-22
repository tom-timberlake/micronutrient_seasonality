# Script 6 | Household socioeconomic and agricultural predictors in Jumla, Nepal
#
# I combine household enrolment records, farmer questionnaires and participant
# information to produce one row per enrolled household. Script 7 uses the
# household barcode to link material socioeconomic position (SEP), educational
# attainment and crop richness to individual seasonality scores.
#
# Run in a fresh R session from the project root. Place the three survey files
# in input_data. Tables go to output_data/Script06 and plots to plots/Script06.

# 1. Read the three survey files -----------------------------------------------

library(tidyverse)
library(readxl)

input_dir  <- "input_data"
output_dir <- "output_data/Script06"
dir.create(output_dir, showWarnings = FALSE, recursive = TRUE)

figure_dir <- "plots/Script06"
dir.create(figure_dir, showWarnings = FALSE, recursive = TRUE)

# Allow filename suffixes but require a single match for each survey.
find_one_file <- function(pattern) {
  x <- list.files(input_dir, pattern = pattern, full.names = TRUE, ignore.case = TRUE)
  if (length(x) != 1) {
    stop("Expected exactly one file matching: ", pattern, "\nFound: ", paste(x, collapse = ", "))
  }
  x
}

farmer_file <- find_one_file("^MP_farmer_questionnaire.*\\.xlsx$")
info_file   <- find_one_file("^participant_info.*\\.xlsx$")
enrol_file  <- find_one_file("^participant_enrolment_all_data.*\\.csv$")

farmer_meta <- read_excel(farmer_file, sheet = "Info")
farmer      <- read_excel(farmer_file, sheet = "Farmer questionnaire")
participant <- read_excel(info_file, sheet = "data")
enrol       <- read_csv(enrol_file, show_col_types = FALSE)

# 2. Check household identifiers and repeated farmer questionnaires ------------

cat("\nHousehold counts in source datasets:\n")
cat("  Enrolment:", n_distinct(enrol$hh_barcode), "\n")
cat("  Farmer questionnaire:", n_distinct(farmer$hh_barcode), "\n")
cat("  Participant information:", n_distinct(participant$hh_barcode), "\n\n")

if (anyNA(enrol$hh_barcode) || anyDuplicated(enrol$hh_barcode)) {
  stop("Enrolment requires one non-missing barcode per household.")
}

# Where a household has multiple farmer questionnaires, I retain the most
# recently completed one. Check repeated barcodes before combining surveys.
duplicate_farmer_hh <- farmer %>%
  count(hh_barcode) %>%
  filter(n > 1)

if (nrow(duplicate_farmer_hh) > 0) {
  cat("Repeated farmer questionnaires detected for:",
      paste(duplicate_farmer_hh$hh_barcode, collapse = ", "), "\n")
  cat("Keeping the most recently completed questionnaire for each repeated household.\n\n")
}

farmer <- farmer %>%
  mutate(.completed = suppressWarnings(as.POSIXct(completed_time))) %>%
  arrange(hh_barcode, .completed) %>%
  group_by(hh_barcode) %>%
  slice_tail(n = 1) %>%
  ungroup() %>%
  select(-.completed)

# 3. Code indicators of material living conditions -----------------------------

# I keep education, income, land, livestock and crop richness separate from the
# material SEP index. Asset checkboxes 1–16 record ownership. I treat blank
# boxes as unselected and omit option 17 (none of the above).
#
#  1 radio                 5 sewing machine     9 motor pump    13 tractor
#  2 television            6 fridge            10 cupboard      14 tempo
#  3 smartphone            7 camera            11 bicycle       15 car/taxi/Jeep
#  4 push-button phone     8 computer/laptop   12 motorbike     16 bus
asset_cols <- intersect(
  paste0("hh_assets_", 1:16),
  names(enrol)
)

enrol_sep <- enrol %>%
  mutate(
    across(
      all_of(asset_cols),
      ~ replace_na(as.numeric(.x), 0)
    )
  )

# I code six further indicators so that higher values reflect better living
# conditions. Negating collection time gives shorter trips a higher score. I retain
# the original spelling of the water source categories.
enrol_sep <- enrol_sep %>%
  mutate(
    water_source_score = case_when(
      drinking_source == "Mul (natural sources of water emerging from mounrtains)" ~ 0,
      drinking_source == "Public Tap" ~ 1,
      drinking_source == "Tap in yard/plot" ~ 2,
      drinking_source == "Tap in dwelling" ~ 3,
      TRUE ~ NA_real_
    ),

    water_access_score = -as.numeric(collect_water_time),

    sanitation_score = case_when(
      toilet_type == "Bushes/Stream/Open Areas" ~ 0,
      toilet_type == "Pan Toilet" & share_toilet == "Yes" ~ 1,
      toilet_type == "Pan Toilet" & share_toilet == "No" ~ 2,
      TRUE ~ NA_real_
    ),

    improved_floor = case_when(
      floor_material == "Mud" ~ 0,
      floor_material %in% c("Cement", "Wooden planks") ~ 1,
      TRUE ~ NA_real_
    ),

    improved_roof = case_when(
      roof_material == "Flat roof made of mud" ~ 0,
      roof_material == "Metal sheets" ~ 1,
      TRUE ~ NA_real_
    ),

    rooms_per_person = as.numeric(room_number) / as.numeric(hh_size)
  )

# Wall material and electricity access varied little among households. I omit
# both and include toilet type only within the sanitation score.
sep_candidates <- enrol_sep %>%
  select(
    all_of(asset_cols),
    water_source_score,
    water_access_score,
    sanitation_score,
    improved_floor,
    improved_roof,
    rooms_per_person
  )

# Replace missing non-asset values with the observed median for each indicator
# before screening.
non_asset_cols <- setdiff(names(sep_candidates), asset_cols)

sep_candidates <- sep_candidates %>%
  mutate(
    across(
      all_of(non_asset_cols),
      ~ ifelse(
        is.na(.x),
        median(.x, na.rm = TRUE),
        .x
      )
    )
  )

# 4. Screen indicators and calculate the material SEP score --------------------

# I retain binary indicators with prevalence from 5% to 95% inclusive. Other
# indicators must have positive variance across households.
is_binary <- function(x) {
  all(na.omit(unique(x)) %in% c(0, 1))
}

sep_screen <- map_dfr(names(sep_candidates), function(v) {

  x <- sep_candidates[[v]]

  binary <- is_binary(x)

  prevalence <- if (binary) {
    mean(x == 1, na.rm = TRUE)
  } else {
    NA_real_
  }

  this_sd <- sd(x, na.rm = TRUE)

  keep <- if (binary) {
    !is.na(prevalence) &&
      prevalence >= 0.05 &&
      prevalence <= 0.95
  } else {
    !is.na(this_sd) &&
      this_sd > 0
  }

  reason <- if (all(is.na(x))) {
    "Excluded: no observed values"
  } else if (keep) {
    "Retained: sufficient between-household variation"
  } else if (binary && prevalence < 0.05) {
    "Excluded: present in <5% of households"
  } else if (binary && prevalence > 0.95) {
    "Excluded: present in >95% of households"
  } else {
    "Excluded: no between-household variation"
  }

  tibble(
    indicator = v,
    type = if_else(binary, "binary", "continuous/ordinal"),
    prevalence = prevalence,
    sd = this_sd,
    retained = keep,
    reason = reason
  )
})

sep_keep <- sep_screen %>%
  filter(retained) %>%
  pull(indicator)

if (length(sep_keep) < 2) {
  stop("Too few SEP indicators survived screening for PCA.")
}

# Centre and scale the retained indicators before principal component analysis
# (PCA). I use the first principal component (PC1) as the material SEP index.
sep_pca <- prcomp(
  sep_candidates[, sep_keep, drop = FALSE],
  center = TRUE,
  scale. = TRUE
)

sep_score <- sep_pca$x[, 1]

# The sign of PC1 is arbitrary. Orient the scores and loadings so the scores
# correlate positively with the household mean of the standardised indicators.
standardized_sep_indicators <- scale(
  sep_candidates[, sep_keep, drop = FALSE]
)

material_reference <- rowMeans(
  standardized_sep_indicators,
  na.rm = TRUE
)

if (
  cor(
    sep_score,
    material_reference,
    use = "complete.obs"
  ) < 0
) {

  sep_score <- -sep_score

  sep_pca$rotation[, 1] <-
    -sep_pca$rotation[, 1]
}

sep_score_z <- as.numeric(scale(sep_score))

sep_variance_pc1 <-
  summary(sep_pca)$importance[2, 1]

# Report all loadings, flagging indicators that run counter to the overall
# material gradient.
sep_loadings <- tibble(
  indicator = rownames(sep_pca$rotation),
  PC1_loading = sep_pca$rotation[, 1]
) %>%
  mutate(
    loading_direction = case_when(
      PC1_loading > 0 ~ "Positive / expected direction",
      PC1_loading < 0 ~ "Negative / inspect",
      TRUE ~ "Zero"
    )
  ) %>%
  arrange(desc(abs(PC1_loading)))

# Count only the assets retained in the PCA for a descriptive comparison with
# the continuous score. Quintile 1 represents the lowest scores.
retained_asset_cols <- intersect(
  asset_cols,
  sep_keep
)

asset_count <- if (length(retained_asset_cols) > 0) {

  rowSums(
    sep_candidates[, retained_asset_cols, drop = FALSE],
    na.rm = TRUE
  )

} else {

  rep(NA_real_, nrow(sep_candidates))
}

sep_hh <- enrol_sep %>%
  transmute(
    hh_barcode,
    village_name,
    village_code = if ("village_code" %in% names(enrol_sep)) {
      village_code
    } else {
      NA
    },
    hh_size,
    room_number,
    caste,
    hh_income_source = hh_income,
    hh_remittances,

    SEP_score = sep_score_z,

    SEP_quintile = ntile(SEP_score, 5),

    SEP_asset_count = asset_count
  )

message("SEP indicators retained: ", length(sep_keep), " of ", ncol(sep_candidates))
message("Variance explained by SEP PC1: ", round(100 * sep_variance_pc1, 1), "%")

# 5. Summarise farm area, agricultural income and livestock --------------------

# Use land areas converted to square metres to avoid counting the same land
# twice. I treat missing rented area, hive counts and livestock counts as zero.
ag_hh <- farmer %>%
  transmute(
    hh_barcode,
    owned_land_sq_m = as.numeric(own_sq_metre),
    rented_land_sq_m = replace_na(as.numeric(rent_sq_metre), 0),
    farm_area_sq_m = as.numeric(farm_sq_metre),
    agricultural_income_npr = as.numeric(farming_income),
    occupied_hives = replace_na(as.numeric(occupied_hive_number), 0),
    total_hives = replace_na(as.numeric(hive_number), 0)
  )

livestock_number_cols <- intersect(
  c("cow_number", "ox_number", "buffalo_number", "chicken_number", "goat_number",
    "sheep_number", "pig_number", "quail_number", "rabbit_number", "duck_number",
    "horse_number", "fish_number"),
  names(farmer)
)

livestock_data <- farmer %>%
  select(hh_barcode, all_of(livestock_number_cols)) %>%
  mutate(across(all_of(livestock_number_cols), ~ replace_na(as.numeric(.x), 0)))

# Include livestock types recorded in at least 5% of households in the index. I
# standardise the log-transformed counts, average across types and standardise
# the resulting score. Totals and richness use all recorded types.
livestock_screen <- map_dfr(livestock_number_cols, function(v) {
  prevalence <- mean(livestock_data[[v]] > 0, na.rm = TRUE)
  tibble(
    indicator = v,
    prevalence = prevalence,
    retained = prevalence >= 0.05,
    reason = if_else(prevalence >= 0.05,
                     "Retained in livestock index",
                     "Excluded from index: owned by <5% of households")
  )
})

livestock_keep <- livestock_screen %>% filter(retained) %>% pull(indicator)

livestock_transformed <- livestock_data %>%
  select(all_of(livestock_keep)) %>%
  mutate(across(everything(), log1p))

livestock_standardized <- scale(livestock_transformed)
livestock_asset_score <- rowMeans(livestock_standardized)
livestock_asset_score <- as.numeric(scale(livestock_asset_score))

livestock_hh <- livestock_data %>%
  mutate(
    livestock_total_animals = rowSums(across(all_of(livestock_number_cols))),
    livestock_species_richness = rowSums(across(all_of(livestock_number_cols), ~ .x > 0)),
    livestock_asset_score = livestock_asset_score
  ) %>%
  select(hh_barcode, livestock_total_animals, livestock_species_richness,
         livestock_asset_score, all_of(livestock_number_cols))

ag_hh <- ag_hh %>% left_join(livestock_hh, by = "hh_barcode")

# 6. Calculate a separate agricultural resource score --------------------------

# For exploratory comparisons, I combine log-transformed farm area and the
# livestock index using PCA. I impute missing component values with their
# medians. Income, beehives and crop richness remain separate.
ag_components <- ag_hh %>%
  transmute(
    log_farm_area = log1p(farm_area_sq_m),
    livestock_asset_score = livestock_asset_score
  ) %>%
  mutate(across(everything(), ~ ifelse(is.na(.x), median(.x, na.rm = TRUE), .x)))

ag_pca <- prcomp(ag_components, center = TRUE, scale. = TRUE)
ag_resource_score <- ag_pca$x[, 1]

# Orient PC1 towards the sum of the standardised land and livestock measures.
resource_reference <- as.numeric(scale(ag_components$log_farm_area)) +
                      as.numeric(scale(ag_components$livestock_asset_score))
if (cor(ag_resource_score, resource_reference, use = "complete.obs") < 0) {
  ag_resource_score <- -ag_resource_score
  ag_pca$rotation[, 1] <- -ag_pca$rotation[, 1]
}

ag_hh <- ag_hh %>%
  mutate(agricultural_resource_score = as.numeric(scale(ag_resource_score)))

ag_loadings <- tibble(
  indicator = rownames(ag_pca$rotation),
  PC1_loading = ag_pca$rotation[, 1]
)

cat("Agricultural-resource PC1 explained",
    round(100 * summary(ag_pca)$importance[2, 1], 1), "% of component variance.\n\n")

# 7. Count crops grown in the previous year ------------------------------------

# I identify crop checkboxes from the questionnaire metadata and exclude the
# option for none of the above. Each selected crop contributes one,
# irrespective of area or production volume. Blank boxes contribute zero.
crop_meta <- farmer_meta %>%
  filter(str_detect(str_to_lower(Description_or_question),
                    "which of the following crops have you grown in the last year"),
         !str_detect(str_to_lower(Description_or_question), "none of the above"))

crop_cols <- intersect(crop_meta$Column.header, names(farmer))

if (!length(crop_cols) || length(setdiff(crop_meta$Column.header, crop_cols))) {
  stop("Check crop checkbox names against the farmer questionnaire metadata.")
}

crop_hh <- farmer %>%
  select(hh_barcode, all_of(crop_cols)) %>%
  mutate(across(all_of(crop_cols), ~ replace_na(as.numeric(.x), 0))) %>%
  mutate(crop_richness = rowSums(across(all_of(crop_cols), ~ .x > 0))) %>%
  select(hh_barcode, crop_richness)

cat("Crop richness calculated from", length(crop_cols), "individual crop checkboxes.\n\n")

# 8. Estimate the highest recorded educational attainment ----------------------

# I use the highest grade reported for a sampled participant or spouse in each
# household. The lookup assigns approximate years of schooling to each
# category. Households without a recorded grade remain missing.
education_long <- bind_rows(
  participant %>% select(hh_barcode, grade = highest_grade),
  participant %>% select(hh_barcode, grade = spouse_highest_grade)
) %>%
  mutate(grade = as.numeric(grade))

education_labels <- c(
  `1` = "No schooling/kindergarten only",
  `2` = "Grade 1", `3` = "Grade 2", `4` = "Grade 3", `5` = "Grade 4",
  `6` = "Grade 5", `7` = "Grade 6", `8` = "Grade 7", `9` = "Grade 8",
  `10` = "Grade 9", `11` = "SLC pass", `12` = "Plus two pass",
  `13` = "Bachelor degree", `14` = "Higher than bachelor"
)

education_years_lookup <- c(
  `1` = 0, `2` = 1, `3` = 2, `4` = 3, `5` = 4, `6` = 5, `7` = 6,
  `8` = 7, `9` = 8, `10` = 9, `11` = 10, `12` = 12, `13` = 16, `14` = 18
)

education_hh <- education_long %>%
  group_by(hh_barcode) %>%
  summarise(
    hh_highest_education_code = if (all(is.na(grade))) NA_real_ else max(grade, na.rm = TRUE),
    .groups = "drop"
  ) %>%
  mutate(
    hh_highest_education = unname(education_labels[as.character(hh_highest_education_code)]),
    hh_highest_education_years_approx =
      unname(education_years_lookup[as.character(hh_highest_education_code)])
  )

# 9. Link the household records ------------------------------------------------

# Keep all enrolled households, including those without a matching farmer
# questionnaire or education record. The questionnaire flag uses recorded farm
# area as a proxy for survey coverage.
household_predictors <- sep_hh %>%
  left_join(ag_hh, by = "hh_barcode") %>%
  left_join(crop_hh, by = "hh_barcode") %>%
  left_join(education_hh, by = "hh_barcode") %>%
  arrange(village_name, hh_barcode)

household_predictors <- household_predictors %>%
  mutate(
    has_farmer_questionnaire = !is.na(farm_area_sq_m),
    has_education_data = !is.na(hh_highest_education_code)
  )

# 10. Explore associations between SEP and other household characteristics -----

# These plots and Spearman correlations describe how the SEP score relates to
# independently recorded household characteristics. They do not determine which
# predictors enter the seasonality models.
plot_theme <- theme_bw(base_size = 11) +
  theme(panel.grid.minor = element_blank())

p_sep_income <- household_predictors %>%
  filter(!is.na(SEP_score), !is.na(agricultural_income_npr)) %>%
  ggplot(aes(x = log1p(agricultural_income_npr), y = SEP_score)) +
  geom_point(alpha = 0.65) +
  geom_smooth(method = "lm", se = TRUE) +
  labs(
    x = "log(annual agricultural income, NPR + 1)",
    y = "Household SEP score",
    title = "SEP and agricultural income"
  ) +
  plot_theme

p_sep_education <- household_predictors %>%
  filter(!is.na(SEP_score), !is.na(hh_highest_education_years_approx)) %>%
  ggplot(aes(x = hh_highest_education_years_approx, y = SEP_score)) +
  geom_point(position = position_jitter(width = 0.15, height = 0, seed = 123),
             alpha = 0.55) +
  geom_smooth(method = "lm", se = TRUE) +
  labs(
    x = "Highest household education (approx. years)",
    y = "Household SEP score",
    title = "SEP and household education"
  ) +
  plot_theme

p_sep_land <- household_predictors %>%
  filter(!is.na(SEP_score), !is.na(farm_area_sq_m)) %>%
  ggplot(aes(x = log1p(farm_area_sq_m), y = SEP_score)) +
  geom_point(alpha = 0.65) +
  geom_smooth(method = "lm", se = TRUE) +
  labs(
    x = "log(farm area, m² + 1)",
    y = "Household SEP score",
    title = "SEP and farm area"
  ) +
  plot_theme

p_sep_livestock <- household_predictors %>%
  filter(!is.na(SEP_score), !is.na(livestock_asset_score)) %>%
  ggplot(aes(x = livestock_asset_score, y = SEP_score)) +
  geom_point(alpha = 0.65) +
  geom_smooth(method = "lm", se = TRUE) +
  labs(
    x = "Livestock asset score",
    y = "Household SEP score",
    title = "SEP and livestock resources"
  ) +
  plot_theme

# For the boxplot, show income sources reported by at least five households.
income_source_counts <- household_predictors %>%
  filter(!is.na(hh_income_source), hh_income_source != "") %>%
  count(hh_income_source, name = "n") %>%
  filter(n >= 5)

p_sep_income_source <- household_predictors %>%
  semi_join(income_source_counts, by = "hh_income_source") %>%
  ggplot(aes(x = reorder(hh_income_source, SEP_score, median, na.rm = TRUE), y = SEP_score)) +
  geom_boxplot(outlier.alpha = 0.5) +
  coord_flip() +
  labs(
    x = "Main household income source",
    y = "Household SEP score",
    title = "SEP by main household income source"
  ) +
  plot_theme

save_plot <- function(plot, filename, width = 6, height = 4.5) {
  ggsave(file.path(figure_dir, filename), plot = plot,
         width = width, height = height, units = "in", dpi = 300)
}

save_plot(p_sep_income, "SEP_vs_agricultural_income.png")
save_plot(p_sep_education, "SEP_vs_household_education.png")
save_plot(p_sep_land, "SEP_vs_farm_area.png")
save_plot(p_sep_livestock, "SEP_vs_livestock_assets.png")
save_plot(p_sep_income_source, "SEP_by_income_source.png", width = 7, height = 5)

# Use complete pairs for each correlation and report the sample size.
cor_test_row <- function(data, x, y = "SEP_score") {
  d <- data %>% select(all_of(c(x, y))) %>% drop_na()
  if (nrow(d) < 3) {
    return(tibble(variable = x, n = nrow(d), spearman_rho = NA_real_, p_value = NA_real_))
  }
  ct <- suppressWarnings(cor.test(d[[x]], d[[y]], method = "spearman", exact = FALSE))
  tibble(
    variable = x,
    n = nrow(d),
    spearman_rho = unname(ct$estimate),
    p_value = ct$p.value
  )
}

sep_exploratory_correlations <- bind_rows(
  cor_test_row(household_predictors %>% mutate(log_agricultural_income = log1p(agricultural_income_npr)),
               "log_agricultural_income"),
  cor_test_row(household_predictors, "hh_highest_education_years_approx"),
  cor_test_row(household_predictors %>% mutate(log_farm_area = log1p(farm_area_sq_m)),
               "log_farm_area"),
  cor_test_row(household_predictors, "livestock_asset_score"),
  cor_test_row(household_predictors, "agricultural_resource_score"),
  cor_test_row(household_predictors, "crop_richness")
)

# 11. Export household predictors and diagnostic tables ------------------------

write_csv(
  household_predictors,
  file.path(output_dir, "household_predictor_metrics.csv"),
  na = ""
)

write_csv(sep_screen,       file.path(output_dir, "SEP_variable_screening.csv"))
write_csv(sep_loadings,     file.path(output_dir, "SEP_PCA_loadings.csv"))
write_csv(livestock_screen, file.path(output_dir, "livestock_variable_screening.csv"))
write_csv(ag_loadings,      file.path(output_dir, "agricultural_resource_PCA_loadings.csv"))
write_csv(sep_exploratory_correlations,
          file.path(output_dir, "SEP_exploratory_correlations.csv"))
