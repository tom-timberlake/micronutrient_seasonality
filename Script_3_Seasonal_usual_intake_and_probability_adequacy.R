# Script 3 | Seasonal variation in usual intake and micronutrient adequacy
#
# I use repeated 24-hour recalls to estimate monthly distributions of usual
# intake in four population groups in Jumla, Nepal. I compare simulated intakes
# with nutrient requirements to estimate mean probability of adequacy (PA).
# The draws represent a population distribution, not individual participants.
#
# Run in a fresh R session from the project root after Script 1. Use UTF-8
# for nutrient names. The requirements workbook must contain an EAR sheet.
# Tables and simulations go to output_data/Script03 and plots to plots/Script03.
# SVG export requires svglite.

# 1. Set up the analysis -------------------------------------------------------

library(tidyverse)
library(readxl)
library(lme4)

intake_file <- "output_data/Script01/Nutrient_intake_data.csv"
EAR_file    <- "input_data/estimated_average_requirements.xlsx"

output_dir <- "output_data/Script03"
plot_dir   <- "plots/Script03"

for (path in c(intake_file, EAR_file)) {
  if (!file.exists(path)) stop("Missing input file: ", path)
}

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

# 2. Prepare recall data and define the study groups ---------------------------

intake_data <- read.csv(intake_file) %>%
  mutate(date = as.Date(date))

EAR_data <- read_excel(
  EAR_file,
  sheet = "EAR",
  na = c("", "---", NA)
) %>%
  as.data.frame()

# The survey codes December as 1 and January as 2. Convert to calendar months,
# leaving unrecognised codes missing.
intake_data <- intake_data %>%
  mutate(
    actual_month = case_when(
      recall_month == 2  ~ 1,
      recall_month == 3  ~ 2,
      recall_month == 4  ~ 3,
      recall_month == 5  ~ 4,
      recall_month == 6  ~ 5,
      recall_month == 7  ~ 6,
      recall_month == 8  ~ 7,
      recall_month == 9  ~ 8,
      recall_month == 10 ~ 9,
      recall_month == 11 ~ 10,
      recall_month == 12 ~ 11,
      recall_month == 1  ~ 12,
      TRUE ~ NA_real_
    )
  )

nutrient_metadata <- tibble::tribble(
  ~nutrient,                    ~display_name,       ~model_type, ~plot_order,
  "Calcium_mg",                 "Calcium",           "one_part",  1,
  "Iron_mg",                    "Iron",              "one_part",  2,
  "Zinc_mg",                    "Zinc",              "one_part",  3,
  "VitaminC_mg",                "Vitamin C",         "one_part",  4,
  "VitARE_µg",                  "Vitamin A",         "one_part", 5,
  "VitaminE_mg",                "Vitamin E",         "one_part", 6,
  "ThiaminB1_mg",               "Thiamin (B1)",      "one_part",  7,
  "RiboflavinB2_mg",            "Riboflavin (B2)",   "one_part",  8,
  "NiacinB3_mg",                "Niacin (B3)",       "one_part",  9,
  "VitaminB6pyridoxine_mg",     "Vitamin B6",        "one_part",  10,
  "FolateTotal_µg",             "Folate (B9)",       "one_part",  11,
  "VitaminB12_µg",              "Vitamin B12",       "two_part", 12
)

one_part_nutrients <- nutrient_metadata %>%
  filter(model_type == "one_part") %>%
  pull(nutrient)

population_groups <- c("adol_fem", "adult_fem", "adult_male", "u5_child")

population_group_labels <- c(
  "adol_fem"   = "Adolescent girls",
  "adult_fem"  = "Adult women",
  "adult_male" = "Adult men",
  "u5_child"   = "Children"
)

# 3. Match each recall to an estimated average requirement (EAR) ---------------

# I assign requirements at each recall because age and physiological status can
# change during follow-up. Missing pregnancy, lactation and menstruation codes
# are treated as zero.
intake_data <- intake_data %>%
  mutate(
    currently_pregnant = replace_na(currently_pregnant, 0),
    mother_breastfeeding_2wks = replace_na(mother_breastfeeding_2wks, 0),
    periods_yet = replace_na(periods_yet, 0),

    # Codes of 2 or above indicate that menstruation has begun.
    periods_yet_binary = if_else(periods_yet >= 2, 1, 0),

    EAR_category = case_when(
      # Lactation takes precedence if both conditions are recorded.
      sex == "f" & mother_breastfeeding_2wks == 1 ~ "lactating",
      sex == "f" & currently_pregnant == 1 & mother_breastfeeding_2wks == 0 ~ "pregnant",

      # Males
      sex == "m" & age_y_at_recall >= 0   & age_y_at_recall <= 0.5 ~ "m_0.5",
      sex == "m" & age_y_at_recall > 0.5  & age_y_at_recall <= 1   ~ "m_1",
      sex == "m" & age_y_at_recall > 1    & age_y_at_recall <= 3   ~ "m_3",
      sex == "m" & age_y_at_recall > 3    & age_y_at_recall <= 6   ~ "m_6",
      sex == "m" & age_y_at_recall > 6    & age_y_at_recall <= 9   ~ "m_9",
      sex == "m" & age_y_at_recall > 9    & age_y_at_recall <= 15  ~ "m_15",
      sex == "m" & age_y_at_recall > 15   & age_y_at_recall <= 18  ~ "m_18",
      sex == "m" & age_y_at_recall > 18   & age_y_at_recall <= 50  ~ "m_50",
      sex == "m" & age_y_at_recall > 50   & age_y_at_recall <= 65  ~ "m_65",
      sex == "m" & age_y_at_recall > 65   & age_y_at_recall <= 100 ~ "m_100",

      # Females
      sex == "f" & age_y_at_recall >= 0   & age_y_at_recall <= 0.5 ~ "f_0.5",
      sex == "f" & age_y_at_recall > 0.5  & age_y_at_recall <= 1   ~ "f_1",
      sex == "f" & age_y_at_recall > 1    & age_y_at_recall <= 3   ~ "f_3",
      sex == "f" & age_y_at_recall > 3    & age_y_at_recall <= 6   ~ "f_6",
      sex == "f" & age_y_at_recall > 6    & age_y_at_recall <= 9   ~ "f_9",

      sex == "f" & age_y_at_recall > 9 & age_y_at_recall <= 15 &
        periods_yet_binary == 0 ~ "f_15_pre",

      sex == "f" & age_y_at_recall > 9 & age_y_at_recall <= 15 &
        periods_yet_binary == 1 ~ "f_15_period",

      sex == "f" & age_y_at_recall > 15 & age_y_at_recall <= 18  ~ "f_18",
      sex == "f" & age_y_at_recall > 18 & age_y_at_recall <= 50  ~ "f_50",
      sex == "f" & age_y_at_recall > 50 & age_y_at_recall <= 65  ~ "f_65",
      sex == "f" & age_y_at_recall > 65 & age_y_at_recall <= 100 ~ "f_100",

      TRUE ~ NA_character_
    )
  )

if (anyDuplicated(EAR_data$EAR_category)) {
  stop("The EAR sheet must contain one row per requirement category.")
}

diet_EAR_data <- intake_data %>%
  left_join(EAR_data, by = "EAR_category")

# Count recalls without an assigned category and check that assigned categories
# occur in the workbook.
EAR_matching_check <- diet_EAR_data %>%
  summarise(
    n_recalls = n(),
    n_missing_EAR_category = sum(is.na(EAR_category)),
    percent_missing_EAR_category = 100 * mean(is.na(EAR_category))
  )

save_csv(EAR_matching_check, "EAR_matching_check.csv")

unmatched <- setdiff(na.omit(intake_data$EAR_category), EAR_data$EAR_category)
if (length(unmatched)) {
  warning("Categories missing from the EAR sheet: ", paste(unmatched, collapse = ", "))
}

# Use the earliest recall within each participant, group and calendar month.
# Each participant then contributes one requirement profile per group per
# month, regardless of the number of recalls.
requirement_profiles <- diet_EAR_data %>%
  arrange(resp_id, actual_month, date) %>%
  group_by(resp_id, resp_cat, actual_month) %>%
  slice(1) %>%
  ungroup()

save_csv(
  requirement_profiles %>%
    select(resp_id, resp_cat, actual_month, age_y_at_recall, EAR_category),
  "monthly_requirement_profiles.csv"
)

# 4. Select a Box–Cox transformation for each nutrient and group ---------------

# The inverse transformation returns NA for draws outside its domain. I report
# the percentage of invalid draws in the monthly summaries.
boxcox_transform <- function(y, lambda) {
  if (abs(lambda) < 1e-8) log(y) else (y^lambda - 1) / lambda
}

inverse_boxcox <- function(z, lambda) {
  if (abs(lambda) < 1e-8) return(exp(z))

  inside <- lambda * z + 1
  out <- rep(NA_real_, length(z))
  valid <- inside > 0
  out[valid] <- inside[valid]^(1 / lambda)
  out
}

# I compare transformations by maximum likelihood, including the Jacobian to
# account for the change of scale. The final models use restricted maximum
# likelihood (REML).
estimate_boxcox_lambda <- function(data, nutrient,
                                   lambda_grid = seq(-1.5, 1.5, by = 0.05)) {

  model_data <- data %>%
    select(resp_id, actual_month, all_of(nutrient)) %>%
    drop_na()

  y_original <- model_data[[nutrient]]

  # For groups with zero intake on some days, shift all values by half
  # the smallest positive intake. Remove the shift after back-transformation.
  offset <- if (any(y_original <= 0)) {
    0.5 * min(y_original[y_original > 0], na.rm = TRUE)
  } else {
    0
  }

  model_data$y_positive <- y_original + offset

  lambda_profile <- purrr::map_dfr(lambda_grid, function(lambda) {

    model_data$y_bc <- boxcox_transform(model_data$y_positive, lambda)

    fit <- try(
      lmer(
        y_bc ~ factor(actual_month) + (1 | resp_id),
        data = model_data,
        REML = FALSE,
        control = lmerControl(
          optimizer = "bobyqa",
          optCtrl = list(maxfun = 200000)
        )
      ),
      silent = TRUE
    )

    if (inherits(fit, "try-error")) {
      return(tibble(lambda = lambda, adjusted_logLik = NA_real_))
    }

    jacobian <- (lambda - 1) * sum(log(model_data$y_positive))

    tibble(
      lambda = lambda,
      adjusted_logLik = as.numeric(logLik(fit)) + jacobian
    )
  })

  best_lambda <- lambda_profile %>%
    filter(!is.na(adjusted_logLik)) %>%
    slice_max(adjusted_logLik, n = 1, with_ties = FALSE) %>%
    pull(lambda)

  if (!length(best_lambda)) stop("No Box-Cox model fitted for ", nutrient)

  list(
    lambda = best_lambda,
    offset = offset,
    profile = lambda_profile
  )
}

# 5. Estimate usual intake for the 11 nutrients with one-part models -----------

# Month is a categorical fixed effect. The respondent random intercept captures
# between-person variation on the transformed scale.
fit_one_part_usual_intake <- function(data, nutrient, subgroup) {

  group_data <- data %>%
    filter(resp_cat == subgroup) %>%
    select(resp_id, actual_month, all_of(nutrient)) %>%
    drop_na()

  bc <- estimate_boxcox_lambda(group_data, nutrient)

  group_data <- group_data %>%
    mutate(
      y_positive = .data[[nutrient]] + bc$offset,
      y_bc = boxcox_transform(y_positive, bc$lambda)
    )

  final_model <- lmer(
    y_bc ~ factor(actual_month) + (1 | resp_id),
    data = group_data,
    REML = TRUE,
    control = lmerControl(
      optimizer = "bobyqa",
      optCtrl = list(maxfun = 200000)
    )
  )

  vc <- as.data.frame(VarCorr(final_model))

  between_variance <- vc %>%
    filter(grp == "resp_id") %>%
    pull(vcov)

  within_variance <- sigma(final_model)^2

  list(
    model = final_model,
    lambda = bc$lambda,
    offset = bc$offset,
    lambda_profile = bc$profile,
    between_variance = between_variance,
    within_variance = within_variance,
    nutrient = nutrient,
    subgroup = subgroup
  )
}

# I simulate 20, 000 intakes per month, nutrient and group using the monthly
# fixed effect and between-person variance. I omit day-to-day residual
# variation. The same seed governs the subsequent B12 and requirement draws.
N_SIM <- 20000
set.seed(20260907)

simulate_one_part_usual_intake <- function(fit_object, n_sim = N_SIM) {

  month_grid <- data.frame(actual_month = 1:12)

  monthly_fixed_means <- predict(
    fit_object$model,
    newdata = month_grid,
    re.form = NA,
    allow.new.levels = TRUE
  )

  between_sd <- sqrt(fit_object$between_variance)

  purrr::map_dfr(1:12, function(m) {

    transformed_usual <- rnorm(
      n_sim,
      mean = monthly_fixed_means[m],
      sd = between_sd
    )

    usual <- inverse_boxcox(transformed_usual, fit_object$lambda) -
      fit_object$offset

    # Truncate negative back-transformed values at zero.
    usual <- pmax(usual, 0)

    tibble(
      nutrient = fit_object$nutrient,
      resp_cat = fit_object$subgroup,
      actual_month = m,
      sim_id = seq_len(n_sim),
      usual_intake = usual
    )
  })
}

one_part_index <- crossing(
  nutrient = one_part_nutrients,
  resp_cat = population_groups
)

one_part_fits <- vector("list", nrow(one_part_index))

for (i in seq_len(nrow(one_part_index))) {

  nutrient_i <- one_part_index$nutrient[i]
  group_i    <- one_part_index$resp_cat[i]

  message(
    "One-part usual-intake model ",
    i, "/", nrow(one_part_index),
    ": ", nutrient_i, " - ", group_i
  )

  one_part_fits[[i]] <- fit_one_part_usual_intake(
    diet_EAR_data,
    nutrient = nutrient_i,
    subgroup = group_i
  )
}

names(one_part_fits) <- paste(
  one_part_index$nutrient,
  one_part_index$resp_cat,
  sep = "__"
)

# 6. Save one-part model diagnostics and simulated intakes ---------------------

one_part_diagnostics <- purrr::map_dfr(one_part_fits, function(x) {

  tibble(
    nutrient = x$nutrient,
    resp_cat = x$subgroup,
    n_recalls = nobs(x$model),
    n_people = unname(ngrps(x$model)["resp_id"]),
    boxcox_lambda = x$lambda,
    zero_offset = x$offset,
    between_person_variance = x$between_variance,
    within_person_variance = x$within_variance,
    within_between_variance_ratio = x$within_variance / x$between_variance,
    ICC = x$between_variance /
      (x$between_variance + x$within_variance),
    AIC = AIC(x$model),
    singular_fit = isSingular(x$model, tol = 1e-5)
  )
})

save_csv(
  one_part_diagnostics,
  "usual_intake_one_part_model_diagnostics.csv"
)

boxcox_profiles <- purrr::map_dfr(one_part_fits, function(x) {
  x$lambda_profile %>%
    mutate(
      nutrient = x$nutrient,
      resp_cat = x$subgroup,
      selected_lambda = x$lambda,
      offset = x$offset
    )
})

save_csv(
  boxcox_profiles,
  "usual_intake_BoxCox_profiles.csv"
)

one_part_usual_intakes <- purrr::map_dfr(
  one_part_fits,
  simulate_one_part_usual_intake
)

sim_path <- file.path(
  output_dir,
  "usual_intake_one_part_simulations.rds"
)
saveRDS(one_part_usual_intakes, sim_path)

# Use the same summary statistics for the one-part models and the full set of
# nutrients.
summarise_usual_intake <- function(data) {
  data %>%
    group_by(nutrient, resp_cat, actual_month) %>%
    summarise(
      mean_usual_intake = mean(usual_intake, na.rm = TRUE),
      median_usual_intake = median(usual_intake, na.rm = TRUE),
      p05 = quantile(usual_intake, 0.05, na.rm = TRUE),
      p25 = quantile(usual_intake, 0.25, na.rm = TRUE),
      p75 = quantile(usual_intake, 0.75, na.rm = TRUE),
      p95 = quantile(usual_intake, 0.95, na.rm = TRUE),
      percent_invalid = 100 * mean(is.na(usual_intake)),
      .groups = "drop"
    )
}

one_part_usual_summary <- summarise_usual_intake(one_part_usual_intakes)

save_csv(
  one_part_usual_summary,
  "usual_intake_one_part_monthly_summary.csv"
)

# 7. Model the probability and amount of vitamin B12 consumption ---------------

# Many recalls contain no vitamin B12. I fit a logistic mixed model to all
# recalls and a Box–Cox mixed model to positive intakes only.
fit_B12_two_part <- function(data, subgroup) {

  b12 <- data %>%
    filter(resp_cat == subgroup) %>%
    select(resp_id, actual_month, VitaminB12_µg) %>%
    drop_na() %>%
    mutate(consumed = as.integer(VitaminB12_µg > 0))

  # Probability of consuming B12 on a recall day
  probability_model <- glmer(
    consumed ~ factor(actual_month) + (1 | resp_id),
    data = b12,
    family = binomial(link = "logit"),
    control = glmerControl(
      optimizer = "bobyqa",
      optCtrl = list(maxfun = 200000)
    )
  )

  probability_between_variance <- as.data.frame(
    VarCorr(probability_model)
  ) %>%
    filter(grp == "resp_id") %>%
    pull(vcov)

  # Amount consumed on days with positive B12 intake
  positive <- b12 %>%
    filter(VitaminB12_µg > 0)

  bc <- estimate_boxcox_lambda(
    positive,
    "VitaminB12_µg"
  )

  positive <- positive %>%
    mutate(
      y_bc = boxcox_transform(VitaminB12_µg, bc$lambda)
    )

  amount_model <- lmer(
    y_bc ~ factor(actual_month) + (1 | resp_id),
    data = positive,
    REML = TRUE,
    control = lmerControl(
      optimizer = "bobyqa",
      optCtrl = list(maxfun = 200000)
    )
  )

  amount_between_variance <- as.data.frame(
    VarCorr(amount_model)
  ) %>%
    filter(grp == "resp_id") %>%
    pull(vcov)

  list(
    subgroup = subgroup,
    probability_model = probability_model,
    amount_model = amount_model,
    amount_lambda = bc$lambda,
    lambda_profile = bc$profile,
    probability_between_variance = probability_between_variance,
    amount_between_variance = amount_between_variance,
    amount_within_variance = sigma(amount_model)^2
  )
}

B12_fits <- population_groups %>%
  set_names() %>%
  map(function(group_i) {
    message("Two-part B12 model: ", group_i)
    fit_B12_two_part(diet_EAR_data, group_i)
  })

# I approximate usual B12 intake by multiplying the probability of consumption
# by the amount on a consumption day. The two random intercepts are drawn
# independently, so the simulation assumes no correlation between them.
simulate_B12_usual_intake <- function(fit_object, n_sim = N_SIM) {

  month_grid <- data.frame(actual_month = 1:12)

  probability_fixed <- predict(
    fit_object$probability_model,
    newdata = month_grid,
    type = "link",
    re.form = NA,
    allow.new.levels = TRUE
  )

  amount_fixed <- predict(
    fit_object$amount_model,
    newdata = month_grid,
    re.form = NA,
    allow.new.levels = TRUE
  )

  probability_sd <- sqrt(fit_object$probability_between_variance)
  amount_sd      <- sqrt(fit_object$amount_between_variance)

  map_dfr(1:12, function(m) {

    probability_random <- rnorm(n_sim, 0, probability_sd)
    consumption_probability <- plogis(
      probability_fixed[m] + probability_random
    )

    amount_random <- rnorm(n_sim, 0, amount_sd)
    transformed_amount <- amount_fixed[m] + amount_random

    positive_amount <- inverse_boxcox(
      transformed_amount,
      fit_object$amount_lambda
    )

    usual_B12 <- consumption_probability * positive_amount

    tibble(
      nutrient = "VitaminB12_µg",
      resp_cat = fit_object$subgroup,
      actual_month = m,
      sim_id = seq_len(n_sim),
      usual_intake = usual_B12,
      consumption_probability = consumption_probability,
      positive_day_amount = positive_amount
    )
  })
}

B12_usual_intakes <- map_dfr(
  B12_fits,
  simulate_B12_usual_intake
)

B12_sim_path <- file.path(
  output_dir,
  "usual_intake_B12_two_part_simulations.rds"
)
saveRDS(B12_usual_intakes, B12_sim_path)

B12_diagnostics <- map_dfr(B12_fits, function(x) {
  tibble(
    nutrient = "VitaminB12_µg",
    resp_cat = x$subgroup,
    amount_boxcox_lambda = x$amount_lambda,
    probability_between_variance = x$probability_between_variance,
    amount_between_variance = x$amount_between_variance,
    amount_within_variance = x$amount_within_variance,
    amount_ICC = x$amount_between_variance /
      (x$amount_between_variance + x$amount_within_variance),
    probability_AIC = AIC(x$probability_model),
    amount_AIC = AIC(x$amount_model),
    probability_singular = isSingular(x$probability_model, tol = 1e-5),
    amount_singular = isSingular(x$amount_model, tol = 1e-5)
  )
})

save_csv(
  B12_diagnostics,
  "usual_intake_B12_model_diagnostics.csv"
)

# 8. Combine monthly intake distributions for all 12 nutrients -----------------

all_usual_intakes <- bind_rows(
  one_part_usual_intakes,
  B12_usual_intakes %>%
    select(nutrient, resp_cat, actual_month, sim_id, usual_intake)
)

usual_intake_monthly_summary <- summarise_usual_intake(all_usual_intakes)

save_csv(
  usual_intake_monthly_summary,
  "usual_intake_monthly_summary_all_nutrients.csv"
)

# 9. Define the nutrient requirement distributions -----------------------------

# For nutrients other than iron, I use a normal requirement distribution with
# the EAR and standard deviation from the workbook. Zinc uses the low
# bioavailability values.
requirement_column_lookup <- tibble::tribble(
  ~nutrient,                    ~EAR_column,           ~SD_column,
  "Calcium_mg",                 "Calcium_EAR",         "Calcium_SD",
  "Zinc_mg",                    "Zinc_low_bioav_EAR",  "Zinc_low_bioav_SD",
  "VitaminC_mg",                "Vitamin_C_EAR",       "Vitamin_C_SD",
  "ThiaminB1_mg",               "Thiamin_EAR",         "Thiamin_SD",
  "RiboflavinB2_mg",            "Riboflavin_EAR",      "Riboflavin_SD",
  "NiacinB3_mg",                "Niacin_EAR",          "Niacin_SD",
  "VitaminB6pyridoxine_mg",     "Vitamin_B6_EAR",      "Vitamin_B6_SD",
  "FolateTotal_µg",             "Folate_EAR",          "Folate_SD",
  "VitARE_µg",                  "Vit_A_EAR",           "Vit_A_SD",
  "VitaminE_mg",                "Vit_E_EAR",           "Vit_E_SD",
  "VitaminB12_µg",              "Vit_b12_EAR",         "Vit_b12_SD"
)

# For iron, I use group-specific intake thresholds (mg/day) to assign
# probabilities of adequacy. Pregnancy and lactation take precedence over the
# age and sex categories. Each set of 13 thresholds defines 14 probability
# intervals.
iron_pa_lookup <- function(intake, resp_cat, age_y, EAR_category) {

  common_probs <- c(
    0, 0.04, 0.07, 0.15, 0.25, 0.35, 0.45,
    0.55, 0.65, 0.75, 0.85, 0.92, 0.96, 1
  )

  breaks_adult_female <- c(
    15.91, 17.59, 19.64, 22.41, 24.75, 26.87, 29.07,
    31.55, 34.69, 38.99, 47.00, 55.78, 65.63
  )

  breaks_adult_male <- c(
    14.31, 15.46, 16.72, 18.34, 19.60, 20.68, 21.73,
    22.77, 23.96, 25.36, 27.70, 29.03, 30.58
  )

  breaks_adol_1 <- c(
    11.65, 12.98, 14.56, 16.54, 17.95, 19.21, 20.39,
    21.62, 22.91, 24.43, 26.59, 28.39, 30.04
  )

  breaks_adol_2 <- c(
    16.69, 18.23, 20.21, 22.73, 24.75, 26.62, 28.49,
    30.55, 32.96, 36.13, 41.56, 47.11, 53.46
  )

  breaks_preg_lact <- c(
    16.7, 18.25, 20.23, 22.75, 24.77, 26.64, 28.51,
    30.56, 32.98, 36.14, 41.58, 47.12, 53.64
  )

  breaks_child_1 <- c(
    10.9, 13.1, 15.7, 18.9, 21.2, 23.0, 24.9,
    26.7, 28.6, 30.9, 34.0, 36.6, 38.8
  )

  breaks_child_2 <- c(
    4.0, 4.5, 5.6, 7.1, 8.4, 9.6, 10.9,
    12.2, 13.8, 15.8, 18.9, 21.9, 24.6
  )

  breaks_child_3 <- c(
    4.82, 5.9, 7.45, 9.48, 11.3, 13.07, 14.83,
    16.74, 19.01, 21.92, 26.35, 30.46, 34.27
  )

  use_breaks <- function(x, breaks) {
    idx <- findInterval(x, breaks, rightmost.closed = TRUE)
    common_probs[pmin(idx + 1, length(common_probs))]
  }

  PA <- rep(NA_real_, length(intake))

  for (i in seq_along(intake)) {

    if (EAR_category[i] %in% c("pregnant", "lactating")) {
      PA[i] <- use_breaks(intake[i], breaks_preg_lact)

    } else if (resp_cat[i] == "adult_fem") {
      PA[i] <- use_breaks(intake[i], breaks_adult_female)

    } else if (resp_cat[i] == "adult_male") {
      PA[i] <- use_breaks(intake[i], breaks_adult_male)

    } else if (resp_cat[i] == "adol_fem" && age_y[i] < 14) {
      PA[i] <- use_breaks(intake[i], breaks_adol_1)

    } else if (resp_cat[i] == "adol_fem" && age_y[i] < 19) {
      PA[i] <- use_breaks(intake[i], breaks_adol_2)

    } else if (resp_cat[i] == "adol_fem") {
      PA[i] <- use_breaks(intake[i], breaks_adult_female)

    } else if (resp_cat[i] == "u5_child" && age_y[i] <= 1) {
      PA[i] <- use_breaks(intake[i], breaks_child_1)

    } else if (resp_cat[i] == "u5_child" && age_y[i] < 3) {
      PA[i] <- use_breaks(intake[i], breaks_child_2)

    } else if (resp_cat[i] == "u5_child") {
      PA[i] <- use_breaks(intake[i], breaks_child_3)
    }
  }

  PA
}

# 10. Calculate monthly probability of adequacy --------------------------------

# I pair each valid simulated intake with a requirement profile sampled with
# replacement from the same group and month. The simulated intake and profile
# are sampled independently within each group and month.
calculate_monthly_PA <- function(nutrient_i, group_i, month_i) {

  sim <- all_usual_intakes %>%
    filter(
      nutrient == nutrient_i,
      resp_cat == group_i,
      actual_month == month_i
    ) %>%
    filter(!is.na(usual_intake))

  profiles <- requirement_profiles %>%
    filter(
      resp_cat == group_i,
      actual_month == month_i
    )

  if (nrow(sim) == 0 || nrow(profiles) == 0) return(NULL)

  sampled_profiles <- profiles %>%
    slice_sample(n = nrow(sim), replace = TRUE)

  if (nutrient_i == "Iron_mg") {

    PA <- iron_pa_lookup(
      intake = sim$usual_intake,
      resp_cat = sampled_profiles$resp_cat,
      age_y = sampled_profiles$age_y_at_recall,
      EAR_category = sampled_profiles$EAR_category
    )

  } else {

    req_info <- requirement_column_lookup %>%
      filter(nutrient == nutrient_i)

    EAR_values <- sampled_profiles[[req_info$EAR_column]]
    SD_values  <- sampled_profiles[[req_info$SD_column]]

    Z <- (sim$usual_intake - EAR_values) / SD_values
    PA <- pnorm(Z)
  }

  tibble(
    nutrient = nutrient_i,
    resp_cat = group_i,
    actual_month = month_i,
    sim_id = seq_len(nrow(sim)),
    usual_intake = sim$usual_intake,
    PA = PA
  )
}

PA_index <- crossing(
  nutrient = nutrient_metadata$nutrient,
  resp_cat = population_groups,
  actual_month = 1:12
)

PA_simulations <- pmap_dfr(
  PA_index,
  function(nutrient, resp_cat, actual_month) {
    calculate_monthly_PA(nutrient, resp_cat, actual_month)
  }
)

PA_sim_path <- file.path(
  output_dir,
  "monthly_probability_adequacy_simulations.rds"
)
saveRDS(PA_simulations, PA_sim_path)

# 11. Summarise adequacy by group and across the study population --------------

# The 2.5th and 97.5th percentiles describe variation among simulated
# probabilities. They do not quantify uncertainty in the monthly mean.
monthly_PA_by_group <- PA_simulations %>%
  group_by(nutrient, resp_cat, actual_month) %>%
  summarise(
    mean_PA = mean(PA, na.rm = TRUE),
    median_PA = median(PA, na.rm = TRUE),
    p025_PA = quantile(PA, 0.025, na.rm = TRUE),
    p975_PA = quantile(PA, 0.975, na.rm = TRUE),
    .groups = "drop"
  ) %>%
  left_join(
    nutrient_metadata %>%
      select(nutrient, display_name, plot_order),
    by = "nutrient"
  ) %>%
  mutate(
    population_group = recode(resp_cat, !!!population_group_labels)
  )

save_csv(
  monthly_PA_by_group,
  "monthly_probability_adequacy_by_population_group.csv"
)

# Weight each group by its share of the participants observed that month. Each
# participant counts once, irrespective of the number of recalls.
population_weights <- requirement_profiles %>%
  count(resp_cat, actual_month, name = "n_people") %>%
  group_by(actual_month) %>%
  mutate(weight = n_people / sum(n_people)) %>%
  ungroup()

monthly_PA_population <- monthly_PA_by_group %>%
  left_join(
    population_weights,
    by = c("resp_cat", "actual_month")
  ) %>%
  group_by(nutrient, display_name, plot_order, actual_month) %>%
  summarise(
    mean_PA = weighted.mean(mean_PA, weight, na.rm = TRUE),
    .groups = "drop"
  )

save_csv(
  monthly_PA_population,
  "monthly_probability_adequacy_population.csv"
)

# 12. Measure seasonal variation in adequacy -----------------------------------

# I give each month equal weight in the annual mean. I report both the
# proportional decline from peak to trough and the absolute range because small
# peaks can produce large proportional declines.
summarise_PA_seasonality <- function(data) {
  data %>%
    summarise(
      min_PA = min(mean_PA, na.rm = TRUE),
      max_PA = max(mean_PA, na.rm = TRUE),
      annual_mean_PA = mean(mean_PA, na.rm = TRUE),
      min_month = actual_month[which.min(mean_PA)],
      max_month = actual_month[which.max(mean_PA)],
      normalised_amplitude = if_else(
        max_PA > 0,
        1 - min_PA / max_PA,
        NA_real_
      ),
      absolute_range = max_PA - min_PA,
      .groups = "drop"
    ) %>%
    arrange(desc(normalised_amplitude))
}

PA_seasonality_population <- monthly_PA_population %>%
  group_by(nutrient, display_name, plot_order) %>%
  summarise_PA_seasonality()

save_csv(
  PA_seasonality_population,
  "probability_adequacy_seasonality_by_nutrient.csv"
)

PA_seasonality_by_group <- monthly_PA_by_group %>%
  group_by(
    nutrient, display_name, plot_order,
    resp_cat, population_group
  ) %>%
  summarise_PA_seasonality()

save_csv(
  PA_seasonality_by_group,
  "probability_adequacy_seasonality_by_population_group.csv"
)

# 13. Plot monthly adequacy for the population and each group ------------------

# Each nutrient panel starts at zero and has its own upper limit.
nutrient_plot_order <- nutrient_metadata %>%
  distinct(nutrient, plot_order) %>%
  arrange(plot_order) %>%
  pull(nutrient) %>%
  unique()

population_plot_data <- monthly_PA_population %>%
  mutate(
    nutrient = factor(
      nutrient,
      levels = nutrient_plot_order
    )
  )

PA_population_plot <- ggplot(
  population_plot_data,
  aes(x = actual_month, y = mean_PA)
) +
  geom_line(linewidth = 0.8) +
  geom_point(size = 1.8) +
  facet_wrap(
    ~nutrient,
    ncol = 3,
    scales = "free_y",
    labeller = as_labeller(
      setNames(
        nutrient_metadata$display_name,
        nutrient_metadata$nutrient
      )
    )
  ) +
  scale_x_continuous(
    breaks = 1:12,
    labels = c("J", "F", "M", "A", "M", "J", "J", "A", "S", "O", "N", "D")
  ) +
  scale_y_continuous(
    labels = scales::percent_format(accuracy = 1),
    limits = c(0, NA)
  ) +
  labs(
    x = "Month",
    y = "Mean probability of adequacy"
  ) +
  theme_classic(base_size = 11) +
  theme(
    strip.text = element_text(size = 9),
    axis.text.x = element_text(size = 8)
  )

save_plot_pair(
  PA_population_plot,
  "probability_adequacy_seasonality_population",
  width = 6,
  height = 6
)

group_plot_data <- monthly_PA_by_group %>%
  mutate(
    nutrient = factor(
      nutrient,
      levels = nutrient_plot_order
    ),
    population_group = factor(
      population_group,
      levels = unname(population_group_labels)
    )
  )

PA_group_plot <- ggplot(
  group_plot_data,
  aes(
    x = actual_month,
    y = mean_PA,
    group = population_group,
    linetype = population_group,
    colour = population_group
  )
) +
  geom_line(linewidth = 0.85) +
  geom_point(size = 1.6) +
  facet_wrap(
    ~nutrient,
    ncol = 3,
    scales = "free_y",
    labeller = as_labeller(
      setNames(
        nutrient_metadata$display_name,
        nutrient_metadata$nutrient
      )
    )
  ) +
  scale_x_continuous(
    breaks = 1:12,
    labels = c("J", "F", "M", "A", "M", "J", "J", "A", "S", "O", "N", "D")
  ) +
  scale_y_continuous(
    labels = scales::percent_format(accuracy = 1),
    limits = c(0, NA)
  ) +
  labs(
    x = "Month",
    y = "Mean probability of adequacy",
    linetype = "Population group",
    colour = "Population group"
  ) +
  theme_classic(base_size = 11) +
  theme(
    strip.text = element_text(size = 9),
    axis.text.x = element_text(size = 8),
    legend.position = "bottom"
  )

save_plot_pair(
  PA_group_plot,
  "probability_adequacy_seasonality_by_population_group",
  width = 8,
  height = 8
)

# 14. Order nutrients by annual adequacy and seasonal variation ----------------

# The heatmap uses a common probability scale and orders nutrients by annual
# mean PA.
heatmap_order <- monthly_PA_population %>%
  group_by(nutrient) %>%
  summarise(
    annual_mean_PA = mean(mean_PA, na.rm = TRUE),
    .groups = "drop"
  ) %>%
  arrange(annual_mean_PA) %>%
  pull(nutrient)

heatmap_data <- monthly_PA_population %>%
  mutate(
    nutrient = factor(nutrient, levels = heatmap_order),
    month_name = factor(
      actual_month,
      levels = 1:12,
      labels = c(
        "Jan", "Feb", "Mar", "Apr", "May", "Jun",
        "Jul", "Aug", "Sep", "Oct", "Nov", "Dec"
      )
    )
  )

adequacy_heatmap <- ggplot(
  heatmap_data,
  aes(x = month_name, y = nutrient, fill = mean_PA)
) +
  geom_tile(colour = "white") +
  scale_fill_gradientn(
    colours = c("red", "yellow", "green"),
    limits = c(0, 1),
    labels = scales::percent_format(accuracy = 1)
  ) +
  scale_y_discrete(
    labels = setNames(
      nutrient_metadata$display_name,
      nutrient_metadata$nutrient
    )
  ) +
  labs(
    x = "Month",
    y = "",
    fill = "Probability\nof adequacy"
  ) +
  theme_minimal(base_size = 11)

save_plot_pair(
  adequacy_heatmap,
  "probability_adequacy_heatmap_population",
  width = 7,
  height = 6
)

# Rank nutrients separately by the proportional decline in mean PA.
ranked_seasonality_summary <- PA_seasonality_population %>%
  mutate(
    seasonal_rank = rank(
      -normalised_amplitude,
      ties.method = "min"
    )
  ) %>%
  arrange(seasonal_rank)

save_csv(
  ranked_seasonality_summary,
  "ranked_nutrient_adequacy_seasonality.csv"
)
