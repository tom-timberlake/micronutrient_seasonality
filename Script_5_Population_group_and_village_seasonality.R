# Script 5 | Population and village differences in seasonality in Jumla, Nepal
#
# I compare individual peak-to-trough ratios among four population groups
# and ten villages. Each nutrient has a separate mixed-effects model.
# The main analysis includes all eligible children. Script 4 also reports
# comparisons after excluding children with positive or unknown breastfeeding
# status.
#
# Run from the project root in a fresh R session after Script 4. Tables and
# fitted models go to output_data/Script05 and figures to plots/Script05.
# SVG export requires svglite.

# 1. Set up the analysis -------------------------------------------------------

library(tidyverse)
library(lme4)
library(emmeans)

seasonality_file <- "output_data/Script04/individual_nutrient_seasonality_scores_ALL.csv"

output_dir <- "output_data/Script05"
plot_dir   <- "plots/Script05"

dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(plot_dir, recursive = TRUE, showWarnings = FALSE)

if (!file.exists(seasonality_file)) {
  stop("Cannot find: ", seasonality_file)
}

save_csv <- function(x, filename) {
  readr::write_csv(x, file.path(output_dir, filename), na = "")
}

save_plot_pair <- function(plot, stem, width, height) {
  for (ext in c(".png", ".svg")) {
    ggsave(
      filename = file.path(plot_dir, paste0(stem, ext)),
      plot = plot, width = width, height = height, units = "in",
      dpi = 600, bg = "white"
    )
  }
}

# 2. Prepare individual scores and record sample sizes -------------------------

scores <- read_csv(seasonality_file, show_col_types = FALSE)

# For earlier exports without a ratio column, reconstruct the score from the
# fitted peak and trough. A zero trough gives an undefined ratio.
if (!"peak_to_trough_ratio" %in% names(scores)) {
  if (!all(c("min_fitted_intake", "max_fitted_intake") %in% names(scores))) {
    stop("Run Script 4 to export peak_to_trough_ratio or both fitted intake extrema.")
  }
  scores <- scores %>%
    mutate(
      peak_to_trough_ratio = if_else(
        is.finite(min_fitted_intake) & min_fitted_intake > 0 & is.finite(max_fitted_intake),
        max_fitted_intake / min_fitted_intake,
        NA_real_
      )
    )
}

# Exclude total food mass, energy and macronutrients if present. Count valid
# scores before excluding records with missing group, village or household
# information.
micronutrient_scores <- scores %>%
  filter(
    !str_detect(
      display_name,
      regex("grams|total food|energy|protein|^fat$", ignore_case = TRUE)
    )
  )

ratio_availability <- micronutrient_scores %>%
  group_by(display_name, population_group) %>%
  summarise(
    n_scores = n(),
    n_with_valid_ratio = sum(is.finite(peak_to_trough_ratio) & peak_to_trough_ratio >= 1),
    n_without_valid_ratio = n_scores - n_with_valid_ratio,
    .groups = "drop"
  )

save_csv(ratio_availability, "peak_to_trough_ratio_availability.csv")

group_order <- c("Children", "Adolescent girls", "Adult women", "Adult men")

dat <- micronutrient_scores %>%
  filter(
    is.finite(peak_to_trough_ratio),
    peak_to_trough_ratio >= 1,
    !is.na(population_group),
    !is.na(village_code),
    !is.na(hh_barcode)
  ) %>%
  mutate(
    population_group = factor(
      population_group,
      levels = group_order
    ),
    village_code = factor(village_code),
    hh_barcode = factor(hh_barcode),
    seasonality_log = log(peak_to_trough_ratio)
  )

if (nrow(dat) == 0) {
  stop("No usable micronutrient peak-to-trough ratios are available for modelling.")
}

nutrients <- dat %>%
  distinct(display_name) %>%
  pull(display_name)

sample_sizes <- dat %>%
  group_by(display_name, population_group) %>%
  summarise(
    n_participants = n_distinct(resp_id),
    n_households = n_distinct(hh_barcode),
    .groups = "drop"
  )

save_csv(sample_sizes, "sample_sizes_by_nutrient_and_population_group.csv")

# 3. Fit a mixed-effects model for each micronutrient --------------------------

# I model the natural log of the ratio. Population group and village are fixed
# effects. A household random intercept accounts for clustering. I use maximum
# likelihood for both full and reduced models so that their fixed effects can
# be compared.
models <- setNames(
  lapply(nutrients, function(nut) {

    d <- dat %>% filter(display_name == nut)

    lmer(
      seasonality_log ~
        population_group +
        village_code +
        (1 | hh_barcode),
      data = d,
      REML = FALSE,
      control = lmerControl(
        optimizer = "bobyqa",
        optCtrl = list(maxfun = 200000)
      )
    )
  }),
  nutrients
)

# 4. Test overall differences among population groups and villages -------------

# Compare the full model with each reduced model using a likelihood-ratio test.
# The degrees of freedom equal the difference in the number of fitted
# parameters.
summarise_test <- function(comparison, nut, term) {
  df_column <- intersect(c("Df", "Chi Df"), names(comparison))
  test_df <- if (length(df_column)) {
    comparison[[df_column[1]]][2]
  } else {
    diff(comparison[["npar"]])
  }

  tibble(
    nutrient = nut,
    factor = term,
    chisq = comparison[["Chisq"]][2],
    df = test_df,
    p_value = comparison[["Pr(>Chisq)"]][2]
  )
}

# I control the false discovery rate across nutrients using the
# Benjamini–Hochberg procedure separately for each factor.
omnibus_tests <- map_dfr(nutrients, function(nut) {

  d <- dat %>% filter(display_name == nut)
  full <- models[[nut]]

  no_group <- lmer(
    seasonality_log ~ village_code + (1 | hh_barcode),
    data = d,
    REML = FALSE,
    control = lmerControl(optimizer = "bobyqa", optCtrl = list(maxfun = 200000))
  )

  no_village <- lmer(
    seasonality_log ~ population_group + (1 | hh_barcode),
    data = d,
    REML = FALSE,
    control = lmerControl(optimizer = "bobyqa", optCtrl = list(maxfun = 200000))
  )

  group_cmp <- anova(no_group, full)
  village_cmp <- anova(no_village, full)

  bind_rows(
    summarise_test(group_cmp, nut, "Population group"),
    summarise_test(village_cmp, nut, "Village")
  )
}) %>%
  group_by(factor) %>%
  mutate(p_FDR = p.adjust(p_value, method = "BH")) %>%
  ungroup()

save_csv(omnibus_tests, "population_group_and_village_omnibus_tests.csv")

# 5. Estimate adjusted geometric mean peak-to-trough ratios --------------------

# For each nutrient I average population group estimates over villages and
# village estimates over population groups. Exponentiating the marginal means
# and their confidence limits returns them to the ratio scale.
group_estimates <- map(models, function(model) emmeans(model, ~ population_group))
village_estimates <- map(models, function(model) emmeans(model, ~ village_code))

summarise_means <- function(emm, nut) {
  as_tibble(as.data.frame(emm)) %>%
    rename(
      lower_log = any_of(c("lower.CL", "asymp.LCL")),
      upper_log = any_of(c("upper.CL", "asymp.UCL"))
    ) %>%
    mutate(
      nutrient = nut,
      adjusted_peak_to_trough_ratio = exp(emmean),
      lower_ratio = exp(lower_log),
      upper_ratio = exp(upper_log),
      percent_increase_from_trough = 100 * (adjusted_peak_to_trough_ratio - 1),
      .before = 1
    )
}

group_emmeans <- imap_dfr(group_estimates, summarise_means)
village_emmeans <- imap_dfr(village_estimates, summarise_means)

save_csv(group_emmeans, "population_group_adjusted_peak_to_trough_ratios.csv")
save_csv(village_emmeans, "village_adjusted_peak_to_trough_ratios.csv")

# 6. Compare pairs of population groups and villages ---------------------------

# I apply the Tukey adjustment separately to each set of comparisons within a
# nutrient. An exponentiated contrast above one indicates greater seasonality
# in the first group or village named in the contrast.
summarise_pairs <- function(emm, nut) {
  as.data.frame(pairs(emm, adjust = "tukey")) %>%
    as_tibble() %>%
    mutate(
      nutrient = nut,
      ratio_of_peak_to_trough_ratios = exp(estimate),
      .before = 1
    )
}

group_pairwise <- imap_dfr(group_estimates, summarise_pairs)
village_pairwise <- imap_dfr(village_estimates, summarise_pairs)

save_csv(group_pairwise, "population_group_pairwise_Tukey.csv")
save_csv(village_pairwise, "village_pairwise_Tukey.csv")

# 7. Order nutrients consistently across both figures --------------------------

# I order nutrients by their unadjusted mean log ratio across participants. The
# points show adjusted geometric means and the bars show confidence intervals.
# A ratio of one indicates equal fitted peak and trough intakes.
nutrient_order <- dat %>%
  group_by(display_name) %>%
  summarise(
    mean_log_ratio = mean(seasonality_log),
    .groups = "drop"
  ) %>%
  arrange(mean_log_ratio) %>%
  pull(display_name)

group_plot_data <- group_emmeans %>%
  mutate(
    nutrient = factor(nutrient, levels = nutrient_order),
    population_group = factor(
      population_group,
      levels = group_order
    )
  )

village_plot_data <- village_emmeans %>%
  mutate(
    nutrient = factor(nutrient, levels = nutrient_order)
  )

# 8. Plot adjusted ratios by population group ----------------------------------

group_dodge <- position_dodge(width = 0.9)

group_plot <- ggplot(
  group_plot_data,
  aes(
    x = adjusted_peak_to_trough_ratio,
    y = nutrient,
    colour = population_group,
    group = population_group
  )
) +
  geom_hline(
    yintercept = seq_len(nlevels(group_plot_data$nutrient) - 1L) + 0.5,
    colour = "grey82",
    linewidth = 0.6
  ) +
  geom_vline(
    xintercept = 1,
    colour = "grey55",
    linewidth = 0.45
  ) +
  geom_errorbar(
    aes(xmin = lower_ratio, xmax = upper_ratio),
    orientation = "y",
    position = group_dodge,
    width = 0,
    linewidth = 0.55,
    show.legend = FALSE
  ) +
  geom_point(
    aes(shape = population_group),
    position = group_dodge,
    size = 2
  ) +
  scale_colour_manual(
    name = NULL,
    values = c(
      "Children" = "#D55E00",
      "Adolescent girls" = "#CC79A7",
      "Adult women" = "#0072B2",
      "Adult men" = "#009E73"
    )
  ) +
  scale_shape_manual(
    name = NULL,
    values = c(
      "Children" = 16,
      "Adolescent girls" = 17,
      "Adult women" = 15,
      "Adult men" = 18
    )
  ) +
  scale_x_continuous(
    breaks = function(limits) seq(floor(limits[1]), ceiling(limits[2])),
    minor_breaks = function(limits) {
      guides <- seq(floor(limits[1]), ceiling(limits[2]), by = 0.2)
      guides[abs(guides - round(guides)) > 1e-8]
    },
    labels = function(x) paste0(x, "\u00d7"),
    expand = expansion(mult = c(0.025, 0.045))
  ) +
  labs(
    x = "Adjusted peak-to-trough ratio",
    y = NULL
  ) +
  guides(
    colour = guide_legend(nrow = 1),
    shape = guide_legend(nrow = 1)
  ) +
  theme_bw(base_size = 11) +
  theme(
    legend.position = "top",
    legend.text = element_text(size = 9.5),
    legend.key.width = grid::unit(1, "lines"),
    legend.spacing.x = grid::unit(4, "pt"),
    panel.border = element_blank(),
    panel.grid.major.y = element_blank(),
    panel.grid.minor.y = element_blank(),
    panel.grid.major.x = element_line(colour = "grey70", linewidth = 0.6),
    panel.grid.minor.x = element_line(colour = "grey80", linewidth = 0.4),
    axis.line.x = element_line(colour = "grey35", linewidth = 0.35),
    axis.ticks.x = element_line(colour = "grey35", linewidth = 0.35),
    axis.ticks.y = element_blank(),
    axis.text.y = element_text(colour = "grey15", margin = margin(r = 6)),
    axis.text.x = element_text(colour = "grey15"),
    axis.title.x = element_text(margin = margin(t = 9)),
    plot.margin = margin(6, 12, 6, 6)
  )

save_plot_pair(
  group_plot, "population_group_comparison_all_micronutrients",
  width = 6, height = 5
)

# 9. Plot adjusted ratios by village -------------------------------------------

village_colors <- c(
  "CHAU" = "#863771",
  "CHUM" = "#1A66AB",
  "GADI" = "#7BAFDD",
  "LORP" = "#4CB364",
  "LUMA" = "#CAE0AC",
  "PATM" = "#F3EC5A",
  "PERE" = "#EE8238",
  "RINI" = "#E96138",
  "TIRK" = "#DC3439",
  "URTH" = "#68312D"
)

village_plot <- ggplot(
  village_plot_data,
  aes(
    x = adjusted_peak_to_trough_ratio,
    y = nutrient,
    colour = village_code
  )
) +
  geom_vline(
    xintercept = 1,
    colour = "grey65",
    linewidth = 0.35
  ) +

  geom_hline(
    yintercept = seq_len(length(levels(village_plot_data$nutrient)) - 1L) + 0.5,
    colour = "grey90",
    linewidth = 0.35
  ) +

  geom_errorbar(
    aes(xmin = lower_ratio, xmax = upper_ratio),
    orientation = "y",
    position = position_dodge(width = 0.8),
    width = 0,
    linewidth = 0.55
  ) +
  geom_point(
    position = position_dodge(width = 0.8),
    size = 1.9
  ) +
  scale_colour_manual(
    values = village_colors,
    breaks = names(village_colors),
    name = "Village"
  ) +
  scale_x_continuous(labels = function(x) paste0(x, "\u00d7")) +
  labs(
    x = "Adjusted peak-to-trough ratio",
    y = NULL,
    colour = "Village"
  ) +
  theme_bw(base_size = 11) +
  theme(
    legend.position = "top",
    legend.title = element_text(size = 10),
    legend.text = element_text(size = 8.8),
    panel.grid.major.y = element_blank(),
    panel.grid.minor = element_blank(),
    panel.grid.major.x = element_line(colour = "grey88", linewidth = 0.35),
    axis.text.y = element_text(size = 9),
    axis.text.x = element_text(size = 9),
    axis.title.x = element_text(size = 10.5)
  ) +
  guides(
    colour = guide_legend(
      nrow = 2,
      byrow = TRUE,
      override.aes = list(size = 2.8)
    )
  )

save_plot_pair(
  village_plot, "village_comparison_all_micronutrients",
  width = 7, height = 5
)

# 10. Save the fitted models ---------------------------------------------------

saveRDS(
  models,
  file.path(output_dir, "population_group_village_models_all_micronutrients.rds")
)
