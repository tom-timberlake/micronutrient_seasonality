# Reproducible R code for the manuscript entitled:

**‘High-frequency dietary surveys reveal multiple periods of nutritional vulnerability shaped by the seasonality of smallholder food systems’**

**Author:** Thomas P. Timberlake  
**Last updated:** 22/12/2026  
**Version:** 1.0

---

## Overview

This project investigates how agricultural seasonality shapes human nutrition in smallholder farming communities in Jumla District, Nepal. We combine 15,687 dietary recalls collected fortnightly from 776 individuals across ten communities over a 12-month period with agricultural, socioeconomic and environmental data.

The analyses address three main research questions:

1. **How does micronutrient intake vary through the year, and who experiences the greatest seasonality?**
2. **What features of the diet and food system generate these seasonal nutrient patterns?**
3. **What factors amplify or buffer seasonality in micronutrient intake?**

This README provides a structured outline of the analytical workflow, from processing dietary recall data and modelling seasonal nutrient intake through to estimating micronutrient adequacy, quantifying individual-level seasonality and investigating the food-source and household characteristics associated with seasonal nutritional vulnerability.

Each script is described below, alongside its contribution to the manuscript and supplementary figures and tables.

**For best results:**

- Run each script in the order provided.
- Begin each script in a fresh R session.
- Set the working directory to the root of the project folder.
- Ensure that all required input files are present in the `/input_data` folder.
- Use UTF-8 encoding to preserve special characters in nutrient names and units.

### Required Input Files

The following input files are required to reproduce the analyses:

- `Dietary_data_condensed.csv` – Ingredient-level dietary recall data, nutrient composition, food characteristics and participant information.
- `estimated_average_requirements.xlsx` – Age-, sex- and physiological-status-specific nutrient requirements.
- `MP_farmer_questionnaire.xlsx` – Household agricultural practices, crop production, livestock ownership and agricultural income.
- `participant_enrolment_all_data.csv` – Household composition, asset ownership, housing characteristics and living conditions.
- `participant_info.xlsx` – Participant demographic and educational information.
- `Crop_seasonality.xlsx` – Seasonal timing of crop planting, flowering and harvesting.
- `seasonal_calendar_data.xlsx` – Monthly temperature, rainfall, agricultural activity and reported household hunger.

### Data Availability

All required input files are provided in the `/input_data` folder of this repository, with the exception of the main dietary recall dataset (`Dietary_data_condensed.csv`), which exceeds GitHub's file size limit.

The dietary recall data are publicly available through the NERC Environmental Information Data Centre (EIDC) as part of the following archived dataset:

Memmott, J., Timberlake, T. P., Baral, S., Bhandari, L., Bhusal, D. R., Bohara, S., et al. (2024). *Ecological, dietary, and socio-economic data from 10 smallholder farming villages in Jumla District, Nepal, 2021–2022* [Data set]. NERC Environmental Information Data Centre. [https://doi.org/10.5285/d7434d83-c30d-4186-aab0-9764821cd807](https://doi.org/10.5285/d7434d83-c30d-4186-aab0-9764821cd807)

To reproduce the analyses, download the dietary recall data and place the file in the `/input_data` folder under the filename `Dietary_data_condensed.csv` before running Script 1.

### Output Files

- Processed datasets, statistical summaries and fitted models are saved in the `/output_data` directory.
- Figures are saved under `/plots`, primarily in PNG and SVG formats.
- Scripts 1–7 generate numbered subdirectories corresponding to each analysis script.
- Script 8 saves outputs directly to the `/output_data` and `/plots` directories.

---

## Required Packages

The scripts use a range of R packages for data import, manipulation, statistical modelling, model diagnostics and visualisation. The main packages include:

- **tidyverse, dplyr, tidyr, reshape2:** Data manipulation, aggregation and reshaping.
- **readxl, data.table, openxlsx:** Importing and processing dietary, agricultural and socioeconomic datasets.
- **lubridate:** Processing recall dates and defining seasonal time variables.
- **mgcv:** Generalised additive models (GAMs) and hierarchical seasonal models.
- **lme4, lmerTest:** Linear and generalised linear mixed-effects modelling.
- **emmeans:** Estimated marginal means and adjusted pairwise comparisons.
- **broom.mixed, performance:** Model summaries, diagnostics and collinearity assessments.
- **ggplot2, ggridges, ggtext, ggrepel:** Statistical graphics, seasonal trajectories and calendar visualisations.
- **patchwork, cowplot, gridExtra:** Combining individual plots into multi-panel figures.
- **scales, svglite:** Axis formatting and vector graphic export.

Additional packages loaded by Script 8 include `skimr`, `bipartite`, `plyr`, `vegan`, `MARSS` and `ggnewscale`.

All required packages can be installed using the following command:

    install.packages(c(
      "tidyverse", "lubridate", "readxl", "mgcv", "patchwork",
      "svglite", "ggrepel", "lme4", "lmerTest", "emmeans",
      "broom.mixed", "performance", "ggtext", "scales",
      "data.table", "skimr", "openxlsx", "reshape2", "tidyr",
      "gridExtra", "bipartite", "ggplot2", "plyr", "cowplot",
      "vegan", "MARSS", "ggridges", "ggnewscale"
    ))

---

## Running the Workflow

1. **Set Up the Environment**
   - Ensure that all required packages are installed.
   - Set the working directory to the project root, containing the `/input_data`, `/output_data` and `/plots` folders.
   - Ensure that the original input filenames and Excel worksheet names are retained.

2. **Execution**
   - Run the scripts sequentially:

     `Script 1 → Script 2 → Script 3 → Script 4 → Script 5 → Script 6 → Script 7 → Script 8`

   - Scripts 6 and 8 can also be run independently of the preceding scripts.
   - Scripts 3 and 4 involve fitting multiple statistical models and generating simulated or predicted intake distributions and may therefore take longer to complete.

3. **Reproducibility**
   - Intermediate datasets generated by earlier scripts serve as inputs for subsequent analyses.
   - Model diagnostics, sample sizes and intermediate calculations are exported throughout the workflow.
   - Sensitivity analyses are included within the relevant scripts.

---

## Script Summaries

### **Script 1: Summarising Dietary Data and Modelling Population-Level Nutrient Seasonality**

**Manuscript Question 1:** How does micronutrient intake vary through the year?

**Purpose:**  
Calculate daily nutrient intakes from ingredient-level dietary recall data and quantify the magnitude and timing of seasonal variation in nutrient intake across the study population.

**Key Steps:**

- Import and prepare ingredient-level dietary recall data.
- Calculate the contribution of each ingredient to daily nutrient intake, accounting for nutrient composition and retention during cooking.
- Aggregate ingredient-level nutrient contributions to calculate total daily nutrient intake for each participant and recall.
- Calculate fortnightly mean nutrient intakes across the 591 adults and adolescent girls.
- Fit penalised cyclic generalised additive models (GAMs) to estimate seasonal nutrient intake trajectories.
- Generate daily predictions across a standardised 365-day year, including 95% confidence intervals.
- Calculate annual mean intake, seasonal minima and maxima, the timing of peaks and troughs, and peak-to-trough ratios.
- Assess model fit and export model diagnostics.
- Export ingredient-level and respondent-level datasets for subsequent analyses.

**Main Outputs:**

- `diet_ingred_intake_data.csv` – Ingredient-level nutrient contributions.
- `Nutrient_intake_data.csv` – Daily nutrient intakes for all participants.
- `Nutrient_intake_data_no_child.csv` – Daily nutrient intakes for adults and adolescent girls.
- `fortnight_intakes_no_child.csv` – Fortnightly population-average nutrient intakes.
- `Nutrient_seasonality_summary.csv` – Summary of seasonal variation in nutrient intake.
- `Nutrient_GAM_diagnostics.csv` – Model diagnostics.

**Manuscript Figures and Tables:**

- **Figure 2:** Seasonal variation in daily nutrient intake among adults and adolescent girls.
- **Table S3:** Summary of seasonal variation in nutrient intake.
- **Table S6:** Diagnostics for cyclic GAMs of seasonal nutrient intake.

---

### **Script 2: Investigating Nutrient Sources and Seasonal Food-Group Consumption**

**Manuscript Question 2:** What features of the diet and food system generate these seasonal nutrient patterns?

**Purpose:**  
Investigate how seasonal changes in the consumption of different foods and food groups contribute to fluctuations in nutrient intake, and quantify reliance on locally produced, wild-harvested and imported foods.

**Key Steps:**

- Import ingredient-level nutrient contributions and fortnightly intake data generated in Script 1.
- Classify individual foods into broad food groups adapted from FAO dietary-diversity classifications.
- Calculate the annual contribution of locally produced, wild-harvested and imported foods to each nutrient.
- Quantify seasonal changes in the geographical sources of food intake by mass.
- Calculate the contribution of each food group to annual and fortnightly nutrient intake.
- Account for non-consumption by assigning zero intake to food groups not consumed during completed dietary recalls.
- Fit cyclic GAMs to fortnightly mean consumption of individual food groups and total food intake.
- Identify the ten leading food sources of each nutrient.
- Model seasonal consumption patterns for selected individual foods, including mustard, potatoes, rice and Jumli beans.
- Generate multi-panel figures illustrating seasonal food-group consumption and the dietary origins of nutrient intake.

**Main Outputs:**

- Annual and fortnightly nutrient contributions by food group and geographical source.
- Food-group seasonality estimates, fitted trajectories and model diagnostics.
- Individual food contributions to nutrient intake.
- Ranked lists of the leading food sources of each nutrient.

**Manuscript Figures and Tables:**

- **Figure 4:** Seasonal variation in the consumption of major food groups and total food intake.
- **Figure 5A:** Seasonal contributions of major food groups to nutrient intake.
- **Figure 5B:** Annual proportional contribution of locally produced, wild-harvested and imported foods to nutrient intake.
- **Figure 5C:** Seasonal variation in the proportional contribution of each geographical source to total food intake by mass.
- **Figure S4:** Leading food sources of energy and nutrients.
- **Figure S5:** Contribution of major food groups to annual dietary intake.
- **Table S7:** Diagnostics for cyclic GAMs of seasonal food-group consumption.

---

### **Script 3: Estimating Seasonal Usual Intake and Probability of Nutrient Adequacy**

**Manuscript Question 1:** How does seasonal variation in nutrient intake translate into changes in micronutrient adequacy?

**Purpose:**  
Estimate seasonal variation in the probability of micronutrient adequacy while accounting for day-to-day variability in repeated 24-hour dietary recalls and differences in nutrient requirements among participants.

**Key Steps:**

- Import respondent-level daily nutrient intake data generated in Script 1.
- Assign nutrient requirement categories to individual recalls according to age, sex, menstruation, pregnancy and lactation status.
- Estimate appropriate Box–Cox transformations separately for each nutrient and population group.
- Fit mixed-effects models to distinguish between-person variation in intake from within-person, day-to-day variation.
- Simulate monthly usual-intake distributions for each nutrient and population group.
- Apply a separate two-part modelling approach to vitamin B12, accounting for the probability of consumption and the amount consumed on positive-intake days.
- Compare simulated usual-intake distributions with nutrient requirement distributions to calculate the probability of adequacy.
- Apply group-specific probability tables for iron requirements.
- Calculate monthly probability of adequacy for each population group and for the study population as a whole.
- Quantify the magnitude and timing of seasonal variation in micronutrient adequacy.

**Main Outputs:**

- Monthly usual-intake distributions and model diagnostics.
- Monthly probability of adequacy by nutrient and population group.
- Population-level probability of adequacy estimates.
- Ranked summaries of seasonal variation in nutrient adequacy.
- Additional population-level adequacy plots and heatmaps.

**Manuscript Figures:**

- **Figure S3:** Monthly probability of micronutrient adequacy by population group.

---

### **Script 4: Calculating Individual-Level Micronutrient Seasonality**

**Manuscript Questions 1 and 3:** Who experiences the greatest seasonality, and what factors explain differences among individuals?

**Purpose:**  
Quantify the magnitude of seasonal variation in nutrient intake experienced by individual participants, providing the seasonality measures used in subsequent population-group, village and determinant analyses.

**Key Steps:**

- Import respondent-level daily nutrient intake data generated in Script 1.
- Assess longitudinal sampling coverage for each participant.
- Retain participants with at least 18 dietary recalls spanning at least 10 months of the study.
- Fit hierarchical GAMs incorporating a population-level cyclic seasonal smooth, participant-specific random intercepts and participant-specific annual sine and cosine terms.
- Predict daily nutrient intake trajectories across a standardised 365-day year for each eligible participant.
- Back-transform fitted values to the original nutrient intake scale.
- Calculate participant-specific annual mean intake, seasonal minima and maxima, and the timing of peak and trough intake.
- Calculate individual-level seasonality measures for 11 micronutrients.
- Assess model fit and examine associations between estimated seasonality and longitudinal sampling coverage.
- Summarise individual seasonality scores by nutrient, population group and village.

Vitamin B12 is excluded from the individual-level seasonality analysis because of its highly episodic consumption.

**Individual Seasonality Metrics:**

Two complementary measures of individual-level seasonality are calculated:

- **Peak-to-trough ratio:** Maximum fitted intake divided by minimum fitted intake. This measure is used in the population-group and village comparisons in Script 5.
- **Relative seasonal amplitude:** The difference between maximum and minimum fitted intake divided by annual mean fitted intake. This measure is used in the determinant analyses in Script 7.

**Sensitivity Analysis:**

Population-group comparisons are repeated after excluding children recorded as breastfeeding during any dietary recall, together with children of unknown breastfeeding status. This assesses whether the exclusion of breastmilk from dietary intake estimates influences the observed differences in seasonality between children and older population groups.

**Main Outputs:**

- `participant_longitudinal_coverage.csv` – Participant-level sampling coverage.
- `eligible_participants.csv` – Participants meeting the longitudinal inclusion criteria.
- `individual_nutrient_seasonality_scores_ALL.csv` – Individual-level seasonality measures for each participant and nutrient.
- `individual_fitted_seasonal_curves_all_nutrients.rds` – Predicted daily nutrient intake trajectories.
- Model diagnostics and descriptive summaries of individual-level seasonality.
- Exploratory plots of seasonality scores by nutrient, population group and village.

**Manuscript Figures:**

- Provides the underlying individual-level seasonality estimates used to generate **Figures 3, 6 and S2** in Scripts 5 and 7.

---

### **Script 5: Comparing Micronutrient Seasonality Among Population Groups and Villages**

**Manuscript Question 1:** Who experiences the greatest seasonal variation in micronutrient intake?

**Purpose:**  
Assess whether the magnitude of individual-level micronutrient seasonality differs among population groups and study villages, accounting for shared household characteristics.

**Key Steps:**

- Import individual-level seasonality scores generated in Script 4.
- Identify participants with valid peak-to-trough ratios for each micronutrient.
- Fit separate linear mixed-effects models for each of the 11 micronutrients.
- Include population group and village as fixed effects and household as a random intercept.
- Test the overall effects of population group and village using likelihood-ratio tests.
- Apply false discovery rate (FDR) correction across nutrients separately for each explanatory factor.
- Calculate estimated marginal means and 95% confidence intervals for each population group and village.
- Back-transform estimates to obtain adjusted geometric mean peak-to-trough ratios.
- Conduct Tukey-adjusted pairwise comparisons within each nutrient.
- Generate comparative figures illustrating differences in seasonality among population groups and villages.

**Main Outputs:**

- Sample sizes by nutrient and population group.
- Overall statistical tests of population-group and village differences.
- Adjusted peak-to-trough ratios and associated confidence intervals.
- Tukey-adjusted pairwise comparisons.
- Fitted mixed-effects models.

**Manuscript Figures:**

- **Figure 3:** Seasonal fluctuations in micronutrient intake by population group.
- **Figure S2:** Variation in micronutrient seasonality across the ten study villages.

---

### **Script 6: Generating Household Socioeconomic and Agricultural Predictor Metrics**

**Manuscript Question 3:** What household characteristics may amplify or buffer seasonal variation in micronutrient intake?

**Purpose:**  
Combine household enrolment data, participant information and farmer questionnaire responses to generate household-level socioeconomic and agricultural indicators for the determinant analyses.

**Key Steps:**

- Import household enrolment, participant information and farmer questionnaire datasets.
- Check household identifiers and resolve repeated farmer questionnaire records.
- Prepare indicators of durable asset ownership, housing quality, water access, sanitation and household living space.
- Screen indicators for sufficient variation among households.
- Conduct principal component analysis (PCA) to derive a continuous measure of material socioeconomic position (SEP).
- Calculate household agricultural resource indicators, including farm area, livestock ownership and agricultural income.
- Calculate crop richness as the number of different crops grown by each household during the preceding year.
- Determine the highest recorded educational attainment within each household using participant and spouse information.
- Examine correlations between household socioeconomic and agricultural characteristics.
- Merge all indicators into a single household-level dataset.

**Main Outputs:**

- `household_predictor_metrics.csv` – Household-level socioeconomic and agricultural predictors used in Script 7.
- `SEP_variable_screening.csv` – Indicators considered for inclusion in the SEP index.
- `SEP_PCA_loadings.csv` – Principal component loadings for the SEP index.
- Agricultural resource and livestock indicator summaries.
- Exploratory correlations and diagnostic plots examining relationships between SEP, education, income, farm area and livestock ownership.

**Manuscript Figures:**

- Provides the household-level explanatory variables used to generate **Figure 6** in Script 7.

---

### **Script 7: Investigating the Determinants of Micronutrient Seasonality**

**Manuscript Question 3:** What factors amplify or buffer seasonality in micronutrient intake?

**Purpose:**  
Investigate how characteristics of the foods supplying each nutrient and the socioeconomic and agricultural circumstances of households influence the magnitude of seasonal variation in individual nutrient intake.

The analysis focuses on four micronutrients exhibiting pronounced seasonal variation: calcium, vitamin A, vitamin C and folate.

**Key Steps:**

- Import ingredient-level nutrient contributions from Script 1, individual seasonality scores from Script 4 and household predictor metrics from Script 6.
- Calculate three nutrient-specific food-source characteristics for each participant:

  1. **Food-source diversity** – Shannon diversity of the proportional contributions of different foods to nutrient intake.
  2. **Imported-food reliance** – Proportion of nutrient intake derived from imported foods.
  3. **Perishability** – Nutrient-weighted mean perishability of the foods contributing to intake.

- Combine these with three household-level characteristics:

  1. **Socioeconomic position (SEP)** – A PCA-derived index of material household living conditions.
  2. **Educational attainment** – Highest recorded educational attainment within the household.
  3. **Crop richness** – Number of different crops grown by the household.

- Standardise explanatory variables and log-transform relative seasonal amplitude using `log(1 + relative seasonal amplitude)`.
- Fit separate linear mixed-effects models for each micronutrient, including all six explanatory variables simultaneously.
- Account for population group and village as fixed effects and household as a random intercept.
- Extract standardised model coefficients, 95% confidence intervals and associated P values.
- Apply FDR correction across the four nutrients separately for each explanatory variable.
- Assess predictor correlations, multicollinearity and model residuals.
- Generate coefficient plots illustrating the direction and magnitude of associations between each predictor and micronutrient seasonality.

**Sensitivity and Supplementary Analyses:**

- Repeat the primary models using untransformed relative seasonal amplitude.
- Fit food-source predictors separately to assess the influence of correlations among these predictors.
- Examine correlations in individual-level seasonality across nutrients.
- Fit a pooled cross-nutrient mixed-effects model incorporating participant and household random intercepts.
- Test whether associations between predictors and seasonal amplitude differ significantly among nutrients using interaction terms and likelihood-ratio tests.

**Main Outputs:**

- `analysis_dataset_determinants_of_seasonality.csv` – Combined analytical dataset.
- `primary_continuous_determinants.csv` – Standardised coefficients, confidence intervals and FDR-adjusted P values.
- `primary_model_diagnostics.csv` – Model diagnostics.
- `primary_model_collinearity.csv` – Collinearity assessments.
- Food-source classification tables, sensitivity analysis results and pooled model outputs.
- Coefficient plots and residual diagnostic figures.

**Manuscript Figures and Tables:**

- **Figure 6:** Food-source and household factors associated with seasonality in micronutrient intake.
- **Table S4:** Food-source and household predictors of micronutrient seasonality.
- **Table S5:** Sensitivity of associations between food-source characteristics and individual micronutrient seasonality.

---

### **Script 8: Plotting the Agricultural and Seasonal Calendar**

**Manuscript Questions 1 and 2:** Providing agricultural and environmental context for seasonal patterns of nutrient intake and food availability.

**Purpose:**  
Characterise the agricultural year in Jumla and illustrate the seasonal relationships between crop phenology, climatic conditions and reported household hunger.

**Key Steps:**

- Import crop phenology and monthly seasonal calendar data.
- Calculate the mean timing of planting, flowering and harvesting for each crop.
- Summarise the proportion of farming households growing each crop.
- Group crops into broad agricultural categories.
- Generate ridgeline plots illustrating the seasonal distribution of planting, flowering and harvesting events.
- Standardise monthly temperature, rainfall and household hunger indicators for visualisation.
- Combine climatic, agricultural and household hunger data into circular seasonal calendars.
- Export alternative colour versions of the seasonal calendar for assembly into the final manuscript figure.

**Main Outputs:**

- `crop_calendar.csv` – Crop-specific cultivation and phenology summaries.
- `Crop_calendar_plot.png` and `Crop_calendar_plot.svg` – Seasonal timing of agricultural activities by crop category.
- `Seasonal_calendar_plot.png` and `Seasonal_calendar_plot.svg` – Circular seasonal calendar components.

**Manuscript Figures and Tables:**

- **Figure 1:** Seasonal calendar of the agricultural year in Jumla.
- **Figure S1:** Seasonal timing of planting, flowering and harvest across key crop groups.
- **Table S2:** Crop cultivation and seasonal timing of planting, flowering and harvest.

The final multicolour version of Figure 1 was assembled separately using the graphical components generated by this script.

---

## Summary of Manuscript Figures and Corresponding Analysis Scripts

| Figure | Description | Analysis Script |
|--------|-------------|-----------------|
| Figure 1 | Seasonal calendar of the agricultural year in Jumla | Script 8 |
| Figure 2 | Seasonal variation in population-level nutrient intake | Script 1 |
| Figure 3 | Differences in micronutrient seasonality among population groups | Scripts 4 and 5 |
| Figure 4 | Seasonal variation in food-group consumption | Script 2 |
| Figure 5 | Food-group contributions and geographical sources of nutrient intake | Script 2 |
| Figure 6 | Food-source and household determinants of micronutrient seasonality | Scripts 1, 4, 6 and 7 |
| Figure S1 | Seasonal timing of planting, flowering and harvesting | Script 8 |
| Figure S2 | Differences in micronutrient seasonality among villages | Scripts 4 and 5 |
| Figure S3 | Monthly probability of micronutrient adequacy by population group | Script 3 |
| Figure S4 | Leading food sources of energy and nutrients | Script 2 |
| Figure S5 | Annual food-group contributions to nutrient intake | Script 2 |

Figures S6 and S7 comprise the study location map and agricultural landscape photographs, respectively, and were prepared separately from the R analyses.
