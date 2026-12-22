# Script 8 | Crop phenology and the seasonal calendar in Jumla, Nepal
#
# I summarise planting, flowering and harvesting months for each crop and
# plot the timing of these events by crop category. I then plot monthly
# patterns in temperature, rainfall, crop indicators and household hunger.
#
# Run from the project root in a fresh R session. This script clears the
# workspace. The output_data and plots directories must already exist.

# 1. Set up the analysis and import the calendar data --------------------------

rm(list = ls())

library(tidyverse)
library(readxl)
library(data.table)
library(skimr)
library(openxlsx)
library(reshape2)
library(tidyr)
library(gridExtra)
library(bipartite)
library(ggplot2)
library(plyr)
library(cowplot)
library(mgcv)
library(vegan)
library(patchwork)
library(MARSS)
library(ggridges)
library(ggnewscale)

crop_data <- data.table(read_excel("input_data/Crop_seasonality.xlsx",
                                  sheet = "Sheet1",
                                  na = c("", "---", NA)))

seasonal_calendar <- data.table(read_excel("input_data/seasonal_calendar_data.xlsx",
                                   sheet = "Sheet1",
                                   na = c("", "---", NA)))

# 2. Summarise planting, flowering and harvesting months -----------------------

# I calculate the arithmetic mean of the recorded month numbers for each
# crop, omitting missing values separately for each event. The final column
# gives the mean proportion of farmers growing the crop.
crop_calendar <- crop_data %>%
  dplyr::group_by(Crop_category, Crop_name) %>%
  dplyr::summarise(mean_planting_month = mean(Planting_month_number, na.rm = TRUE),
                   mean_flowering_month = mean(Flowering_month_number, na.rm = TRUE),
                   mean_harvesting_month = mean(Harvesting_month_number, na.rm = TRUE),
                   prop_farmers_growing = mean(prop_farmers_growing, na.rm = TRUE))

write.csv(crop_calendar, "output_data/crop_calendar.csv")

# 3. Plot the timing of crop events by category --------------------------------

# The exported table includes herbs and spices. I exclude them from the
# figure and omit events for which no month was recorded.
crop_calendar_filtered <- crop_calendar %>% filter(Crop_category != "Herbs & spices")

crop_calendar_long <- crop_calendar_filtered %>%
  pivot_longer(cols = c(mean_planting_month, mean_flowering_month, mean_harvesting_month),
               names_to = "Event",
               values_to = "Month") %>%
  drop_na(Month)

# Order the categories from leafy vegetables at the top to pulses at the bottom.
crop_calendar_long <- crop_calendar_long %>%
  mutate(Crop_category = factor(Crop_category, levels = rev(c(
    "Leafy vegetables", "Vegetables", "Fruits", "Cereals","Tubers",  "Oilseeds", "Pulses"
  ))))

# Each crop contributes one mean month per recorded event. I give crops
# equal weight regardless of the proportion of farmers growing them.
crop_calendar_plot <- ggplot(crop_calendar_long, aes(x = Month, y = Crop_category, fill = Event, color = Event)) +
  geom_density_ridges(alpha = 0.6, scale = 1, rel_min_height = 0.01) +
  scale_x_continuous(breaks = 1:12, labels = month.abb, limits = c(1, 12)) +
  scale_fill_manual(values = c("#EE8238", "#DC3439", "#1A66AB"),
                    labels = c("Flowering", "Harvesting", "Planting")) +
  scale_color_manual(values = c("#EE8238", "#DC3439", "#1A66AB"),
                     labels = c("Flowering", "Harvesting", "Planting")) +
  labs(
    title = "",
    x = "",
    y = "",
    fill = "Event",
    color = "Event"
  ) +
  theme_minimal() +
  theme(
    axis.text.x = element_text(face = "bold"),
    axis.text.y = element_text(face = "bold")
  )

ggsave(plot=crop_calendar_plot, filename="plots/Crop_calendar_plot.svg", width=6, height=5, dpi=500, bg="white")
ggsave(plot=crop_calendar_plot, filename="plots/Crop_calendar_plot.png", width=6, height=5, dpi=500, bg="white")

# 4. Prepare monthly values for the circular calendar --------------------------

# I divide rainfall and the proportion of households reporting hunger by
# their respective maxima. I scale temperature using its annual minimum
# and maximum and leave the binary crop indicators unchanged.
data_scaled <- seasonal_calendar %>%
  mutate(prop_hh_hungry = prop_hh_hungry / max(prop_hh_hungry),
    mean_temp_degC = (mean_temp_degC - min(mean_temp_degC)) / (max(mean_temp_degC) - min(mean_temp_degC)),
    rainfall_mm = rainfall_mm / max(rainfall_mm)
  )

# Each row represents one variable in one month.
data_long <- melt(data_scaled, id.vars = c("month_number", "month"),
                  variable.name = "Variable", value.name = "Value")

# Set the order of the rings from temperature at the centre to hunger outside.
data_long <- data_long %>%
  mutate(Radius = case_when(
    Variable == "mean_temp_degC" ~ 2,
    Variable == "rainfall_mm" ~ 3,
    Variable == "Mustard" ~ 4,
    Variable == "Potato" ~ 5,
    Variable == "Cereals" ~ 6,
    Variable == "Beans" ~ 7,
        Variable == "prop_hh_hungry" ~ 8))

# Set the position of each text label separately from the coloured tiles.
variable_labels <- tibble(
  Variable = c("mean_temp_degC", "rainfall_mm",
               "Mustard", "Potato", "Cereals","Beans",  "prop_hh_hungry"),
  Radius = c(1, 2, 3, 4, 5, 6, 7),
  Label = c( "Temperature (°C)", "Rainfall (mm)",
            "Mustard","Potato","Cereals", "Beans",  "Household Hunger")
)

data_long$month <- factor(data_long$month,
                          levels = c("Jan", "Feb", "Mar", "Apr", "May", "Jun",
                                     "Jul", "Aug", "Sep", "Oct", "Nov", "Dec"))

# 5. Plot and export the seasonal calendar -------------------------------------

# I plot the same monthly data in three colour schemes so the panels can
# be overlaid when preparing the figure.
seasonal_calendar_red <- ggplot(data_long, aes(x = month, y = Radius, fill = Value)) +
  geom_tile(color = "grey") +
  coord_polar(theta = "x", start = 0) +
  scale_fill_gradient(low = "white", high = "#DC3439") +
  theme_minimal() +
  theme(axis.title = element_blank(),
        axis.text.y = element_blank(),
        panel.grid = element_blank(),
        axis.text.x = element_text(face = "bold", angle = 0)) +
  labs(title = "", fill = "Intensity") +
  geom_text(data = variable_labels, aes(x = 1, y = Radius, label = Label),
            inherit.aes = FALSE, hjust = 0, size = 3, fontface = "plain") +
  scale_x_discrete(expand = c(0, 0))

seasonal_calendar_blue <- ggplot(data_long, aes(x = month, y = Radius, fill = Value)) +
  geom_tile(color = "grey") +
  coord_polar(theta = "x", start = 0) +
  scale_fill_gradient(low = "lightblue", high = "#1A66AB") +
  theme_minimal() +
  theme(axis.title = element_blank(),
        axis.text.y = element_blank(),
        panel.grid = element_blank(),
        axis.text.x = element_text(face = "bold", angle = 0)) +
  labs(title = "", fill = "Intensity") +
  geom_text(data = variable_labels, aes(x = 1, y = Radius, label = Label),
            inherit.aes = FALSE, hjust = 0, size = 3, fontface = "plain") +
  scale_x_discrete(expand = c(0, 0))

seasonal_calendar_purple <- ggplot(data_long, aes(x = month, y = Radius, fill = Value)) +
  geom_tile(color = "grey") +
  coord_polar(theta = "x", start = 0) +
  scale_fill_gradient(low = "white", high = "#863771") +
  theme_minimal() +
  theme(axis.title = element_blank(),
        axis.text.y = element_blank(),
        panel.grid = element_blank(),
        axis.text.x = element_text(face = "bold", angle = 0)) +
  labs(title = "", fill = "Intensity") +
  geom_text(data = variable_labels, aes(x = 1, y = Radius, label = Label),
            inherit.aes = FALSE, hjust = 0, size = 3, fontface = "plain") +
  scale_x_discrete(expand = c(0, 0))

# Save the three versions together in SVG and PNG formats.
seasonal_calendar <- seasonal_calendar_red / seasonal_calendar_blue / seasonal_calendar_purple + plot_layout(guides = "collect")

ggsave(plot=seasonal_calendar, filename="plots/Seasonal_calendar_plot.svg", width=5, height=12, dpi=500, bg="white")
ggsave(plot=seasonal_calendar, filename="plots/Seasonal_calendar_plot.png", width=5, height=12, dpi=500, bg="white")
