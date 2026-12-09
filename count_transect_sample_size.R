# Explanation ------------------------------------------------------------
# Goal: how many transects per fixed site are needed to detect a change in counts between two
# years. Stand-alone version of app.R, using the same functions (R/count_power_functions.R).
# Inputs: mean and CV of transect totals, between-year correlation of fixed transects (rho).
# Example: one transect of 4 quadrats counted 0, 1, 3, 12 (total 16), with an assumed CV of 0.9.
# Outputs: transects needed for a precise yearly mean, and power to detect a decline, comparing
# fixed (permanent) transects with random transects (new random positions each year).
# # 0 To do ---------------------------------------------------------------
# replace mean_count, cv and rho with values from pilot data for each site
# mean_count and cv must come from the same sampling unit as 'method' (quadrats or belt)
# 1. Load Libraries ------------------------------------------------------
library(tidyverse)
source(file.path(".", "R", "count_power_functions.R"))
source("https://raw.githubusercontent.com/gerard-ricardo/data/master/theme_sleek2")   # set theme
options(scipen = 999)   # turn off scientific notation
set.seed(123)
# 1 Settings -------------------------------------------------------------
mean_count <- 16   ## mean count per transect
cv <- 0.9   ## CV of transect totals (SD / mean)
rho <- 0.7   ## between-year correlation of fixed transects (log scale)
method <- "quadrat"   ## "quadrat" or "belt"
n_quad <- 4   # quadrats per transect (quadrat method)
quad_size <- 1   # quadrat size, m2
belt_length <- 20   # belt length, m (belt method)
belt_width <- 1   # belt width, m
positions <- "even"   ## quadrat positions: "even" (same every survey) or "random" (new each survey)
grad_ratio <- 1   ## density ratio between the two ends of the transect (1 = no gradient)
decline <- 0.5   ## proportional decline between two years to detect
n_grid <- c(2, 3, 4, 6, 8, 10, 15, 20, 30)   # transects per site to test
designs <- c("fixed", "random")
n_sim <- 200   # simulations per scenario (raise to 1000 for final numbers)
alpha_level <- 0.05
power_target <- 0.8
# 2. Sampling design -----------------------------------------------------
unit_label(method, n_quad, quad_size, belt_length, belt_width)   # area searched per transect
p0 <- transect_diagram(method, n_quad, quad_size, belt_length, belt_width, grad_ratio, positions)
p0
unit <- unit_settings(method, n_quad, grad_ratio, positions)   # gradient only matters for random
# quadrat positions; then quadrat counts are adjusted by Poisson regression on position
# 3. Precision of a single year's mean -----------------------------------
precision_table <- tibble(d_target = c(0.1, 0.2, 0.3)) %>%
  mutate(n_transects = precision_n(cv, d_target))
precision_table
# 4. Power simulation ----------------------------------------------------
power_table <- power_curve(n_grid, designs, decline, mean_count, cv, rho, n_sim, alpha_level,
  check_type1 = TRUE, unit = unit)   # takes under a minute
power_table   # check: type1 should sit near alpha_level
sum(power_table$n_failed)   # check: failed model fits, counted as non-detections
min_n_for_power(power_table, power_target)   # NA = not reached within n_grid
# 5. Plotting ------------------------------------------------------------
p1 <- ggplot(power_table, aes(x = n_transect, y = power, colour = design)) +
  geom_line() +
  geom_point() +
  geom_line(aes(y = type1), linetype = "dotted") +   # false-positive rate
  geom_hline(yintercept = c(power_target, alpha_level), linetype = "dashed") +
  labs(x = "Transects per site", y = "Power", colour = "Transects") +
  theme(legend.position = "right")   # theme_sleek2 hides the legend
p1
