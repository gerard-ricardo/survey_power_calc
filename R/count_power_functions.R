# Explanation ------------------------------------------------------------
# Core functions for the transect count sample-size calculator (change between two years).
# Used by app.R (Shiny loads the R/ folder automatically) and by count_transect_sample_size.R.
# Data model (one site): transect total Y[j, t] ~ Poisson(mean_count * change[t] * Z[j, t])
#   change = 1 in year 1 and 1 - decline in year 2
#   Z[j, t] = exp(b[j] + e[j, t] - sigma^2 / 2)   # lognormal, mean 1
#   sigma from the CV of transect totals: CV^2 = 1 / mean + (exp(sigma^2) - 1)
#   fixed transects: b[j] ~ N(0, rho * sigma^2) kept both years, e[j, t] ~ N(0, (1 - rho) * sigma^2)
#   random transects: a fresh N(0, sigma^2) effect each year (new random positions)
# Test: linear model on log(count + 0.5), year (+ transect if fixed), t-test on the year term.
# (A negative binomial GLM was tried first, but its false-positive rate was 11-19% at alpha 0.05,
# mainly for fixed transects, where per-transect effects bias the dispersion estimate.)
# 1. Converting inputs ---------------------------------------------------
cv_to_sigma <- function(mean_count, cv) {
  extra_cv2 <- cv^2 - 1 / mean_count   # variation beyond pure Poisson noise
  if (extra_cv2 <= 0) return(0)   # CV no larger than Poisson: no transect-to-transect variation
  sqrt(log(1 + extra_cv2))
}
# 2. Simulation ----------------------------------------------------------
sim_two_years <- function(n_transect, decline, mean_count, sigma, rho, design) {
  year_mult <- c(1, 1 - decline)   # density in year 1 and year 2
  n_obs <- n_transect * 2
  if (design == "fixed") {
    persist <- rep(rnorm(n_transect, 0, sqrt(rho) * sigma), times = 2)   # same both years
    log_eff <- persist + rnorm(n_obs, 0, sqrt(1 - rho) * sigma)
  } else {
    log_eff <- rnorm(n_obs, 0, sigma)   # random transects: independent each year
  }
  mu <- mean_count * rep(year_mult, each = n_transect) * exp(log_eff - sigma^2 / 2)
  data.frame(transect = factor(rep(seq_len(n_transect), times = 2)),
    year = factor(rep(1:2, each = n_transect)), count = rpois(n_obs, mu))
}
# 3. Testing -------------------------------------------------------------
test_change <- function(series, design) {
  if (sum(series$count) == 0) return(1)   # nothing counted: no evidence of change
  series$log_count <- log(series$count + 0.5)   # 0.5 keeps zeros
  form <- if (design == "fixed") log_count ~ year + transect else log_count ~ year   # paired
  fit <- tryCatch(lm(form, data = series), error = function(e) NULL)
  if (is.null(fit) || fit$df.residual < 1) return(NA_real_)
  coef_table <- suppressWarnings(coef(summary(fit)))   # hides "essentially perfect fit" (all 0s)
  if (!"year2" %in% rownames(coef_table)) return(NA_real_)   # e.g. year term aliased
  coef_table["year2", "Pr(>|t|)"]
}
# 4. Power curve ---------------------------------------------------------
power_curve <- function(n_grid, designs, decline, mean_count, cv, rho, n_sim,
  alpha_level = 0.05, check_type1 = TRUE, progress = NULL) {
  sigma <- cv_to_sigma(mean_count, cv)
  grid <- expand.grid(n_transect = n_grid, design = designs, stringsAsFactors = FALSE)
  rows <- vector("list", nrow(grid))
  for (i in seq_len(nrow(grid))) {
    des <- grid$design[i]
    n_tr <- grid$n_transect[i]
    p_change <- replicate(n_sim, test_change(sim_two_years(n_tr, decline, mean_count, sigma, rho,
      des), des))
    p_null <- if (check_type1) {
      replicate(n_sim, test_change(sim_two_years(n_tr, 0, mean_count, sigma, rho, des), des))
    } else {
      rep(NA_real_, n_sim)
    }
    rows[[i]] <- data.frame(n_transect = n_tr, design = des,
      power = mean(!is.na(p_change) & p_change < alpha_level),   # failed fits count as misses
      type1 = if (check_type1) mean(!is.na(p_null) & p_null < alpha_level) else NA_real_,
      n_failed = sum(is.na(p_change)))
    if (!is.null(progress)) progress(1 / nrow(grid), detail = paste0(des, ", n = ", n_tr))
  }
  do.call(rbind, rows)
}
min_n_for_power <- function(power_table, power_target) {
  designs <- unique(power_table$design)
  data.frame(design = designs, n_needed = sapply(designs, function(des) {
    ok <- power_table$n_transect[power_table$design == des & power_table$power >= power_target]
    if (length(ok) == 0) NA_real_ else min(ok)   # NA = not reached within the n grid
  }), row.names = NULL)
}
# 5. Precision -----------------------------------------------------------
precision_n <- function(cv, d_target) ceiling(cv^2 / d_target^2)   # D = SE / mean = CV / sqrt(n)
# 6. Transect diagram ----------------------------------------------------
transect_diagram <- function(n_quad) {
  transect_len <- 10
  quad_x <- (seq_len(n_quad) - 0.5) / n_quad * transect_len   # evenly spaced along transect
  quad_half <- min(0.35, transect_len / n_quad * 0.3)   # quadrats shrink when there are many
  quads <- data.frame(quadrat = seq_len(n_quad), x = quad_x)
  ggplot() +
    annotate("segment", x = 0, xend = transect_len, y = 0, yend = 0, colour = "grey30",
      linewidth = 1) +
    geom_rect(data = quads, aes(xmin = x - quad_half, xmax = x + quad_half, ymin = -quad_half,
      ymax = quad_half), fill = "#2a9d8f", colour = "black", linewidth = 0.3) +
    geom_text(data = quads, aes(x = x, y = -quad_half - 0.35, label = paste0("Q", quadrat)),
      size = if (n_quad > 12) 3 else 4) +
    annotate("text", x = 0, y = 0.9, hjust = 0, size = 4.5,
      label = paste0("One transect, ", n_quad, " quadrats")) +
    annotate("text", x = transect_len, y = 0.9, hjust = 1, size = 4.5,
      label = "Transect count = sum of quadrat counts") +
    coord_fixed(xlim = c(-0.3, transect_len + 0.3), ylim = c(-1.2, 1.2)) +
    theme_void()
}
