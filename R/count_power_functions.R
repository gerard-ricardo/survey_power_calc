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
# Gradient (quadrats): density along the transect changes log-linearly from one end to the
# other, so the far end has grad_ratio times the density of the near end. Quadrat counts are
# Poisson around (transect mean / n_quad) * gradient weight at the quadrat's position (0 to 1).
# The gradient is estimated by Poisson regression on position (with one level per transect-year)
# and each transect total is rescaled to what an evenly covered transect would have counted.
# With evenly spaced quadrats, or a belt covering the whole transect, the gradient averages out.
# 2. Sampling unit settings ----------------------------------------------
unit_settings <- function(method = "belt", n_quad = 4, grad_ratio = 1, positions = "even") {
  list(method = method, n_quad = n_quad, grad_ratio = grad_ratio, positions = positions)
}
gradient_weight <- function(x, grad_ratio) {
  if (grad_ratio == 1) return(rep(1, length(x)))
  grad_ratio^x * log(grad_ratio) / (grad_ratio - 1)   # averages 1 over the whole transect
}
# 3. Simulation ----------------------------------------------------------
sim_two_years <- function(n_transect, decline, mean_count, sigma, rho, design,
  unit = unit_settings()) {
  year_mult <- c(1, 1 - decline)   # density in year 1 and year 2
  n_obs <- n_transect * 2
  if (design == "fixed") {
    persist <- rep(rnorm(n_transect, 0, sqrt(rho) * sigma), times = 2)   # same both years
    log_eff <- persist + rnorm(n_obs, 0, sqrt(1 - rho) * sigma)
  } else {
    log_eff <- rnorm(n_obs, 0, sigma)   # random transects: independent each year
  }
  mu <- mean_count * rep(year_mult, each = n_transect) * exp(log_eff - sigma^2 / 2)
  transect <- factor(rep(seq_len(n_transect), times = 2))
  year <- factor(rep(1:2, each = n_transect))
  if (unit$method == "belt" || unit$positions == "even") {   # gradient averages out
    weight_sum <- if (unit$method == "belt") 1 else
      mean(gradient_weight((seq_len(unit$n_quad) - 0.5) / unit$n_quad, unit$grad_ratio))
    return(data.frame(transect = transect, year = year, count = rpois(n_obs, mu * weight_sum)))
  }
  n_quad <- unit$n_quad
  position <- runif(n_obs * n_quad)   # random quadrat positions along the transect each survey
  quad_mu <- rep(mu, each = n_quad) / n_quad * gradient_weight(position, unit$grad_ratio)
  data.frame(unit_id = rep(seq_len(n_obs), each = n_quad), transect = rep(transect, each = n_quad),
    year = rep(year, each = n_quad), position = position, count = rpois(n_obs * n_quad, quad_mu))
}
# 4. Gradient adjustment -------------------------------------------------
adjust_for_gradient <- function(quads, adjust = TRUE) {
  n_quad <- sum(quads$unit_id == 1)
  slope <- 0
  if (adjust && sum(quads$count) > 0) {
    fit <- tryCatch(suppressWarnings(glm(count ~ position + factor(unit_id), family = poisson,
      data = quads)), error = function(e) NULL)   # warnings: units with all-zero counts
    if (!is.null(fit) && is.finite(coef(fit)["position"])) slope <- unname(coef(fit)["position"])
  }
  quad_share <- exp(slope * quads$position)   # expected count at each position, relative
  full_share <- if (slope == 0) 1 else (exp(slope) - 1) / slope   # average over whole transect
  count_sum <- tapply(quads$count, quads$unit_id, sum)
  share_mean <- tapply(quad_share, quads$unit_id, mean)
  first_row <- match(seq_along(count_sum), quads$unit_id)
  data.frame(transect = quads$transect[first_row], year = quads$year[first_row],
    count = as.numeric(count_sum * full_share / share_mean))   # as if evenly covered
}
# 5. Testing -------------------------------------------------------------
test_change <- function(series, design, adjust = TRUE) {
  if ("position" %in% names(series)) series <- adjust_for_gradient(series, adjust)
  if (sum(series$count) == 0) return(1)   # nothing counted: no evidence of change
  series$log_count <- log(series$count + 0.5)   # 0.5 keeps zeros
  form <- if (design == "fixed") log_count ~ year + transect else log_count ~ year   # paired
  fit <- tryCatch(lm(form, data = series), error = function(e) NULL)
  if (is.null(fit) || fit$df.residual < 1) return(NA_real_)
  coef_table <- suppressWarnings(coef(summary(fit)))   # hides "essentially perfect fit" (all 0s)
  if (!"year2" %in% rownames(coef_table)) return(NA_real_)   # e.g. year term aliased
  coef_table["year2", "Pr(>|t|)"]
}
# 6. Power curve ---------------------------------------------------------
power_curve <- function(n_grid, designs, decline, mean_count, cv, rho, n_sim,
  alpha_level = 0.05, check_type1 = TRUE, progress = NULL, unit = unit_settings(),
  adjust = TRUE) {
  sigma <- cv_to_sigma(mean_count, cv)
  grid <- expand.grid(n_transect = n_grid, design = designs, stringsAsFactors = FALSE)
  rows <- vector("list", nrow(grid))
  for (i in seq_len(nrow(grid))) {
    des <- grid$design[i]
    n_tr <- grid$n_transect[i]
    p_change <- replicate(n_sim, test_change(sim_two_years(n_tr, decline, mean_count, sigma, rho,
      des, unit), des, adjust))
    p_null <- if (check_type1) {
      replicate(n_sim, test_change(sim_two_years(n_tr, 0, mean_count, sigma, rho, des, unit), des,
        adjust))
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
# 7. Precision -----------------------------------------------------------
precision_n <- function(cv, d_target) ceiling(cv^2 / d_target^2)   # D = SE / mean = CV / sqrt(n)
# 8. Area searched -------------------------------------------------------
area_searched <- function(method, n_quad = 4, quad_size = 1, belt_length = 20, belt_width = 1) {
  if (method == "belt") belt_length * belt_width else n_quad * quad_size   # m^2 per transect
}
unit_label <- function(method, n_quad = 4, quad_size = 1, belt_length = 20, belt_width = 1) {
  area <- area_searched(method, n_quad, quad_size, belt_length, belt_width)
  if (method == "belt") {
    paste0("Belt ", belt_length, " m x ", belt_width, " m = ", signif(area, 3), " m2 searched")
  } else {
    paste0(n_quad, " quadrats x ", quad_size, " m2 = ", signif(area, 3), " m2 searched")
  }
}
# 9. Transect diagram ----------------------------------------------------
transect_diagram <- function(method = "quadrat", n_quad = 4, quad_size = 1, belt_length = 20,
  belt_width = 1, grad_ratio = 1, positions = "even") {
  transect_len <- 10   # drawing units, not to scale
  title_left <- if (method == "belt") "One belt transect" else paste0("One transect, ", n_quad,
    " quadrats")
  title_right <- if (method == "belt") "Transect count = all animals in the belt" else
    "Transect count = sum of quadrat counts"
  grad_text <- if (grad_ratio == 1) "No density gradient along the transect" else
    paste0("Density gradient: the far end has ", grad_ratio, " times the density of the near end")
  n_strip <- 100   # thin rectangles that shade the gradient
  strip <- data.frame(xmin = (seq_len(n_strip) - 1) / n_strip * transect_len,
    xmax = seq_len(n_strip) / n_strip * transect_len)
  strip$weight <- gradient_weight((seq_len(n_strip) - 0.5) / n_strip, grad_ratio)
  strip_half <- if (method == "belt") 0.3 else 0.55   # belt is the strip itself
  p1 <- ggplot() +
    geom_rect(data = strip, aes(xmin = xmin, xmax = xmax, ymin = -strip_half, ymax = strip_half,
      fill = weight)) +
    scale_fill_gradient(low = "#fdf0e4", high = "#f4a261", limits = c(0, 2.5), oob = scales::squish,
      guide = "none") +
    annotate("text", x = 0, y = 0.95, hjust = 0, size = 4.5, label = title_left) +
    annotate("text", x = transect_len, y = 0.95, hjust = 1, size = 4.5, label = title_right) +
    annotate("text", x = transect_len / 2, y = -1, size = 4, colour = "grey30",
      label = unit_label(method, n_quad, quad_size, belt_length, belt_width)) +
    annotate("text", x = transect_len / 2, y = -1.35, size = 4, colour = "grey30",
      label = grad_text)
  if (method == "belt") {
    p1 <- p1 +
      annotate("rect", xmin = 0, xmax = transect_len, ymin = -strip_half, ymax = strip_half,
        fill = NA, colour = "black", linewidth = 0.3) +
      annotate("segment", x = 0, xend = transect_len, y = 0, yend = 0, colour = "grey30",
        linewidth = 0.8, linetype = "dashed")
  } else {
    if (positions == "random") {
      set.seed(2)   # example positions only, one per section so they do not overlap in the drawing
      quad_x <- ((seq_len(n_quad) - 1) + runif(n_quad, 0.15, 0.85)) / n_quad * transect_len
    } else {
      quad_x <- (seq_len(n_quad) - 0.5) / n_quad * transect_len   # evenly spaced along transect
    }
    quad_half <- min(0.35, transect_len / n_quad * 0.3)   # quadrats shrink when there are many
    quads <- data.frame(quadrat = seq_len(n_quad), x = quad_x)
    if (positions == "random") {
      p1 <- p1 + annotate("text", x = transect_len / 2, y = 0.72, size = 3.5, colour = "grey30",
        label = "Example of random quadrat positions (they change every survey)")
    }
    p1 <- p1 +
      annotate("segment", x = 0, xend = transect_len, y = 0, yend = 0, colour = "grey30",
        linewidth = 1) +
      geom_rect(data = quads, aes(xmin = x - quad_half, xmax = x + quad_half, ymin = -quad_half,
        ymax = quad_half), fill = "#2a9d8f", colour = "black", linewidth = 0.3) +
      geom_text(data = quads, aes(x = x, y = -quad_half - 0.25, label = paste0("Q", quadrat)),
        size = if (n_quad > 12) 2.8 else 3.5)
  }
  p1 +
    coord_fixed(xlim = c(-0.3, transect_len + 0.3), ylim = c(-1.6, 1.2)) +
    theme_void()
}
