# Explanation ------------------------------------------------------------
# Shiny app: how many transects per fixed site are needed to detect a change in counts between
# two years? Inputs are the mean and CV of transect totals and the between-year correlation of
# fixed transects. Power is found by simulation; functions live in R/count_power_functions.R
# (loaded automatically by Shiny). Run with shiny::runApp() from this folder.
# 1. Load Libraries ------------------------------------------------------
library(shiny)
library(bslib)
library(ggplot2)
# 2. UI ------------------------------------------------------------------
sidebar_inputs <- sidebar(width = 340,
  accordion(open = c("Sampling unit", "Count data", "Change to detect"),
    accordion_panel("Sampling unit",
      radioButtons("method", NULL, choices = c("Quadrats along a transect" = "quadrat",
        "Belt transect" = "belt"), inline = TRUE),
      conditionalPanel("input.method == 'quadrat'",
        numericInput("n_quad", "Quadrats per transect", value = 4, min = 1, max = 20),
        numericInput("quad_size", "Quadrat size (m2)", value = 1, min = 0.01, step = 0.25),
        radioButtons("positions", "Quadrat positions along the transect",
          choices = c("Evenly spaced, same every survey" = "even",
            "Random, new positions every survey" = "random"))),
      conditionalPanel("input.method == 'belt'",
        numericInput("belt_length", "Belt length (m)", value = 20, min = 1, step = 5),
        numericInput("belt_width", "Belt width (m)", value = 1, min = 0.1, step = 0.5)),
      uiOutput("area_text"),
      numericInput("grad_ratio", "Gradient: density ratio between the two ends", value = 1,
        min = 1, max = 50, step = 0.5),
      helpText("1 = no gradient. 4 = one end has 4 times the density of the other. Only affects",
        "results for quadrats at random positions; otherwise the gradient averages out.")),
    accordion_panel("Count data",
      numericInput("mean_count", "Mean count per transect", value = 16, min = 0.01, step = 1),
      helpText("Counts and CV must come from the same sampling unit (same method and area)."),
      numericInput("cv", "CV of transect totals (SD / mean)", value = 0.9, min = 0, step = 0.05),
      sliderInput("rho", "Between-year correlation of fixed transects", min = 0, max = 0.99,
        value = 0.7, step = 0.05),
      helpText("Share of the transect-to-transect variation (log scale) that persists from year",
        "to year. Only used for the fixed design.")),
    accordion_panel("Change to detect",
      sliderInput("pct_decline", "Decline between two years (%)", min = 5, max = 90, value = 50,
        step = 5)),
    accordion_panel("Simulation settings",
      checkboxGroupInput("designs", "Designs", choices = c("Fixed transects" = "fixed",
        "Random transects" = "random"), selected = c("fixed", "random")),
      textInput("n_grid", "Transects per site to test", value = "2, 3, 4, 6, 8, 10, 15, 20, 30"),
      numericInput("alpha_level", "Significance level (alpha)", value = 0.05, min = 0.001,
        max = 0.2, step = 0.01),
      numericInput("power_target", "Target power", value = 0.8, min = 0.5, max = 0.99, step = 0.05),
      numericInput("n_sim", "Simulations per scenario", value = 200, min = 50, max = 5000,
        step = 50),
      checkboxInput("check_type1", "Also check false-positive rate", value = TRUE),
      numericInput("seed", "Random seed", value = 1))),
  actionButton("run", "Run power simulation", class = "btn-primary"))
tab_design <- nav_panel("Sampling design",
  card(card_header("One transect"),
    plotOutput("design_plot", height = "220px"),
    markdown(paste("Each transect gives **one count**: the sum of its **quadrats**, or",
      "everything counted in the **belt**. The transect is the replicate, not the quadrat or a",
      "section of belt. Each fixed **site** is surveyed in two years.\n\n",
      "- **Fixed transects:** the same permanent transects are resurveyed in both years, so each",
      "transect is compared with itself (paired).\n",
      "- **Random transects:** new random positions are chosen within the site each year",
      "(unpaired)."))))
tab_precision <- nav_panel("Precision",
  layout_columns(col_widths = breakpoints(sm = 12, lg = c(5, 7)),
    card(card_header("Transects for a precise yearly mean"), tableOutput("precision_table"),
      markdown(paste("Precision D = SE / mean = CV / sqrt(n). D = 0.2 is a common monitoring",
        "standard. This is about estimating one year's mean, not detecting change."))),
    card(card_header("Precision against effort"), plotOutput("precision_plot"))))
tab_power <- nav_panel("Power",
  uiOutput("power_summary"),
  layout_columns(col_widths = breakpoints(sm = 12, lg = c(7, 5)),   # stack on narrow screens
    card(card_header("Power curve"), plotOutput("power_plot", height = "450px")),
    card(card_header("Results"), tableOutput("power_table"))))
tab_assumptions <- nav_panel("Assumptions",
  card(card_body(markdown("
### Design assumptions
- **The transect is the replicate.** Quadrats on one transect, or sections of one belt, are not
  independent, so they are added together. The mean and CV you enter are for **transect
  totals**.
- **Mean and CV must match the sampling unit.** Values measured with 4 quadrats do not apply to
  a belt (or to a different number or size of quadrats). A larger area searched usually gives a
  higher mean and a lower CV, so fewer transects. The calculator does not convert between them.
- **Transects are independent of each other** within a year: spaced far enough apart that
  neighbouring transects do not share the same patch, and placed at random (or systematically
  with a random start) within the site.
- **Fixed design:** the same permanent transects are relocated accurately and surveyed in both
  years, with the same number of quadrats, quadrat size (or belt length and width) and search
  effort.
- **Random design:** new random positions each year, chosen independently of the previous
  year (not kept near old positions or targeted at good habitat).
- **Constant detectability.** Observers, season, tide and visibility are similar between years,
  so a change in counts reflects a change in density.
- **The site is fixed** and the result applies to that site. Each site has its own mean and CV;
  run the calculator per site (or for the most variable site).
- **No zero-inflation** beyond what the CV implies (e.g. no unsuitable habitat inside the site).
- **Quadrats:** quadrats sit at fixed spacing along the transect and every animal inside each
  quadrat is counted.
- **Belts:** the belt width is held constant (e.g. with a measuring bar), every animal inside
  the belt is found, animals on the edge are counted by a consistent rule, and none are counted
  twice.

### Gradient along the transect
- Strength is the **density ratio between the two ends** (1 = no gradient). Density changes by
  the same percentage per metre along the transect (log-linear).
- The gradient has the **same direction and strength on every transect and in both years**;
  only overall density changes between years. Every transect spans the whole gradient, and
  each quadrat's position along the transect is recorded.
- The mean count you enter is for a transect **covered evenly from end to end**.
- **Quadrats at random positions:** the gradient is estimated by Poisson regression of quadrat
  counts on position (with a separate level for each transect in each year), and each transect
  total is rescaled to what an evenly covered transect would have counted. The usual test is
  then run on these adjusted totals.
- **Evenly spaced quadrats or a full belt:** every transect samples the gradient in the same way,
  so it averages out in the totals and does not change the sample size.

### Statistical assumptions
- Transect counts follow a **Poisson-lognormal** distribution, so they are clumped
  (overdispersed).
- The test is a linear model on **log(count + 0.5)**: a paired comparison within transects
  (transect as a factor) for the fixed design, and an unpaired comparison for random
  transects. This kept the false-positive rate near alpha in testing; a negative binomial GLM
  did not (11 to 19% at alpha = 0.05).
- **Analyse the real data the same way** (or with a mixed model that has a transect random
  effect). The sample sizes only hold for the analysis they were simulated with.
- **The CV stays the same when density falls.** The model keeps transect-to-transect
  variation on the log scale constant, so the Poisson part of the CV grows as counts drop.
- **Between-year correlation** (fixed design) is on the log scale and is the share of the
  transect-to-transect variation that persists from one year to the next.
- **Tests are two-sided** t-tests at the chosen alpha. Check the false-positive column: it should
  sit near alpha (simulation noise is about +/- 0.03 at 200 simulations).
- Failed model fits are counted as non-detections.
"))))
tab_guide <- nav_panel("Input guide",
  card(card_body(markdown("
### Which inputs matter most
1. **CV of transect totals** (SD / mean): how much transects differ from each other. This
   drives everything.
2. **Between-year correlation of fixed transects**: how similar the same transect is from one
   year to the next. The bigger it is, the more a fixed design gains.
3. **Mean count per transect**: matters mainly at low counts, where chance zeros dominate.
4. **The decline to detect**, alpha and target power: set these by policy, not by data.

### Why CV, not SE or SD
- **SE** = SD / sqrt(n) already depends on the number of transects, which is what you are
  solving for, so it cannot be an input.
- **SD** of counts rises with the mean, so a value from one site or year does not carry over.
- **CV** has no units, compares across sites and is what sample size depends on. For counts,
  CV^2 = 1 / mean + 1 / k, where k is the negative binomial dispersion.

### Estimating the inputs
- Mean and CV: from transect totals at the site (ideally 5 or more transects).
- Between-year correlation: from the same permanent transects counted in two years, as the
  correlation of log(count + 0.5). Counting noise pulls this down, so it is conservative.
  Without data, 0.5 to 0.8 is a plausible range for habitat-driven counts; try both ends.
- A small pilot tends to **underestimate** the CV. Consider using a higher value than measured.
"))))
ui <- page_navbar(title = "Transect count sample-size calculator", sidebar = sidebar_inputs,
  fillable = FALSE,   # let cards take their natural height and the page scroll
  theme = bs_theme(version = 5, bootswatch = "flatly"),
  tab_design, tab_precision, tab_power, tab_assumptions, tab_guide)
# 3. Server --------------------------------------------------------------
server <- function(input, output, session) {
  output$design_plot <- renderPlot({
    req(input$n_quad >= 1, input$quad_size > 0, input$belt_length > 0, input$belt_width > 0,
      input$grad_ratio >= 1)
    transect_diagram(input$method, input$n_quad, input$quad_size, input$belt_length,
      input$belt_width, input$grad_ratio, input$positions)
  })
  output$area_text <- renderUI({
    req(input$n_quad >= 1, input$quad_size > 0, input$belt_length > 0, input$belt_width > 0)
    area <- area_searched(input$method, input$n_quad, input$quad_size, input$belt_length,
      input$belt_width)
    helpText(paste0(signif(area, 3), " m2 searched per transect. Mean density = ",
      signif(input$mean_count / area, 3), " per m2."))
  })
  output$precision_table <- renderTable({
    d_targets <- c(0.1, 0.2, 0.3, 0.5)
    data.frame(`Precision D (SE / mean)` = d_targets,
      `Transects needed` = as.integer(precision_n(input$cv, d_targets)), check.names = FALSE)
  }, digits = 2)
  output$precision_plot <- renderPlot({
    n_seq <- 1:60
    precision_data <- data.frame(n = n_seq, d = input$cv / sqrt(n_seq))
    ggplot(precision_data, aes(x = n, y = d)) +
      geom_line(linewidth = 0.8) +
      geom_hline(yintercept = c(0.2, 0.3), linetype = "dashed", colour = "grey50") +
      labs(x = "Transects per site", y = "Precision (SE / mean)") +
      coord_cartesian(ylim = c(0, min(1.5, max(precision_data$d)))) +
      theme_bw(base_size = 13)
  })
  results <- eventReactive(input$run, {
    n_grid <- suppressWarnings(as.integer(strsplit(input$n_grid, "[,;[:space:]]+")[[1]]))
    n_grid <- sort(unique(n_grid[!is.na(n_grid) & n_grid >= 2]))   # at least 2 transects
    validate(need(length(n_grid) > 0, "Enter transect numbers of 2 or more."),
      need(length(input$designs) > 0, "Pick at least one design."),
      need(input$mean_count > 0, "Mean count must be above 0."),
      need(input$cv >= 0, "CV cannot be negative."),
      need(input$grad_ratio >= 1, "Gradient ratio must be 1 or more."),
      need(input$n_quad >= 1, "Enter at least 1 quadrat."))
    unit <- unit_settings(input$method, input$n_quad, input$grad_ratio, input$positions)
    set.seed(input$seed)
    table_out <- withProgress(message = "Simulating", value = 0, {
      power_curve(n_grid, input$designs, input$pct_decline / 100, input$mean_count, input$cv,
        input$rho, input$n_sim, input$alpha_level, input$check_type1, progress = incProgress,
        unit = unit)
    })
    list(table = table_out, pct_decline = input$pct_decline, power_target = input$power_target,
      alpha_level = input$alpha_level, check_type1 = input$check_type1)
  })
  design_names <- c(fixed = "Fixed transects", random = "Random transects")
  output$power_summary <- renderUI({
    if (input$run == 0) return(card(card_body("Set the inputs and press Run power simulation.")))
    res <- results()
    needed <- min_n_for_power(res$table, res$power_target)
    lines <- sapply(seq_len(nrow(needed)), function(i) {
      if (is.na(needed$n_needed[i])) {
        paste0("**", design_names[needed$design[i]], ":** target power not reached within the ",
          "transect numbers tested.")
      } else {
        paste0("**", design_names[needed$design[i]], ":** ", needed$n_needed[i],
          " transects per site.")
      }
    })
    card(card_body(markdown(paste0("Transects per site for ", res$power_target * 100,
      "% power to detect a ", res$pct_decline, "% decline between two years:\n\n",
      paste0("- ", lines, collapse = "\n")))))
  })
  output$power_plot <- renderPlot({
    res <- results()
    plot_data <- res$table
    plot_data$design <- design_names[plot_data$design]
    p1 <- ggplot(plot_data, aes(x = n_transect, y = power, colour = design)) +
      geom_line(linewidth = 0.8) +
      geom_point(size = 2) +
      geom_hline(yintercept = res$power_target, linetype = "dashed") +
      scale_y_continuous(limits = c(0, 1)) +
      scale_colour_manual(values = c("Fixed transects" = "#e76f51",
        "Random transects" = "#2a9d8f")) +
      labs(x = "Transects per site", y = "Power", colour = NULL) +
      theme_bw(base_size = 13) +
      theme(legend.position = "bottom")
    if (res$check_type1) {
      p1 <- p1 + geom_line(aes(y = type1), linetype = "dotted") +
        geom_hline(yintercept = res$alpha_level, colour = "grey50", linewidth = 0.3) +
        labs(caption = "Dotted lines: false-positive rate (should sit near alpha, grey line)")
    }
    p1
  })
  output$power_table <- renderTable({
    res <- results()
    table_out <- res$table
    table_out$design <- design_names[table_out$design]
    names(table_out) <- c("Transects", "Design", "Power", "False-positive rate", "Failed fits")
    if (!res$check_type1) table_out[["False-positive rate"]] <- NULL
    table_out
  }, digits = 2)
}
shinyApp(ui, server)
