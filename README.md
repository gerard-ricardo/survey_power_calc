# Transect count sample-size calculator

A Shiny app (and stand-alone R script) that estimates how many transects per site are needed to
detect a decline in counts between two years at fixed monitoring sites.

It compares two field designs:

- **Fixed transects:** the same permanent transects are resurveyed in both years (paired).
- **Random transects:** new random positions are chosen within the site each year (unpaired).

Counts can come from **quadrats along a transect** or from a **belt transect**. Either way, each
transect gives one count (the sum of its quadrats, or everything counted in the belt), and the
transect is the replicate.

## Running the app

From this folder in R:

```r
shiny::runApp()
```

Or open `app.R` in RStudio and click **Run App**.

Required packages: `shiny`, `bslib`, `ggplot2`. The stand-alone script also uses `tidyverse`.

## Inputs

| Input | What it is |
|---|---|
| Sampling unit | Quadrats (number and size, m²) or belt (length and width, m). Sets the diagram and the area searched. |
| Quadrat positions | Evenly spaced and the same every survey, or random along the transect every survey. |
| Gradient ratio | Density at one end of the transect divided by density at the other (1 = no gradient). |
| Mean count per transect | Average transect total at the site. |
| CV of transect totals | SD / mean of transect totals. The most influential input. |
| Between-year correlation | How similar the same fixed transect is from one year to the next (log scale). Only used for fixed transects. |
| Decline to detect | Percentage drop in mean density between the two years. |
| Alpha, target power | Significance level and the power wanted (default 0.05 and 0.8). |

The mean and CV must come from the same sampling unit you plan to use. Values measured with
quadrats do not apply to a belt, or to a different number or size of quadrats.

### Why CV rather than SE or SD

- **SE** depends on the number of transects, which is what is being solved for.
- **SD** of counts rises with the mean, so it does not carry over between sites or years.
- **CV** has no units and is what sample size depends on. For counts,
  CV² = 1 / mean + 1 / k, where k is the negative binomial dispersion.

## Outputs

- **Sampling design:** a diagram of one transect (quadrats or belt) and the area searched.
- **Precision:** transects needed for a set precision of one year's mean,
  D = SE / mean = CV / √n. This is not used for detecting change.
- **Power:** power against the number of transects for each design, the smallest number that
  reaches the target power, and the false-positive rate as a check.

## How it works

1. Year 1 transect totals are simulated from a Poisson-lognormal model with the given mean and CV.
   Fixed transects keep a share of their transect effect (the between-year correlation) into
   year 2; random transects get a new effect each year.
2. Year 2 is simulated the same way, with the mean multiplied by (1 − decline).
3. Each simulated survey is tested with a linear model on log(count + 0.5): a paired comparison
   within transects for fixed transects, and an unpaired comparison for random transects.
4. Power is the share of simulated surveys with p < alpha. Repeating this with no decline gives
   the false-positive rate, which should sit near alpha.

To detect a 50% decline (log ratio −0.69) with 80% power at alpha = 0.05, the SE of the
difference in log means between years must be about 0.69 / 2.8 ≈ 0.25 or less. Fixed transects
reach this with fewer transects because only the part of the variation that changes between
years counts against them.

### Gradient along the transect

Density can change along the transect (for example across a platform). Its strength is given as
the density ratio between the two ends, and density changes log-linearly in between.

- **Evenly spaced quadrats or a full belt:** every transect samples the gradient the same way, so
  it averages out in the transect totals and does not change the sample size.
- **Quadrats at random positions:** where the quadrats fall along the gradient adds noise. The
  gradient is estimated by Poisson regression of quadrat counts on position (with a separate
  level for each transect in each year), and each transect total is rescaled to what an evenly
  covered transect would have counted before testing. This recovers most of the power lost to
  the gradient.

The gradient is assumed to have the same direction and strength on every transect and in both
years; only overall density changes.

## Key assumptions

- The transect is the replicate; quadrats or belt sections on one transect are not independent.
- Transects are independent of each other within a year and placed at random (or systematically
  with a random start) within the site.
- Fixed transects are relocated accurately and surveyed with the same effort, quadrat size or
  belt dimensions in both years.
- Random transects are re-positioned independently each year.
- Detectability is constant between years (observers, season, tide, visibility).
- Quadrats: every animal inside each quadrat is counted. Belts: the width is held constant,
  every animal inside the belt is found, edge animals are counted by a consistent rule, and none
  are counted twice.
- The result applies to one site; run it per site, or for the most variable site.
- The CV on the log scale stays the same when density falls.
- Analyse the real data the same way as the simulation (or with a mixed model that has a
  transect random effect); the sample sizes only hold for that analysis.

The full list is in the app's **Assumptions** tab.

## Files

| File | Purpose |
|---|---|
| `app.R` | The Shiny app. |
| `R/count_power_functions.R` | Simulation, test, power and diagram functions, shared by the app and the script. Loaded automatically by Shiny. |
| `count_transect_sample_size.R` | Stand-alone script version for running in RStudio line by line. |
