#####  20 · What past El Ninos did to prevalence and to net use  #####

cli::cli_h1("20 El Nino history")

source(here::here("R", "00_setup.R"))

source(here::here("R", "00_setup_v2.R"))

# inputs : the CPC RONI series, MAP's modelled PfPR 2-10 surfaces for
#          every year of the release, MAP's modelled insecticide-treated
#          net use surfaces for the same years, MAP's parasite rate survey
#          points (map_pr_africa.csv, written by 03a), the ADM2 layer and
#          the WorldPop mosaic
# outputs: enso_seasons_v2.csv      one row per Nov-Mar season since 1993:
#                                   mean and peak RONI, strength class
#          pfpr_year_units.csv      per district per year, the modelled
#                                   population-weighted PfPR (cached: a
#                                   second run only fetches missing years)
#          itn_year_units.csv       the same for net use
#          pfpr_year_region.csv     the annual series, overall and by WHO
#                                   subregion, with the year-on-year change
#          itn_year_region.csv      the same for net use
#          enso_effect_v2.csv       the El Nino effect on each series, and
#                                   what it implies for 2026-27
#          fig_enso_pfpr_history.png
#          fig_enso_itn_use.png
#
# every year is summarised on the same district set and the same
# population grid, so what moves between years is transmission or net use
# and not where people live or which districts are counted. the modelled
# surfaces start in 2000, which is after the 1997-98 El Nino, so the
# survey points carry the 1990s on their own and are drawn as a separate
# series rather than joined to the modelled one

## ---------------------------------------------------------------------------##
# Parameters -------------------------------------------------------------------
## ---------------------------------------------------------------------------##

# the modelled surfaces available in this MAP release
model_years <- 2000:pfpr_year

# the survey arm. 1993 is the first year of the C3S hindcast climatology
# this pipeline uses everywhere else
survey_years <- 1993:2022

itn_dataset_id <- "Interventions__202608_Africa_Insecticide_Treated_Net_Use"

africa_extent <- matrix(c(-20, -36, 55, 38), nrow = 2)

min_pfpr_coverage <- 0.25

# a Nov-Mar season counts as an El Nino at this mean RONI, which is the
# CPC's own threshold
enso_threshold <- 0.5

# a country needs this many survey points in a year before its annual
# figure is allowed into the country-balanced survey index; a country
# surveyed once is a cluster, not a country
min_surveys_country_year <- 3

# survey points outside this age range are a different measure from PfPR
# 2-10 and are left out
survey_age_max <- 15

## ---------------------------------------------------------------------------##
# El Nino seasons from RONI ----------------------------------------------------
## ---------------------------------------------------------------------------##

cli::cli_h2("Seasons")

roni <- read_roni()

# a season is named by the year it starts in: the 2015-16 season is
# Nov 2015 to Mar 2016. the malaria year that follows it is the next one
season_of <- function(d) {
  y <- as.integer(format(d, "%Y"))

  m <- as.integer(format(d, "%m"))

  ifelse(m >= 11, y, ifelse(m <= 3, y - 1L, NA_integer_))
}

seasons <- roni |>
  dplyr::mutate(season = season_of(date)) |>
  dplyr::filter(!is.na(season), !is.na(roni), season >= 1993) |>
  dplyr::group_by(season) |>
  dplyr::summarise(
    months = dplyr::n(),
    roni_mean = mean(roni),
    roni_peak = roni[which.max(abs(roni))],
    .groups = "drop"
  ) |>
  dplyr::filter(months >= 4) |>
  dplyr::mutate(
    label = sprintf("%d-%02d", season, (season + 1) %% 100),
    # the CPC names an event by its peak three-month index and calls it an
    # event on the sustained value, so the two are read from different
    # statistics of the same season
    strength = roni_class(roni_peak),
    is_enso = roni_mean >= enso_threshold,
    # the transmission year a season acts on: rain falling Nov to Mar
    # produces cases from a month or two later, so the response is read
    # in the calendar year after the season starts
    outcome_year = season + 1L
  )

# the forecast season is not in the observed RONI series yet; it is added
# from the CPC outlook the rest of the pipeline already carries
forecast_season <- data.frame(
  season = init_year,
  months = length(roni_outlook),
  roni_mean = mean(roni_outlook),
  roni_peak = max(roni_outlook),
  label = sprintf("%d-%02d", init_year, (init_year + 1) %% 100),
  strength = roni_class(max(roni_outlook)),
  is_enso = TRUE,
  outcome_year = init_year + 1L,
  stringsAsFactors = FALSE
)

seasons <- seasons |>
  dplyr::filter(season < init_year) |>
  dplyr::bind_rows(forecast_season)

write_table(seasons, "enso_seasons_v2.csv")

events <- dplyr::filter(seasons, is_enso)

cli::cli_alert_info(
  "El Nino seasons since 1993: {paste(events$label, collapse = ', ')}"
)

## ---------------------------------------------------------------------------##
# Units and the population grid -------------------------------------------------
## ---------------------------------------------------------------------------##

cli::cli_h2("Units")

units <- read_units(paths$units, "adm2_id")

pop <- terra::rast(paths$pop_raster)

# the district set is fixed at the districts that carry transmission in
# the reference year, so a district entering or leaving MAP's limits does
# not move the series
ref <- read_table("risk_bands_units.csv") |>
  dplyr::select(unit_id, adm0, band_now, pop_sum)

endemic_ids <- ref |>
  dplyr::filter(band_now != "Outside P. falciparum limits") |>
  dplyr::pull(unit_id)

cli::cli_alert_info("{length(endemic_ids)} districts in the fixed set")

weighted_median <- function(values, coverage_fraction, weights) {
  w <- coverage_fraction * dplyr::coalesce(weights, 0)

  ok <- !is.na(values) & w > 0

  if (!any(ok)) return(NA_real_)

  matrixStats::weightedMedian(values[ok], w[ok], interpolate = TRUE)
}

pop_coverage <- function(values, coverage_fraction, weights) {
  w <- coverage_fraction * dplyr::coalesce(weights, 0)

  if (sum(w) == 0) return(NA_real_)

  sum(w[!is.na(values)]) / sum(w)
}

## ---------------------------------------------------------------------------##
# Annual surfaces, cached -------------------------------------------------------
## ---------------------------------------------------------------------------##

# one worker for both series. the raster is kept on disk under its own
# name so a second run of this script downloads nothing
annual_series <- function(dataset_id, dir_name, file_fmt, cache_name,
                          scale = 100, label = "series") {
  dest_dir <- file.path(pfpr_dir, dir_name)

  dir.create(dest_dir, recursive = TRUE, showWarnings = FALSE)

  cache_file <- file.path(paths$tables, cache_name)

  have <- if (file.exists(cache_file)) {
    readr::read_csv(
      cache_file,
      col_types = readr::cols(unit_id = "c", .default = "?"),
      show_col_types = FALSE
    )
  } else {
    NULL
  }

  done <- if (is.null(have)) integer(0) else sort(unique(have$year))

  todo <- setdiff(model_years, done)

  if (length(todo) == 0) {
    cli::cli_alert_success("{label}: all {length(model_years)} years cached")

    return(have)
  }

  cli::cli_alert_info(
    "{label}: {length(todo)} year{?s} to fetch ({length(done)} cached)"
  )

  pop_on <- NULL

  t0 <- Sys.time()

  out <- vector("list", length(todo))

  for (i in seq_along(todo)) {
    yr <- todo[i]

    dest <- file.path(dest_dir, sprintf(file_fmt, yr))

    if (!file.exists(dest)) {
      res <- try(
        malariaAtlas::getRaster(
          dataset_id = dataset_id, year = yr, extent = africa_extent
        ),
        silent = TRUE
      )

      if (inherits(res, "try-error")) {
        cli::cli_alert_warning(
          "{label} {yr} unavailable: {conditionMessage(attr(res, 'condition'))}"
        )

        next
      }

      r <- if (inherits(res, "SpatRaster")) res else terra::rast(res)

      # a year published as a projection can come back with no values
      if (all(is.na(terra::minmax(r[[1]])))) {
        cli::cli_alert_warning("{label} {yr} came back empty")

        next
      }

      terra::writeRaster(r[[1]], dest, overwrite = TRUE)
    }

    r <- terra::rast(dest)[[1]]

    if (is.null(pop_on)) {
      pop_on <- terra::resample(pop, r, method = "sum")

      pop_on <- terra::ifel(is.na(pop_on), 0, pop_on)
    }

    med <- exactextractr::exact_extract(
      r, units, fun = weighted_median, weights = pop_on, progress = FALSE
    )

    cov <- exactextractr::exact_extract(
      r, units, fun = pop_coverage, weights = pop_on, progress = FALSE
    )

    v <- scale * as.vector(med)

    v[is.na(cov) | cov < min_pfpr_coverage] <- NA_real_

    out[[i]] <- data.frame(
      unit_id = units$unit_id, year = yr, value = v, coverage = as.vector(cov)
    )

    progress_line(label, i, length(todo), t0)
  }

  res <- dplyr::bind_rows(have, dplyr::bind_rows(out))

  readr::write_csv(res, cache_file, na = "")

  cli::cli_alert_success("Saved {.file {cache_name}}")

  res
}

cli::cli_h2("Modelled PfPR by year")

pfpr_units <- annual_series(
  pfpr_dataset_id, "pfpr", "pfpr_africa_%d.tif", "pfpr_year_units.csv",
  scale = 100, label = "PfPR"
)

cli::cli_h2("Modelled net use by year")

itn_units <- annual_series(
  itn_dataset_id, "itn_use", "itn_use_africa_%d.tif", "itn_year_units.csv",
  scale = 100, label = "Net use"
)

## ---------------------------------------------------------------------------##
# Roll up to Africa and to the WHO subregions ----------------------------------
## ---------------------------------------------------------------------------##

cli::cli_h2("Annual series")

roll_up <- function(units_tbl, value_name) {
  d <- units_tbl |>
    dplyr::filter(unit_id %in% endemic_ids, !is.na(value)) |>
    dplyr::left_join(dplyr::select(ref, unit_id, adm0, pop_sum), by = "unit_id") |>
    dplyr::mutate(subregion = subregion_of(adm0))

  africa <- d |>
    dplyr::group_by(year) |>
    dplyr::summarise(
      value = stats::weighted.mean(value, pop_sum, na.rm = TRUE),
      units = dplyr::n(),
      .groups = "drop"
    ) |>
    dplyr::mutate(subregion = "All endemic districts")

  region <- d |>
    dplyr::group_by(year, subregion) |>
    dplyr::summarise(
      value = stats::weighted.mean(value, pop_sum, na.rm = TRUE),
      units = dplyr::n(),
      .groups = "drop"
    ) |>
    dplyr::mutate(subregion = as.character(subregion))

  dplyr::bind_rows(africa, region) |>
    dplyr::filter(subregion != "Not in a WHO malaria subregion") |>
    dplyr::arrange(subregion, year) |>
    dplyr::group_by(subregion) |>
    dplyr::mutate(change = value - dplyr::lag(value)) |>
    dplyr::ungroup() |>
    dplyr::rename(!!value_name := value)
}

pfpr_region <- roll_up(pfpr_units, "pfpr_pct")

itn_region <- roll_up(itn_units, "itn_use_pct")

write_table(pfpr_region, "pfpr_year_region.csv")

write_table(itn_region, "itn_year_region.csv")

## ---------------------------------------------------------------------------##
# The survey arm, 1993 onwards --------------------------------------------------
## ---------------------------------------------------------------------------##

cli::cli_h2("Survey points")

pr <- readr::read_csv(
  paths$pr_surveys,
  col_types = readr::cols(country_id = "c", .default = "?"),
  show_col_types = FALSE
) |>
  dplyr::filter(
    !is.na(year_start), !is.na(examined), !is.na(positive), examined > 0,
    year_start %in% survey_years,
    is.na(upper_age) | upper_age <= survey_age_max
  ) |>
  dplyr::mutate(subregion = as.character(subregion_of(country_id)))

cli::cli_alert_info(
  "{nrow(pr)} survey points in {min(pr$year_start)}-{max(pr$year_start)},
  {dplyr::n_distinct(pr$country_id)} countries"
)

# the pooled annual rate is whatever was surveyed that year, so a year in
# which one high-burden country ran a large survey reads high for that
# reason alone. the balanced index averages country annual rates instead,
# over the countries that contributed enough points that year
survey_country <- pr |>
  dplyr::group_by(year = year_start, country_id, subregion) |>
  dplyr::summarise(
    surveys = dplyr::n(),
    examined = sum(examined),
    positive = sum(positive),
    .groups = "drop"
  ) |>
  dplyr::mutate(pfpr_pct = 100 * positive / examined)

survey_year <- survey_country |>
  dplyr::group_by(year) |>
  dplyr::summarise(
    surveys = sum(surveys),
    countries = dplyr::n(),
    pooled_pct = 100 * sum(positive) / sum(examined),
    .groups = "drop"
  ) |>
  dplyr::left_join(
    survey_country |>
      dplyr::filter(surveys >= min_surveys_country_year) |>
      dplyr::group_by(year) |>
      dplyr::summarise(
        balanced_pct = mean(pfpr_pct),
        balanced_countries = dplyr::n(),
        .groups = "drop"
      ),
    by = "year"
  )

write_table(survey_year, "survey_pfpr_year_v2.csv")

write_table(survey_country, "survey_pfpr_country_year_v2.csv")

## ---------------------------------------------------------------------------##
# What an El Nino does to each series -------------------------------------------
## ---------------------------------------------------------------------------##

cli::cli_h2("El Nino effect")

# PfPR in Africa fell steeply from about 2005 and has been flat since, so
# the level of a series in an El Nino year says almost nothing. the
# year-on-year change does: an El Nino year is scored against what the
# other years of the same series did
enso_outcome_years <- events$outcome_year

effect_of <- function(d, value_col, label) {
  x <- d |>
    dplyr::filter(subregion == "All endemic districts", !is.na(change)) |>
    dplyr::mutate(enso = year %in% enso_outcome_years)

  if (sum(x$enso) < 2 || sum(!x$enso) < 2) {
    cli::cli_alert_warning("{label}: not enough years to compare")

    return(NULL)
  }

  fit <- stats::t.test(change ~ enso, data = x)

  # t.test orders groups FALSE then TRUE, so the El Nino effect is the
  # second mean less the first
  diff <- unname(fit$estimate[2] - fit$estimate[1])

  ci <- -rev(fit$conf.int)

  data.frame(
    series = label,
    value = value_col,
    n_enso = sum(x$enso),
    n_other = sum(!x$enso),
    mean_enso = unname(fit$estimate[2]),
    mean_other = unname(fit$estimate[1]),
    effect = diff,
    lower = ci[1],
    upper = ci[2],
    p_value = unname(fit$p.value),
    stringsAsFactors = FALSE
  )
}

eff_pfpr <- effect_of(pfpr_region, "pfpr_pct", "Modelled PfPR 2-10 (pp/yr)")

eff_itn <- effect_of(itn_region, "itn_use_pct", "Modelled net use (pp/yr)")

# the same comparison per subregion, which is what the response plan needs
effect_by_region <- function(d, label) {
  d |>
    dplyr::filter(subregion != "All endemic districts", !is.na(change)) |>
    dplyr::mutate(enso = year %in% enso_outcome_years) |>
    dplyr::group_by(subregion) |>
    dplyr::summarise(
      n_enso = sum(enso),
      mean_enso = mean(change[enso]),
      mean_other = mean(change[!enso]),
      effect = mean(change[enso]) - mean(change[!enso]),
      se = sqrt(
        stats::var(change[enso]) / sum(enso) +
          stats::var(change[!enso]) / sum(!enso)
      ),
      .groups = "drop"
    ) |>
    dplyr::mutate(
      series = label,
      lower = effect - 1.96 * se,
      upper = effect + 1.96 * se
    )
}

eff_region <- dplyr::bind_rows(
  effect_by_region(pfpr_region, "Modelled PfPR 2-10 (pp/yr)"),
  effect_by_region(itn_region, "Modelled net use (pp/yr)")
)

enso_effect <- dplyr::bind_rows(eff_pfpr, eff_itn)

write_table(enso_effect, "enso_effect_v2.csv")

write_table(eff_region, "enso_effect_region_v2.csv")

print(as.data.frame(enso_effect), row.names = FALSE)

## ---------------------------------------------------------------------------##
# What that implies for 2026-27 -------------------------------------------------
## ---------------------------------------------------------------------------##

cli::cli_h2("Prediction for the coming season")

# the question is not what the average El Nino year did but what the next
# one will do, so the interval has to be a prediction interval for a
# single year and not a confidence interval for a mean. it is wider, and
# it is the honest one to quote
#
# the last year of data is 2025 and the El Nino outcome year is 2027, so
# getting from one to the other takes two steps and not one: 2026 as an
# ordinary year, then 2027 as an El Nino year. the two steps are drawn
# together from the fitted model, so the interval on the 2027 level
# carries the uncertainty in both of them rather than only the second
n_sim <- 20000

predict_next <- function(d, value_col, label) {
  x <- d |>
    dplyr::filter(subregion == "All endemic districts", !is.na(change)) |>
    dplyr::mutate(enso = year %in% enso_outcome_years)

  if (sum(x$enso) < 2) return(NULL)

  fit <- stats::lm(change ~ enso, data = x)

  pred <- stats::predict(
    fit, data.frame(enso = TRUE), interval = "prediction", level = 0.80
  )

  last <- d |>
    dplyr::filter(
      subregion == "All endemic districts", !is.na(.data[[value_col]])
    ) |>
    dplyr::slice_max(year, n = 1)

  base <- last[[value_col]][1]

  base_year <- last$year[1]

  target_year <- init_year + 1L

  # the years between the last observation and the El Nino outcome year,
  # each scored for whether its own season was an El Nino
  path <- seq(base_year + 1L, target_year)

  set.seed(20261130)

  beta <- stats::coef(fit)

  root <- chol(stats::vcov(fit))

  draws <- matrix(stats::rnorm(n_sim * length(beta)), n_sim) %*% root

  draws <- sweep(draws, 2, beta, "+")

  sigma <- summary(fit)$sigma

  total <- rep(0, n_sim)

  for (yr in path) {
    is_e <- yr %in% enso_outcome_years

    mu <- draws[, 1] + if (is_e) draws[, 2] else 0

    total <- total + mu + stats::rnorm(n_sim, 0, sigma)
  }

  q <- stats::quantile(total, c(0.10, 0.50, 0.90), names = FALSE)

  data.frame(
    series = label,
    base_year = base_year,
    base_value = base,
    target_year = target_year,
    # the El Nino year's own change, which is the effect being quoted
    change = unname(pred[1, "fit"]),
    change_lower = unname(pred[1, "lwr"]),
    change_upper = unname(pred[1, "upr"]),
    # the whole path from the last observation to the outcome year
    path_years = paste(path, collapse = ", "),
    path_change = mean(total),
    path_lower = q[1],
    path_upper = q[3],
    value = base + mean(total),
    value_lower = base + q[1],
    value_upper = base + q[3],
    stringsAsFactors = FALSE
  )
}

prediction <- dplyr::bind_rows(
  predict_next(pfpr_region, "pfpr_pct", "Modelled PfPR 2-10 (pp/yr)"),
  predict_next(itn_region, "itn_use_pct", "Modelled net use (pp/yr)")
)

write_table(prediction, "enso_prediction_v2.csv")

print(as.data.frame(prediction), row.names = FALSE)

pred_of <- function(label) {
  out <- dplyr::filter(prediction, series == label)

  if (nrow(out) == 0) NULL else out
}

pred_pfpr <- pred_of("Modelled PfPR 2-10 (pp/yr)")

pred_itn <- pred_of("Modelled net use (pp/yr)")

# the predicted point, drawn at the outcome year of the forecast season
pred_layer <- function(p) {
  if (is.null(p)) return(NULL)

  list(
    ggplot2::geom_linerange(
      data = p,
      ggplot2::aes(x = target_year, ymin = value_lower, ymax = value_upper),
      inherit.aes = FALSE, colour = ahadi[["dark_yellow"]], linewidth = 0.9
    ),
    ggplot2::geom_point(
      data = p,
      ggplot2::aes(x = target_year, y = value),
      inherit.aes = FALSE, colour = ahadi[["dark_yellow"]],
      fill = "#FFFFFF", shape = 23, size = 2.6, stroke = 1
    )
  )
}

## ---------------------------------------------------------------------------##
# Figure: prevalence through the El Ninos ---------------------------------------
## ---------------------------------------------------------------------------##

cli::cli_h2("Figures")

# the El Nino seasons as shaded bands behind every panel, coloured by how
# strong the season was
bands <- events |>
  dplyr::mutate(xmin = season + 10 / 12, xmax = season + 1 + 3 / 12)

band_layer <- function(ymin = -Inf, ymax = Inf) {
  list(
    ggplot2::geom_rect(
      data = bands,
      ggplot2::aes(xmin = xmin, xmax = xmax, fill = strength),
      ymin = ymin, ymax = ymax, inherit.aes = FALSE, alpha = 0.55
    ),
    ggplot2::scale_fill_manual(
      values = pal_strength, name = "El Niño season (mean RONI)",
      breaks = c("Very strong", "Strong", "Moderate", "Weak"),
      drop = FALSE
    )
  )
}

model_africa <- pfpr_region |>
  dplyr::filter(subregion == "All endemic districts")

p_series <- ggplot2::ggplot() +
  band_layer() +
  ggplot2::geom_line(
    data = survey_year,
    ggplot2::aes(year, balanced_pct, colour = "Survey points (balanced)"),
    linewidth = 0.5, linetype = "22"
  ) +
  # the points were sized by how many surveys stood behind each year.
  # at this scale the sizes are almost indistinguishable, so the legend
  # cost a row and explained a difference nobody could see; the sampling
  # effort is in survey_pfpr_year_v2.csv and in the speaker notes instead
  ggplot2::geom_point(
    data = survey_year,
    ggplot2::aes(year, balanced_pct, colour = "Survey points (balanced)"),
    size = 1.6
  ) +
  ggplot2::geom_line(
    data = model_africa,
    ggplot2::aes(year, pfpr_pct, colour = "Modelled surface (MAP)"),
    linewidth = 1.1
  ) +
  pred_layer(pred_pfpr) +
  ggplot2::scale_colour_manual(
    values = c(
      "Modelled surface (MAP)" = ahadi[["navy"]],
      "Survey points (balanced)" = ahadi[["golden"]]
    ),
    name = NULL
  ) +
  ggplot2::scale_x_continuous(
    breaks = seq(1993, init_year + 1, 3),
    limits = c(1992.5, init_year + 1.6)
  ) +
  ggplot2::labs(
    subtitle = paste0(
      "Population-weighted P. falciparum prevalence in children 2 to 10, ",
      "across the districts that carry transmission today",
      if (!is.null(pred_pfpr)) {
        sprintf(
          ".\nThe diamond is the predicted %d value, %.1f%% (80%% prediction interval %.1f to %.1f), from what El Niño years have done since 2000",
          pred_pfpr$target_year, pred_pfpr$value, pred_pfpr$value_lower,
          pred_pfpr$value_upper
        )
      } else {
        ""
      }
    ),
    x = NULL,
    y = "PfPR 2-10 (%)"
  ) +
  plot_theme +
  ggplot2::theme(
    legend.position = "bottom",
    legend.box = "vertical",
    legend.box.just = "left",
    legend.margin = ggplot2::margin(0, 0, 0, 0)
  )

# the second panel is the one that carries the claim: how much the change
# in an El Nino year differs from the change in every other year
change_dat <- model_africa |>
  dplyr::filter(!is.na(change)) |>
  dplyr::mutate(
    enso = year %in% enso_outcome_years,
    group = ifelse(enso, "Year after an El Niño season", "Every other year")
  )

eff_txt <- if (is.null(eff_pfpr)) {
  "not enough years to compare"
} else {
  sprintf(
    "El Niño years change by %+.2f pp a year against %+.2f pp in other years: a difference of %+.2f pp (95%% CI %+.2f to %+.2f)",
    eff_pfpr$mean_enso, eff_pfpr$mean_other, eff_pfpr$effect,
    eff_pfpr$lower, eff_pfpr$upper
  )
}

p_change <- ggplot2::ggplot(change_dat, ggplot2::aes(year, change)) +
  ggplot2::geom_hline(yintercept = 0, colour = ahadi[["grey_text"]],
    linewidth = 0.4) +
  ggplot2::geom_col(
    ggplot2::aes(fill = group), width = 0.72
  ) +
  ggplot2::scale_fill_manual(
    values = c(
      "Year after an El Niño season" = ahadi[["golden"]],
      "Every other year" = ahadi[["light_blue"]]
    ),
    name = NULL
  ) +
  ggplot2::scale_x_continuous(
    breaks = seq(1993, init_year + 1, 3),
    limits = c(1992.5, init_year + 1.6)
  ) +
  ggplot2::labs(
    subtitle = eff_txt,
    x = NULL,
    y = "Change in PfPR 2-10\n(percentage points)"
  ) +
  plot_theme +
  ggplot2::theme(legend.position = "bottom")

p_hist <- patchwork::wrap_plots(p_series, p_change, ncol = 1,
  heights = c(1.5, 1)) +
  annot_v2(
    "Prevalence through every El Niño since 1993",
    paste0(
      "Shaded bands are the Nov to Mar El Niño seasons, from the CPC ",
      "Relative Oceanic Niño Index; the band at the right is the ",
      "forecast 2026-27 season"
    )
  )

save_fig_v2(p_hist, "fig_enso_pfpr_history.png", 13, 8)

## ---------------------------------------------------------------------------##
# Figure: net use through the El Ninos ------------------------------------------
## ---------------------------------------------------------------------------##

itn_africa <- itn_region |>
  dplyr::filter(subregion == "All endemic districts")

p_itn <- ggplot2::ggplot() +
  band_layer() +
  ggplot2::geom_line(
    data = itn_africa, ggplot2::aes(year, itn_use_pct),
    colour = ahadi[["navy"]], linewidth = 1.1
  ) +
  ggplot2::geom_point(
    data = dplyr::filter(itn_africa, year %in% enso_outcome_years),
    ggplot2::aes(year, itn_use_pct), colour = ahadi[["navy"]],
    fill = ahadi[["golden"]], shape = 21, size = 2.6, stroke = 0.8
  ) +
  pred_layer(pred_itn) +
  ggplot2::scale_x_continuous(
    breaks = seq(2000, init_year + 1, 3),
    limits = c(1999.5, init_year + 1.6)
  ) +
  ggplot2::labs(
    subtitle = paste0(
      "Population-weighted share of people sleeping under an ",
      "insecticide-treated net, same districts",
      if (!is.null(pred_itn)) {
        sprintf(
          ".\nPredicted %d value %.1f%% (80%% prediction interval %.1f to %.1f).",
          pred_itn$target_year, pred_itn$value, pred_itn$value_lower,
          pred_itn$value_upper
        )
      } else {
        ""
      }
    ),
    x = NULL,
    y = "Net use (%)"
  ) +
  plot_theme +
  ggplot2::theme(legend.position = "bottom")

itn_change <- itn_africa |>
  dplyr::filter(!is.na(change)) |>
  dplyr::mutate(
    enso = year %in% enso_outcome_years,
    group = ifelse(enso, "Year after an El Niño season", "Every other year")
  )

itn_txt <- if (is.null(eff_itn)) {
  "not enough years to compare"
} else {
  sprintf(
    "Net use rises %+.2f pp in an El Niño year against %+.2f pp in other years: a difference of %+.2f pp (95%% CI %+.2f to %+.2f, p = %.2f)",
    eff_itn$mean_enso, eff_itn$mean_other, eff_itn$effect,
    eff_itn$lower, eff_itn$upper, eff_itn$p_value
  )
}

p_itn_change <- ggplot2::ggplot(itn_change, ggplot2::aes(year, change)) +
  ggplot2::geom_hline(yintercept = 0, colour = ahadi[["grey_text"]],
    linewidth = 0.4) +
  ggplot2::geom_col(ggplot2::aes(fill = group), width = 0.72) +
  ggplot2::scale_fill_manual(
    values = c(
      "Year after an El Niño season" = ahadi[["golden"]],
      "Every other year" = ahadi[["light_blue"]]
    ),
    name = NULL
  ) +
  ggplot2::scale_x_continuous(
    breaks = seq(2000, init_year + 1, 3),
    limits = c(1999.5, init_year + 1.6)
  ) +
  ggplot2::labs(
    subtitle = itn_txt,
    x = NULL,
    y = "Change in net use\n(percentage points)"
  ) +
  plot_theme +
  ggplot2::theme(legend.position = "bottom")

p_itn_all <- patchwork::wrap_plots(p_itn, p_itn_change, ncol = 1,
  heights = c(1.4, 1)) +
  annot_v2(
    "Net use through every El Niño since the modelled series begins",
    paste0(
      "MAP's modelled insecticide-treated net use, 2000 to ", pfpr_year
    )
  )

save_fig_v2(p_itn_all, "fig_enso_itn_use.png", 13, 7.6)

cli::cli_h1("20 complete")
