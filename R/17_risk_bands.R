#####  17 · Risk bands, people in them, and which way the forecast points  #####

cli::cli_h1("17 Transmission bands and population at risk")

source(here::here("R", "00_setup.R"))

# inputs : MAP PfPR for the current year and for the baseline El Nino year
#          (downloaded once), the WorldPop mosaic, hazard_v2_africa.csv
#          (09), the ADM2 table's temperature anomalies, the ADM2 layer
# outputs: risk_bands_units.csv    per unit: PfPR in both years, the band
#                                  each falls in, population, and which
#                                  way the forecast points
#          risk_bands_country.csv  population by country, band and signal
#          map_risk_bands.png      the forecast beside both years of PfPR
#          fig_pop_by_band.png     population by band across the anomaly
#                                  scale, for rainfall and for temperature
#          fig_top15_at_risk.png   the fifteen countries with the most
#                                  people at risk, wetter and hotter
#
# everything else in this pipeline reports anomalies and ratios. this
# script reports people. a district is placed in a transmission band, the
# population living in it is counted, and the count is read against how
# the forecast moves that district, so the answer to "how many and where"
# does not depend on the response function that 14 could not validate
#
# 2015 is the comparison because it is the last El Nino of this size with
# a settled PfPR surface. both years are weighted by the same population
# grid, so the difference between them is transmission changing, not
# people moving

## ---------------------------------------------------------------------------##
# Parameters -------------------------------------------------------------------
## ---------------------------------------------------------------------------##

baseline_year <- 2015

# the share of a district's people who must live inside MAP's transmission
# limits for it to get a PfPR value at all, as in
# africa_enso_vs_pfpr_adm2.R. below it a handful of border pixels would
# otherwise speak for a whole district
min_pfpr_coverage <- 0.25

# WHO's higher-transmission categories are moderate at 10-35% and high
# above 35% parasite prevalence. The split below 10% into very low and low
# at 1% is the common national adaptation rather than WHO's own, so the
# cut-points sit here where they can be changed
band_breaks <- c(-Inf, 1, 10, 35, Inf)

band_labels <- c(
  "Very low, under 1%", "Low, 1 to 10%", "Moderate, 10 to 35%",
  "High, over 35%"
)

pal_bands <- c(
  "Very low, under 1%" = "#F2F2F3",
  "Low, 1 to 10%" = "#AADEE9",
  "Moderate, 10 to 35%" = "#FFC225",
  "High, over 35%" = "#AA9B33",
  "Outside P. falciparum limits" = "#FFFFFF"
)

# a district counts as forecast wetter at this standardised anomaly in its
# largest forecast month, and as forecast hotter in the top quarter of the
# temperature anomaly. every district in the window is warmer than its
# normal, so "hotter" has to mean hotter than the rest, not hotter than
# nothing
wet_z <- 0.5

hot_quantile <- 0.75

# bins along the anomaly scale for the stacked figure
z_bins <- c(-Inf, -1, -0.5, -0.25, 0.25, 0.5, 1, Inf)

z_bin_labels <- c(
  "Under -1", "-1 to -0.5", "-0.5 to -0.25", "-0.25 to 0.25",
  "0.25 to 0.5", "0.5 to 1", "Over 1"
)

top_n <- 15

africa_extent <- matrix(c(-20, -36, 55, 38), nrow = 2)

## ---------------------------------------------------------------------------##
# PfPR for both years ----------------------------------------------------------
## ---------------------------------------------------------------------------##

cli::cli_h2("PfPR surfaces")

units <- read_units(paths$units, "adm2_id")

pfpr_path <- function(year) {
  file.path(dirname(paths$pfpr_raster), sprintf("pfpr_africa_%d.tif", year))
}

get_pfpr <- function(year) {
  dest <- pfpr_path(year)

  if (!file.exists(dest)) {
    cli::cli_alert_info("Downloading PfPR for {year}")

    res <- try(
      malariaAtlas::getRaster(
        dataset_id = pfpr_dataset_id, year = year, extent = africa_extent
      ),
      silent = TRUE
    )

    if (inherits(res, "try-error")) {
      cli::cli_abort("PfPR {year} not available: {conditionMessage(attr(res, 'condition'))}")
    }

    # getRaster already hands back a SpatRaster. wrapping it in rast()
    # again returns an object with no cell values, which writeRaster then
    # refuses. only the central estimate is kept
    r <- if (inherits(res, "SpatRaster")) res else terra::rast(res)

    terra::writeRaster(r[[1]], dest, overwrite = TRUE)
  }

  terra::rast(dest)[[1]]
}

pfpr_now <- get_pfpr(pfpr_year)

pfpr_base <- get_pfpr(baseline_year)

# the same population grid for both years, summed onto the PfPR grid as
# counts rather than resampled, so a 5 km cell keeps the people in it
pop <- terra::rast(paths$pop_raster)

pop_on_pfpr <- terra::resample(pop, pfpr_now, method = "sum")

pop_on_pfpr <- terra::ifel(is.na(pop_on_pfpr), 0, pop_on_pfpr)

# population-weighted median, as in africa_enso_vs_pfpr_adm2.R: each pixel
# weighted by the share of it inside the district times the people in it
weighted_median <- function(values, coverage_fraction, weights) {
  w <- coverage_fraction * dplyr::coalesce(weights, 0)

  ok <- !is.na(values) & w > 0

  if (!any(ok)) return(NA_real_)

  matrixStats::weightedMedian(values[ok], w[ok], interpolate = TRUE)
}

# share of a district's people living in pixels that carry a value at all.
# MAP leaves pixels outside the transmission limits empty, and without
# this a handful of border pixels would speak for a whole district
pop_coverage <- function(values, coverage_fraction, weights) {
  w <- coverage_fraction * dplyr::coalesce(weights, 0)

  if (sum(w) == 0) return(NA_real_)

  sum(w[!is.na(values)]) / sum(w)
}

summarise_year <- function(r, label) {
  med <- exactextractr::exact_extract(
    r, units, fun = weighted_median, weights = pop_on_pfpr, progress = FALSE
  )

  cov <- exactextractr::exact_extract(
    r, units, fun = pop_coverage, weights = pop_on_pfpr, progress = FALSE
  )

  out <- data.frame(
    unit_id = units$unit_id,
    pfpr = 100 * as.vector(med),
    coverage = as.vector(cov)
  )

  out$pfpr[is.na(out$coverage) | out$coverage < min_pfpr_coverage] <- NA_real_

  names(out) <- c("unit_id", paste0(c("pfpr_", "coverage_"), label))

  out
}

t0 <- Sys.time()

now <- summarise_year(pfpr_now, pfpr_year)

progress_line("PfPR years", 1, 2, t0)

base <- summarise_year(pfpr_base, baseline_year)

progress_line("PfPR years", 2, 2, t0)

pop_unit <- data.frame(
  unit_id = units$unit_id,
  pop_sum = exactextractr::exact_extract(pop, units, "sum", progress = FALSE)
)

## ---------------------------------------------------------------------------##
# Bands and which way the forecast points --------------------------------------
## ---------------------------------------------------------------------------##

cli::cli_h2("Bands")

hazard <- read_table("hazard_v2_africa.csv") |>
  dplyr::select(unit_id, adm0, adm2, z_peak, peak_month, window_coverage,
    confidence)

adm2_tbl <- readr::read_csv(
  paths$adm2_csv,
  col_types = readr::cols(adm2_id = "c", adm0 = "c", .default = "?"),
  show_col_types = FALSE
) |>
  dplyr::rename(unit_id = adm2_id) |>
  dplyr::select(unit_id, temp_anom_season)

# a district with no usable PfPR is named as such rather than left blank,
# so it is never mistaken for a very low one
band_of <- function(x) {
  out <- as.character(cut(x, band_breaks, labels = band_labels))

  factor(
    dplyr::coalesce(out, "Outside P. falciparum limits"),
    c(band_labels, "Outside P. falciparum limits")
  )
}

risk <- hazard |>
  dplyr::left_join(now, by = "unit_id") |>
  dplyr::left_join(base, by = "unit_id") |>
  dplyr::left_join(pop_unit, by = "unit_id") |>
  dplyr::left_join(adm2_tbl, by = "unit_id") |>
  dplyr::rename(
    pfpr_now = !!paste0("pfpr_", pfpr_year),
    pfpr_base = !!paste0("pfpr_", baseline_year)
  ) |>
  dplyr::mutate(
    band_now = band_of(pfpr_now),
    band_base = band_of(pfpr_base),
    pfpr_change = pfpr_now - pfpr_base
  )

hot_cut <- stats::quantile(
  risk$temp_anom_season, hot_quantile, na.rm = TRUE, names = FALSE
)

risk <- risk |>
  dplyr::mutate(
    forecast_wetter = !is.na(z_peak) & z_peak >= wet_z,
    forecast_hotter = !is.na(temp_anom_season) & temp_anom_season >= hot_cut,
    forecast_signal = dplyr::case_when(
      forecast_wetter & forecast_hotter ~ "Wetter and hotter",
      forecast_wetter ~ "Wetter",
      forecast_hotter ~ "Hotter",
      TRUE ~ "Neither"
    )
  )

write_table(risk, "risk_bands_units.csv")

cli::cli_alert_info(
  "Hotter is the top {round(100 * (1 - hot_quantile))}% of the temperature
  anomaly, which here is {round(hot_cut, 2)} C or more"
)

in_limits <- risk |>
  dplyr::filter(band_now != "Outside P. falciparum limits")

cli::cli_alert_info(
  "{nrow(in_limits)} districts inside the limits,
  {round(sum(in_limits$pop_sum, na.rm = TRUE) / 1e6)}M people"
)

band_totals <- risk |>
  dplyr::group_by(band_now) |>
  dplyr::summarise(
    units = dplyr::n(),
    people_m = round(sum(pop_sum, na.rm = TRUE) / 1e6, 1),
    .groups = "drop"
  )

print(as.data.frame(band_totals), row.names = FALSE)

# the district median counts every district alike, including the empty
# ones. the population-weighted mean counts people, which is what this
# script is for, and the two do not say the same thing here
shift <- risk |>
  dplyr::filter(!is.na(pfpr_now), !is.na(pfpr_base)) |>
  dplyr::summarise(
    units = dplyr::n(),
    median_base = round(stats::median(pfpr_base), 2),
    median_now = round(stats::median(pfpr_now), 2),
    weighted_base = round(stats::weighted.mean(pfpr_base, pop_sum, na.rm = TRUE), 2),
    weighted_now = round(stats::weighted.mean(pfpr_now, pop_sum, na.rm = TRUE), 2),
    moved_down = sum(as.integer(band_now) < as.integer(band_base)),
    moved_up = sum(as.integer(band_now) > as.integer(band_base))
  )

write_table(shift, "risk_bands_shift.csv")

cli::cli_alert_info(
  "Against {baseline_year}, population-weighted PfPR
  {shift$weighted_base}% to {shift$weighted_now}%; the unweighted district
  median moved {shift$median_base}% to {shift$median_now}%, so the rise
  sits in districts with few people in them"
)

cli::cli_alert_info(
  "{shift$moved_down} districts are in a lower band than in
  {baseline_year}, {shift$moved_up} in a higher one"
)

## ---------------------------------------------------------------------------##
# Country table ----------------------------------------------------------------
## ---------------------------------------------------------------------------##

cli::cli_h2("By country")

country <- risk |>
  dplyr::filter(band_now != "Outside P. falciparum limits") |>
  dplyr::group_by(adm0, band_now, forecast_signal) |>
  dplyr::summarise(
    units = dplyr::n(),
    people = sum(pop_sum, na.rm = TRUE),
    .groups = "drop"
  )

write_table(country, "risk_bands_country.csv")

# people at risk, counted as those living where transmission is moderate
# or high, split by which way the forecast points
at_risk <- risk |>
  dplyr::filter(band_now %in% band_labels[3:4]) |>
  dplyr::mutate(
    wetter = dplyr::if_else(forecast_wetter, pop_sum, 0),
    hotter = dplyr::if_else(forecast_hotter, pop_sum, 0)
  ) |>
  dplyr::group_by(adm0) |>
  dplyr::summarise(
    units = dplyr::n(),
    people_total = sum(pop_sum, na.rm = TRUE),
    people_wetter = sum(wetter, na.rm = TRUE),
    people_hotter = sum(hotter, na.rm = TRUE),
    .groups = "drop"
  )

write_table(at_risk, "at_risk_country.csv")

cli::cli_alert_info(
  "Moderate or high transmission and forecast wetter:
  {round(sum(at_risk$people_wetter) / 1e6)}M people; forecast hotter:
  {round(sum(at_risk$people_hotter) / 1e6)}M"
)

## ---------------------------------------------------------------------------##
# The forecast beside both years -----------------------------------------------
## ---------------------------------------------------------------------------##

cli::cli_h2("Map")

map_base <- simplify_for_map(units)

# z_breaks, z_labels, pal_z and hazard_class() come from 00_setup.R
lines <- country_lines(units)

# the same field, the same cut-points and the same confidence mask as
# map_hazard_peak.png in 09, so this panel and the standalone map of the
# forecast are one map shown at two sizes rather than two different ones
map_z <- map_base |>
  dplyr::left_join(
    dplyr::select(risk, unit_id, z_peak, confidence), by = "unit_id"
  ) |>
  dplyr::mutate(cls = hazard_class(z_peak, confidence))

p_z <- ggplot2::ggplot(map_z) +
  ggplot2::geom_sf(ggplot2::aes(fill = cls), colour = NA) +
  ggplot2::geom_sf(data = lines, fill = NA, colour = ahadi[["grey_text"]],
    linewidth = 0.12) +
  ggplot2::scale_fill_manual(values = pal_z, drop = TRUE, name = NULL) +
  ggplot2::guides(fill = ggplot2::guide_legend(nrow = 4)) +
  ggplot2::labs(subtitle = "Rainfall anomaly, largest forecast month") +
  map_theme +
  ggplot2::theme(legend.position = "bottom")

band_map <- function(col, subtitle) {
  d <- map_base |>
    dplyr::left_join(
      dplyr::select(risk, unit_id, band = dplyr::all_of(col)), by = "unit_id"
    ) |>
    dplyr::mutate(
      band = factor(
        dplyr::coalesce(as.character(band), "Outside P. falciparum limits"),
        names(pal_bands)
      )
    )

  ggplot2::ggplot(d) +
    ggplot2::geom_sf(ggplot2::aes(fill = band), colour = NA) +
    ggplot2::geom_sf(data = lines, fill = NA, colour = ahadi[["grey_text"]],
      linewidth = 0.12) +
    ggplot2::scale_fill_manual(values = pal_bands, drop = FALSE, name = NULL) +
    ggplot2::guides(fill = ggplot2::guide_legend(nrow = 4)) +
    ggplot2::labs(subtitle = subtitle) +
    map_theme +
    ggplot2::theme(legend.position = "bottom")
}

p_now <- band_map("band_now", sprintf("Transmission band, %d", pfpr_year))

p_base <- band_map("band_base", sprintf("Transmission band, %d", baseline_year))

p_map <- patchwork::wrap_plots(p_z, p_now, p_base, nrow = 1) +
  patchwork::plot_annotation(
    title = "Forecast rainfall anomaly and P. falciparum transmission band",
    subtitle = paste0(
      "Population-weighted PfPR 2-10 by district, ", baseline_year, " and ",
      pfpr_year, ", from the same MAP release"
    ),
    caption = paste(
      "Moderate and high follow WHO's transmission categories;",
      "the split below 10% is a national adaptation."
    ),
    theme = ggplot2::theme(
      plot.title = ggplot2::element_text(
        face = "bold", colour = ahadi[["navy"]], size = 13
      ),
      plot.subtitle = ggplot2::element_text(colour = ahadi[["grey_text"]]),
      plot.caption = ggplot2::element_text(colour = ahadi[["grey_text"]])
    )
  )

save_fig(p_map, "map_risk_bands.png", 15, 7)

## ---------------------------------------------------------------------------##
# People along the anomaly scale -----------------------------------------------
## ---------------------------------------------------------------------------##

cli::cli_h2("Population by band across the scale")

t_breaks <- stats::quantile(
  risk$temp_anom_season, seq(0, 1, length.out = 8), na.rm = TRUE, names = FALSE
)

t_breaks <- unique(round(t_breaks, 2))

scale_long <- dplyr::bind_rows(
  risk |>
    dplyr::filter(!is.na(z_peak)) |>
    dplyr::mutate(
      panel = "Rainfall anomaly (SD of the district's normal)",
      bin = factor(
        as.character(cut(z_peak, z_bins, labels = z_bin_labels)), z_bin_labels
      )
    ),
  risk |>
    dplyr::filter(!is.na(temp_anom_season)) |>
    dplyr::mutate(
      panel = "Temperature anomaly (degrees C)",
      bin = cut(temp_anom_season, t_breaks, include.lowest = TRUE, dig.lab = 2)
    )
) |>
  dplyr::filter(!is.na(bin), band_now != "Outside P. falciparum limits") |>
  dplyr::group_by(panel, bin, band_now) |>
  dplyr::summarise(people = sum(pop_sum, na.rm = TRUE), .groups = "drop")

# the bars count people. a second row of the same bars held each bin's
# split between bands as a share; it answers a different question from
# the one this figure is for, so the figure now reports people only and
# the shares are left to the text
scale_long <- scale_long |>
  dplyr::mutate(people_m = people / 1e6)

scale_long$band_now <- droplevels(scale_long$band_now)

p_scale <- ggplot2::ggplot(
  scale_long, ggplot2::aes(bin, people_m, fill = band_now)
) +
  ggplot2::geom_col(width = 0.75) +
  ggplot2::scale_fill_manual(values = pal_bands, drop = TRUE, name = NULL) +
  ggplot2::facet_wrap(~panel, nrow = 1, scales = "free_x") +
  ggplot2::guides(fill = ggplot2::guide_legend(nrow = 1)) +
  ggplot2::labs(
    title = "Population across malaria transmission bands",
    x = NULL,
    y = "People (millions)"
  ) +
  plot_theme +
  ggplot2::theme(
    strip.text = ggplot2::element_text(face = "bold", colour = ahadi[["navy"]]),
    axis.text.x = ggplot2::element_text(angle = 30, hjust = 1)
  )

save_fig(p_scale, "fig_pop_by_band.png", 12, 5.5)

## ---------------------------------------------------------------------------##
# Who carries the people -------------------------------------------------------
## ---------------------------------------------------------------------------##

cli::cli_h2("Top countries")

# country codes are no use to a reader; the printed name is
country_name <- function(iso) {
  nm <- suppressWarnings(
    countrycode::countrycode(iso, "iso3c", "country.name")
  )

  # the names this audience uses, where countrycode's differ
  overrides <- c(
    COD = "DR Congo", COG = "Republic of Congo",
    TZA = "Tanzania", SWZ = "Eswatini"
  )

  out <- dplyr::coalesce(nm, iso)

  dplyr::coalesce(overrides[iso], out)
}

# a country with almost nobody in these bands is a blank row, not a finding
min_people_ranked <- 1e5

rank_long <- dplyr::bind_rows(
  risk |>
    dplyr::filter(forecast_wetter, band_now %in% band_labels[3:4]) |>
    dplyr::mutate(panel = "Forecast wetter"),
  risk |>
    dplyr::filter(forecast_hotter, band_now %in% band_labels[3:4]) |>
    dplyr::mutate(panel = "Forecast hotter")
) |>
  dplyr::group_by(panel, adm0, band_now) |>
  dplyr::summarise(people = sum(pop_sum, na.rm = TRUE), .groups = "drop")

keep <- rank_long |>
  dplyr::group_by(panel, adm0) |>
  dplyr::summarise(total = sum(people), .groups = "drop") |>
  dplyr::filter(total >= min_people_ranked) |>
  dplyr::group_by(panel) |>
  dplyr::slice_max(total, n = top_n) |>
  dplyr::ungroup()

rank_plot <- rank_long |>
  dplyr::inner_join(
    dplyr::select(keep, panel, adm0, total), by = c("panel", "adm0")
  ) |>
  dplyr::mutate(
    panel = factor(panel, c("Forecast wetter", "Forecast hotter")),
    country = country_name(adm0)
  )

# a country is ordered within its own panel, so the two rankings are each
# read top down rather than sharing one order
rank_plot <- rank_plot |>
  dplyr::mutate(key = paste(country, as.integer(panel), sep = "___"))

key_levels <- rank_plot |>
  dplyr::distinct(panel, country, total, key) |>
  dplyr::arrange(dplyr::desc(panel), total) |>
  dplyr::pull(key)

rank_plot$key <- factor(rank_plot$key, levels = key_levels)

# only the two bands this figure counts are kept in the legend; the pale
# ones would otherwise sit on the white background as blank squares
rank_plot$band_now <- droplevels(rank_plot$band_now)

p_rank <- ggplot2::ggplot(
  rank_plot, ggplot2::aes(people / 1e6, key, fill = band_now)
) +
  ggplot2::geom_col(width = 0.72) +
  ggplot2::scale_y_discrete(labels = function(x) sub("___.*$", "", x)) +
  ggplot2::scale_fill_manual(values = pal_bands, drop = TRUE, name = NULL) +
  ggplot2::facet_wrap(~panel, scales = "free_y", nrow = 1) +
  ggplot2::guides(fill = ggplot2::guide_legend(nrow = 1)) +
  ggplot2::labs(
    title = "Countries carrying the most people at risk",
    subtitle = paste0(
      "People in moderate and high transmission districts. Wetter is ",
      wet_z, " SD or more in the largest forecast month; hotter is the top ",
      round(100 * (1 - hot_quantile)), "% of the temperature anomaly."
    ),
    x = "People (millions)",
    y = NULL,
    caption = paste0(
      "A country can appear in both panels, and a district in both. ",
      "Population from WorldPop ", pfpr_year, "."
    )
  ) +
  plot_theme +
  ggplot2::theme(
    strip.text = ggplot2::element_text(face = "bold", colour = ahadi[["navy"]])
  )

save_fig(p_rank, "fig_top15_at_risk.png", 12, 7)

cli::cli_h1("17 complete")
