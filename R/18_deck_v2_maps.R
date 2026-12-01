#####  18 · Forecast maps for the second deck, with zero on every scale  #####

cli::cli_h1("18 Deck v2 maps")

source(here::here("R", "00_setup.R"))

source(here::here("R", "00_setup_v2.R"))

# inputs : adm2_enso_anom_vs_pfpr.csv (the mm/day and degree anomalies per
#          district), hazard_monthly_africa.csv (09, the calibrated
#          standardised anomaly per district per month),
#          hazard_v2_africa.csv (09, the largest month and the confidence
#          class), risk_bands_units.csv (17, the transmission band in both
#          years and the people in each district), the ADM2 layer
# outputs: hazard_median_v2.csv            per unit: the median of the
#                                          five forecast months beside the
#                                          largest one
#          map_rain_anom_zero.png          mm/day, six panels, zero on the
#                                          colour bar
#          map_temp_anom_zero.png          degrees C, six panels, zero on
#                                          the colour bar
#          map_rain_district_peak_median.png  largest month and median,
#                                          side by side, numeric legend
#          map_rain_bands_pop.png          median anomaly, both years of
#                                          the WHO transmission band, and
#                                          where the people are
#          map_rain_monthly_range.png      the five months as maps, and
#                                          the spread across districts in
#                                          each of them
#
# nothing is recomputed from the forecast files here. every field already
# exists; what changes is how it is cut and labelled. the first deck
# reported the largest of the five forecast months and named its classes
# "Much drier" to "Much wetter". the largest month is the loudest month,
# not the typical one, so the median of the window is carried alongside
# it, and the classes are now the numbers they always were

## ---------------------------------------------------------------------------##
# Inputs -----------------------------------------------------------------------
## ---------------------------------------------------------------------------##

cli::cli_h2("Reading")

units <- read_units(paths$units, "adm2_id")

map_base <- simplify_for_map(units)

lines <- country_lines(units)

adm2_tbl <- readr::read_csv(
  paths$adm2_csv,
  col_types = readr::cols(adm2_id = "c", adm0 = "c", .default = "?"),
  show_col_types = FALSE
) |>
  dplyr::rename(unit_id = adm2_id)

monthly <- read_table("hazard_monthly_africa.csv")

hazard2 <- read_table("hazard_v2_africa.csv") |>
  dplyr::select(unit_id, adm0, adm2, z_peak, peak_month, window_coverage,
    confidence)

risk <- read_table("risk_bands_units.csv") |>
  dplyr::select(unit_id, adm0, pfpr_now, pfpr_base, band_now, band_base,
    pop_sum)

month_labels <- format(target_dates, "%b %Y")

## ---------------------------------------------------------------------------##
# The median of the window -----------------------------------------------------
## ---------------------------------------------------------------------------##

cli::cli_h2("Median across the forecast window")

# the largest month answers "how bad does it get"; the median answers
# "what does the window mostly look like". a district wet in one month and
# near normal in four reads the same as a district wet in all five on the
# first measure and not on the second
window <- monthly |>
  dplyr::filter(date %in% target_dates, !is.na(z_cal))

z_med <- window |>
  dplyr::group_by(unit_id) |>
  dplyr::summarise(
    z_median = stats::median(z_cal),
    z_min = min(z_cal),
    z_max = max(z_cal),
    n_months = dplyr::n(),
    .groups = "drop"
  )

# 09 takes the largest month over every lead it holds, and that includes
# the initialisation month of October. October is outside the window
# every title in this deck names, so the largest month is recomputed here
# over Nov to Mar alone. without this the peak and the median summarise
# different sets of months and the comparison between them is not a
# comparison of summaries but of windows. 09's own column is kept beside
# it under its own name rather than overwritten
z_pk <- window |>
  dplyr::group_by(unit_id) |>
  dplyr::slice_max(abs(z_cal), n = 1, with_ties = FALSE) |>
  dplyr::ungroup() |>
  dplyr::select(unit_id, z_peak_win = z_cal, peak_month_win = date)

hazard2 <- hazard2 |>
  dplyr::rename(z_peak_any = z_peak, peak_month_any = peak_month) |>
  dplyr::left_join(z_pk, by = "unit_id") |>
  dplyr::left_join(z_med, by = "unit_id") |>
  dplyr::rename(z_peak = z_peak_win, peak_month = peak_month_win)

outside <- hazard2 |>
  dplyr::filter(!is.na(peak_month_any), !(peak_month_any %in% target_dates))

cli::cli_alert_info(
  "{nrow(outside)} districts had their largest month outside the window
  ({format(min(target_dates), '%b %Y')} to
  {format(max(target_dates), '%b %Y')}); their largest month is now taken
  inside it"
)

write_table(
  dplyr::select(hazard2, unit_id, adm0, adm2, z_peak, peak_month, z_median,
    z_min, z_max, n_months, z_peak_any, peak_month_any, window_coverage,
    confidence),
  "hazard_median_v2.csv"
)

both <- hazard2 |>
  dplyr::filter(!is.na(z_peak), !is.na(z_median))

cli::cli_alert_info(
  "Median vs largest month: mean |z| {round(mean(abs(both$z_median)), 3)}
  against {round(mean(abs(both$z_peak)), 3)}; the median is smaller in
  {round(100 * mean(abs(both$z_median) < abs(both$z_peak)))}% of districts"
)

cli::cli_alert_info(
  "Districts at or above 0.5 SD: {sum(both$z_peak >= 0.5)} on the largest
  month, {sum(both$z_median >= 0.5)} on the median; at or below -0.5 SD:
  {sum(both$z_peak <= -0.5)} and {sum(both$z_median <= -0.5)}"
)

## ---------------------------------------------------------------------------##
# mm/day and degrees, six panels each -------------------------------------------
## ---------------------------------------------------------------------------##

cli::cli_h2("Forecast anomaly maps")

month_cols <- tolower(format(target_dates, "%b_%Y"))

season_label <- paste(
  format(min(target_dates), "%b %Y"), "to",
  format(max(target_dates), "%b %Y"), "mean"
)

anomaly_panels <- function(prefix, fill_scale, title, subtitle, caption,
                           file) {
  long <- map_base |>
    dplyr::select(unit_id) |>
    dplyr::left_join(
      dplyr::select(
        adm2_tbl, unit_id, dplyr::starts_with(paste0(prefix, "_"))
      ),
      by = "unit_id"
    ) |>
    tidyr::pivot_longer(
      cols = dplyr::starts_with(paste0(prefix, "_")),
      names_to = "month",
      values_to = "anom"
    ) |>
    dplyr::mutate(
      month = factor(
        month,
        levels = paste0(prefix, "_", c(month_cols, "season")),
        labels = c(month_labels, season_label)
      )
    )

  p <- ggplot2::ggplot(long) +
    ggplot2::geom_sf(ggplot2::aes(fill = anom), colour = NA) +
    ggplot2::geom_sf(
      data = lines, fill = NA, colour = ahadi[["grey_text"]], linewidth = 0.12
    ) +
    ggplot2::facet_wrap(~month, ncol = 3) +
    fill_scale +
    ggplot2::guides(
      fill = ggplot2::guide_coloursteps(even.steps = TRUE, show.limits = FALSE)
    ) +
    ggplot2::labs(title = title, subtitle = subtitle, caption = caption) +
    map_theme +
    ggplot2::theme(
      strip.text = ggplot2::element_text(
        face = "bold", colour = ahadi[["navy"]]
      ),
      legend.key.width = ggplot2::unit(2.4, "cm"),
      legend.key.height = ggplot2::unit(0.45, "cm"),
      legend.title = ggplot2::element_text(colour = ahadi[["grey_text"]])
    )

  save_fig_v2(p, file, 12, 9.5)
}

n_centres_txt <- "C3S multi-system ensemble mean of 9 centres"

anomaly_panels(
  "rain_anom",
  scale_rain_mm_v2(),
  "Forecast rainfall anomaly during the 2026-27 El Niño",
  n_centres_txt,
  "Brown = drier than normal, teal = wetter. Zero is marked on the scale.",
  "map_rain_anom_zero.png"
)

anomaly_panels(
  "temp_anom",
  scale_temp_v2(),
  "Forecast near-surface temperature anomaly during the 2026-27 El Niño",
  n_centres_txt,
  paste(
    "Red = warmer than normal, blue = cooler. Zero is marked on the scale;",
    "no endemic district is forecast below it."
  ),
  "map_temp_anom_zero.png"
)

## ---------------------------------------------------------------------------##
# District anomaly: largest month and median ------------------------------------
## ---------------------------------------------------------------------------##

cli::cli_h2("District anomaly, largest month and median")

# a district whose centres disagree, or whose forecast carries too little
# measured skill, is drawn in flat grey over the colour scale rather than
# given a class it cannot support
low_conf <- function(d) dplyr::filter(d, confidence == "Low")

no_season <- function(d) {
  dplyr::filter(
    d, is.na(confidence) | confidence == "Outside the rainfall season"
  )
}

z_panel <- function(col, subtitle,
                    scale_name = "Rainfall anomaly (SD of the district's normal)") {
  d <- map_base |>
    dplyr::select(unit_id) |>
    dplyr::left_join(
      dplyr::select(hazard2, unit_id, confidence, z = dplyr::all_of(col)),
      by = "unit_id"
    )

  shown <- d |>
    dplyr::mutate(
      z = dplyr::if_else(
        is.na(confidence) |
          confidence %in% c("Low", "Outside the rainfall season"),
        NA_real_, z
      )
    )

  ggplot2::ggplot() +
    ggplot2::geom_sf(data = shown, ggplot2::aes(fill = z), colour = NA) +
    ggplot2::geom_sf(
      data = low_conf(d), fill = ahadi[["grey"]], colour = NA
    ) +
    ggplot2::geom_sf(
      data = no_season(d), fill = "#FFFFFF", colour = NA
    ) +
    ggplot2::geom_sf(
      data = lines, fill = NA, colour = ahadi[["grey_text"]], linewidth = 0.12
    ) +
    scale_z_v2(scale_name) +
    ggplot2::guides(
      fill = ggplot2::guide_coloursteps(even.steps = TRUE, show.limits = FALSE)
    ) +
    ggplot2::labs(subtitle = subtitle) +
    map_theme +
    ggplot2::theme(
      legend.key.width = ggplot2::unit(2.2, "cm"),
      legend.key.height = ggplot2::unit(0.45, "cm"),
      legend.title = ggplot2::element_text(colour = ahadi[["grey_text"]])
    )
}

p_peak <- z_panel("z_peak", "Peak of the five forecast months")

p_med <- z_panel("z_median", "Median of the five forecast months")

p_pm <- patchwork::wrap_plots(p_peak, p_med, nrow = 1, guides = "collect") +
  annot_v2(
    "Forecast rainfall anomaly by district",
    paste0(
      "C3S 9-centre mean for ", format(min(target_dates), "%b %Y"), " to ",
      format(max(target_dates), "%b %Y")
    )
  ) &
  ggplot2::theme(legend.position = "bottom")

save_fig_v2(p_pm, "map_rain_district_peak_median.png", 12, 7.6)

## ---------------------------------------------------------------------------##
# Median anomaly, both bands, and the people ------------------------------------
## ---------------------------------------------------------------------------##

cli::cli_h2("Median anomaly beside the bands and the population")

band_panel <- function(col, subtitle) {
  d <- map_base |>
    dplyr::select(unit_id) |>
    dplyr::left_join(
      dplyr::select(risk, unit_id, band = dplyr::all_of(col)), by = "unit_id"
    ) |>
    dplyr::mutate(
      band = factor(
        dplyr::coalesce(as.character(band), "Outside P. falciparum limits"),
        names(pal_bands_v2)
      )
    )

  ggplot2::ggplot(d) +
    ggplot2::geom_sf(ggplot2::aes(fill = band), colour = NA) +
    ggplot2::geom_sf(
      data = lines, fill = NA, colour = ahadi[["grey_text"]], linewidth = 0.12
    ) +
    ggplot2::scale_fill_manual(values = pal_bands_v2, drop = FALSE, name = NULL) +
    ggplot2::guides(fill = ggplot2::guide_legend(nrow = 5)) +
    ggplot2::labs(subtitle = subtitle) +
    map_theme +
    ggplot2::theme(legend.position = "bottom")
}

pop_breaks <- c(-Inf, 1e5, 2.5e5, 5e5, 1e6, Inf)

pop_labels <- c(
  "Under 100 000", "100 000 to 250 000", "250 000 to 500 000",
  "500 000 to 1 million", "Over 1 million"
)

pal_pop <- stats::setNames(
  c("#F2F2F3", "#AADEE9", "#5EAADD", "#628DA5", "#0F2333"), pop_labels
)

d_pop <- map_base |>
  dplyr::select(unit_id) |>
  dplyr::left_join(dplyr::select(risk, unit_id, pop_sum), by = "unit_id") |>
  dplyr::mutate(
    cls = factor(
      as.character(cut(pop_sum, pop_breaks, labels = pop_labels)), pop_labels
    )
  )

p_pop <- ggplot2::ggplot(d_pop) +
  ggplot2::geom_sf(ggplot2::aes(fill = cls), colour = NA) +
  ggplot2::geom_sf(
    data = lines, fill = NA, colour = ahadi[["grey_text"]], linewidth = 0.12
  ) +
  ggplot2::scale_fill_manual(
    values = pal_pop, na.value = "#FFFFFF", drop = FALSE, name = NULL
  ) +
  ggplot2::guides(fill = ggplot2::guide_legend(nrow = 5)) +
  ggplot2::labs(subtitle = "People per district, WorldPop 2025") +
  map_theme +
  ggplot2::theme(legend.position = "bottom")

p_z_med <- z_panel(
  "z_median", "Rainfall anomaly, median forecast month", "Rainfall anomaly (SD)"
) +
  ggplot2::theme(
    legend.key.width = ggplot2::unit(2, "cm"),
    legend.text = ggplot2::element_text(size = 7),
    legend.title.position = "top"
  )

p_four <- patchwork::wrap_plots(
  p_z_med,
  band_panel("band_now", sprintf("WHO transmission band, %d", pfpr_year)),
  band_panel("band_base", "WHO transmission band, 2015"),
  p_pop,
  nrow = 1
) +
  annot_v2(
    "Forecast rainfall, P. falciparum transmission band and population",
    paste0(
      "Population-weighted PfPR 2-10 by district, 2015 and ", pfpr_year,
      ", from the same MAP release"
    )
  )

# 15.5 inches rather than 18: the slide is 9.56 inches wide, so a wider
# figure only makes its own labels smaller once it is placed
save_fig_v2(p_four, "map_rain_bands_pop.png", 15.5, 7)

## ---------------------------------------------------------------------------##
# Month by month, and the spread across districts -------------------------------
## ---------------------------------------------------------------------------##

cli::cli_h2("Month by month")

monthly_map <- window |>
  dplyr::left_join(dplyr::select(hazard2, unit_id, confidence), by = "unit_id")

d_month <- map_base |>
  dplyr::select(unit_id) |>
  dplyr::left_join(
    dplyr::select(monthly_map, unit_id, date, z_cal, confidence),
    by = "unit_id",
    relationship = "many-to-many"
  ) |>
  dplyr::filter(!is.na(date)) |>
  dplyr::mutate(
    month = factor(format(date, "%b %Y"), levels = month_labels),
    z_shown = dplyr::if_else(
      is.na(confidence) |
        confidence %in% c("Low", "Outside the rainfall season"),
      NA_real_, z_cal
    )
  )

p_months <- ggplot2::ggplot(d_month) +
  ggplot2::geom_sf(ggplot2::aes(fill = z_shown), colour = NA) +
  ggplot2::geom_sf(
    data = lines, fill = NA, colour = ahadi[["grey_text"]], linewidth = 0.12
  ) +
  ggplot2::facet_wrap(~month, nrow = 1) +
  scale_z_v2() +
  ggplot2::guides(
    fill = ggplot2::guide_coloursteps(even.steps = TRUE, show.limits = FALSE)
  ) +
  map_theme +
  ggplot2::theme(
    strip.text = ggplot2::element_text(face = "bold", colour = ahadi[["navy"]]),
    legend.key.width = ggplot2::unit(2.6, "cm"),
    legend.key.height = ggplot2::unit(0.45, "cm"),
    legend.title = ggplot2::element_text(colour = ahadi[["grey_text"]])
  )

# the spread across districts in each month, weighted by nobody: this is
# about how far apart the districts are, not how many people are in them
spread <- window |>
  dplyr::left_join(dplyr::select(hazard2, unit_id, confidence), by = "unit_id") |>
  dplyr::filter(
    !is.na(confidence), confidence != "Outside the rainfall season"
  ) |>
  dplyr::mutate(month = factor(format(date, "%b %Y"), levels = month_labels)) |>
  dplyr::group_by(month) |>
  dplyr::summarise(
    p10 = stats::quantile(z_cal, 0.10),
    p25 = stats::quantile(z_cal, 0.25),
    p50 = stats::median(z_cal),
    p75 = stats::quantile(z_cal, 0.75),
    p90 = stats::quantile(z_cal, 0.90),
    units = dplyr::n(),
    .groups = "drop"
  )

write_table(spread, "rain_month_spread_v2.csv")

p_spread <- ggplot2::ggplot(spread, ggplot2::aes(month)) +
  ggplot2::geom_hline(
    yintercept = 0, colour = ahadi[["navy"]], linewidth = 0.5
  ) +
  ggplot2::geom_linerange(
    ggplot2::aes(ymin = p10, ymax = p90),
    colour = ahadi[["grey_blue"]], linewidth = 1
  ) +
  ggplot2::geom_crossbar(
    ggplot2::aes(y = p50, ymin = p25, ymax = p75),
    fill = ahadi[["light_blue"]], colour = ahadi[["navy"]],
    width = 0.3, linewidth = 0.4
  ) +
  ggplot2::geom_text(
    ggplot2::aes(y = p90, label = sprintf("%+.2f", p90)),
    vjust = -0.7, size = 3, colour = ahadi[["grey_text"]]
  ) +
  ggplot2::geom_text(
    ggplot2::aes(y = p10, label = sprintf("%+.2f", p10)),
    vjust = 1.6, size = 3, colour = ahadi[["grey_text"]]
  ) +
  ggplot2::scale_y_continuous(
    breaks = scales::breaks_width(0.25),
    labels = function(x) sprintf("%+.2g", x),
    expand = ggplot2::expansion(mult = 0.12)
  ) +
  ggplot2::labs(
    subtitle = paste(
      "Spread across districts in each month: bar is the middle half,",
      "line the 10th to 90th percentile, notch the median"
    ),
    x = NULL,
    y = "Rainfall anomaly (SD)"
  ) +
  plot_theme +
  ggplot2::theme(
    plot.subtitle = ggplot2::element_text(colour = ahadi[["grey_text"]]),
    panel.grid.major.x = ggplot2::element_blank()
  )

p_stack <- patchwork::wrap_plots(p_months, p_spread, ncol = 1,
  heights = c(1, 1)) +
  annot_v2(
    "The forecast month by month, and how far apart districts are",
    paste0(
      "C3S 9-centre mean, district rainfall anomaly in SD of the ",
      "district's 1993-2016 CHIRPS normal"
    ),
    paste(
      "Maps: grey where the centres disagree or skill is too low, white",
      "outside the rainfall season. The spread below counts districts,",
      "not people."
    )
  )

save_fig_v2(p_stack, "map_rain_monthly_range.png", 16, 7.6)

cli::cli_h1("18 complete")
