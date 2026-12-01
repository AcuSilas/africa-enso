#####  19 · People across the anomaly scale, and who carries them  #####

cli::cli_h1("19 Deck v2 population figures")

source(here::here("R", "00_setup.R"))

source(here::here("R", "00_setup_v2.R"))

# inputs : risk_bands_units.csv (17, the transmission band in 2015 and in
#          the current year and the people in each district),
#          hazard_median_v2.csv (18, the largest month and the median),
#          adm2_enso_anom_vs_pfpr.csv (the anomalies in mm/day and degrees)
# outputs: anomaly_mm_units_v2.csv       per unit: the mm/day anomaly in
#                                        the largest month and the median
#                                        of the window, with both bands
#          pop_by_anomaly_v2.csv         people by anomaly class and band
#          at_risk_subregion_v2.csv      people at risk by WHO subregion
#          fig_pop_by_band_mm.png        slide: people across the rainfall
#                                        and temperature anomaly, zero on
#                                        both scales, no standard
#                                        deviations
#          fig_pop_peak_median.png       the same count under the largest
#                                        month and under the median, for
#                                        both years of the band
#          fig_at_risk_subregion.png     people at risk by WHO subregion,
#                                        forecast wetter and forecast drier
#
# the first deck reported the rainfall anomaly here in standard deviations
# of each district's own normal. that is the right unit for deciding
# whether a district is unusually wet, and the wrong unit for a bar chart
# of people, because the reader cannot tell what a bar means without
# knowing the district. these panels report millimetres a day

## ---------------------------------------------------------------------------##
# Parameters -------------------------------------------------------------------
## ---------------------------------------------------------------------------##

# rainfall classes in mm/day, cut at zero
mm_bins <- c(-Inf, -2, -1, -0.5, 0, 0.5, 1, 2, Inf)

mm_labels <- c(
  "Under -2", "-2 to -1", "-1 to -0.5", "-0.5 to 0",
  "0 to 0.5", "0.5 to 1", "1 to 2", "Over 2"
)

# temperature classes in degrees C, also cut at zero. the class below zero
# is kept even though it is empty: that it is empty is the finding. the
# classes are a quarter of a degree above 0.5 because the whole endemic
# range sits between 0.4 and 2.4, and half-degree classes would put two
# thirds of Africa in two bars
temp_bins <- c(-Inf, 0, 0.5, 0.75, 1, 1.25, 1.5, 1.75, 2, 2.25, Inf)

# written to two decimals so no temperature class shares a label with a
# rainfall one; the two panels share a column, and a shared label would
# share an axis position
temp_bin_labels <- c(
  "Under 0", "0.00 to 0.50", "0.50 to 0.75", "0.75 to 1.00",
  "1.00 to 1.25", "1.25 to 1.50", "1.50 to 1.75", "1.75 to 2.00",
  "2.00 to 2.25", "Over 2.25"
)

# a district counts as forecast wetter or drier at this standardised
# anomaly in the median of its five forecast months. the classification
# stays in SD because "unusually wet for this district" is what it has to
# mean; the bar charts report millimetres because those have to be read
# without knowing the district
#
# on the median this is a much smaller group than on the largest month:
# the median is the typical month of the window rather than its loudest,
# so a district carried by one wet month no longer counts as wetter
#
# 0.5 is deliberate and not inherited. the median of five months is
# smaller than the largest of them by construction, so the same number is
# a stronger test than it was, and most of the fall from 102 million
# people to 19 million is that rather than a change in the forecast.
# loosening it to 0.25 would put the counts back up, and "unusually wet"
# would mean less; the figure draws the largest-month count behind the
# median instead, so the looser reading is on the slide without the
# threshold having to carry it
wet_z <- 0.5

dry_z <- -0.5

## ---------------------------------------------------------------------------##
# Inputs -----------------------------------------------------------------------
## ---------------------------------------------------------------------------##

cli::cli_h2("Reading")

risk <- read_table("risk_bands_units.csv") |>
  dplyr::select(unit_id, adm0, adm2, pfpr_now, pfpr_base, band_now, band_base,
    pop_sum)

haz <- read_table("hazard_median_v2.csv") |>
  dplyr::select(unit_id, z_peak, peak_month, z_median, confidence)

adm2_tbl <- readr::read_csv(
  paths$adm2_csv,
  col_types = readr::cols(adm2_id = "c", adm0 = "c", .default = "?"),
  show_col_types = FALSE
) |>
  dplyr::rename(unit_id = adm2_id)

month_cols <- paste0("rain_anom_", tolower(format(target_dates, "%b_%Y")))

# the mm/day anomaly in the district's own largest forecast month, so
# "largest month" names the same month everywhere in the deck, and the
# median of the five
mm_long <- adm2_tbl |>
  dplyr::select(unit_id, dplyr::all_of(month_cols)) |>
  tidyr::pivot_longer(
    dplyr::all_of(month_cols), names_to = "col", values_to = "mm"
  ) |>
  dplyr::mutate(
    date = target_dates[match(col, month_cols)]
  )

# the median is taken over the same districts as the largest month and
# not over every district on the map. the mm/day anomaly exists
# everywhere, including in districts whose rainy season is outside this
# window, but the largest month only exists where the forecast is worth
# reading at all. taking the median over the wider set would make the
# median look like it moved people inwards when some of that movement is
# just more districts joining the count
usable <- haz |>
  dplyr::filter(!is.na(peak_month)) |>
  dplyr::pull(unit_id)

mm_unit <- mm_long |>
  dplyr::filter(!is.na(mm), unit_id %in% usable) |>
  dplyr::group_by(unit_id) |>
  dplyr::summarise(mm_median = stats::median(mm), .groups = "drop")

mm_peak <- mm_long |>
  dplyr::inner_join(
    dplyr::select(haz, unit_id, peak_month), by = "unit_id"
  ) |>
  dplyr::filter(date == peak_month) |>
  dplyr::select(unit_id, mm_peak = mm)

dat <- risk |>
  dplyr::left_join(haz, by = "unit_id") |>
  dplyr::left_join(mm_unit, by = "unit_id") |>
  dplyr::left_join(mm_peak, by = "unit_id") |>
  dplyr::left_join(
    dplyr::select(adm2_tbl, unit_id, temp_anom_season), by = "unit_id"
  ) |>
  dplyr::mutate(
    subregion = subregion_of(adm0),
    band_now = factor(band_now, names(pal_bands_v2)),
    band_base = factor(band_base, names(pal_bands_v2)),
    # the classification runs on the median of the window, not on its
    # largest month. the largest month answers "how bad does it get in
    # the worst month"; the question this deck is asking of a district is
    # whether the season as a whole is unusual for it, and the median is
    # the summary that answers that. the peak flags are kept beside it so
    # the two can be compared in the table
    forecast_wetter = !is.na(z_median) & z_median >= wet_z,
    forecast_drier = !is.na(z_median) & z_median <= dry_z,
    wetter_peak = !is.na(z_peak) & z_peak >= wet_z,
    drier_peak = !is.na(z_peak) & z_peak <= dry_z
  )

write_table(
  dplyr::select(dat, unit_id, adm0, adm2, subregion, pop_sum, pfpr_now,
    pfpr_base, band_now, band_base, z_peak, z_median, mm_peak, mm_median,
    temp_anom_season, forecast_wetter, forecast_drier, wetter_peak,
    drier_peak),
  "anomaly_mm_units_v2.csv"
)

endemic <- dat |>
  dplyr::filter(band_now != "Outside P. falciparum limits")

cli::cli_alert_info(
  "{nrow(endemic)} districts inside the limits,
  {round(sum(endemic$pop_sum, na.rm = TRUE) / 1e6)}M people"
)

cli::cli_alert_info(
  "Temperature anomaly over the window: {round(min(dat$temp_anom_season, na.rm = TRUE), 2)}
  to {round(max(dat$temp_anom_season, na.rm = TRUE), 2)} C;
  {sum(dat$temp_anom_season < 0, na.rm = TRUE)} districts below zero"
)

## ---------------------------------------------------------------------------##
# People across the anomaly scale ----------------------------------------------
## ---------------------------------------------------------------------------##

cli::cli_h2("People across the scale")

cut_label <- function(x, bins, labels) {
  as.character(cut(x, bins, labels = labels))
}

# the two panels use different class sets; the column holds both, in the
# order they are read
all_bin_levels <- c(mm_labels, temp_bin_labels)

rain_panel <- "Rainfall anomaly (mm/day), median forecast month"

temp_panel <- "Temperature anomaly (°C), Nov 2026 to Mar 2027 mean"

scale_long <- dplyr::bind_rows(
  endemic |>
    dplyr::filter(!is.na(mm_median)) |>
    dplyr::mutate(
      panel = rain_panel,
      bin = cut_label(mm_median, mm_bins, mm_labels)
    ),
  endemic |>
    dplyr::filter(!is.na(temp_anom_season)) |>
    dplyr::mutate(
      panel = temp_panel,
      bin = cut_label(temp_anom_season, temp_bins, temp_bin_labels)
    )
) |>
  dplyr::group_by(panel, bin, band_now) |>
  dplyr::summarise(people = sum(pop_sum, na.rm = TRUE), .groups = "drop") |>
  dplyr::mutate(people_m = people / 1e6)

# an empty class is still a class. "Under 0" on the temperature panel has
# nobody in it, and a reader who cannot see the empty slot cannot see that
# every endemic district is forecast warmer than its own normal
empty_bins <- dplyr::bind_rows(
  tidyr::expand_grid(panel = rain_panel, bin = mm_labels),
  tidyr::expand_grid(panel = temp_panel, bin = temp_bin_labels)
) |>
  dplyr::anti_join(
    dplyr::distinct(scale_long, panel, bin), by = c("panel", "bin")
  ) |>
  dplyr::mutate(
    band_now = scale_long$band_now[1], people = 0, people_m = 0
  )

scale_long <- dplyr::bind_rows(scale_long, empty_bins) |>
  dplyr::mutate(bin = factor(bin, all_bin_levels))

write_table(scale_long, "pop_by_anomaly_v2.csv")

# the total above each bar, because the question this figure answers is
# how many people, and a stacked bar is read to its own top
bar_totals <- function(d) {
  d |>
    dplyr::group_by(panel, bin) |>
    dplyr::summarise(people_m = sum(people_m), .groups = "drop") |>
    dplyr::filter(people_m > 0)
}

scale_long$band_now <- droplevels(scale_long$band_now)

p_scale <- ggplot2::ggplot(
  scale_long, ggplot2::aes(bin, people_m, fill = band_now)
) +
  ggplot2::geom_col(width = 0.75) +
  ggplot2::geom_text(
    data = bar_totals(scale_long),
    ggplot2::aes(bin, people_m, label = round(people_m)),
    inherit.aes = FALSE, vjust = -0.5, size = 3,
    colour = ahadi[["grey_text"]]
  ) +
  ggplot2::scale_fill_manual(values = pal_bands_v2, drop = TRUE, name = NULL) +
  ggplot2::scale_y_continuous(expand = ggplot2::expansion(mult = c(0, 0.12))) +
  ggplot2::facet_wrap(~panel, nrow = 1, scales = "free_x") +
  ggplot2::guides(fill = ggplot2::guide_legend(nrow = 1)) +
  ggplot2::labs(
    title = "Population across malaria transmission bands",
    x = NULL,
    y = "People (millions)",
    caption = paste0("Population from WorldPop ", pfpr_year, ".")
  ) +
  plot_theme +
  ggplot2::theme(
    strip.text = ggplot2::element_text(face = "bold", colour = ahadi[["navy"]]),
    axis.text.x = ggplot2::element_text(angle = 30, hjust = 1)
  )

save_fig_v2(p_scale, "fig_pop_by_band_mm.png", 12, 5.6)

## ---------------------------------------------------------------------------##
# Largest month against median, in both years ----------------------------------
## ---------------------------------------------------------------------------##

cli::cli_h2("Largest month against median")

# the same people counted four ways: under the loudest month of the
# window and under its median, against the transmission band of 2015 and
# of today. the four panels answer whether the choice of summary, or the
# decade between the two El Ninos, moves more people
grid_long <- tidyr::expand_grid(
  measure = c("Peak forecast month", "Median forecast month"),
  year = c(pfpr_year, 2015)
) |>
  purrr::pmap(function(measure, year) {
    band_col <- if (year == 2015) "band_base" else "band_now"

    mm_col <- if (measure == "Median forecast month") "mm_median" else "mm_peak"

    d <- dat |>
      dplyr::mutate(
        band = .data[[band_col]],
        mm = .data[[mm_col]]
      ) |>
      dplyr::filter(
        !is.na(mm), !is.na(band), band != "Outside P. falciparum limits"
      )

    d |>
      dplyr::mutate(
        measure = measure,
        year = year,
        bin = factor(cut_label(mm, mm_bins, mm_labels), mm_labels)
      ) |>
      dplyr::group_by(measure, year, bin, band) |>
      dplyr::summarise(people = sum(pop_sum, na.rm = TRUE), .groups = "drop")
  }) |>
  dplyr::bind_rows() |>
  dplyr::mutate(
    people_m = people / 1e6,
    measure = factor(
      measure, c("Peak forecast month", "Median forecast month")
    ),
    panel = factor(
      paste0(measure, "  ·  transmission band ", year),
      c(
        paste0("Peak forecast month  ·  transmission band ", pfpr_year),
        paste0("Peak forecast month  ·  transmission band 2015"),
        paste0("Median forecast month  ·  transmission band ", pfpr_year),
        paste0("Median forecast month  ·  transmission band 2015")
      )
    ),
    band = droplevels(factor(band, names(pal_bands_v2)))
  )

write_table(grid_long, "pop_peak_median_v2.csv")

grid_tot <- grid_long |>
  dplyr::group_by(panel, bin) |>
  dplyr::summarise(people_m = sum(people_m), .groups = "drop") |>
  dplyr::filter(people_m > 0)

p_grid <- ggplot2::ggplot(
  grid_long, ggplot2::aes(bin, people_m, fill = band)
) +
  ggplot2::geom_col(width = 0.75) +
  ggplot2::geom_text(
    data = grid_tot,
    ggplot2::aes(bin, people_m, label = round(people_m)),
    inherit.aes = FALSE, vjust = -0.5, size = 2.6,
    colour = ahadi[["grey_text"]]
  ) +
  ggplot2::scale_fill_manual(values = pal_bands_v2, drop = TRUE, name = NULL) +
  ggplot2::scale_y_continuous(expand = ggplot2::expansion(mult = c(0, 0.14))) +
  ggplot2::facet_wrap(~panel, nrow = 2) +
  ggplot2::guides(fill = ggplot2::guide_legend(nrow = 1)) +
  ggplot2::labs(
    title = "Population Across Peak and Median Forecasts",
    subtitle = "Rainfall anomaly in mm/day, Nov 2026 to Mar 2027",
    x = "Rainfall anomaly (mm/day)",
    y = "People (millions)"
  ) +
  plot_theme +
  ggplot2::theme(
    strip.text = ggplot2::element_text(face = "bold", colour = ahadi[["navy"]]),
    axis.text.x = ggplot2::element_text(angle = 30, hjust = 1)
  )

save_fig_v2(p_grid, "fig_pop_peak_median.png", 13, 8)

## ---------------------------------------------------------------------------##
# Who carries the people at risk, by WHO subregion -----------------------------
## ---------------------------------------------------------------------------##

cli::cli_h2("WHO subregions")

in_bands <- dplyr::filter(dat, band_now %in% band_labels_v2[3:4])

at_risk <- dplyr::bind_rows(
  in_bands |>
    dplyr::filter(forecast_wetter) |>
    dplyr::mutate(panel = "Forecast wetter"),
  in_bands |>
    dplyr::filter(forecast_drier) |>
    dplyr::mutate(panel = "Forecast drier")
) |>
  dplyr::group_by(panel, subregion, band_now) |>
  dplyr::summarise(
    units = dplyr::n(),
    people = sum(pop_sum, na.rm = TRUE),
    .groups = "drop"
  ) |>
  dplyr::mutate(
    panel = factor(panel, c("Forecast wetter", "Forecast drier")),
    people_m = people / 1e6,
    band_now = droplevels(factor(band_now, names(pal_bands_v2)))
  )

write_table(at_risk, "at_risk_subregion_v2.csv")

totals <- at_risk |>
  dplyr::group_by(panel, subregion) |>
  dplyr::summarise(people_m = sum(people_m), .groups = "drop")

print(as.data.frame(totals), row.names = FALSE)

cli::cli_alert_info(
  "Moderate or high transmission and forecast wetter:
  {round(sum(at_risk$people_m[at_risk$panel == 'Forecast wetter']), 1)}M
  people; forecast drier:
  {round(sum(at_risk$people_m[at_risk$panel == 'Forecast drier']), 1)}M"
)

# every subregion appears in both panels, even at zero, so the two are
# read against each other rather than as two different rankings
# only the subregions that carry people in either panel are drawn. the
# two that are left out, the low transmission countries of east and
# southern Africa and the African countries of the WHO Eastern
# Mediterranean Region, hold under a tenth of a million people between
# them in both panels, so a bar for each would be a blank row. they are
# named in the speaker notes rather than lost
subs_drawn <- c(
  "East and southern Africa, high transmission",
  "Central Africa",
  "West Africa"
)

# with the low transmission group off the chart there is no second east
# and southern Africa bar to tell it apart from, so the qualifier comes
# off the label here and stays in the notes
label_drawn <- c(
  "East and southern Africa, high transmission" = "East & southern Africa",
  "Central Africa" = "Central Africa",
  "West Africa" = "West Africa"
)

grid_sub <- tidyr::expand_grid(
  panel = factor(
    c("Forecast wetter", "Forecast drier"),
    c("Forecast wetter", "Forecast drier")
  ),
  subregion = factor(subs_drawn, subregion_levels),
  band_now = levels(at_risk$band_now)
) |>
  dplyr::left_join(
    dplyr::select(at_risk, panel, subregion, band_now, people_m),
    by = c("panel", "subregion", "band_now")
  ) |>
  dplyr::mutate(
    people_m = dplyr::coalesce(people_m, 0),
    band_now = factor(band_now, names(pal_bands_v2)),
    label = label_drawn[as.character(subregion)]
  )

sub_order <- grid_sub |>
  dplyr::group_by(label) |>
  dplyr::summarise(total = sum(people_m), .groups = "drop") |>
  dplyr::arrange(total) |>
  dplyr::pull(label)

grid_sub$label <- factor(grid_sub$label, sub_order)

p_sub <- ggplot2::ggplot(
  grid_sub, ggplot2::aes(people_m, label, fill = band_now)
) +
  ggplot2::geom_col(width = 0.68) +
  ggplot2::scale_x_continuous(
    expand = ggplot2::expansion(mult = c(0, 0.06))
  ) +
  ggplot2::scale_fill_manual(values = pal_bands_v2, drop = TRUE, name = NULL) +
  ggplot2::facet_wrap(~panel, nrow = 1) +
  ggplot2::guides(fill = ggplot2::guide_legend(nrow = 1)) +
  ggplot2::labs(
    title = "Population at Risk by WHO Sub-Region",
    x = "People (millions)",
    y = NULL
  ) +
  plot_theme +
  ggplot2::theme(
    strip.text = ggplot2::element_text(face = "bold", colour = ahadi[["navy"]]),
    panel.grid.major.y = ggplot2::element_blank()
  )

save_fig_v2(p_sub, "fig_at_risk_subregion.png", 12, 4.4)

## ---------------------------------------------------------------------------##
# The numbers the slides quote --------------------------------------------------
## ---------------------------------------------------------------------------##

cli::cli_h2("Facts for the deck")

# the interpretation slides used to carry these numbers typed in by hand,
# which is how a deck and the figures behind it drift apart. they are
# written here and read back when the deck is built
class_people <- function(which_panel) {
  scale_long |>
    dplyr::filter(panel == which_panel) |>
    dplyr::group_by(bin) |>
    dplyr::summarise(people_m = sum(people_m), .groups = "drop")
}

rain_class <- class_people(rain_panel)

temp_class <- class_people(temp_panel)

sum_bins <- function(d, bins) sum(d$people_m[d$bin %in% bins])

wet_mm <- sum_bins(rain_class, c("0.5 to 1", "1 to 2", "Over 2"))

dry_mm <- sum_bins(rain_class, c("Under -2", "-2 to -1", "-1 to -0.5"))

temp_top <- dplyr::slice_max(temp_class, people_m, n = 1)

wetter_by_sub <- at_risk |>
  dplyr::filter(panel == "Forecast wetter") |>
  dplyr::group_by(subregion) |>
  dplyr::summarise(people_m = sum(people_m), .groups = "drop") |>
  dplyr::arrange(dplyr::desc(people_m))

drier_by_sub <- at_risk |>
  dplyr::filter(panel == "Forecast drier") |>
  dplyr::group_by(subregion) |>
  dplyr::summarise(people_m = sum(people_m), .groups = "drop") |>
  dplyr::arrange(dplyr::desc(people_m))

mod_high <- dplyr::filter(dat, band_now %in% band_labels_v2[3:4])

fact <- function(metric, value, text = NA_character_) {
  data.frame(metric = metric, value = value, text = text,
    stringsAsFactors = FALSE)
}

facts <- dplyr::bind_rows(
  fact("endemic_units", nrow(endemic)),
  fact("endemic_people_m", sum(endemic$pop_sum, na.rm = TRUE) / 1e6),
  fact("rain_reading_people_m", sum(rain_class$people_m)),
  fact("rain_wet_people_m", wet_mm),
  fact("rain_dry_people_m", dry_mm),
  fact("wetter_people_m", sum(wetter_by_sub$people_m)),
  fact("drier_people_m", sum(drier_by_sub$people_m)),
  fact(
    "wetter_people_peak_m",
    sum(mod_high$pop_sum[mod_high$wetter_peak], na.rm = TRUE) / 1e6
  ),
  fact(
    "drier_people_peak_m",
    sum(mod_high$pop_sum[mod_high$drier_peak], na.rm = TRUE) / 1e6
  ),
  fact("wetter_units", sum(dat$forecast_wetter)),
  fact("drier_units", sum(dat$forecast_drier)),
  fact("wetter_units_peak", sum(dat$wetter_peak)),
  fact("drier_units_peak", sum(dat$drier_peak)),
  fact("temp_min", min(dat$temp_anom_season, na.rm = TRUE)),
  fact("temp_max", max(dat$temp_anom_season, na.rm = TRUE)),
  fact("temp_below_zero_units", sum(dat$temp_anom_season < 0, na.rm = TRUE)),
  fact("temp_top_people_m", temp_top$people_m[1],
    as.character(temp_top$bin[1])),
  fact("wet_z", wet_z),
  fact("dry_z", dry_z)
)

both_summaries <- dplyr::filter(dat, !is.na(z_peak), !is.na(z_median))

facts <- dplyr::bind_rows(
  facts,
  fact("mean_abs_peak", mean(abs(both_summaries$z_peak))),
  fact("mean_abs_median", mean(abs(both_summaries$z_median))),
  fact(
    "median_smaller_pct",
    100 * mean(abs(both_summaries$z_median) < abs(both_summaries$z_peak))
  )
)

# the subregions, in the order the slide names them
for (i in seq_len(min(3, nrow(wetter_by_sub)))) {
  facts <- dplyr::bind_rows(
    facts,
    fact(sprintf("wetter_sub%d_people_m", i), wetter_by_sub$people_m[i],
      as.character(wetter_by_sub$subregion[i]))
  )
}

for (i in seq_len(min(3, nrow(drier_by_sub)))) {
  facts <- dplyr::bind_rows(
    facts,
    fact(sprintf("drier_sub%d_people_m", i), drier_by_sub$people_m[i],
      as.character(drier_by_sub$subregion[i]))
  )
}

write_table(facts, "deck_v2_facts.csv")

print(as.data.frame(facts), row.names = FALSE, digits = 4)

cli::cli_alert_info(
  "On the median: {round(sum(wetter_by_sub$people_m))}M people forecast
  wetter against {round(sum(mod_high$pop_sum[mod_high$wetter_peak], na.rm = TRUE) / 1e6)}M
  on the largest month; drier {round(sum(drier_by_sub$people_m))}M against
  {round(sum(mod_high$pop_sum[mod_high$drier_peak], na.rm = TRUE) / 1e6)}M"
)

cli::cli_h1("19 complete")
