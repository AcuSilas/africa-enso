#####  02 · Forecast hazard: standardised C3S anomalies and agreement  #####

cli::cli_h1("02 Forecast hazard by unit")

source(here::here("R", "00_setup.R"))

# inputs : per-centre C3S rainfall anomaly files and the ADM2 table from
#          africa_enso_vs_pfpr_adm2.R; rain_africa.csv and
#          tele_season_africa.csv from 01
# outputs: hazard_members_africa.csv  z per unit, centre and month
#          hazard_africa.csv          season summary, agreement, confidence
#          map_forecast_hazard.png

units <- read_units(paths$units, "adm2_id")

## ---------------------------------------------------------------------------##
# Per-centre anomalies ---------------------------------------------------------
## ---------------------------------------------------------------------------##

cli::cli_h2("C3S anomalies by centre")

fc_files <- list.files(
  paths$c3s,
  pattern = sprintf(
    "^prate_anom_.+_s[0-9]+_%d%02d\\.(nc|tif)$",
    init_year,
    init_month
  ),
  full.names = TRUE
)

# area-weighted mean per unit and lead, converted from m/s to mm/day
read_centre <- function(f) {
  r <- tryCatch(terra::rast(f), error = function(e) NULL)

  if (is.null(r)) return(NULL)

  leads <- suppressWarnings(
    as.integer(sub(".*forecastMonth=(\\d+).*", "\\1", names(r)))
  )

  if (anyNA(leads) || !all(lead_months %in% leads)) return(NULL)

  r <- r[[match(lead_months, leads)]] * 8.64e7

  v <- exactextractr::exact_extract(r, units, "mean", progress = FALSE)

  data.frame(
    unit_id = rep(units$unit_id, times = length(lead_months)),
    centre = sub("^prate_anom_(.+)_s[0-9]+_[0-9]{6}\\..*$", "\\1", basename(f)),
    date = rep(target_dates, each = nrow(units)),
    anom_mm_day = unlist(v, use.names = FALSE)
  )
}

members <- lapply(fc_files, read_centre) |>
  dplyr::bind_rows()

adm2 <- readr::read_csv(
  paths$adm2_csv,
  col_types = readr::cols(adm2_id = "c", adm0 = "c", .default = "?"),
  show_col_types = FALSE
) |>
  dplyr::rename(unit_id = adm2_id)

# without per-centre files, fall back on the multi-model mean in the ADM2
# table: one "member", so agreement can't be judged
if (nrow(members) == 0) {
  cli::cli_alert_warning(
    "No per-centre files for {init_year}-{init_month}; using the multi-model
    mean (no spread, confidence capped at Medium)"
  )

  mme_cols <- paste0(
    "rain_anom_",
    tolower(month.abb[as.integer(format(target_dates, "%m"))]),
    "_",
    format(target_dates, "%Y")
  )

  members <- adm2 |>
    dplyr::select(unit_id, dplyr::all_of(mme_cols)) |>
    tidyr::pivot_longer(-unit_id, values_to = "anom_mm_day") |>
    dplyr::mutate(
      centre = "mme",
      date = target_dates[match(name, mme_cols)]
    ) |>
    dplyr::select(unit_id, centre, date, anom_mm_day)
}

n_centres <- dplyr::n_distinct(members$centre)

cli::cli_alert_info("{n_centres} forecast centre{?s}")

## ---------------------------------------------------------------------------##
# Standardised anomalies -------------------------------------------------------
## ---------------------------------------------------------------------------##

cli::cli_h2("Standardised anomalies")

# C3S anomalies are against each model's 1993-2016 hindcast, so they are
# scaled by the CHIRPS SD over the same years. dry months get no z
clim <- read_table("rain_africa.csv") |>
  dplyr::distinct(unit_id, month, clim_mean, clim_sd)

members <- members |>
  dplyr::mutate(
    month = as.integer(format(date, "%m")),
    anom_mm = anom_mm_day * days_in_month(date)
  ) |>
  dplyr::left_join(clim, by = c("unit_id", "month")) |>
  dplyr::mutate(
    wet_month = clim_mean >= dry_mm & clim_sd > 0,
    z = dplyr::if_else(wet_month, anom_mm / clim_sd, NA_real_),
    pct_normal = dplyr::if_else(wet_month, 100 * anom_mm / clim_mean, NA_real_)
  )

write_table(
  dplyr::select(members, unit_id, centre, date, anom_mm, z, pct_normal),
  "hazard_members_africa.csv"
)

## ---------------------------------------------------------------------------##
# Agreement and confidence -----------------------------------------------------
## ---------------------------------------------------------------------------##

cli::cli_h2("Agreement and confidence")

by_month <- members |>
  dplyr::group_by(unit_id, date) |>
  dplyr::summarise(
    z_mean = mean(z, na.rm = TRUE),
    agree = mean(sign(z) == sign(mean(z, na.rm = TRUE)), na.rm = TRUE),
    pct_normal = mean(pct_normal, na.rm = TRUE),
    .groups = "drop"
  ) |>
  dplyr::mutate(dplyr::across(c(z_mean, agree, pct_normal), \(x) {
    dplyr::if_else(is.nan(x), NA_real_, x)
  }))

# confidence rises when centres agree, the anomaly is sizeable, and the
# observed teleconnection points the same way (empirical cross-check)
hazard <- by_month |>
  dplyr::group_by(unit_id) |>
  dplyr::summarise(
    z_season = mean(z_mean, na.rm = TRUE),
    agree_season = mean(agree, na.rm = TRUE),
    pct_normal_season = mean(pct_normal, na.rm = TRUE),
    n_wet_months = sum(z_mean >= tier_rules$wet_z, na.rm = TRUE),
    .groups = "drop"
  ) |>
  dplyr::mutate(dplyr::across(
    c(z_season, agree_season, pct_normal_season),
    \(x) dplyr::if_else(is.nan(x), NA_real_, x)
  )) |>
  dplyr::left_join(read_table("tele_season_africa.csv"), by = "unit_id") |>
  dplyr::mutate(
    z_empirical = tele_season * mean(roni_outlook),
    consistent = sign(z_season) == sign(z_empirical) & abs(z_empirical) >= 0.25,
    confidence = dplyr::case_when(
      is.na(z_season) ~ NA_character_,
      n_centres >= 3 & agree_season >= 7 / 9 & abs(z_season) >= 0.5 &
        consistent & n_sig >= 2 ~ "High",
      agree_season >= 2 / 3 & abs(z_season) >= 0.25 ~ "Medium",
      TRUE ~ "Low"
    )
  ) |>
  dplyr::left_join(
    dplyr::select(
      adm2, unit_id, adm0, adm2, pop_sum, pfpr_pct, pfpr_pop_coverage
    ),
    by = "unit_id"
  ) |>
  dplyr::relocate(unit_id, adm0, adm2)

write_table(hazard, "hazard_africa.csv")

cli::cli_alert_info(
  "Confidence: {paste(names(table(hazard$confidence)),
  table(hazard$confidence), collapse = ', ')}"
)

## ---------------------------------------------------------------------------##
# Map --------------------------------------------------------------------------
## ---------------------------------------------------------------------------##

cli::cli_h2("Hazard map")

z_breaks <- c(-Inf, -1, -0.5, -0.25, 0.25, 0.5, 1, Inf)

z_labels <- c(
  "Much drier", "Drier", "Slightly drier", "Near normal",
  "Slightly wetter", "Wetter", "Much wetter"
)

map_data <- units |>
  sf::st_simplify(preserveTopology = TRUE, dTolerance = 0.01) |>
  suppressWarnings() |>
  dplyr::left_join(
    dplyr::select(hazard, unit_id, z_season, confidence),
    by = "unit_id"
  ) |>
  dplyr::mutate(
    z_class = as.character(cut(z_season, z_breaks, labels = z_labels)),
    z_class = dplyr::case_when(
      is.na(z_class) ~ "Dry season or no data",
      confidence == "Low" ~ "Low confidence",
      TRUE ~ z_class
    ),
    z_class = factor(
      z_class,
      c(z_labels, "Low confidence", "Dry season or no data")
    )
  )

p <- ggplot2::ggplot(map_data) +
  ggplot2::geom_sf(
    ggplot2::aes(fill = z_class),
    colour = NA,
    show.legend = TRUE
  ) +
  ggplot2::geom_sf(
    data = country_lines(units),
    fill = NA,
    colour = ahadi[["grey_text"]],
    linewidth = 0.2
  ) +
  ggplot2::scale_fill_manual(
    values = c(pal_dry_wet, ahadi[["grey"]], "white"),
    drop = FALSE,
    name = NULL
  ) +
  ggplot2::guides(
    fill = ggplot2::guide_legend(
      nrow = 3,
      override.aes = list(colour = ahadi[["grey"]], linewidth = 0.3)
    )
  ) +
  ggplot2::labs(
    title = "Forecast rainfall anomaly scaled to each district's normal",
    subtitle = paste0(
      "C3S ", n_centres, "-centre mean, ",
      format(min(target_dates), "%b %Y"), " to ",
      format(max(target_dates), "%b %Y"),
      ", in SD of ", min(clim_years), "\u2013", max(clim_years), " CHIRPS"
    ),
    caption = paste(
      "Low confidence: centres split, small anomaly, or opposite to the",
      "observed El Ni\u00f1o response."
    )
  ) +
  map_theme

save_fig(p, "map_forecast_hazard.png", 8, 8.5)

cli::cli_h1("02 complete")
