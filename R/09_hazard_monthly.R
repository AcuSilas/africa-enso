#####  09 · The forecast month by month, downscaled and calibrated  #####

cli::cli_h1("09 Monthly hazard by unit")

source(here::here("R", "00_setup.R"))

# inputs : per-centre C3S rainfall anomaly files for leads 1-6 (08a fetches
#          lead 1), rain_africa.csv (01), skill_africa.csv (08),
#          response_vcov.csv (03b), the ADM2 table and layer, and the
#          CHIRPS monthly tifs for the coarse-to-fine ratio
# outputs: hazard_monthly_africa.csv  unit x month: raw, downscaled and
#                                     calibrated z, tercile probabilities,
#                                     centre agreement
#          hazard_v2_africa.csv       unit: peak month, lag-weighted shock,
#                                     season weights, window coverage,
#                                     confidence
#          map_hazard_monthly.png, map_hazard_peak.png,
#          map_window_coverage.png, fig_hazard_aggregation.png
#
# 02 averages the five forecast months into one number per district. that
# halves the anomaly, because a district wet in December and dry in March
# comes out near zero, and it does not match 03b, which fits an explicit
# zero to four month lag. this script keeps every month separate and adds
# three things 02 does not do: the initialisation month, a coarse-to-fine
# correction so a 1 degree anomaly is not spread evenly over a district
# whose rainfall is not, and a variance calibration that scales the
# ensemble mean by how well that district is predicted at all

## ---------------------------------------------------------------------------##
# Parameters -------------------------------------------------------------------
## ---------------------------------------------------------------------------##

# every lead on disk, including the initialisation month
lead_all <- 1:6

all_dates <- seq(
  as.Date(sprintf("%d-%02d-01", init_year, init_month)),
  by = "month",
  length.out = max(lead_all)
)

# months whose outcome the projection cares about: the forecast window plus
# the lag tail that follows it
outcome_dates <- target_dates

# the transmission a month of rain generates lands a month or two later, so
# a district's forecast month is weighted by the rain that normally falls
# one and two months earlier
habitat_lags <- 1:2

africa_area <- c(38, -26, -36, 60)

# the anomaly correlation the variance calibration needs is the dynamical
# forecast's own, which cannot be measured without the C3S hindcast
# archive. 08 measures the statistical index model's correlation instead,
# which is a floor and not a fair figure for a dynamical forecast, so a
# district is calibrated on whichever is larger: its measured value, or
# this placeholder for a seasonal rainfall forecast over tropical Africa.
# downloading the hindcasts and measuring it per district is the single
# change that would retire this number
acc_floor <- 0.25

## ---------------------------------------------------------------------------##
# Per-centre anomalies, every lead ---------------------------------------------
## ---------------------------------------------------------------------------##

cli::cli_h2("C3S anomalies, leads 1 to 6")

units <- read_units(paths$units, "adm2_id")

fc_files <- list.files(
  paths$c3s,
  pattern = sprintf(
    "^prate_anom_.+_s[0-9]+_%d%02d(_l1)?\\.nc$", init_year, init_month
  ),
  full.names = TRUE
)

# area-weighted mean per unit and lead, m/s to mm/day. files hold whatever
# leads were requested, so each layer is placed by its own forecastMonth
read_centre <- function(f) {
  r <- tryCatch(terra::rast(f), error = function(e) NULL)

  if (is.null(r)) return(NULL)

  leads <- suppressWarnings(
    as.integer(sub(".*forecastMonth=(\\d+).*", "\\1", names(r)))
  )

  keep <- which(!is.na(leads) & leads %in% lead_all)

  if (length(keep) == 0) return(NULL)

  r <- r[[keep]] * 8.64e7

  v <- exactextractr::exact_extract(r, units, "mean", progress = FALSE)

  data.frame(
    unit_id = rep(units$unit_id, times = length(keep)),
    centre = sub("^prate_anom_(.+)_s[0-9]+_[0-9]{6}(_l1)?\\.nc$", "\\1",
      basename(f)),
    date = rep(all_dates[leads[keep]], each = nrow(units)),
    anom_mm_day = unlist(v, use.names = FALSE)
  )
}

members <- lapply(fc_files, read_centre) |>
  dplyr::bind_rows() |>
  dplyr::distinct(unit_id, centre, date, .keep_all = TRUE)

if (nrow(members) == 0) cli::cli_abort("No C3S files for {init_year}-{init_month}")

n_centres <- dplyr::n_distinct(members$centre)

got_dates <- sort(unique(members$date))

cli::cli_alert_info(
  "{n_centres} centre{?s}, {length(got_dates)} month{?s}:
  {paste(format(got_dates, '%b'), collapse = ', ')}"
)

if (!all_dates[1] %in% got_dates) {
  cli::cli_alert_warning(
    "Lead 1 ({format(all_dates[1], '%b %Y')}) is missing; run 08a and re-run
    this script to include it"
  )
}

## ---------------------------------------------------------------------------##
# Coarse to fine ---------------------------------------------------------------
## ---------------------------------------------------------------------------##

cli::cli_h2("Coarse-to-fine correction")

# the forecast is a 1 degree field. extracting it over a district gives
# that district the grid cell's anomaly whatever its own rainfall is, so a
# dry rain-shadow district and a wet highland in the same cell are handed
# the same millimetres. the anomaly is turned into a fraction of the grid
# cell's own climatology and applied to the district's CHIRPS climatology,
# which is the delta-ratio step used in statistical downscaling
chirps_file <- function(y, m) {
  f <- file.path(
    chirps_dir, sprintf("africa_monthly_chirps-v3.0.%d.%02d.tif", y, m)
  )

  if (file.exists(f)) return(f)

  f2 <- file.path(chirps_dir, sprintf("chirps-v3.0.%d.%02d.tif", y, m))

  if (file.exists(f2)) f2 else NA_character_
}

ratio_file <- file.path(paths$tables, "downscale_ratio.csv")

if (file.exists(ratio_file)) {
  ratio <- read_table("downscale_ratio.csv")

  cli::cli_alert_info("Re-using {.file downscale_ratio.csv}")
} else {
  # the C3S grid, taken from one forecast file so the aggregation matches
  grid <- terra::rast(fc_files[1])[[1]]

  ratio <- lapply(sort(unique(as.integer(format(all_dates, "%m")))), function(m) {
    files <- vapply(clim_years, chirps_file, character(1), m = m)

    files <- files[!is.na(files)]

    if (length(files) == 0) return(NULL)

    clim <- terra::app(terra::rast(files), mean, na.rm = TRUE)

    clim <- terra::crop(
      clim,
      terra::ext(africa_area[2], africa_area[4], africa_area[3], africa_area[1])
    )

    fine <- exactextractr::exact_extract(clim, units, "mean", progress = FALSE)

    coarse_grid <- terra::resample(clim, grid, method = "average")

    coarse <- exactextractr::exact_extract(
      coarse_grid, units, "mean", progress = FALSE
    )

    data.frame(
      unit_id = units$unit_id,
      month = m,
      clim_fine = fine,
      clim_coarse = coarse
    )
  }) |>
    dplyr::bind_rows() |>
    dplyr::mutate(
      # a district drier than its grid cell gets less of the cell's
      # anomaly, not the same amount. the ratio is held within a factor of
      # four so one near-zero cell cannot explode a district
      ratio = pmin(pmax(clim_fine / clim_coarse, 0.25), 4),
      ratio = dplyr::if_else(
        is.finite(ratio) & clim_coarse > 0, ratio, 1
      )
    )

  write_table(ratio, "downscale_ratio.csv")
}

cli::cli_alert_info(
  "Coarse-to-fine ratio: median {round(stats::median(ratio$ratio, na.rm = TRUE), 2)},
  {sum(ratio$ratio > 1.5, na.rm = TRUE)} unit-months above 1.5,
  {sum(ratio$ratio < 0.67, na.rm = TRUE)} below 0.67"
)

## ---------------------------------------------------------------------------##
# Standardised anomalies and terciles ------------------------------------------
## ---------------------------------------------------------------------------##

cli::cli_h2("Standardised anomalies")

rain <- readr::read_csv(
  file.path(paths$tables, "rain_africa.csv"),
  col_types = readr::cols_only(
    unit_id = "c", year = "i", month = "i", z = "d",
    clim_mean = "d", clim_sd = "d"
  ),
  show_col_types = FALSE
)

clim <- rain |>
  dplyr::distinct(unit_id, month, clim_mean, clim_sd)

# the observed thirds of each district-month, from the same years the
# forecast anomalies are defined against. rainfall is skewed, so these are
# taken from the data rather than assumed normal
terciles <- rain |>
  dplyr::filter(year %in% clim_years, !is.na(z)) |>
  dplyr::group_by(unit_id, month) |>
  dplyr::summarise(
    z33 = stats::quantile(z, 1 / 3, names = FALSE),
    z67 = stats::quantile(z, 2 / 3, names = FALSE),
    .groups = "drop"
  )

members <- members |>
  dplyr::mutate(month = as.integer(format(date, "%m"))) |>
  dplyr::left_join(clim, by = c("unit_id", "month")) |>
  dplyr::left_join(
    dplyr::select(ratio, unit_id, month, ratio), by = c("unit_id", "month")
  ) |>
  dplyr::mutate(
    anom_mm = anom_mm_day * days_in_month(date),
    anom_mm_down = anom_mm * dplyr::coalesce(ratio, 1),
    wet_month = clim_mean >= dry_mm & clim_sd > 0,
    z_raw = dplyr::if_else(wet_month, anom_mm / clim_sd, NA_real_),
    z_down = dplyr::if_else(wet_month, anom_mm_down / clim_sd, NA_real_)
  )

write_table(
  dplyr::select(members, unit_id, centre, date, anom_mm, anom_mm_down,
    z_raw, z_down),
  "hazard_members_monthly.csv"
)

## ---------------------------------------------------------------------------##
# Calibration ------------------------------------------------------------------
## ---------------------------------------------------------------------------##

cli::cli_h2("Variance calibration")

skill <- read_table("skill_africa.csv") |>
  dplyr::select(unit_id, skill_use, acc_season, acc_multi, r_multi,
    dominant_index) |>
  dplyr::mutate(
    skill_measured = skill_use,
    skill_from_floor = dplyr::coalesce(skill_measured, 0) < acc_floor,
    skill_use = pmax(dplyr::coalesce(skill_measured, 0), acc_floor)
  )

cli::cli_alert_info(
  "{sum(skill$skill_from_floor)} of {nrow(skill)} units fall back on the
  {acc_floor} skill floor; median applied skill
  {round(stats::median(skill$skill_use), 3)}"
)

by_month <- members |>
  dplyr::group_by(unit_id, date, month) |>
  dplyr::summarise(
    n_centres = sum(!is.na(z_down)),
    z_raw = mean(z_raw, na.rm = TRUE),
    # spread and agreement are taken ACROSS the centres, so they have to be
    # computed while z_down is still the per-centre vector. naming the group
    # mean z_down in this same summarise() shadowed it for every expression
    # that followed, which made sd_centres NA everywhere and agree exactly 1
    # for all 5,340 districts, so two of the three confidence criteria could
    # never bind. the ensemble mean is therefore taken last
    sd_centres = stats::sd(z_down, na.rm = TRUE),
    agree = mean(sign(z_down) == sign(mean(z_down, na.rm = TRUE)), na.rm = TRUE),
    z_down = mean(z_down, na.rm = TRUE),
    .groups = "drop"
  ) |>
  dplyr::mutate(dplyr::across(
    c(z_raw, z_down, sd_centres, agree),
    \(x) dplyr::if_else(is.nan(x), NA_real_, x)
  ))

# tercile probabilities from the centres, which is what nine ensemble means
# can honestly support: the share of centres above the observed upper third
# and below the lower third
probs <- members |>
  dplyr::left_join(terciles, by = c("unit_id", "month")) |>
  dplyr::filter(!is.na(z_down), !is.na(z67)) |>
  dplyr::group_by(unit_id, date) |>
  dplyr::summarise(
    p_upper = mean(z_down > z67),
    p_lower = mean(z_down < z33),
    .groups = "drop"
  )

# the ensemble mean of a seasonal forecast is not on the same scale as an
# observed anomaly: averaging centres removes the unpredictable part and
# shrinks the spread. the standard variance calibration rescales it to the
# predictable variance, z_cal = r * z / sd(z), with r the district's
# cross-validated correlation. r for the dynamical forecast cannot be had
# without the C3S hindcast archive, so the statistical teleconnection's
# held-out correlation from 08 stands in for it, which makes this a floor
# rather than a best estimate. sd(z) is taken across districts within a
# month, there being only one forecast to measure it on
sd_by_month <- by_month |>
  dplyr::group_by(date) |>
  dplyr::summarise(sd_space = stats::sd(z_down, na.rm = TRUE), .groups = "drop")

monthly <- by_month |>
  dplyr::left_join(sd_by_month, by = "date") |>
  dplyr::left_join(skill, by = "unit_id") |>
  dplyr::left_join(probs, by = c("unit_id", "date")) |>
  dplyr::mutate(
    inflation = dplyr::if_else(
      is.na(skill_use) | sd_space <= 0, NA_real_, skill_use / sd_space
    ),
    z_cal = z_down * inflation
  )

cli::cli_alert_info(
  "Calibration factor: median {round(stats::median(monthly$inflation, na.rm = TRUE), 2)},
  range {round(min(monthly$inflation, na.rm = TRUE), 2)} to
  {round(max(monthly$inflation, na.rm = TRUE), 2)}"
)

## ---------------------------------------------------------------------------##
# Lag-weighted shock -----------------------------------------------------------
## ---------------------------------------------------------------------------##

cli::cli_h2("Lag-weighted shock")

# 03b fits a separate coefficient for each lag, so the shock a district
# carries into an outcome month is a weighted sum of the preceding months,
# not their average. the weights are the fitted coefficients' sizes,
# normalised, with wet and dry months weighted separately
rv <- read_table("response_vcov.csv") |>
  dplyr::select(term, estimate)

lag_weight <- function(prefix) {
  w <- rv$estimate[startsWith(rv$term, prefix)]

  w <- abs(w)

  if (sum(w) == 0) rep(1 / length(w), length(w)) else w / sum(w)
}

w_pos <- lag_weight("pos")

w_neg <- lag_weight("neg")

cli::cli_alert_info(
  "Lag weights, wet: {paste(round(w_pos, 2), collapse = ', ')};
  dry: {paste(round(w_neg, 2), collapse = ', ')}"
)

z_lookup <- monthly |>
  dplyr::select(unit_id, date, z_cal) |>
  tidyr::pivot_wider(names_from = date, values_from = z_cal)

z_mat <- as.matrix(z_lookup[, -1])

colnames(z_mat) <- names(z_lookup)[-1]

# positive and negative parts, so a wet month and a dry month are not
# allowed to cancel inside one weighted sum
pos_mat <- pmax(z_mat, 0)

neg_mat <- pmin(z_mat, 0)

shock_for <- function(d) {
  lags <- 0:max_lag

  cols <- as.character(shift_months(d, -lags))

  have <- cols %in% colnames(z_mat)

  p <- rowSums(
    sweep(pos_mat[, cols[have], drop = FALSE], 2, w_pos[have], "*"),
    na.rm = TRUE
  )

  n <- rowSums(
    sweep(neg_mat[, cols[have], drop = FALSE], 2, w_neg[have], "*"),
    na.rm = TRUE
  )

  data.frame(
    unit_id = z_lookup$unit_id,
    date = d,
    shock_pos = p,
    shock_neg = n,
    lags_covered = sum(have)
  )
}

shocks <- lapply(outcome_dates, shock_for) |>
  dplyr::bind_rows()

monthly <- dplyr::left_join(monthly, shocks, by = c("unit_id", "date"))

write_table(
  dplyr::select(
    monthly, unit_id, date, month, n_centres, z_raw, z_down, z_cal,
    sd_centres, agree, p_upper, p_lower, inflation, skill_use,
    shock_pos, shock_neg, lags_covered
  ),
  "hazard_monthly_africa.csv"
)

## ---------------------------------------------------------------------------##
# Season weights and window coverage -------------------------------------------
## ---------------------------------------------------------------------------##

cli::cli_h2("Season weights")

# how much of a district's year of rain falls in each month, and how much
# of the rain that drives the forecast window's transmission falls inside
# the window at all. a Sahelian district whose rain is July to September is
# being scored on its dry season, and this is the column that says so
season <- clim |>
  dplyr::group_by(unit_id) |>
  dplyr::mutate(
    annual = sum(clim_mean, na.rm = TRUE),
    share = dplyr::if_else(annual > 0, clim_mean / annual, NA_real_)
  ) |>
  dplyr::ungroup()

share_lookup <- stats::setNames(season$share, paste(season$unit_id, season$month))

# weight for each outcome month: the share of annual rain normally falling
# one and two months before it
habitat_weight <- lapply(outcome_dates, function(d) {
  m <- as.integer(format(shift_months(d, -habitat_lags), "%m"))

  w <- rowMeans(
    vapply(m, function(mm) {
      share_lookup[paste(unique(season$unit_id), mm)]
    }, numeric(dplyr::n_distinct(season$unit_id))),
    na.rm = TRUE
  )

  data.frame(unit_id = unique(season$unit_id), date = d, habitat_w = w)
}) |>
  dplyr::bind_rows()

coverage <- habitat_weight |>
  dplyr::group_by(unit_id) |>
  dplyr::summarise(window_coverage = sum(habitat_w, na.rm = TRUE), .groups = "drop")

cli::cli_alert_info(
  "Window coverage: median {round(stats::median(coverage$window_coverage, na.rm = TRUE), 2)}
  of the rain that drives {format(min(outcome_dates), '%b')}-{format(max(outcome_dates), '%b')}
  transmission falls inside the forecast window"
)

## ---------------------------------------------------------------------------##
# Unit summary -----------------------------------------------------------------
## ---------------------------------------------------------------------------##

cli::cli_h2("Unit summary")

adm2 <- readr::read_csv(
  paths$adm2_csv,
  col_types = readr::cols(adm2_id = "c", adm0 = "c", .default = "?"),
  show_col_types = FALSE
) |>
  dplyr::rename(unit_id = adm2_id) |>
  dplyr::select(unit_id, adm0, adm2, pop_sum, pfpr_pct, pfpr_pop_coverage)

peak <- monthly |>
  dplyr::filter(!is.na(z_cal)) |>
  dplyr::group_by(unit_id) |>
  dplyr::slice_max(abs(z_cal), n = 1, with_ties = FALSE) |>
  dplyr::ungroup() |>
  dplyr::select(unit_id, z_peak = z_cal, peak_month = date,
    p_upper_peak = p_upper, p_lower_peak = p_lower)

hazard2 <- monthly |>
  dplyr::left_join(habitat_weight, by = c("unit_id", "date")) |>
  dplyr::group_by(unit_id) |>
  dplyr::summarise(
    n_months = sum(!is.na(z_cal)),
    z_season_cal = mean(z_cal, na.rm = TRUE),
    z_season_raw = mean(z_raw, na.rm = TRUE),
    # the same months weighted by when this district's rain actually falls
    z_weighted = {
      w <- habitat_w[!is.na(z_cal)]
      v <- z_cal[!is.na(z_cal)]
      if (length(v) == 0 || sum(w, na.rm = TRUE) == 0) NA_real_ else
        sum(v * w, na.rm = TRUE) / sum(w, na.rm = TRUE)
    },
    shock_pos_max = suppressWarnings(max(shock_pos, na.rm = TRUE)),
    shock_neg_min = suppressWarnings(min(shock_neg, na.rm = TRUE)),
    # the single outcome month carrying the largest lag-weighted shock,
    # signed. taking the biggest wet month and the biggest dry month from
    # different months and adding them would describe no month at all
    shock_peak = {
      net <- dplyr::coalesce(shock_pos, 0) + dplyr::coalesce(shock_neg, 0)
      if (all(is.na(net))) NA_real_ else net[which.max(abs(net))]
    },
    n_wet_months = sum(z_cal >= tier_rules$wet_z, na.rm = TRUE),
    n_dry_months = sum(z_cal <= tier_rules$dry_z, na.rm = TRUE),
    agree_season = mean(agree, na.rm = TRUE),
    p_upper_mean = mean(p_upper, na.rm = TRUE),
    p_lower_mean = mean(p_lower, na.rm = TRUE),
    skill_use = dplyr::first(skill_use),
    skill_measured = dplyr::first(skill_measured),
    skill_from_floor = dplyr::first(skill_from_floor),
    r_multi = dplyr::first(r_multi),
    dominant_index = dplyr::first(dominant_index),
    .groups = "drop"
  ) |>
  dplyr::mutate(dplyr::across(
    dplyr::where(is.numeric), \(x) dplyr::if_else(is.finite(x), x, NA_real_)
  )) |>
  dplyr::left_join(peak, by = "unit_id") |>
  dplyr::left_join(coverage, by = "unit_id") |>
  dplyr::left_join(adm2, by = "unit_id") |>
  dplyr::mutate(
    # confidence now rests on measured skill rather than on a rule of
    # thumb: the centres must agree, the calibrated signal must be of a
    # usable size, and the district must be one the indices predict at all
    confidence = dplyr::case_when(
      is.na(z_peak) | is.na(window_coverage) ~ NA_character_,
      window_coverage < 0.10 ~ "Outside the rainfall season",
      agree_season >= 7 / 9 & abs(z_peak) >= 0.5 & skill_use >= 0.3 ~ "High",
      agree_season >= 2 / 3 & abs(z_peak) >= 0.25 & skill_use >= 0.15 ~ "Medium",
      TRUE ~ "Low"
    )
  ) |>
  dplyr::relocate(unit_id, adm0, adm2)

write_table(hazard2, "hazard_v2_africa.csv")

cli::cli_alert_info(
  "Confidence: {paste(names(table(hazard2$confidence, useNA = 'ifany')),
  table(hazard2$confidence, useNA = 'ifany'), collapse = ', ')}"
)

cli::cli_alert_info(
  "Mean |z|: season mean {round(mean(abs(hazard2$z_season_cal), na.rm = TRUE), 3)},
  season-weighted {round(mean(abs(hazard2$z_weighted), na.rm = TRUE), 3)},
  largest month {round(mean(abs(hazard2$z_peak), na.rm = TRUE), 3)}"
)

## ---------------------------------------------------------------------------##
# Maps and figures -------------------------------------------------------------
## ---------------------------------------------------------------------------##

cli::cli_h2("Maps")

map_base <- simplify_for_map(units)

# z_breaks, z_labels, pal_z and hazard_class() come from 00_setup.R
map_month <- map_base |>
  dplyr::select(unit_id) |>
  dplyr::right_join(
    dplyr::select(monthly, unit_id, date, z_cal), by = "unit_id"
  ) |>
  dplyr::mutate(
    panel = factor(format(date, "%b %Y"), format(sort(unique(date)), "%b %Y")),
    # no confidence mask here: this panel is the raw monthly field, and
    # confidence is judged per district over the whole window, not per month
    cls = hazard_class(z_cal)
  )

p_month <- ggplot2::ggplot(map_month) +
  ggplot2::geom_sf(ggplot2::aes(fill = cls), colour = NA) +
  ggplot2::geom_sf(
    data = country_lines(units), fill = NA,
    colour = ahadi[["grey_text"]], linewidth = 0.1
  ) +
  ggplot2::scale_fill_manual(values = pal_z, drop = TRUE, name = NULL) +
  ggplot2::facet_wrap(~panel, ncol = 3) +
  ggplot2::guides(
    fill = ggplot2::guide_legend(
      nrow = 1, override.aes = list(colour = ahadi[["grey"]], linewidth = 0.3)
    )
  ) +
  ggplot2::labs(
    title = "Calibrated rainfall anomaly, by forecast month",
    subtitle = paste0(
      n_centres, "-centre mean, scaled to each district's 1993-2016 SD and",
      " to its cross-validated skill"
    ),
    caption = "Months are kept separate rather than averaged into a season."
  ) +
  map_theme +
  ggplot2::theme(
    strip.text = ggplot2::element_text(face = "bold", colour = ahadi[["navy"]])
  )

save_fig(p_month, "map_hazard_monthly.png", 11, 8.5)

# the one-panel version the deck carries: each district's largest
# forecast month, with everything below Medium confidence greyed out.
# 17's first panel is this same field, classified by the same helper, so
# the two slides show one map rather than two that quietly disagree
map_peak <- map_base |>
  dplyr::left_join(
    dplyr::select(hazard2, unit_id, z_peak, confidence), by = "unit_id"
  ) |>
  dplyr::mutate(cls = hazard_class(z_peak, confidence))

p_peak <- ggplot2::ggplot(map_peak) +
  ggplot2::geom_sf(ggplot2::aes(fill = cls), colour = NA) +
  ggplot2::geom_sf(
    data = country_lines(units), fill = NA,
    colour = ahadi[["grey_text"]], linewidth = 0.2
  ) +
  ggplot2::scale_fill_manual(values = pal_z, drop = TRUE, name = NULL) +
  ggplot2::guides(
    fill = ggplot2::guide_legend(
      nrow = 3, override.aes = list(colour = ahadi[["grey"]], linewidth = 0.3)
    )
  ) +
  ggplot2::labs(
    title = "Forecast rainfall anomaly by district",
    subtitle = paste0(
      "C3S ", n_centres, "-centre mean, largest month of ",
      format(min(outcome_dates), "%b %Y"), " to ",
      format(max(outcome_dates), "%b %Y"), "\n",
      "in SD of ", min(clim_years), "\u2013", max(clim_years),
      " CHIRPS"
    )
  ) +
  map_theme

save_fig(p_peak, "map_hazard_peak.png", 8, 8.5)

pal_cov <- c(
  "Under 10%" = "#FFFFFF",
  "10 to 25%" = "#E8E1BC",
  "25 to 50%" = "#AADEE9",
  "50 to 75%" = "#5EAADD",
  "Over 75%" = "#0F2333"
)

map_cov <- map_base |>
  dplyr::left_join(coverage, by = "unit_id") |>
  dplyr::mutate(
    cls = cut(
      window_coverage,
      c(-Inf, 0.10, 0.25, 0.50, 0.75, Inf),
      labels = names(pal_cov)
    ),
    cls = factor(dplyr::coalesce(as.character(cls), "Under 10%"), names(pal_cov))
  )

p_cov <- ggplot2::ggplot(map_cov) +
  ggplot2::geom_sf(ggplot2::aes(fill = cls), colour = NA) +
  ggplot2::geom_sf(
    data = country_lines(units), fill = NA,
    colour = ahadi[["grey_text"]], linewidth = 0.15
  ) +
  ggplot2::scale_fill_manual(values = pal_cov, drop = FALSE, name = NULL) +
  ggplot2::guides(
    fill = ggplot2::guide_legend(
      nrow = 1, override.aes = list(colour = ahadi[["grey"]], linewidth = 0.3)
    )
  ) +
  ggplot2::labs(
    title = "Share of the rain behind the forecast window that falls inside it",
    subtitle = paste0(
      "Climatological rainfall one and two months before each of ",
      format(min(outcome_dates), "%b"), " to ", format(max(outcome_dates), "%b")
    ),
    caption = paste(
      "A district low on this scale is being scored outside the season that",
      "drives its transmission."
    )
  ) +
  map_theme

save_fig(p_cov, "map_window_coverage.png", 8, 8.5)

agg <- hazard2 |>
  dplyr::select(unit_id, adm0, `Season mean` = z_season_cal,
    `Season weighted` = z_weighted, `Largest month` = z_peak) |>
  tidyr::pivot_longer(-c(unit_id, adm0), names_to = "measure", values_to = "z") |>
  dplyr::filter(!is.na(z)) |>
  dplyr::mutate(
    measure = factor(measure, c("Season mean", "Season weighted", "Largest month"))
  )

p_agg <- ggplot2::ggplot(agg, ggplot2::aes(z, measure)) +
  ggplot2::geom_vline(xintercept = 0, colour = ahadi[["grey"]]) +
  ggplot2::geom_vline(
    xintercept = c(-0.5, 0.5), colour = ahadi[["grey"]], linetype = "dashed"
  ) +
  ggplot2::geom_violin(
    fill = ahadi[["light_blue"]], colour = ahadi[["navy"]], linewidth = 0.3
  ) +
  ggplot2::geom_boxplot(
    width = 0.12, outlier.shape = NA, fill = "white",
    colour = ahadi[["navy"]], linewidth = 0.3
  ) +
  ggplot2::coord_cartesian(xlim = c(-1.5, 1.5)) +
  ggplot2::labs(
    title = "Calibrated rainfall anomaly under three ways of summarising the window",
    subtitle = "One value per district, all districts with an estimate",
    x = "Rainfall anomaly (SD of the 1993-2016 normal)",
    y = NULL,
    caption = paste(
      "Dashed lines mark the +/-0.5 SD the tier rules use. Season weighted",
      "weights each month by the rain that normally precedes it.
Tails are",
      "trimmed at the plot limits."
    )
  ) +
  plot_theme

save_fig(p_agg, "fig_hazard_aggregation.png", 8.5, 4.5)

cli::cli_h1("09 complete")
