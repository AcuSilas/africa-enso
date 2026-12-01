#####  10 · How the rain falls, not just how much  #####

cli::cli_h1("10 Sub-monthly rainfall metrics by unit")

source(here::here("R", "00_setup.R"))

# inputs : CHIRPS v3.0 Africa dekad tifs in climate/chirps_dekad,
#          indices_monthly.csv (08), the ADM2 layer
# outputs: rain_dekad_units.csv   per unit, year and month: total, wettest
#                                 dekad, wet and dry dekad counts
#          rain_metrics_clim.csv  the 1993-2016 normal of each metric
#          tele_metrics.csv       each metric's response to the indices
#          map_intensity_response.png, fig_metric_response.png
#
# 01 and 09 work from monthly totals. a mosquito does not: the same 150 mm
# is a month of damp ground if it arrives over nine dekads and a flood
# that scours the larvae out if it arrives in one. these metrics separate
# how often it rained from how hard, and then ask whether El Nino moves
# the two differently, which a monthly total cannot show
#
# dekads are ten-day periods, three to a month, so this is a coarse view
# of structure. true rain days and dry spells need the daily archive,
# which is tens of gigabytes

## ---------------------------------------------------------------------------##
# Parameters -------------------------------------------------------------------
## ---------------------------------------------------------------------------##

dekad_dir <- file.path(paths$climate, "chirps_dekad")

dekad_cache <- file.path(paths$climate, "dekad_cache")

dir.create(dekad_cache, recursive = TRUE, showWarnings = FALSE)

# a dekad counts as wet above this many millimetres and dry below the other
wet_dekad_mm <- 10

dry_dekad_mm <- 5

metric_years <- tele_years

## ---------------------------------------------------------------------------##
# Extract by year --------------------------------------------------------------
## ---------------------------------------------------------------------------##

cli::cli_h2("Dekad rainfall by district")

units <- read_units(paths$units, "adm2_id")

dekad_files <- function(y) {
  f <- file.path(
    dekad_dir,
    sprintf("chirps-v3.0.%d.%02d.%d.tif", y, rep(1:12, each = 3), rep(1:3, 12))
  )

  f[file.exists(f)]
}

have <- vapply(metric_years, function(y) length(dekad_files(y)), integer(1))

cli::cli_alert_info(
  "{sum(have)} dekad files on disk, {sum(have == 36)} complete years of
  {length(metric_years)}"
)

if (sum(have == 36) < 10) {
  cli::cli_abort(
    "Too few complete years of dekads; finish the download and re-run"
  )
}

# one pass over the polygons per year rather than per file, which is the
# difference between minutes and hours
extract_year <- function(y) {
  cache <- file.path(dekad_cache, sprintf("dekad_%d.csv", y))

  if (file.exists(cache)) {
    return(readr::read_csv(
      cache, col_types = readr::cols(unit_id = "c", .default = "d"),
      show_col_types = FALSE
    ))
  }

  f <- dekad_files(y)

  if (length(f) != 36) return(NULL)

  r <- terra::rast(f)

  v <- exactextractr::exact_extract(r, units, "mean", progress = FALSE)

  out <- data.frame(
    unit_id = rep(units$unit_id, times = 36),
    year = y,
    month = rep(rep(1:12, each = 3), each = nrow(units)),
    dekad = rep(rep(1:3, 12), each = nrow(units)),
    rain = unlist(v, use.names = FALSE)
  )

  readr::write_csv(out, cache, na = "")

  out
}

t0 <- Sys.time()

dekads <- lapply(seq_along(metric_years), function(i) {
  y <- metric_years[i]

  out <- extract_year(y)

  if (i %% 5 == 0) progress_line("Dekad years", i, length(metric_years), t0)

  out
}) |>
  dplyr::bind_rows()

cli::cli_alert_success(
  "{nrow(dekads)} unit-dekads over {dplyr::n_distinct(dekads$year)} years"
)

## ---------------------------------------------------------------------------##
# Metrics ----------------------------------------------------------------------
## ---------------------------------------------------------------------------##

cli::cli_h2("Monthly metrics")

metrics <- dekads |>
  dplyr::filter(!is.na(rain)) |>
  dplyr::group_by(unit_id, year, month) |>
  dplyr::summarise(
    total = sum(rain),
    max_dekad = max(rain),
    n_wet = sum(rain >= wet_dekad_mm),
    n_dry = sum(rain < dry_dekad_mm),
    # what share of the month's rain fell in its wettest ten days
    concentration = dplyr::if_else(sum(rain) > 0, max(rain) / sum(rain), NA_real_),
    .groups = "drop"
  )

write_table(metrics, "rain_dekad_units.csv")

metric_cols <- c("total", "max_dekad", "n_wet", "concentration")

clim <- metrics |>
  dplyr::filter(year %in% clim_years) |>
  dplyr::group_by(unit_id, month) |>
  dplyr::summarise(
    dplyr::across(dplyr::all_of(metric_cols), list(
      mean = \(x) mean(x, na.rm = TRUE),
      sd = \(x) stats::sd(x, na.rm = TRUE)
    )),
    .groups = "drop"
  )

write_table(clim, "rain_metrics_clim.csv")

## ---------------------------------------------------------------------------##
# Does El Nino change how the rain falls ---------------------------------------
## ---------------------------------------------------------------------------##

cli::cli_h2("Response of each metric to the indices")

# the index columns are read with their types stated. the series start in
# different decades, so a column that is empty for the first thousand rows
# is guessed as logical and every real value below is dropped without an
# error, which silently empties the regressions
indices <- readr::read_csv(
  file.path(paths$tables, "indices_monthly.csv"),
  col_types = readr::cols(
    year = "i", month = "i", roni_z = "d", dmi_z = "d", satl_z = "d",
    .default = "?"
  ),
  show_col_types = FALSE
) |>
  dplyr::select(year, month, roni_z, dmi_z, satl_z) |>
  dplyr::filter(!is.na(roni_z))

cli::cli_alert_info(
  "Indices: {sum(!is.na(indices$roni_z))} months with RONI,
  {sum(!is.na(indices$dmi_z))} with DMI, {sum(!is.na(indices$satl_z))} with
  South Atlantic SST"
)

units_all <- sort(unique(metrics$unit_id))

# the same one-solve-per-month fit as 08, applied to each metric in turn
fit_metric <- function(metric) {
  d <- metrics |>
    dplyr::select(unit_id, year, month, value = dplyr::all_of(metric)) |>
    dplyr::inner_join(clim |>
      dplyr::select(
        unit_id, month,
        mu = dplyr::all_of(paste0(metric, "_mean")),
        sdv = dplyr::all_of(paste0(metric, "_sd"))
      ), by = c("unit_id", "month")) |>
    dplyr::mutate(z = dplyr::if_else(sdv > 0, (value - mu) / sdv, NA_real_)) |>
    dplyr::inner_join(indices, by = c("year", "month"))

  lapply(1:12, function(m) {
    dm <- d[d$month == m, ]

    yrs <- sort(unique(dm$year))

    if (length(yrs) < 20) return(NULL)

    y <- matrix(
      NA_real_, nrow = length(yrs), ncol = length(units_all),
      dimnames = list(as.character(yrs), units_all)
    )

    y[cbind(match(dm$year, yrs), match(dm$unit_id, units_all))] <- dm$z

    xi <- dm[match(yrs, dm$year), c("roni_z", "dmi_z", "satl_z")]

    x <- cbind(`(Intercept)` = 1, as.matrix(xi))

    ok <- stats::complete.cases(x)

    full <- colSums(is.na(y[ok, , drop = FALSE])) == 0

    if (!any(full)) return(NULL)

    b <- qr.coef(qr(x[ok, , drop = FALSE]), y[ok, full, drop = FALSE])

    data.frame(
      unit_id = colnames(b),
      month = m,
      metric = metric,
      b_roni = b["roni_z", ],
      b_dmi = b["dmi_z", ],
      row.names = NULL
    )
  }) |>
    dplyr::bind_rows()
}

tele_metrics <- lapply(metric_cols, fit_metric) |>
  dplyr::bind_rows()

write_table(tele_metrics, "tele_metrics.csv")

window_months <- as.integer(format(target_dates, "%m"))

summary_tbl <- tele_metrics |>
  dplyr::filter(month %in% window_months) |>
  dplyr::group_by(metric) |>
  dplyr::summarise(
    units = dplyr::n_distinct(unit_id),
    median_b_roni = round(stats::median(b_roni, na.rm = TRUE), 3),
    share_positive = round(mean(b_roni > 0, na.rm = TRUE), 2),
    median_abs = round(stats::median(abs(b_roni), na.rm = TRUE), 3),
    .groups = "drop"
  )

print(as.data.frame(summary_tbl), row.names = FALSE)

## ---------------------------------------------------------------------------##
# Map and figure ---------------------------------------------------------------
## ---------------------------------------------------------------------------##

cli::cli_h2("Map")

map_base <- simplify_for_map(units)

intensity <- tele_metrics |>
  dplyr::filter(month %in% window_months) |>
  dplyr::select(unit_id, month, metric, b_roni) |>
  tidyr::pivot_wider(names_from = metric, values_from = b_roni) |>
  dplyr::group_by(unit_id) |>
  dplyr::summarise(
    b_total = mean(total, na.rm = TRUE),
    b_nwet = mean(n_wet, na.rm = TRUE),
    b_max = mean(max_dekad, na.rm = TRUE),
    # positive where El Nino adds intensity faster than it adds wet dekads
    b_split = mean(max_dekad, na.rm = TRUE) - mean(n_wet, na.rm = TRUE),
    .groups = "drop"
  ) |>
  dplyr::mutate(dplyr::across(
    dplyr::where(is.numeric), \(x) dplyr::if_else(is.finite(x), x, NA_real_)
  ))

write_table(intensity, "rain_intensity_split.csv")

split_breaks <- c(-Inf, -0.2, -0.05, 0.05, 0.2, Inf)

split_labels <- c(
  "More often, not harder", "Slightly more often", "Both alike",
  "Slightly harder", "Harder, not more often"
)

pal_split <- stats::setNames(
  c("#5EAADD", "#AADEE9", "#F2F2F3", "#FFC225", "#AA9B33", "#FFFFFF"),
  c(split_labels, "Dry season or no fit")
)

map_split <- map_base |>
  dplyr::left_join(dplyr::select(intensity, unit_id, b_split), by = "unit_id") |>
  dplyr::mutate(
    cls = as.character(cut(b_split, split_breaks, labels = split_labels)),
    cls = factor(dplyr::coalesce(cls, "Dry season or no fit"), names(pal_split))
  )

p_split <- ggplot2::ggplot(map_split) +
  ggplot2::geom_sf(ggplot2::aes(fill = cls), colour = NA) +
  ggplot2::geom_sf(
    data = country_lines(units), fill = NA,
    colour = ahadi[["grey_text"]], linewidth = 0.15
  ) +
  ggplot2::scale_fill_manual(values = pal_split, drop = FALSE, name = NULL) +
  ggplot2::guides(
    # six categories on one row run off the right edge of an 8 inch figure
    # and the last key is cut in half
    fill = ggplot2::guide_legend(
      nrow = 2, override.aes = list(colour = ahadi[["grey"]], linewidth = 0.3)
    )
  ) +
  ggplot2::labs(
    # the question, not the arithmetic that answers it; this is also the
    # wording the README uses for this script
    title = "Whether El Nino shifts rainfall towards intensity or frequency",
    subtitle = paste0(
      "Wettest-dekad response minus wet-dekad-count response per SD of RONI, ",
      format(min(target_dates), "%b"), " to ", format(max(target_dates), "%b")
    ),
    caption = paste0(
      "Both metrics are standardised, so the difference is in comparable",
      " units.\n",
      "Dekads are ten-day totals, three to a month. Fitted on 1981-2025",
      " CHIRPS, not on the forecast."
    )
  ) +
  map_theme

save_fig(p_split, "map_intensity_response.png", 8, 8.5)

resp_long <- tele_metrics |>
  dplyr::filter(month %in% window_months, is.finite(b_roni)) |>
  dplyr::mutate(
    metric = factor(
      metric,
      c("total", "n_wet", "max_dekad", "concentration"),
      c("Monthly total", "Wet dekads", "Wettest dekad", "Concentration")
    )
  )

p_resp <- ggplot2::ggplot(resp_long, ggplot2::aes(b_roni, metric)) +
  ggplot2::geom_vline(xintercept = 0, colour = ahadi[["grey"]]) +
  ggplot2::geom_violin(
    fill = ahadi[["light_blue"]], colour = ahadi[["navy"]], linewidth = 0.3
  ) +
  ggplot2::geom_boxplot(
    width = 0.12, outlier.shape = NA, fill = "white",
    colour = ahadi[["navy"]], linewidth = 0.3
  ) +
  ggplot2::coord_cartesian(xlim = c(-1, 1)) +
  ggplot2::labs(
    title = "Rainfall metric response to RONI, by metric",
    subtitle = paste0(
      "One value per district and forecast month, ", min(metric_years), "-",
      max(metric_years)
    ),
    x = "Change in the metric (SD) per SD of RONI",
    y = NULL,
    caption = paste(
      "Fitted alongside the Dipole Mode Index and South Atlantic SST.",
      "Whiskers trimmed at the plot limits."
    )
  ) +
  plot_theme

save_fig(p_resp, "fig_metric_response.png", 8, 4.5)

cli::cli_h1("10 complete")
