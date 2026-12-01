#####  01 · ENSO teleconnections: where El Niño moves local rainfall  #####

cli::cli_h1("01 ENSO rainfall teleconnections by unit")

source(here::here("R", "00_setup.R"))

# inputs : CHIRPS v3.0 Africa monthly tifs (sntutils::download_chirps), CPC
#          RONI, the Africa ADM2 layer; districts summarised with
#          sntutils::process_raster_collection
# outputs: rain_<set>.csv  monthly rainfall, climatology and anomaly z
#          tele_<set>.csv  rainfall change in SD per 1 degree C of RONI, per
#                          unit and calendar month (b), smoothed over
#                          months (b_month) and neighbours (b_smooth)
#          tele_season_<set>.csv, map_teleconnection.png

## ---------------------------------------------------------------------------##
# CHIRPS monthly rainfall ------------------------------------------------------
## ---------------------------------------------------------------------------##

cli::cli_h2("CHIRPS monthly rainfall")

unit_sets <- list(africa = read_units(paths$units, "adm2_id"))

# CHIRPS v3.0 Africa monthly tifs in chirps_dir (set in 00_setup.R), named
# as sntutils::download_chirps(version = "3.0") saves them
# (africa_monthly_chirps-v3.0.YYYY.MM.tif). files without the prefix, or
# with underscores for dots, are recognised too
chirps_regex <- paste0(
  "^(africa_monthly_)?chirps-v3[._]0[._]([0-9]{4})[._]([0-9]{2})\\.tif$"
)

chirps_months <- function() {
  f <- list.files(chirps_dir, chirps_regex)

  unique(as.Date(sprintf(
    "%s-%s-01",
    sub(chirps_regex, "\\2", f),
    sub(chirps_regex, "\\3", f)
  )))
}

months_all <- seq(
  as.Date(sprintf("%d-01-01", min(tele_years))),
  as.Date(sprintf("%d-12-01", max(tele_years))),
  by = "month"
)

missing <- months_all[!months_all %in% chirps_months()]

n_found <- length(months_all) - length(missing)

cli::cli_alert_info(paste0(
  n_found, " of ", length(months_all), " CHIRPS months found in ", chirps_dir
))

# only months not on disk are fetched, with the same sntutils function
if (length(missing) > 0 && !test_mode) {
  if (!"version" %in% names(formals(sntutils::download_chirps))) {
    cli::cli_abort(
      "This sntutils has no CHIRPS v3 option; install the patched
      download_chirps() with the version argument"
    )
  }

  sntutils::download_chirps(
    dataset = "africa_monthly",
    start = format(min(missing), "%Y-%m"),
    end = format(max(missing), "%Y-%m"),
    out_dir = chirps_dir,
    version = "3.0",
    max_workers = 3
  )
}

chirps_pattern <- function(yr) {
  sprintf("^(africa_monthly_)?chirps-v3[._]0[._]%d[._][0-9]{2}\\.tif$", yr)
}

found <- chirps_months()

chirps_years <- tele_years[tele_years %in% as.integer(format(found, "%Y"))]

if (length(chirps_years) == 0) {
  cli::cli_abort("No CHIRPS v3.0 months in {.path {chirps_dir}}")
}

if (sum(months_all %in% found) < length(months_all)) {
  cli::cli_alert_warning(paste0(
    length(months_all) - sum(months_all %in% found),
    " CHIRPS months still missing; they are left out"
  ))
}

## ---------------------------------------------------------------------------##
# Rainfall per unit ------------------------------------------------------------
## ---------------------------------------------------------------------------##

cli::cli_h2("Rainfall per unit")

# sntutils::process_raster_collection gives the area-weighted mean per unit
# for each month. it works at full 0.05 degree resolution and keeps nothing
# between runs, so it is called one year at a time and each year is cached:
# the first pass is slow, an interrupted one resumes where it stopped
extract_year <- function(units, set, yr) {
  f <- file.path(paths$climate, sprintf("chirps_%s_%d.csv", set, yr))

  if (file.exists(f)) {
    return(readr::read_csv(f, col_types = "cDd", progress = FALSE))
  }

  out <- sntutils::process_raster_collection(
    directory = chirps_dir,
    shapefile = dplyr::select(units, unit_id),
    id_cols = "unit_id",
    pattern = chirps_pattern(yr),
    aggregations = "mean"
  ) |>
    sf::st_drop_geometry() |>
    dplyr::transmute(
      unit_id = as.character(unit_id),
      date = as.Date(
        sprintf("%d-%02d-01", as.integer(year), as.integer(month))
      ),
      rain_mm = mean
    ) |>
    # a month present under two names (e.g. with and without the prefix)
    # holds identical values; keep one
    dplyr::distinct(unit_id, date, .keep_all = TRUE)

  readr::write_csv(out, f)

  out
}

# z is the anomaly in SD of that unit and calendar month over clim_years;
# dry months (mean < dry_mm) get no z
standardise <- function(rain) {
  rain |>
    dplyr::mutate(
      year = as.integer(format(date, "%Y")),
      month = as.integer(format(date, "%m"))
    ) |>
    dplyr::group_by(unit_id, month) |>
    dplyr::mutate(
      clim_mean = mean(rain_mm[year %in% clim_years], na.rm = TRUE),
      clim_sd = stats::sd(rain_mm[year %in% clim_years], na.rm = TRUE),
      z = dplyr::if_else(
        clim_mean >= dry_mm & clim_sd > 0,
        (rain_mm - clim_mean) / clim_sd,
        NA_real_
      ),
      z = pmax(pmin(z, 4), -4)
    ) |>
    dplyr::ungroup()
}

## ---------------------------------------------------------------------------##
# Teleconnection regression ----------------------------------------------------
## ---------------------------------------------------------------------------##

roni <- read_roni()

# residuals of y on a linear year trend, so slow trends in rainfall or
# reporting don't masquerade as ENSO
resid_on_year <- function(y, t) {
  x <- cbind(1, t)

  as.vector(y - x %*% solve(crossprod(x), crossprod(x, y)))
}

teleconnect <- function(rain) {
  fits <- rain |>
    dplyr::filter(!is.na(z), year %in% tele_years) |>
    dplyr::inner_join(roni, by = "date") |>
    dplyr::filter(!is.na(roni)) |>
    dplyr::group_by(unit_id, month) |>
    dplyr::filter(dplyr::n() >= 20) |>
    dplyr::mutate(
      ry = resid_on_year(z, year),
      rx = resid_on_year(roni, year)
    ) |>
    dplyr::summarise(
      n = dplyr::n(),
      b = sum(ry * rx) / sum(rx^2),
      r = sum(ry * rx) / sqrt(sum(ry^2) * sum(rx^2)),
      .groups = "drop"
    ) |>
    dplyr::mutate(
      t = r * sqrt((n - 3) / pmax(1 - r^2, 1e-9)),
      p = 2 * stats::pt(-abs(t), df = n - 3)
    ) |>
    dplyr::group_by(month) |>
    dplyr::mutate(q = stats::p.adjust(p, method = "BH")) |>
    dplyr::ungroup()

  # dry or short series get no teleconnection (b = 0); b_month averages
  # each month with its neighbouring months (circular) to damp noise
  tidyr::expand_grid(unit_id = unique(rain$unit_id), month = 1:12) |>
    dplyr::left_join(fits, by = c("unit_id", "month")) |>
    dplyr::mutate(b = dplyr::coalesce(b, 0)) |>
    dplyr::arrange(unit_id, month) |>
    dplyr::group_by(unit_id) |>
    dplyr::mutate(
      b_month = (
        b + dplyr::lag(b, default = dplyr::last(b)) +
          dplyr::lead(b, default = dplyr::first(b))
      ) / 3
    ) |>
    dplyr::ungroup() |>
    dplyr::select(unit_id, month, n, b, b_month, r, p, q)
}

# teleconnections are large-scale, so each district's b_month is averaged
# with its neighbours' (queen contiguity). this damps estimation noise that
# would otherwise attenuate every effect estimated from it downstream
neighbour_smooth <- function(tele, units) {
  use_s2 <- sf::sf_use_s2()

  suppressMessages(sf::sf_use_s2(FALSE))

  on.exit(suppressMessages(sf::sf_use_s2(use_s2)))

  nb <- suppressMessages(sf::st_touches(units))

  pairs <- data.frame(
    unit_id = rep(units$unit_id, lengths(nb) + 1L),
    nb_id = unlist(lapply(seq_along(nb), function(i) {
      units$unit_id[c(i, nb[[i]])]
    }))
  )

  smoothed <- pairs |>
    dplyr::inner_join(
      dplyr::select(tele, nb_id = unit_id, month, b_month),
      by = "nb_id",
      relationship = "many-to-many"
    ) |>
    dplyr::group_by(unit_id, month) |>
    dplyr::summarise(b_smooth = mean(b_month), .groups = "drop")

  dplyr::left_join(tele, smoothed, by = c("unit_id", "month"))
}

target_months <- as.integer(format(target_dates, "%m"))

for (set in names(unit_sets)) {
  cli::cli_alert_info("Unit set {.val {set}}: {nrow(unit_sets[[set]])} units")

  t1 <- Sys.time()

  rain <- lapply(seq_along(chirps_years), function(k) {
    out <- extract_year(unit_sets[[set]], set, chirps_years[k])

    progress_line(
      sprintf("Rainfall per district, %d", chirps_years[k]),
      k, length(chirps_years), t1
    )

    out
  }) |>
    dplyr::bind_rows() |>
    standardise()

  tele <- teleconnect(rain) |>
    neighbour_smooth(unit_sets[[set]])

  # teleconnection over the forecast months: mean b_smooth and how many of
  # those months are individually significant (FDR q < 0.1)
  tele_season <- tele |>
    dplyr::filter(month %in% target_months) |>
    dplyr::group_by(unit_id) |>
    dplyr::summarise(
      tele_season = mean(b_smooth),
      n_sig = sum(q < 0.1, na.rm = TRUE),
      .groups = "drop"
    )

  write_table(rain, sprintf("rain_%s.csv", set))

  write_table(tele, sprintf("tele_%s.csv", set))

  write_table(tele_season, sprintf("tele_season_%s.csv", set))
}

## ---------------------------------------------------------------------------##
# Map --------------------------------------------------------------------------
## ---------------------------------------------------------------------------##

cli::cli_h2("Teleconnection map")

tele_breaks <- c(-Inf, -0.6, -0.3, -0.1, 0.1, 0.3, 0.6, Inf)

tele_labels <- c(
  "< -0.6", "-0.6 to -0.3", "-0.3 to -0.1", "-0.1 to 0.1",
  "0.1 to 0.3", "0.3 to 0.6", "> 0.6"
)

map_data <- unit_sets$africa |>
  simplify_for_map() |>
  dplyr::left_join(
    read_table("tele_season_africa.csv"),
    by = "unit_id"
  ) |>
  dplyr::mutate(
    tele_class = cut(tele_season, tele_breaks, labels = tele_labels),
    tele_class = dplyr::if_else(
      n_sig == 0,
      "No significant signal",
      as.character(tele_class)
    ),
    tele_class = factor(tele_class, c(tele_labels, "No significant signal"))
  )

p <- ggplot2::ggplot(map_data) +
  ggplot2::geom_sf(
    ggplot2::aes(fill = tele_class),
    colour = NA,
    show.legend = TRUE
  ) +
  ggplot2::geom_sf(
    data = country_lines(unit_sets$africa),
    fill = NA,
    colour = ahadi[["grey_text"]],
    linewidth = 0.2
  ) +
  ggplot2::scale_fill_manual(
    values = c(pal_dry_wet, ahadi[["grey"]]),
    drop = FALSE,
    na.value = "white",
    name = "SD of rainfall per 1 \u00b0C RONI"
  ) +
  ggplot2::guides(
    fill = ggplot2::guide_legend(
      nrow = 2,
      override.aes = list(colour = ahadi[["grey"]], linewidth = 0.3)
    )
  ) +
  ggplot2::labs(
    title = "Rainfall shifts caused by El Ni\u00f1o during the forecast months",
    subtitle = paste0(
      "CHIRPS ", min(tele_years), "\u2013", max(tele_years),
      " regressed on RONI, mean of ",
      paste(month.abb[target_months], collapse = ", ")
    ),
    caption = paste(
      "Grey: no forecast month with FDR q < 0.1.",
      "Blue = wetter in El Ni\u00f1o."
    )
  ) +
  map_theme

save_fig(p, "map_teleconnection.png", 8, 8.5)

cli::cli_h1("01 complete")
