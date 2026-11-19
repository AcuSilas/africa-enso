#####  01 · ENSO teleconnections: where El Niño moves local rainfall  #####

cli::cli_h1("01 ENSO rainfall teleconnections by unit")

source(here::here("R", "00_setup.R"))

# inputs : CHIRPS v2.0 Africa monthly rainfall, CPC RONI, the Africa ADM2
#          layer
# outputs: rain_<set>.csv  monthly rainfall, climatology and anomaly z
#          tele_<set>.csv  rainfall change in SD per 1 degree C of RONI, per
#                          unit and calendar month (b), smoothed over
#                          months (b_month) and neighbours (b_smooth)
#          tele_season_<set>.csv, map_teleconnection.png

## ---------------------------------------------------------------------------##
# CHIRPS monthly rainfall ------------------------------------------------------
## ---------------------------------------------------------------------------##

cli::cli_h2("CHIRPS monthly rainfall")

chirps_url <- paste0(
  "https://data.chc.ucsb.edu/products/CHIRPS-2.0/africa_monthly/tifs/"
)

months_all <- seq(
  as.Date(sprintf("%d-01-01", min(tele_years))),
  as.Date(sprintf("%d-12-01", max(tele_years))),
  by = "month"
)

chirps_file <- function(d) {
  file.path(paths$chirps, sprintf("chirps-v2.0.%s.tif.gz", format(d, "%Y.%m")))
}

missing <- months_all[!file.exists(chirps_file(months_all))]

if (length(missing) > 0 && !test_mode) {
  cli::cli_alert_info(
    "Downloading {length(missing)} CHIRPS month{?s} (~3 MB each)"
  )

  for (i in seq_along(missing)) {
    safe_download(
      paste0(chirps_url, basename(chirps_file(missing[i]))),
      chirps_file(missing[i])
    )
  }
}

available <- months_all[file.exists(chirps_file(months_all))]

if (length(available) < length(months_all)) {
  cli::cli_alert_warning(
    "{length(months_all) - length(available)} CHIRPS month{?s} unavailable;
    they are left out"
  )
}

## ---------------------------------------------------------------------------##
# Rainfall per unit ------------------------------------------------------------
## ---------------------------------------------------------------------------##

cli::cli_h2("Rainfall per unit")

unit_sets <- list(africa = read_units(paths$units, "adm2_id"))

# one year at a time keeps memory flat; each year is cached
extract_year <- function(units, set, yr) {
  f <- file.path(paths$climate, sprintf("chirps_%s_%d.csv", set, yr))

  if (file.exists(f)) {
    return(readr::read_csv(f, col_types = "cDd", progress = FALSE))
  }

  d <- available[as.integer(format(available, "%Y")) == yr]

  if (length(d) == 0) return(NULL)

  r <- terra::rast(paste0("/vsigzip/", chirps_file(d))) |>
    terra::classify(cbind(-Inf, -1, NA))

  names(r) <- format(d, "m%Y_%m")

  if (chirps_agg > 1) {
    r <- terra::aggregate(r, fact = chirps_agg, fun = "mean", na.rm = TRUE)
  }

  v <- exactextractr::exact_extract(r, units, "mean", progress = FALSE)

  out <- data.frame(
    unit_id = rep(units$unit_id, times = length(d)),
    date = rep(d, each = nrow(units)),
    rain_mm = unlist(v, use.names = FALSE)
  )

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

  rain <- lapply(
    sort(unique(as.integer(format(available, "%Y")))),
    function(yr) extract_year(unit_sets[[set]], set, yr)
  ) |>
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
  sf::st_simplify(preserveTopology = TRUE, dTolerance = 0.01) |>
  suppressWarnings() |>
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
    title = "Where El Ni\u00f1o shifts rainfall during the forecast months",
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
