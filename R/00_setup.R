#####  africa-enso: El Niño effect on malaria burden - shared setup  #####

# sourced at the top of every R/0x script: parameters, paths, the AHADI
# palette and small helpers. set the environment variable
# ENSO_TEST_MODE=true to run the whole pipeline on the synthetic data written
# by R/99_simulate_test_data.R

## ---------------------------------------------------------------------------##
# Parameters -------------------------------------------------------------------
## ---------------------------------------------------------------------------##

test_mode <- tolower(Sys.getenv("ENSO_TEST_MODE", "false")) == "true"

# forecast being projected; must match africa_enso_vs_pfpr_adm2.R. lead 1 is
# the initialisation month, so 2:6 = Nov 2026 to Mar 2027
init_year <- 2026

init_month <- 10

lead_months <- 2:6

# expected RONI over the target months, from the CPC official outlook
# (update monthly). only used for the empirical cross-check of the forecast
roni_outlook <- c(2.5, 2.5, 2.3, 2.0, 1.6)

# climatology years matching the C3S hindcast period, so observed and
# forecast anomalies share one baseline
clim_years <- 1993:2016

# years used to estimate teleconnections
tele_years <- 1981:2025

# CHIRPS 0.05 degree cells are averaged to 0.25 degrees (factor 5) before
# extraction: teleconnections are large-scale and run time drops ~25-fold
chirps_agg <- 5

# months with less mean rainfall than this (mm) count as dry: no
# standardised anomaly and no rainfall teleconnection
dry_mm <- 10

# lagged months in the response function (0 to max_lag)
max_lag <- 4

# El Niño onsets (October of the developing year); events without surveys
# are skipped
enso_onsets <- as.Date(
  c("1997-10-01", "2009-10-01", "2015-10-01", "2023-10-01")
)

# months around onset that belong to an event (kept out of the baselines)
event_window <- -12:9

# months after onset scored as the event (Nov to Jun)
event_score <- 1:8

# Monte Carlo draws of the response function per forecast centre
n_draws <- 200

# variance inflation for units in countries with few surveys, which borrow
# the pooled effect (transferred across ecologies)
transfer_inflation <- 4

min_surveys_country <- 30

# MAP release and year (as in africa_enso_vs_pfpr_adm2.R); the Pf incidence
# surface of the same release gives baseline cases and the conversion from
# prevalence change to case change
pfpr_dataset_id <- "Malaria__202608_Global_Pf_Parasite_Rate"

pfpr_year <- 2025

# survey points: minimum examined (DHS clusters are small by design), and
# at most this many months of fieldwork
min_examined <- c("MAP" = 20, "DHS/MIS" = 5)

max_survey_months <- 2

# action tier thresholds (z = forecast rainfall anomaly in SD, Nov to Mar)
tier_rules <- list(
  surge_p = 0.5,
  surge_rel = 0.10,
  surge_pfpr = 5,
  watch_pfpr = 5,
  wet_z = 0.5,
  flood_z = 1.0,
  dry_z = -0.5,
  dry_pfpr = 1,
  min_coverage = 0.25
)

## ---------------------------------------------------------------------------##
# Paths ------------------------------------------------------------------------
## ---------------------------------------------------------------------------##

# test outputs never touch real ones
base_dir <- if (test_mode) {
  here::here("outputs", "test")
} else {
  here::here("outputs")
}

# DHS/MIS downloads (03a) and an optional baseline-cases override; licensed
# data, so data/ stays out of git
data_dir <- if (test_mode) {
  here::here("outputs", "test", "data")
} else {
  here::here("data")
}

pfpr_dir <- file.path(base_dir, "enso_pfpr")

burden_dir <- file.path(base_dir, "enso_burden")

paths <- list(
  # written by africa_enso_vs_pfpr_adm2.R
  units = file.path(pfpr_dir, "boundaries", "adm2_africa_cgaz.gpkg"),
  adm2_csv = file.path(pfpr_dir, "adm2_enso_anom_vs_pfpr.csv"),
  c3s = file.path(pfpr_dir, "c3s"),
  pfpr_raster = file.path(
    pfpr_dir, "pfpr", sprintf("pfpr_africa_%d.tif", pfpr_year)
  ),
  pop_raster = file.path(
    pfpr_dir, "worldpop", sprintf("pop_africa_%d.tif", pfpr_year)
  ),
  # DHS/MIS (written by 03a) and an optional baseline override
  dhs_clusters = file.path(data_dir, "dhs_clusters.csv"),
  dhs_cache = file.path(data_dir, "dhs_cache"),
  baseline = file.path(data_dir, "baseline_cases.csv"),
  # written by this pipeline
  pr_surveys = file.path(burden_dir, "observations", "map_pr_africa.csv"),
  inc_raster = file.path(
    burden_dir, "observations", sprintf("pf_incidence_africa_%d.tif", pfpr_year)
  ),
  climate = file.path(burden_dir, "climate"),
  chirps = file.path(burden_dir, "climate", "chirps"),
  tables = file.path(burden_dir, "tables"),
  figures = file.path(burden_dir, "figures")
)

for (d in c(paths[c("climate", "chirps", "tables", "figures")],
  dirname(paths$pr_surveys))) {
  dir.create(d, recursive = TRUE, showWarnings = FALSE)
}

options(timeout = 3600)

## ---------------------------------------------------------------------------##
# AHADI palette ----------------------------------------------------------------
## ---------------------------------------------------------------------------##

ahadi <- c(
  navy = "#0F2333",
  bright_blue = "#5EAADD",
  golden = "#FFC225",
  light_blue = "#AADEE9",
  light_green = "#B3CB72",
  dark_yellow = "#AA9B33",
  grey_blue = "#628DA5",
  grey_light = "#F2F2F3",
  grey = "#DAD9D9",
  grey_text = "#5B5E67"
)

# diverging, dry (dark yellow and its tints) to wet (light blue to navy),
# neutral grey at zero
pal_dry_wet <- c(
  "#AA9B33", "#CDC07A", "#E8E1BC", "#F2F2F3", "#AADEE9", "#5EAADD", "#0F2333"
)

pal_tiers <- c(
  "Surge response" = "#0F2333",
  "Epidemic watch" = "#FFC225",
  "Access protection" = "#5EAADD",
  "Drought window and rebound prep" = "#AA9B33",
  "Routine" = "#E6E6E6",
  "No estimate" = "#FFFFFF"
)

## ---------------------------------------------------------------------------##
# Helpers ----------------------------------------------------------------------
## ---------------------------------------------------------------------------##

# downloads under a temporary name, renamed only once complete
safe_download <- function(url, dest) {
  part <- paste0(dest, ".part")

  ok <- tryCatch(
    utils::download.file(url, part, mode = "wb", quiet = TRUE) == 0,
    error = function(e) FALSE,
    warning = function(w) FALSE
  )

  if (ok) file.rename(part, dest) else unlink(part)

  ok
}

# polygon layer with a character unit_id column (and adm0)
read_units <- function(file, id_col = "unit_id") {
  if (!file.exists(file)) cli::cli_abort("Missing boundary file {.file {file}}")

  units <- sf::st_read(file, quiet = TRUE)

  units$unit_id <- as.character(units[[id_col]])

  if (!"adm0" %in% names(units)) units$adm0 <- "ALL"

  units
}

# CPC Relative Oceanic Niño Index as a monthly series: each 3-month value is
# dated to its centre month (DJF 1998 -> 1998-01, NDJ 1997 -> 1997-12)
read_roni <- function() {
  f <- file.path(paths$climate, "RONI.ascii.txt")

  if (!file.exists(f) && !test_mode) {
    safe_download(
      "https://www.cpc.ncep.noaa.gov/data/indices/RONI.ascii.txt",
      f
    )
  }

  if (!file.exists(f)) cli::cli_abort("Could not get {.file RONI.ascii.txt}")

  raw <- utils::read.table(f, header = TRUE, stringsAsFactors = FALSE)

  is_season <- vapply(raw, function(x) all(grepl("^[A-Z]{3}$", x)), TRUE)

  centre <- stats::setNames(
    1:12,
    c(
      "DJF", "JFM", "FMA", "MAM", "AMJ", "MJJ",
      "JJA", "JAS", "ASO", "SON", "OND", "NDJ"
    )
  )

  # year is the first non-season column, the index the last column
  out <- data.frame(
    date = as.Date(
      sprintf(
        "%d-%02d-01",
        raw[[which(!is_season)[1]]],
        centre[raw[[which(is_season)[1]]]]
      )
    ),
    roni = raw[[ncol(raw)]]
  )

  out$roni[out$roni < -9] <- NA

  if (any(abs(out$roni) > 5, na.rm = TRUE)) {
    cli::cli_abort("RONI values look wrong; check {.file {f}}")
  }

  out
}

# number of days in each month of a first-of-month date vector
days_in_month <- function(d) {
  next_month <- as.Date(format(d + 31, "%Y-%m-01"))

  as.integer(format(next_month - 1, "%d"))
}

# months between two first-of-month dates (b - a)
months_between <- function(a, b) {
  12 * (as.integer(format(b, "%Y")) - as.integer(format(a, "%Y"))) +
    as.integer(format(b, "%m")) - as.integer(format(a, "%m"))
}

# first-of-month dates shifted by k months (k may be negative)
shift_months <- function(d, k) {
  m <- as.integer(format(d, "%m")) + k - 1

  y <- as.integer(format(d, "%Y")) + m %/% 12

  as.Date(sprintf("%d-%02d-01", y, m %% 12 + 1))
}

# forecast target months (first of month)
target_dates <- seq(
  as.Date(sprintf("%d-%02d-01", init_year, init_month)),
  by = "month",
  length.out = max(lead_months)
)[lead_months]

write_table <- function(x, name) {
  readr::write_csv(x, file.path(paths$tables, name), na = "")

  cli::cli_alert_success("Saved {.file {name}}")

  invisible(x)
}

read_table <- function(name) {
  f <- file.path(paths$tables, name)

  if (!file.exists(f)) {
    cli::cli_abort("Missing {.file {name}}; run the earlier script first")
  }

  # ids, country codes and event labels stay character (leading zeros,
  # years read as labels)
  header <- names(readr::read_csv(f, n_max = 0, col_types = readr::cols()))

  as_chr <- intersect(c("unit_id", "adm0", "event"), header)

  readr::read_csv(
    f,
    col_types = do.call(
      readr::cols,
      c(
        stats::setNames(rep(list("c"), length(as_chr)), as_chr),
        list(.default = "?")
      )
    ),
    show_col_types = FALSE
  )
}

map_theme <- ggplot2::theme_void(base_size = 11) +
  ggplot2::theme(
    legend.position = "bottom",
    plot.title = ggplot2::element_text(face = "bold", colour = ahadi[["navy"]]),
    plot.subtitle = ggplot2::element_text(
      colour = ahadi[["grey_text"]],
      margin = ggplot2::margin(b = 8)
    ),
    plot.caption = ggplot2::element_text(colour = ahadi[["grey_text"]]),
    plot.margin = ggplot2::margin(10, 10, 10, 10)
  )

plot_theme <- ggplot2::theme_minimal(base_size = 11) +
  ggplot2::theme(
    legend.position = "bottom",
    panel.grid.minor = ggplot2::element_blank(),
    plot.title = ggplot2::element_text(face = "bold", colour = ahadi[["navy"]]),
    plot.subtitle = ggplot2::element_text(colour = ahadi[["grey_text"]]),
    plot.caption = ggplot2::element_text(colour = ahadi[["grey_text"]])
  )

save_fig <- function(p, name, width, height) {
  ggplot2::ggsave(
    file.path(paths$figures, name),
    p,
    width = width,
    height = height,
    dpi = 300,
    bg = "white"
  )

  cli::cli_alert_success("Saved {.file {name}}")
}

# country outlines for maps
country_lines <- function(units) {
  use_s2 <- sf::sf_use_s2()

  suppressMessages(sf::sf_use_s2(FALSE))

  on.exit(suppressMessages(sf::sf_use_s2(use_s2)))

  units |>
    dplyr::group_by(adm0) |>
    dplyr::summarise(.groups = "drop") |>
    suppressMessages()
}
