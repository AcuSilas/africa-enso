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

# 03a skips DHS files your project was not approved for on earlier runs (it
# lists them in dhs_cache/unavailable.csv); set TRUE once DHS approves more
# countries, so it tries them again
dhs_recheck_unavailable <- FALSE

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

# folder holding the CHIRPS v3.0 monthly tifs downloaded with
# sntutils::download_chirps(version = "3.0"); point it at your own download
# folder, e.g. here::here("data", "chirps_v3")
chirps_dir <- paths$chirps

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

# the rainfall anomaly classes every hazard map in this pipeline shares.
# 02 maps the season mean, 09 and 17 the largest forecast month, and those
# are genuinely different fields; but the cut-points, the labels, the
# palette and the rule for what is not shown have to be the same in all of
# them, or two maps of the same forecast read differently for a reason the
# audience cannot see. they lived in three copies until they drifted
z_breaks <- c(-Inf, -1, -0.5, -0.25, 0.25, 0.5, 1, Inf)

z_labels <- c(
  "Much drier", "Drier", "Slightly drier", "Near normal",
  "Slightly wetter", "Wetter", "Much wetter"
)

pal_z <- stats::setNames(
  c(pal_dry_wet, ahadi[["grey"]], "#FFFFFF"),
  c(z_labels, "Low confidence", "Dry season or no estimate")
)

# a district is coloured only where the forecast is worth reading. pass
# the confidence column to grey out the districts that do not clear it;
# leave it out for a diagnostic that is meant to show the raw field
#
# near normal beats Low confidence, and that ordering matters. both
# confidence rules require |z| of at least 0.25 to reach Medium, which is
# exactly the near-normal band, so every near-normal district was being
# greyed as "we cannot tell" when what the forecast says is "not much
# happens here". those are different claims, and the second is the one
# the model is making. grey is left for districts whose signal is large
# enough to act on but whose centres disagree or whose skill is too low
hazard_class <- function(z, confidence = NULL) {
  cls <- as.character(cut(z, z_breaks, labels = z_labels))

  cls <- if (is.null(confidence)) {
    dplyr::coalesce(cls, "Dry season or no estimate")
  } else {
    dplyr::case_when(
      is.na(cls) ~ "Dry season or no estimate",
      confidence %in% c("Outside the rainfall season", NA) ~
        "Dry season or no estimate",
      cls == "Near normal" ~ "Near normal",
      confidence == "Low" ~ "Low confidence",
      TRUE ~ cls
    )
  }

  factor(cls, names(pal_z))
}

# vector groups, shared by the thermal curves in 07 and the rainfall
# against thermal suitability quadrant in 16
pal_vectors <- c(
  "An. gambiae / coluzzii" = "#0F2333",
  "An. arabiensis" = "#FFC225",
  "An. funestus group" = "#5EAADD",
  "An. nili / moucheti" = "#B3CB72",
  "An. melas / merus" = "#628DA5",
  "No records nearby" = "#8C9096"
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

# downloads under a temporary name, renamed only once complete; on failure
# returns FALSE with the error message in attr(, "msg")
safe_download <- function(url, dest) {
  part <- paste0(dest, ".part")

  res <- tryCatch(
    utils::download.file(url, part, mode = "wb", quiet = TRUE),
    error = function(e) conditionMessage(e),
    warning = function(w) conditionMessage(w)
  )

  ok <- is.numeric(res) && res == 0

  if (ok) file.rename(part, dest) else unlink(part)

  structure(ok, msg = if (ok) NULL else as.character(res))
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

# one status line: items done of total, time elapsed and a simple estimate
# of time left at the pace so far
progress_line <- function(label, done, total, t0) {
  elapsed <- as.numeric(difftime(Sys.time(), t0, units = "secs"))

  left <- if (done > 0) elapsed / done * (total - done) else NA_real_

  fmt <- function(x) {
    if (is.na(x)) return("?")

    if (x < 60) return(sprintf("%.0fs", x))

    if (x < 3600) return(sprintf("%.0fm", x / 60))

    sprintf("%.1fh", x / 3600)
  }

  # built as one string: cli keeps line breaks inside messages
  msg <- sprintf(
    "%s: %d/%d (%d%%), %s elapsed, ~%s left",
    label, done, total, round(100 * done / total), fmt(elapsed), fmt(left)
  )

  cli::cli_alert_success(msg)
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

  # every row is used to guess the remaining columns. a column empty for
  # its first thousand rows, which happens whenever a series starts later
  # than the table does, is otherwise typed as logical and all of its real
  # values are dropped, with a parsing note rather than an error
  readr::read_csv(
    f,
    col_types = do.call(
      readr::cols,
      c(
        stats::setNames(rep(list("c"), length(as_chr)), as_chr),
        list(.default = "?")
      )
    ),
    guess_max = Inf,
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

# map-ready polygons: planar geometry (s2 off), repaired, simplified. as in
# africa_enso_vs_pfpr_adm2.R; with s2 on, geoBoundaries polygons that hold
# duplicate vertices stop sf::st_simplify()
simplify_for_map <- function(units) {
  use_s2 <- sf::sf_use_s2()

  suppressMessages(sf::sf_use_s2(FALSE))

  on.exit(suppressMessages(sf::sf_use_s2(use_s2)))

  units |>
    sf::st_make_valid() |>
    sf::st_simplify(preserveTopology = TRUE, dTolerance = 0.01) |>
    suppressWarnings() |>
    suppressMessages()
}

# country outlines for maps, dissolved from full-detail districts (as in
# africa_enso_vs_pfpr_adm2.R) and simplified afterwards. gaps between
# district polygons survive the dissolve as small holes, which draw as stray
# dashes inside countries, so only each polygon's outer ring is kept
country_lines <- function(units) {
  use_s2 <- sf::sf_use_s2()

  suppressMessages(sf::sf_use_s2(FALSE))

  on.exit(suppressMessages(sf::sf_use_s2(use_s2)))

  outer_ring <- function(g) {
    if (inherits(g, "POLYGON")) return(sf::st_polygon(g[1]))

    sf::st_multipolygon(lapply(g, function(p) p[1]))
  }

  out <- units |>
    sf::st_make_valid() |>
    dplyr::group_by(adm0) |>
    dplyr::summarise(.groups = "drop") |>
    sf::st_collection_extract("POLYGON") |>
    suppressMessages() |>
    suppressWarnings()

  sf::st_geometry(out) <- sf::st_sfc(
    lapply(sf::st_geometry(out), outer_ring),
    crs = sf::st_crs(out)
  )

  out |>
    sf::st_simplify(preserveTopology = TRUE, dTolerance = 0.01) |>
    suppressWarnings()
}
