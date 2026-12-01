#####  07 · What the forecast means for the mosquitoes that are there  #####

cli::cli_h1("07 Thermal suitability and vector ecology by unit")

source(here::here("R", "00_setup.R"))

# inputs : adm2_enso_anom_vs_pfpr.csv (forecast rainfall and temperature
#          anomalies per unit and month), hazard_africa.csv (02),
#          tiers.csv (05), the Africa ADM2 layer, the WorldPop mosaic,
#          WorldClim 2.1 monthly mean temperature normals (downloaded
#          once), MAP vector occurrence points (malariaAtlas::getVecOcc)
# outputs: entomology_units.csv   per unit: baseline and forecast
#                                 temperature, thermal suitability for
#                                 An. gambiae and An. stephensi, the
#                                 dominant local vector group and a
#                                 combined rainfall x temperature reading
#          entomology_focus.csv   the same for flagged districts only
#          fig_thermal_curves.png, map_thermal_suitability.png,
# the rainfall against thermal suitability quadrant moved to 16. it needs
# the largest forecast month and the v2 tiers, and 07 runs before both
#
# 02 gives the rainfall side of the hazard. this script adds the side a
# rainfall anomaly cannot carry: whether the forecast temperature moves a
# district towards or past the temperature at which its own vectors
# transmit best, and which vector that is. rainfall and temperature are
# read together, because the same wet anomaly means different things to a
# mosquito breeding in sunlit rain pools and to one breeding in permanent
# vegetated water

## ---------------------------------------------------------------------------##
# Parameters -------------------------------------------------------------------
## ---------------------------------------------------------------------------##

# thermal limits and optimum of the transmission suitability metric S(T) of
# Villena, Ryan, Murdock & Johnson (2022) Ecology 103(8), posterior median
# range: An. gambiae with P. falciparum 19.1-30.1 C, An. stephensi with
# P. falciparum 15.3-37.2 C, both peaking at about 25 C. the older
# Mordecai et al. (2013) curve used by Ryan et al. (2015) is 17-34 C with
# the same 25 C optimum, and is kept as a sensitivity case
thermal_limits <- list(
  "An. gambiae" = c(tmin = 19.1, topt = 25.0, tmax = 30.1),
  "An. stephensi" = c(tmin = 15.3, topt = 25.0, tmax = 37.2),
  "Mordecai 2013" = c(tmin = 17.0, topt = 25.0, tmax = 34.0)
)

# a change in relative suitability smaller than this counts as no thermal
# signal either way
ds_small <- 0.02

# the bounding box of africa_enso_vs_pfpr_adm2.R, in N, W, S, E order, so
# the rasters here are cropped to the same extent as the forecast and
# population layers
africa_area <- c(38, -26, -36, 60)

# countries with published detections of invasive An. stephensi in Africa,
# with the year of the first report. a contextual country flag only, never
# a within-country distribution: MAP's vector occurrence release (201201)
# predates the invasion entirely, so stephensi cannot come from the same
# source as the other species. published years differ by a year or two for
# SDN, KEN, GHA and ERI, and the list grows; replace it from the WHO
# An. stephensi threat map before each run
stephensi_first_report <- c(
  DJI = 2012, ETH = 2016, SDN = 2016, SOM = 2019,
  NGA = 2020, KEN = 2022, GHA = 2022, ERI = 2022
)

# WorldClim 2.1 monthly mean temperature normals, 5 arc-minutes (~9 km).
# these are 1970-2000 normals while the C3S anomalies are against
# 1993-2016, so absolute temperatures here are low by roughly the warming
# between the two baselines (about half a degree over Africa). replacing
# them with ERA5 1993-2016 normals removes that offset
wc_url <- paste0(
  "https://geodata.ucdavis.edu/climate/worldclim/2_1/base/wc2.1_5m_tavg.zip"
)

wc_dir <- file.path(paths$climate, "worldclim")

occ_file <- file.path(
  dirname(paths$pr_surveys), "map_vector_occurrence_africa.csv"
)

dir.create(wc_dir, recursive = TRUE, showWarnings = FALSE)

## ---------------------------------------------------------------------------##
# Thermal suitability ----------------------------------------------------------
## ---------------------------------------------------------------------------##

# a unimodal kernel pinned to the three published temperatures: zero at the
# limits, one at the optimum. S(T) = (T - tmin)^a (tmax - T)^b, whose peak
# sits at (a tmax + b tmin) / (a + b), so b is set from a to put the peak on
# topt. the published S(T) is a composite of seven fitted traits; this keeps
# its limits, optimum and asymmetry without claiming its exact shape
suitability <- function(t, lim, a = 2) {
  b <- a * (lim[["tmax"]] - lim[["topt"]]) / (lim[["topt"]] - lim[["tmin"]])

  peak <- (lim[["topt"]] - lim[["tmin"]])^a * (lim[["tmax"]] - lim[["topt"]])^b

  s <- (t - lim[["tmin"]])^a * (lim[["tmax"]] - t)^b / peak

  dplyr::if_else(t > lim[["tmin"]] & t < lim[["tmax"]], s, 0)
}

## ---------------------------------------------------------------------------##
# Baseline temperature by unit -------------------------------------------------
## ---------------------------------------------------------------------------##

cli::cli_h2("WorldClim temperature normals")

wc_zip <- file.path(wc_dir, basename(wc_url))

wc_tifs <- file.path(
  wc_dir, sprintf("wc2.1_5m_tavg_%02d.tif", as.integer(format(target_dates, "%m")))
)

if (!all(file.exists(wc_tifs))) {
  if (!file.exists(wc_zip)) {
    cli::cli_alert_info("Downloading WorldClim 5m monthly mean temperature")

    ok <- safe_download(wc_url, wc_zip)

    if (!ok) cli::cli_abort("WorldClim download failed: {attr(ok, 'msg')}")
  }

  utils::unzip(wc_zip, exdir = wc_dir)
}

units <- read_units(paths$units, "adm2_id")

tavg <- terra::rast(wc_tifs)

names(tavg) <- format(target_dates, "%Y-%m")

tavg <- terra::crop(
  tavg,
  terra::ext(africa_area[2], africa_area[4], africa_area[3], africa_area[1])
)

# people, not hectares: a highland district's population sits in its valleys,
# so the 1 km WorldPop counts are summed onto the WorldClim grid and used as
# weights. summing (not resampling) keeps the population total right
cli::cli_alert_info("Population-weighting the normals")

pop <- terra::rast(paths$pop_raster)

pop_wc <- terra::resample(pop, tavg[[1]], method = "sum")

pop_wc <- terra::ifel(is.na(pop_wc), 0, pop_wc)

t_base <- exactextractr::exact_extract(
  tavg,
  units,
  "weighted_mean",
  weights = pop_wc,
  default_weight = 0,
  progress = FALSE
)

# districts with no people in any cell fall back on the area mean
t_area <- exactextractr::exact_extract(tavg, units, "mean", progress = FALSE)

t_base <- as.data.frame(t_base)

names(t_base) <- format(target_dates, "%Y-%m")

t_area <- as.data.frame(t_area)

names(t_area) <- format(target_dates, "%Y-%m")

for (j in names(t_base)) {
  t_base[[j]] <- dplyr::coalesce(t_base[[j]], t_area[[j]])
}

t_base$unit_id <- units$unit_id

t_base <- tidyr::pivot_longer(
  t_base,
  -unit_id,
  names_to = "month_label",
  values_to = "t_base"
)

cli::cli_alert_success(
  "Baseline temperature for {dplyr::n_distinct(t_base$unit_id)} units"
)

## ---------------------------------------------------------------------------##
# Forecast temperature by unit -------------------------------------------------
## ---------------------------------------------------------------------------##

cli::cli_h2("Forecast temperature")

adm2 <- readr::read_csv(
  paths$adm2_csv,
  col_types = readr::cols(adm2_id = "c", adm0 = "c", .default = "?"),
  show_col_types = FALSE
) |>
  dplyr::rename(unit_id = adm2_id)

temp_cols <- paste0(
  "temp_anom_",
  tolower(month.abb[as.integer(format(target_dates, "%m"))]),
  "_",
  format(target_dates, "%Y")
)

if (!all(temp_cols %in% names(adm2))) {
  cli::cli_abort("No temperature anomaly columns in {.file {paths$adm2_csv}}")
}

t_anom <- adm2 |>
  dplyr::select(unit_id, dplyr::all_of(temp_cols)) |>
  tidyr::pivot_longer(-unit_id, names_to = "col", values_to = "t_anom") |>
  dplyr::mutate(month_label = format(target_dates, "%Y-%m")[match(col, temp_cols)]) |>
  dplyr::select(unit_id, month_label, t_anom)

# one row per unit and forecast month: where the district sits on the
# suitability curve now, and where the forecast puts it
monthly <- t_base |>
  dplyr::inner_join(t_anom, by = c("unit_id", "month_label")) |>
  dplyr::mutate(
    t_fc = t_base + t_anom,
    s_gam_base = suitability(t_base, thermal_limits[["An. gambiae"]]),
    s_gam_fc = suitability(t_fc, thermal_limits[["An. gambiae"]]),
    s_ste_base = suitability(t_base, thermal_limits[["An. stephensi"]]),
    s_ste_fc = suitability(t_fc, thermal_limits[["An. stephensi"]])
  )

seasonal <- monthly |>
  dplyr::group_by(unit_id) |>
  dplyr::summarise(
    t_base = mean(t_base),
    t_fc = mean(t_fc),
    t_anom = mean(t_anom),
    dplyr::across(dplyr::starts_with("s_"), mean),
    .groups = "drop"
  ) |>
  dplyr::mutate(
    ds_gam = s_gam_fc - s_gam_base,
    ds_ste = s_ste_fc - s_ste_base
  )

cli::cli_alert_info(
  "Season mean temperature anomaly {round(mean(seasonal$t_anom, na.rm = TRUE), 2)} C;
  suitability up in {sum(seasonal$ds_gam > ds_small, na.rm = TRUE)} units,
  down in {sum(seasonal$ds_gam < -ds_small, na.rm = TRUE)}"
)

## ---------------------------------------------------------------------------##
# Which vector is there --------------------------------------------------------
## ---------------------------------------------------------------------------##

cli::cli_h2("Dominant vector group")

if (!file.exists(occ_file)) {
  cli::cli_alert_info("Downloading MAP vector occurrence points for Africa")

  malariaAtlas::getVecOcc(continent = "Africa") |>
    as.data.frame() |>
    dplyr::select(
      dplyr::any_of(
        c("latitude", "longitude", "country", "species_plain", "year_start")
      )
    ) |>
    readr::write_csv(occ_file)
}

occ <- readr::read_csv(occ_file, show_col_types = FALSE) |>
  dplyr::filter(!is.na(latitude), !is.na(longitude)) |>
  dplyr::mutate(
    group = dplyr::case_when(
      grepl("arabiensis", species_plain) ~ "An. arabiensis",
      grepl("melas|merus", species_plain) ~ "An. melas / merus",
      grepl("gambiae|coluzzii", species_plain) ~ "An. gambiae / coluzzii",
      grepl("funestus", species_plain) ~ "An. funestus group",
      grepl("nili|moucheti", species_plain) ~ "An. nili / moucheti",
      TRUE ~ "Other"
    )
  ) |>
  dplyr::filter(group != "Other")

cli::cli_alert_info(
  "{nrow(occ)} occurrence records,
  {dplyr::n_distinct(occ$group)} groups"
)

# occurrence records are collection sites, not a distribution model: they
# are counted on a 0.5 degree grid and smoothed over a 3.5 degree window, so
# each district gets the mix of species recorded in its neighbourhood rather
# than a presence or absence claim for the district itself
grid <- terra::rast(
  xmin = africa_area[2], xmax = africa_area[4],
  ymin = africa_area[3], ymax = africa_area[1],
  resolution = 0.5,
  crs = "EPSG:4326"
)

occ_groups <- sort(unique(occ$group))

counts <- lapply(occ_groups, function(g) {
  pts <- as.matrix(occ[occ$group == g, c("longitude", "latitude")])

  r <- terra::rasterize(pts, grid, fun = "length", background = 0)

  terra::focal(r, w = 7, fun = "sum", na.rm = TRUE)
})

counts <- terra::rast(counts)

names(counts) <- occ_groups

total <- sum(counts)

shares <- terra::ifel(total > 0, counts / total, NA)

names(shares) <- occ_groups

vec_share <- exactextractr::exact_extract(
  shares, units, "mean", progress = FALSE
) |>
  as.data.frame()

names(vec_share) <- occ_groups

vec_share$unit_id <- units$unit_id

vec_share$n_records <- exactextractr::exact_extract(
  total, units, "mean", progress = FALSE
)

vectors <- vec_share |>
  tidyr::pivot_longer(
    dplyr::all_of(occ_groups),
    names_to = "vector_group",
    values_to = "share"
  ) |>
  dplyr::group_by(unit_id) |>
  dplyr::slice_max(share, n = 1, with_ties = FALSE) |>
  dplyr::ungroup() |>
  dplyr::mutate(
    vector_group = dplyr::if_else(
      is.na(share) | n_records < 1, "No records nearby", vector_group
    ),
    vector_share = share
  ) |>
  dplyr::select(unit_id, vector_group, vector_share, n_records)

cli::cli_alert_info(
  "Dominant group: {paste(names(table(vectors$vector_group)),
  table(vectors$vector_group), collapse = ', ')}"
)

## ---------------------------------------------------------------------------##
# Rainfall and temperature read together ---------------------------------------
## ---------------------------------------------------------------------------##

cli::cli_h2("Combined reading")

hazard <- read_table("hazard_africa.csv")

tiers <- read_table("tiers.csv") |>
  dplyr::select(unit_id, tier, excess_rel, p_exceed)

ento <- hazard |>
  dplyr::select(
    unit_id, adm0, adm2, pop_sum, pfpr_pct, pfpr_pop_coverage, z_season,
    confidence
  ) |>
  dplyr::left_join(seasonal, by = "unit_id") |>
  dplyr::left_join(vectors, by = "unit_id") |>
  dplyr::left_join(tiers, by = "unit_id") |>
  dplyr::mutate(
    stephensi_country = adm0 %in% names(stephensi_first_report),
    rain_signal = dplyr::case_when(
      is.na(z_season) ~ "No rainfall estimate",
      z_season >= 0.5 ~ "Wetter",
      z_season <= -0.5 ~ "Drier",
      TRUE ~ "Near normal"
    ),
    temp_signal = dplyr::case_when(
      is.na(ds_gam) ~ "No temperature estimate",
      ds_gam > ds_small ~ "Warming towards optimum",
      ds_gam < -ds_small ~ "Warming past optimum",
      TRUE ~ "Little thermal change"
    ),
    # the two hazards read together. a wet anomaly needs warmth to become
    # transmission, and warmth only helps below the optimum
    signal = dplyr::case_when(
      rain_signal == "Wetter" & temp_signal == "Warming towards optimum" ~
        "Wetter and warming into the window",
      rain_signal == "Wetter" & temp_signal == "Warming past optimum" ~
        "Wetter but too hot to gain",
      rain_signal == "Wetter" ~ "Wetter, temperature neutral",
      rain_signal == "Drier" & temp_signal == "Warming towards optimum" ~
        "Drier but warming into the window",
      rain_signal == "Drier" ~ "Drier, temperature neutral or adverse",
      temp_signal == "Warming towards optimum" ~
        "Rain near normal, warming into the window",
      TRUE ~ "No clear signal"
    )
  )

write_table(ento, "entomology_units.csv")

# the districts a response plan would actually look at: anything the tiers
# flagged, plus high-burden districts with a clear rainfall signal
focus <- ento |>
  dplyr::filter(
    !is.na(z_season),
    !is.na(ds_gam),
    tier %in% c(
      "Surge response", "Epidemic watch", "Access protection",
      "Drought window and rebound prep"
    ) |
      (pfpr_pct >= 25 & abs(z_season) >= 0.5)
  ) |>
  dplyr::arrange(dplyr::desc(pop_sum))

write_table(focus, "entomology_focus.csv")

cli::cli_alert_info(
  "{nrow(focus)} focus districts,
  {round(sum(focus$pop_sum, na.rm = TRUE) / 1e6, 1)}M people"
)

by_signal <- focus |>
  dplyr::group_by(signal, vector_group) |>
  dplyr::summarise(
    units = dplyr::n(),
    people_m = round(sum(pop_sum, na.rm = TRUE) / 1e6, 2),
    median_pfpr = round(stats::median(pfpr_pct, na.rm = TRUE), 1),
    .groups = "drop"
  ) |>
  dplyr::arrange(dplyr::desc(people_m))

write_table(by_signal, "entomology_by_signal.csv")

print(as.data.frame(by_signal), row.names = FALSE)

cli::cli_h1("07 tables complete")

## ---------------------------------------------------------------------------##
# Where each district sits on the curve ----------------------------------------
## ---------------------------------------------------------------------------##

cli::cli_h2("Thermal curve figure")

curve <- lapply(c("An. gambiae", "An. stephensi"), function(s) {
  data.frame(
    species = s,
    t = seq(12, 42, by = 0.05),
    s = suitability(seq(12, 42, by = 0.05), thermal_limits[[s]])
  )
}) |>
  dplyr::bind_rows() |>
  dplyr::mutate(species = factor(species, c("An. gambiae", "An. stephensi")))

focus_fig <- focus |>
  dplyr::mutate(
    panel = dplyr::if_else(
      tier %in% c("Routine", "No estimate") | is.na(tier),
      "High burden, clear rainfall signal",
      as.character(tier)
    ),
    panel = factor(
      panel,
      c(
        "Epidemic watch", "Drought window and rebound prep",
        "Access protection", "Surge response",
        "High burden, clear rainfall signal"
      )
    )
  ) |>
  dplyr::filter(!is.na(panel))

# pal_vectors comes from 00_setup.R

p_curve <- ggplot2::ggplot() +
  ggplot2::geom_vline(
    xintercept = 25,
    colour = ahadi[["grey"]],
    linetype = "dashed"
  ) +
  ggplot2::geom_line(
    data = curve,
    ggplot2::aes(t, s, linetype = species),
    colour = ahadi[["navy"]],
    linewidth = 0.6
  ) +
  ggplot2::geom_segment(
    data = focus_fig,
    ggplot2::aes(
      x = t_base, xend = t_fc, y = s_gam_base, yend = s_gam_fc,
      colour = vector_group
    ),
    arrow = grid::arrow(length = grid::unit(0.045, "in"), type = "closed"),
    linewidth = 0.45,
    alpha = 0.75
  ) +
  ggplot2::scale_linetype_manual(
    values = c("An. gambiae" = "solid", "An. stephensi" = "22"),
    name = "Thermal suitability"
  ) +
  ggplot2::scale_colour_manual(
    values = pal_vectors,
    name = "Vector group recorded nearby"
  ) +
  ggplot2::scale_x_continuous(
    limits = c(14, 36),
    breaks = seq(14, 36, 4),
    labels = function(x) paste0(x, "°C")
  ) +
  ggplot2::facet_wrap(~panel, ncol = 2) +
  ggplot2::guides(
    colour = ggplot2::guide_legend(nrow = 2, override.aes = list(alpha = 1)),
    linetype = ggplot2::guide_legend(nrow = 2)
  ) +
  ggplot2::labs(
    title = "Relative Transmission Suitability",
    subtitle = "Based on Forecasted Temperatures",
    x = "Mean air temperature",
    y = "Relative transmission suitability",
    caption = paste0(
      "Each arrow is one flagged district, from its population-weighted ",
      format(min(target_dates), "%b"), "-",
      format(max(target_dates), "%b"),
      " normal to that normal plus the forecast anomaly"
    )
  ) +
  plot_theme +
  ggplot2::theme(
    strip.text = ggplot2::element_text(
      face = "bold", colour = ahadi[["navy"]], hjust = 0
    ),
    legend.box = "vertical",
    legend.spacing.y = grid::unit(0, "pt")
  )

save_fig(p_curve, "fig_thermal_curves.png", 9, 7.5)

## ---------------------------------------------------------------------------##
# Map of the thermal signal ----------------------------------------------------
## ---------------------------------------------------------------------------##

cli::cli_h2("Thermal suitability map")

ds_breaks <- c(-Inf, -0.10, -0.02, 0.02, 0.10, Inf)

ds_labels <- c(
  "Very Low", "Low", "No change",
  "High", "Very High"
)

pal_ds <- c(
  "Very Low" = "#5EAADD",
  "Low" = "#AADEE9",
  "No change" = "#F2F2F3",
  "High" = "#FFC225",
  "Very High" = "#AA9B33",
  "Outside P. falciparum limits" = "#FFFFFF"
)

map_base <- simplify_for_map(units)

# a temperature that suits a mosquito means nothing where the parasite does
# not circulate, so districts with no PfPR estimate are left blank rather
# than shaded: most of the Sahara would otherwise read as a large gain
in_limits <- ento$unit_id[!is.na(ento$pfpr_pct)]

# the districts where the two windows part company: An. gambiae effectively
# out of range at the forecast temperature while An. stephensi is still
# well inside it. they sit at both ends, highlands too cool for gambiae and
# lowlands too hot for it
hold <- ento |>
  dplyr::filter(
    unit_id %in% in_limits, s_gam_fc < 0.10, s_ste_fc >= 0.50
  )

cli::cli_alert_info(
  "An. gambiae out of window but An. stephensi suitable in {nrow(hold)}
  districts, {round(sum(hold$pop_sum, na.rm = TRUE) / 1e6, 1)}M people
  ({sum(hold$stephensi_country)} of them where stephensi is already reported)"
)

map_ds <- dplyr::bind_rows(
  dplyr::mutate(
    dplyr::select(ento, unit_id, ds = ds_gam),
    species = "An. gambiae (19.1–30.1 °C)"
  ),
  dplyr::mutate(
    dplyr::select(ento, unit_id, ds = ds_ste),
    species = "An. stephensi, invasive (15.3–37.2 °C)"
  )
) |>
  dplyr::mutate(ds = dplyr::if_else(unit_id %in% in_limits, ds, NA_real_)) |>
  dplyr::mutate(
    ds_class = as.character(cut(ds, ds_breaks, labels = ds_labels)),
    ds_class = factor(
      dplyr::coalesce(ds_class, "Outside P. falciparum limits"), names(pal_ds)
    )
  )

map_data <- map_base |>
  dplyr::select(unit_id) |>
  dplyr::right_join(map_ds, by = "unit_id")

p_map <- ggplot2::ggplot(map_data) +
  ggplot2::geom_sf(ggplot2::aes(fill = ds_class), colour = NA) +
  ggplot2::geom_sf(
    data = country_lines(units),
    fill = NA,
    colour = ahadi[["grey_text"]],
    linewidth = 0.15
  ) +
  ggplot2::scale_fill_manual(values = pal_ds, drop = FALSE, name = NULL) +
  ggplot2::facet_wrap(~species, nrow = 1) +
  ggplot2::guides(
    fill = ggplot2::guide_legend(
      nrow = 1,
      override.aes = list(colour = ahadi[["grey"]], linewidth = 0.3)
    )
  ) +
  ggplot2::labs(
    title = paste0(
      "Change in relative suitability, ",
      format(min(target_dates), "%b %Y"), " to ",
      format(max(target_dates), "%b %Y")),
    subtitle ="At each district's population-weighted temperature"
    # caption = paste0(
    #   "The same warming gains suitability in the highlands and loses it in",
    #   " already-hot lowlands.\nAn. stephensi's window is wider at both ends:",
    #   " in ", nrow(hold), " districts (",
    #   round(sum(hold$pop_sum, na.rm = TRUE) / 1e6, 1),
    #   "M people) An. gambiae falls out of range at the forecast",
    #   "\ntemperature while An. stephensi stays suitable."
    # )
  ) +
  map_theme +
  ggplot2::theme(
    strip.text = ggplot2::element_text(face = "bold", colour = ahadi[["navy"]])
  )

save_fig(p_map, "map_thermal_suitability.png", 10, 6.5)

cli::cli_h1("07 complete")
