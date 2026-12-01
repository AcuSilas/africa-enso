#####  11 · A process model of transmission potential, month by month  #####

cli::cli_h1("11 Mechanistic transmission potential by unit")

source(here::here("R", "00_setup.R"))

# inputs : hazard_monthly_africa.csv (09), rain_africa.csv (01), the ADM2
#          table's temperature anomalies, WorldClim normals and the
#          WorldPop mosaic read as in 07
# outputs: process_units.csv     per unit and month: transmission
#                                potential under the climatology and under
#                                the forecast, and the two separately for
#                                temperature alone and rainfall alone
#          process_season.csv    per unit, the season summary
#          map_process_change.png, fig_process_components.png
#
# 03b asks the surveys what an anomaly did to prevalence and gets an
# answer that does not survive its own hindcast. this script asks the
# mosquito instead. nothing here is fitted to African prevalence data: the
# temperature terms are laboratory relationships for gonotrophic cycle,
# sporogony and adult survival, and the water term is a two-parameter
# bucket. it therefore carries a sign and an order of magnitude that the
# regression cannot supply, and no claim to local calibration
#
# the temperature terms use monthly means, which ignores the daily swing.
# at the cool and hot ends that swing changes development and survival in
# ways a mean cannot represent, so highland gains and lowland losses here
# are the direction of the effect rather than its size

## ---------------------------------------------------------------------------##
# Parameters -------------------------------------------------------------------
## ---------------------------------------------------------------------------##

# Detinova's degree-day relationships: days per gonotrophic cycle and days
# for P. falciparum sporogony, both undefined below their base temperature
gono_dd <- 36.5

gono_base <- 9.9

eip_dd <- 111

eip_base <- 18

# Martens' second survival relationship: expected adult lifespan in days as
# a quadratic in temperature, converted to a daily survival probability
martens <- c(-4.4, 1.31, -0.03)

# the water bucket. a month keeps this share of the previous month's
# standing water, and habitat saturates at half its maximum when the store
# reaches hab_half millimetres
water_decay <- 0.5

hab_half <- 120

# larvae take about a month to become biting adults
habitat_lag <- 1

# months the climatology is spun up over before the forecast window, so the
# water store does not start empty
spinup <- 6

africa_area <- c(38, -26, -36, 60)

wc_dir <- file.path(paths$climate, "worldclim")

## ---------------------------------------------------------------------------##
# Temperature terms ------------------------------------------------------------
## ---------------------------------------------------------------------------##

# days per gonotrophic cycle, so the biting rate is its reciprocal
biting_rate <- function(t) {
  g <- gono_dd / pmax(t - gono_base, 0.1)

  dplyr::if_else(t > gono_base, 1 / g, 0)
}

# days of sporogony; below the base temperature the parasite never develops
eip_days <- function(t) {
  dplyr::if_else(t > eip_base, eip_dd / pmax(t - eip_base, 0.1), Inf)
}

daily_survival <- function(t) {
  lifespan <- martens[1] + martens[2] * t + martens[3] * t^2

  dplyr::if_else(lifespan > 1, exp(-1 / lifespan), 0)
}

# relative vectorial capacity without the density term: squared biting
# rate times the chance of surviving sporogony, divided by the death rate
vc_martens <- function(t) {
  a <- biting_rate(t)

  p <- daily_survival(t)

  n <- eip_days(t)

  out <- a^2 * p^n / pmax(-log(p), 1e-6)

  dplyr::if_else(is.finite(out), out, 0)
}

# the same quantity under the thermal limits 07 uses: a unimodal curve
# pinned to An. gambiae's observed range and its optimum near 25 degrees.
# the two disagree on purpose. Martens' survival term keeps rising to
# about 30 degrees, so it makes warming good for transmission almost
# everywhere, while the laboratory thermal limits put much of endemic
# Africa past the peak already. which is right decides the sign of the
# temperature effect over half the continent, so both are carried through
# and reported side by side rather than one being chosen here
vc_thermal <- function(t, lim = c(tmin = 19.1, topt = 25.0, tmax = 30.1),
                       a = 2) {
  b <- a * (lim[["tmax"]] - lim[["topt"]]) / (lim[["topt"]] - lim[["tmin"]])

  peak <- (lim[["topt"]] - lim[["tmin"]])^a * (lim[["tmax"]] - lim[["topt"]])^b

  s <- (t - lim[["tmin"]])^a * (lim[["tmax"]] - t)^b / peak

  dplyr::if_else(t > lim[["tmin"]] & t < lim[["tmax"]], s, 0)
}

## ---------------------------------------------------------------------------##
# Monthly climate per unit -----------------------------------------------------
## ---------------------------------------------------------------------------##

cli::cli_h2("Climatology and forecast by month")

units <- read_units(paths$units, "adm2_id")

# the forecast window plus the months before it that fill the water store
proj_dates <- seq(
  shift_months(target_dates[1], -spinup),
  max(target_dates),
  by = "month"
)

proj_months <- as.integer(format(proj_dates, "%m"))

# rainfall climatology and SD per unit and calendar month
clim <- readr::read_csv(
  file.path(paths$tables, "rain_africa.csv"),
  col_types = readr::cols_only(
    unit_id = "c", month = "i", clim_mean = "d", clim_sd = "d"
  ),
  show_col_types = FALSE
) |>
  dplyr::distinct(unit_id, month, clim_mean, clim_sd)

# temperature normals for every month of the spin-up and window, taken the
# same way as 07: population-weighted, with the area mean where a district
# holds no people
wc_tifs <- file.path(
  wc_dir, sprintf("wc2.1_5m_tavg_%02d.tif", sort(unique(proj_months)))
)

if (!all(file.exists(wc_tifs))) {
  cli::cli_abort("WorldClim normals missing; run 07 first to download them")
}

tavg <- terra::rast(wc_tifs)

tavg <- terra::crop(
  tavg,
  terra::ext(africa_area[2], africa_area[4], africa_area[3], africa_area[1])
)

pop <- terra::rast(paths$pop_raster)

pop_wc <- terra::resample(pop, tavg[[1]], method = "sum")

pop_wc <- terra::ifel(is.na(pop_wc), 0, pop_wc)

t_pop <- exactextractr::exact_extract(
  tavg, units, "weighted_mean", weights = pop_wc, default_weight = 0,
  progress = FALSE
)

t_area <- exactextractr::exact_extract(tavg, units, "mean", progress = FALSE)

t_norm <- as.data.frame(t_pop)

names(t_norm) <- as.character(sort(unique(proj_months)))

t_area <- as.data.frame(t_area)

names(t_area) <- names(t_norm)

for (j in names(t_norm)) t_norm[[j]] <- dplyr::coalesce(t_norm[[j]], t_area[[j]])

t_norm$unit_id <- units$unit_id

t_norm <- tidyr::pivot_longer(
  t_norm, -unit_id, names_to = "month", values_to = "t_norm"
) |>
  dplyr::mutate(month = as.integer(month))

# forecast temperature anomalies, one column per window month
adm2 <- readr::read_csv(
  paths$adm2_csv,
  col_types = readr::cols(adm2_id = "c", adm0 = "c", .default = "?"),
  show_col_types = FALSE
) |>
  dplyr::rename(unit_id = adm2_id)

temp_cols <- paste0(
  "temp_anom_", tolower(month.abb[as.integer(format(target_dates, "%m"))]),
  "_", format(target_dates, "%Y")
)

t_anom <- adm2 |>
  dplyr::select(unit_id, dplyr::all_of(temp_cols)) |>
  tidyr::pivot_longer(-unit_id, names_to = "col", values_to = "t_anom") |>
  dplyr::mutate(date = target_dates[match(col, temp_cols)]) |>
  dplyr::select(unit_id, date, t_anom)

# forecast rainfall anomalies in millimetres, from the calibrated monthly z
hazard <- read_table("hazard_monthly_africa.csv") |>
  dplyr::select(unit_id, date, z_cal)

panel <- tidyr::expand_grid(unit_id = units$unit_id, date = proj_dates) |>
  dplyr::mutate(month = as.integer(format(date, "%m"))) |>
  dplyr::left_join(clim, by = c("unit_id", "month")) |>
  dplyr::left_join(t_norm, by = c("unit_id", "month")) |>
  dplyr::left_join(t_anom, by = c("unit_id", "date")) |>
  dplyr::left_join(hazard, by = c("unit_id", "date")) |>
  dplyr::mutate(
    t_anom = dplyr::coalesce(t_anom, 0),
    rain_base = dplyr::coalesce(clim_mean, 0),
    rain_fc = pmax(rain_base + dplyr::coalesce(z_cal, 0) * dplyr::coalesce(clim_sd, 0), 0),
    t_base = t_norm,
    t_fc = t_norm + t_anom
  ) |>
  dplyr::arrange(unit_id, date)

cli::cli_alert_info(
  "{dplyr::n_distinct(panel$unit_id)} units over {length(proj_dates)} months,
  {format(min(proj_dates), '%b %Y')} to {format(max(proj_dates), '%b %Y')}"
)

## ---------------------------------------------------------------------------##
# Water store and habitat ------------------------------------------------------
## ---------------------------------------------------------------------------##

cli::cli_h2("Water store")

# a leaky bucket filled by the month's rain: standing water carries over,
# so a wet month raises habitat into the month after it as well
water_store <- function(rain, n_unit, n_date) {
  m <- matrix(rain, nrow = n_date, ncol = n_unit)

  out <- matrix(0, nrow = n_date, ncol = n_unit)

  out[1, ] <- m[1, ]

  for (i in 2:n_date) out[i, ] <- water_decay * out[i - 1, ] + m[i, ]

  as.vector(out)
}

n_u <- dplyr::n_distinct(panel$unit_id)

n_d <- length(proj_dates)

# the panel is ordered by unit then date, so each unit is a contiguous run
panel <- panel |>
  dplyr::group_by(unit_id) |>
  dplyr::mutate(
    store_base = Reduce(
      function(prev, r) water_decay * prev + r, rain_base, accumulate = TRUE
    ),
    store_fc = Reduce(
      function(prev, r) water_decay * prev + r, rain_fc, accumulate = TRUE
    ),
    habitat_base = store_base / (store_base + hab_half),
    habitat_fc = store_fc / (store_fc + hab_half),
    # adults bite about a month after the water they grew in
    m_base = dplyr::lag(habitat_base, habitat_lag),
    m_fc = dplyr::lag(habitat_fc, habitat_lag)
  ) |>
  dplyr::ungroup() |>
  dplyr::mutate(
    vc_base_mar = vc_martens(t_base),
    vc_fc_mar = vc_martens(t_fc),
    vc_base_thm = vc_thermal(t_base),
    vc_fc_thm = vc_thermal(t_fc),
    tp_base_mar = vc_base_mar * m_base,
    tp_fc_mar = vc_fc_mar * m_fc,
    tp_base_thm = vc_base_thm * m_base,
    tp_fc_thm = vc_fc_thm * m_fc,
    # each driver on its own, to separate what the heat does from what the
    # rain does, under both temperature formulations
    tp_temp_mar = vc_fc_mar * m_base,
    tp_rain_mar = vc_base_mar * m_fc,
    tp_temp_thm = vc_fc_thm * m_base,
    tp_rain_thm = vc_base_thm * m_fc
  )

process <- panel |>
  dplyr::filter(date %in% target_dates) |>
  dplyr::select(
    unit_id, date, t_base, t_fc, rain_base, rain_fc, habitat_base, habitat_fc,
    dplyr::starts_with("vc_"), dplyr::starts_with("tp_")
  )

write_table(process, "process_units.csv")

## ---------------------------------------------------------------------------##
# Season summary ---------------------------------------------------------------
## ---------------------------------------------------------------------------##

cli::cli_h2("Season summary")

rel_change <- function(fc, base) {
  ok <- base > 0

  dplyr::if_else(ok, fc / dplyr::if_else(ok, base, 1) - 1, NA_real_)
}

season <- process |>
  dplyr::group_by(unit_id) |>
  dplyr::summarise(
    dplyr::across(dplyr::starts_with("tp_"), \(x) sum(x, na.rm = TRUE)),
    t_base = mean(t_base, na.rm = TRUE),
    t_fc = mean(t_fc, na.rm = TRUE),
    rain_base = sum(rain_base, na.rm = TRUE),
    rain_fc = sum(rain_fc, na.rm = TRUE),
    .groups = "drop"
  ) |>
  dplyr::mutate(
    tp_change_mar = rel_change(tp_fc_mar, tp_base_mar),
    tp_change_thm = rel_change(tp_fc_thm, tp_base_thm),
    temp_change_mar = rel_change(tp_temp_mar, tp_base_mar),
    temp_change_thm = rel_change(tp_temp_thm, tp_base_thm),
    rain_change_mar = rel_change(tp_rain_mar, tp_base_mar),
    rain_change_thm = rel_change(tp_rain_thm, tp_base_thm),
    rain_change_pct = 100 * rel_change(rain_fc, rain_base)
  ) |>
  dplyr::left_join(
    dplyr::select(adm2, unit_id, adm0, adm2, pop_sum, pfpr_pct), by = "unit_id"
  ) |>
  dplyr::relocate(unit_id, adm0, adm2)

write_table(season, "process_season.csv")

in_limits <- season |>
  dplyr::filter(!is.na(pfpr_pct), tp_base_mar > 0 | tp_base_thm > 0)

cli::cli_alert_info(
  "Martens survival: median change
  {round(100 * stats::median(in_limits$tp_change_mar, na.rm = TRUE), 1)}%, up in
  {sum(in_limits$tp_change_mar > 0, na.rm = TRUE)} of {nrow(in_limits)} districts"
)

cli::cli_alert_info(
  "Thermal limits: median change
  {round(100 * stats::median(in_limits$tp_change_thm, na.rm = TRUE), 1)}%, up in
  {sum(in_limits$tp_change_thm > 0, na.rm = TRUE)} of {nrow(in_limits)} districts"
)

cli::cli_alert_info(
  "Rainfall alone: median
  {round(100 * stats::median(in_limits$rain_change_mar, na.rm = TRUE), 1)}%;
  {sum(abs(in_limits$rain_change_pct) >= 5, na.rm = TRUE)} districts have
  seasonal rainfall moving by 5% or more"
)

## ---------------------------------------------------------------------------##
# Map and figure ---------------------------------------------------------------
## ---------------------------------------------------------------------------##

cli::cli_h2("Map")

map_base <- simplify_for_map(units)

tp_breaks <- c(-Inf, -0.25, -0.10, -0.02, 0.02, 0.10, 0.25, Inf)

tp_labels <- c(
  "Down over 25%", "Down 10 to 25%", "Down 2 to 10%", "Within 2%",
  "Up 2 to 10%", "Up 10 to 25%", "Up over 25%"
)

pal_tp <- stats::setNames(
  c("#5EAADD", "#AADEE9", "#D7EEF4", "#F2F2F3", "#F6E1A8", "#FFC225",
    "#AA9B33", "#FFFFFF"),
  c(tp_labels, "Outside P. falciparum limits")
)

tp_long <- dplyr::bind_rows(
  data.frame(
    unit_id = in_limits$unit_id,
    panel = "Martens survival, Detinova development",
    tp_change = in_limits$tp_change_mar
  ),
  data.frame(
    unit_id = in_limits$unit_id,
    panel = "Thermal limits of An. gambiae",
    tp_change = in_limits$tp_change_thm
  )
)

map_tp <- map_base |>
  dplyr::select(unit_id) |>
  dplyr::right_join(tp_long, by = "unit_id") |>
  dplyr::mutate(
    panel = factor(panel, c(
      "Martens survival, Detinova development",
      "Thermal limits of An. gambiae"
    )),
    cls = as.character(cut(tp_change, tp_breaks, labels = tp_labels)),
    cls = factor(
      dplyr::coalesce(cls, "Outside P. falciparum limits"), names(pal_tp)
    )
  )

p_tp <- ggplot2::ggplot(map_tp) +
  ggplot2::geom_sf(ggplot2::aes(fill = cls), colour = NA) +
  ggplot2::geom_sf(
    data = country_lines(units), fill = NA,
    colour = ahadi[["grey_text"]], linewidth = 0.15
  ) +
  ggplot2::scale_fill_manual(values = pal_tp, drop = FALSE, name = NULL) +
  ggplot2::guides(
    fill = ggplot2::guide_legend(
      nrow = 1, override.aes = list(colour = ahadi[["grey"]], linewidth = 0.3)
    )
  ) +
  ggplot2::labs(
    title = "Modelled change in transmission potential",
    subtitle = paste0(
      "Relative to the same months under the climatology, ",
      format(min(target_dates), "%b %Y"), " to ",
      format(max(target_dates), "%b %Y")
    ),
    caption = paste(
      "Nothing here is fitted to African prevalence data."
    )
  ) +
  map_theme

save_fig(p_tp, "map_process_change.png", 11, 7)

comp <- in_limits |>
  dplyr::select(
    unit_id, adm0, pop_sum, pfpr_pct,
    `Temperature, Martens` = temp_change_mar,
    `Temperature, thermal limits` = temp_change_thm,
    `Rainfall` = rain_change_mar
  ) |>
  tidyr::pivot_longer(
    c(`Temperature, Martens`, `Temperature, thermal limits`, Rainfall),
    names_to = "driver", values_to = "change"
  ) |>
  dplyr::filter(is.finite(change)) |>
  dplyr::mutate(
    band = cut(
      pfpr_pct, c(-Inf, 1, 5, 25, Inf),
      labels = c("PfPR under 1%", "PfPR 1-5%", "PfPR 5-25%", "PfPR 25% and over")
    )
  )

p_comp <- ggplot2::ggplot(comp, ggplot2::aes(100 * change, band, fill = driver)) +
  ggplot2::geom_vline(xintercept = 0, colour = ahadi[["grey"]]) +
  ggplot2::geom_boxplot(
    outlier.shape = NA, colour = ahadi[["navy"]], linewidth = 0.3,
    position = ggplot2::position_dodge(width = 0.75), width = 0.6
  ) +
  ggplot2::scale_fill_manual(
    values = c(
      `Temperature, Martens` = ahadi[["golden"]],
      `Temperature, thermal limits` = ahadi[["dark_yellow"]],
      Rainfall = ahadi[["bright_blue"]]
    ),
    name = NULL
  ) +
  ggplot2::coord_cartesian(xlim = c(-60, 60)) +
  ggplot2::labs(
    title = "Contribution of temperature and rainfall to the modelled change",
    subtitle = "Districts inside the P. falciparum limits, by current burden",
    x = "Change against the climatology (%)",
    y = NULL,
    caption = paste(
      "Each driver is moved while the other is held at its climatology."
    )
  ) +
  plot_theme

save_fig(p_comp, "fig_process_components.png", 8.5, 5)

cli::cli_h1("11 complete")
