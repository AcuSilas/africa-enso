#####  13 · What else is in the district: nets, spray, cities, water  #####

cli::cli_h1("13 Context layers by unit")

source(here::here("R", "00_setup.R"))

# inputs : MAP intervention surfaces (downloaded once), the WorldPop
#          mosaic, rain_dekad_units.csv (10) where it exists
# outputs: context_units.csv    per unit: net use, net access, indoor
#                               spraying, effective treatment, the share
#                               of people living at urban densities, and a
#                               water-permanence proxy
#          map_context.png, fig_context_vs_hazard.png
#
# the tiers in 05 treat every district with the same forecast the same
# way. two districts with the same rainfall anomaly are not the same risk
# if one has nets on most beds and the other does not, if one is a city
# and the other is farmland, or if one keeps standing water all year and
# the other dries out. this script assembles those three, which 16 then
# uses, and which 12 can test as effect modifiers
#
# urban classification is the degree-of-urbanisation density rule applied
# to the WorldPop grid already on disk, not a separate settlement product

## ---------------------------------------------------------------------------##
# Parameters -------------------------------------------------------------------
## ---------------------------------------------------------------------------##

# MAP surfaces, same release as the PfPR used everywhere else
intervention_sets <- c(
  itn_use = "Interventions__202608_Africa_Insecticide_Treated_Net_Use",
  itn_access = "Interventions__202608_Africa_Insecticide_Treated_Net_Access",
  irs = "Interventions__202608_Africa_IRS_Coverage",
  treatment = "Interventions__202608_Global_Antimalarial_Effective_Treatment"
)

# degree-of-urbanisation thresholds. the density alone is not the rule: an
# urban centre is a contiguous run of cells above the density that holds
# at least the minimum population between them, and a cluster likewise.
# thresholding cell by cell classifies dense farmland as a city, which on
# the WorldPop grid is most of West Africa
urban_centre_density <- 1500

urban_centre_min_pop <- 50000

urban_cluster_density <- 300

urban_cluster_min_pop <- 5000

africa_extent <- matrix(c(-20, -36, 55, 38), nrow = 2)

# the intervention surfaces are published to the same year as PfPR, but the
# last year or two can come back as a projection with no cell values, so
# the most recent solid year is taken and earlier years tried in turn
intervention_years <- c(2022, 2021, 2020)

obs_dir <- dirname(paths$pr_surveys)

## ---------------------------------------------------------------------------##
# Intervention surfaces --------------------------------------------------------
## ---------------------------------------------------------------------------##

cli::cli_h2("Intervention coverage")

units <- read_units(paths$units, "adm2_id")

pop <- terra::rast(paths$pop_raster)

# the same population weighting as 07: coverage where the people are, not
# averaged over empty hectares
weighted_by_pop <- function(r, name) {
  pop_r <- terra::resample(pop, r, method = "sum")

  pop_r <- terra::ifel(is.na(pop_r), 0, pop_r)

  v <- exactextractr::exact_extract(
    r, units, "weighted_mean", weights = pop_r, default_weight = 0,
    progress = FALSE
  )

  a <- exactextractr::exact_extract(r, units, "mean", progress = FALSE)

  stats::setNames(
    data.frame(units$unit_id, dplyr::coalesce(as.vector(v), as.vector(a))),
    c("unit_id", name)
  )
}

get_intervention <- function(name, dataset) {
  dest <- file.path(obs_dir, sprintf("%s_africa.tif", name))

  if (!file.exists(dest)) {
    cli::cli_alert_info("Downloading {name}")

    got <- NULL

    for (yr in intervention_years) {
      res <- try(
        malariaAtlas::getRaster(
          dataset_id = dataset, year = yr, extent = africa_extent
        ),
        silent = TRUE
      )

      if (inherits(res, "try-error")) next

      r <- if (inherits(res, "SpatRaster")) res else terra::rast(res)

      # a year published as a projection comes back with no cell values
      ok <- !is.na(terra::global(r[[1]], "mean", na.rm = TRUE)[1, 1])

      if (isTRUE(ok)) {
        got <- r[[1]]

        cli::cli_alert_info("{name}: using {yr}")

        break
      }
    }

    if (is.null(got)) {
      cli::cli_alert_warning("{name}: no usable year, skipped")

      return(NULL)
    }

    terra::writeRaster(got, dest, overwrite = TRUE)
  }

  weighted_by_pop(terra::rast(dest)[[1]], name)
}

interventions <- Reduce(
  function(a, b) if (is.null(b)) a else dplyr::left_join(a, b, by = "unit_id"),
  lapply(names(intervention_sets), function(n) {
    get_intervention(n, intervention_sets[[n]])
  }),
  init = data.frame(unit_id = units$unit_id)
)

got <- setdiff(names(interventions), "unit_id")

cli::cli_alert_info("Intervention layers: {paste(got, collapse = ', ')}")

## ---------------------------------------------------------------------------##
# Urban share ------------------------------------------------------------------
## ---------------------------------------------------------------------------##

cli::cli_h2("Urban share of population")

# WorldPop cells are people per cell on a 1 km grid, so the count is the
# density. the degree-of-urbanisation rule is applied cell by cell and the
# shares are population-weighted by construction
cell_km2 <- terra::cellSize(pop, unit = "km")

dens <- pop / cell_km2

# contiguous runs of cells above a density, keeping only those whose own
# population reaches the minimum
settlement_pop <- function(mask, min_pop) {
  patch <- terra::patches(
    terra::ifel(mask, 1, NA), directions = 8, zeroAsNA = TRUE
  )

  by_patch <- terra::zonal(pop, patch, fun = "sum", na.rm = TRUE)

  names(by_patch) <- c("patch", "pop")

  keep <- by_patch$patch[!is.na(by_patch$pop) & by_patch$pop >= min_pop]

  if (length(keep) == 0) return(pop * 0)

  terra::ifel(terra::`%in%`(patch, keep), pop, 0)
}

cli::cli_alert_info("Finding contiguous settlements")

pop_centre <- settlement_pop(dens >= urban_centre_density, urban_centre_min_pop)

pop_cluster <- settlement_pop(
  dens >= urban_cluster_density & dens < urban_centre_density,
  urban_cluster_min_pop
)

urban <- data.frame(
  unit_id = units$unit_id,
  pop_total = exactextractr::exact_extract(pop, units, "sum", progress = FALSE),
  pop_centre = exactextractr::exact_extract(
    pop_centre, units, "sum", progress = FALSE
  ),
  pop_cluster = exactextractr::exact_extract(
    pop_cluster, units, "sum", progress = FALSE
  )
) |>
  dplyr::mutate(
    urban_share = dplyr::if_else(pop_total > 0, pop_centre / pop_total, NA_real_),
    periurban_share = dplyr::if_else(
      pop_total > 0, pop_cluster / pop_total, NA_real_
    )
  )

cli::cli_alert_info(
  "Median urban share {round(stats::median(urban$urban_share, na.rm = TRUE), 3)};
  {sum(urban$urban_share >= 0.5, na.rm = TRUE)} districts majority urban"
)

## ---------------------------------------------------------------------------##
# Water permanence -------------------------------------------------------------
## ---------------------------------------------------------------------------##

cli::cli_h2("Water permanence")

dekad_file <- file.path(paths$tables, "rain_dekad_units.csv")

if (file.exists(dekad_file)) {
  # how much of the year a district has rain at all. a district that never
  # fully dries holds the permanent, vegetated water An. funestus breeds
  # in, and carries transmission through the dry months; one that dries
  # out completely depends on the rains arriving
  water <- read_table("rain_dekad_units.csv") |>
    dplyr::filter(year %in% clim_years) |>
    dplyr::group_by(unit_id, year) |>
    dplyr::summarise(
      wet_dekads_year = sum(n_wet, na.rm = TRUE),
      # the driest month of the year: a district whose driest month still
      # carries rain rarely loses its standing water
      driest_month = min(total, na.rm = TRUE),
      .groups = "drop"
    ) |>
    dplyr::group_by(unit_id) |>
    dplyr::summarise(
      wet_dekads_year = mean(wet_dekads_year, na.rm = TRUE),
      dry_season_mm = mean(driest_month, na.rm = TRUE),
      .groups = "drop"
    ) |>
    dplyr::mutate(
      water_permanence = pmin(wet_dekads_year / 36, 1)
    )
} else {
  cli::cli_alert_warning(
    "{.file rain_dekad_units.csv} not found; run 10 for the water-permanence
    columns"
  )

  water <- data.frame(
    unit_id = units$unit_id,
    wet_dekads_year = NA_real_,
    dry_season_mm = NA_real_,
    water_permanence = NA_real_
  )
}

## ---------------------------------------------------------------------------##
# Assemble ---------------------------------------------------------------------
## ---------------------------------------------------------------------------##

cli::cli_h2("Assemble")

adm2 <- readr::read_csv(
  paths$adm2_csv,
  col_types = readr::cols(adm2_id = "c", adm0 = "c", .default = "?"),
  show_col_types = FALSE
) |>
  dplyr::rename(unit_id = adm2_id) |>
  dplyr::select(unit_id, adm0, adm2, pop_sum, pfpr_pct)

context <- adm2 |>
  dplyr::left_join(interventions, by = "unit_id") |>
  dplyr::left_join(
    dplyr::select(urban, unit_id, urban_share, periurban_share), by = "unit_id"
  ) |>
  dplyr::left_join(water, by = "unit_id")

write_table(context, "context_units.csv")

## ---------------------------------------------------------------------------##
# Map and figure ---------------------------------------------------------------
## ---------------------------------------------------------------------------##

cli::cli_h2("Map")

map_base <- simplify_for_map(units)

panels <- list(
  itn_use = "Net use",
  urban_share = "Share of people at urban density",
  water_permanence = "Share of the year with rain"
)

panels <- panels[names(panels) %in% names(context)]

ctx_long <- lapply(names(panels), function(v) {
  data.frame(
    unit_id = context$unit_id,
    panel = panels[[v]],
    value = context[[v]]
  )
}) |>
  dplyr::bind_rows() |>
  dplyr::filter(!is.na(value)) |>
  dplyr::mutate(
    panel = factor(panel, unlist(panels)),
    cls = cut(
      value, c(-Inf, 0.1, 0.25, 0.5, 0.75, Inf),
      labels = c("Under 10%", "10 to 25%", "25 to 50%", "50 to 75%", "Over 75%")
    )
  )

pal_ctx <- c(
  "Under 10%" = "#F2F2F3",
  "10 to 25%" = "#AADEE9",
  "25 to 50%" = "#5EAADD",
  "50 to 75%" = "#628DA5",
  "Over 75%" = "#0F2333",
  "No estimate" = "#FFFFFF"
)

map_ctx <- map_base |>
  dplyr::select(unit_id) |>
  dplyr::right_join(ctx_long, by = "unit_id") |>
  dplyr::mutate(
    cls = factor(dplyr::coalesce(as.character(cls), "No estimate"), names(pal_ctx))
  )

p_ctx <- ggplot2::ggplot(map_ctx) +
  ggplot2::geom_sf(ggplot2::aes(fill = cls), colour = NA) +
  ggplot2::geom_sf(
    data = country_lines(units), fill = NA,
    colour = ahadi[["grey_text"]], linewidth = 0.1
  ) +
  ggplot2::scale_fill_manual(values = pal_ctx, drop = FALSE, name = NULL) +
  ggplot2::facet_wrap(~panel, nrow = 1) +
  ggplot2::guides(
    fill = ggplot2::guide_legend(
      nrow = 1, override.aes = list(colour = ahadi[["grey"]], linewidth = 0.3)
    )
  ) +
  ggplot2::labs(
    title = "Net use, urban density and rainfall persistence by district",
    subtitle = paste0(
      "Population-weighted per district, MAP release ", pfpr_year,
      " for nets and the WorldPop grid for density"
    ),
    caption = paste(
      "Urban density follows the degree-of-urbanisation rule at 1,500",
      "people per square kilometre."
    )
  ) +
  map_theme +
  ggplot2::theme(
    strip.text = ggplot2::element_text(face = "bold", colour = ahadi[["navy"]])
  )

save_fig(p_ctx, "map_context.png", 12, 6)

hazard <- read_table("hazard_v2_africa.csv") |>
  dplyr::select(unit_id, z_peak, confidence)

ctx_haz <- context |>
  dplyr::inner_join(hazard, by = "unit_id") |>
  dplyr::filter(!is.na(z_peak), !is.na(pfpr_pct), !is.na(itn_use))

p_scatter <- ggplot2::ggplot(
  ctx_haz, ggplot2::aes(itn_use, z_peak, size = pop_sum / 1e6,
    colour = urban_share)
) +
  ggplot2::geom_hline(yintercept = 0, colour = ahadi[["grey"]]) +
  ggplot2::geom_point(alpha = 0.6) +
  ggplot2::scale_colour_gradient(
    low = ahadi[["light_green"]], high = ahadi[["navy"]],
    name = "Urban share", labels = scales::percent
  ) +
  ggplot2::scale_size_area(max_size = 6, name = "Population (m)") +
  ggplot2::scale_x_continuous(labels = scales::percent) +
  ggplot2::labs(
    title = "Forecast anomaly against net use, by district",
    subtitle = "Largest single forecast month, districts inside the P. falciparum limits",
    x = "Insecticide-treated net use",
    y = "Rainfall anomaly in the largest month (SD)",
    caption = "Point size is population; colour is the share living at urban density."
  ) +
  plot_theme

save_fig(p_scatter, "fig_context_vs_hazard.png", 8, 6)

cli::cli_h1("13 complete")
