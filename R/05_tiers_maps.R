#####  05 · Action tiers: which response each district needs  #####

cli::cli_h1("05 Action tiers by unit")

source(here::here("R", "00_setup.R"))

# inputs : hazard_africa.csv (02), projection_units.csv (04)
# outputs: tiers.csv, tiers_by_country.csv, map_tiers.png
#
# tiers are checked in order, first match wins:
#   Surge response      likely >10% more cases (P >= 0.5) where PfPR >= 5%
#   Epidemic watch      low-immunity districts (PfPR < 5%) forecast wetter
#   Access protection   very wet (z >= 1): flood and access disruption
#   Drought window and  drier (z <= -0.5) with transmission: suppressed now,
#   rebound prep        rebound risk in the next rains
#   Routine             everything else with an estimate

projection <- read_table("projection_units.csv")

hazard <- read_table("hazard_africa.csv")

tiers <- hazard |>
  dplyr::select(unit_id, adm0, adm2, pop_sum, pfpr_pct, pfpr_pop_coverage,
    z_season, confidence) |>
  dplyr::left_join(
    dplyr::select(projection, unit_id, excess_rel, p_exceed, p_decrease,
      excess_med, transferred),
    by = "unit_id"
  ) |>
  dplyr::mutate(
    tier = dplyr::case_when(
      is.na(z_season) | is.na(pfpr_pct) ~ "No estimate",
      p_exceed >= tier_rules$surge_p & excess_rel >= tier_rules$surge_rel &
        pfpr_pct >= tier_rules$surge_pfpr ~ "Surge response",
      pfpr_pct < tier_rules$watch_pfpr &
        pfpr_pop_coverage >= tier_rules$min_coverage &
        z_season >= tier_rules$wet_z ~ "Epidemic watch",
      z_season >= tier_rules$flood_z ~ "Access protection",
      z_season <= tier_rules$dry_z &
        pfpr_pct >= tier_rules$dry_pfpr ~ "Drought window and rebound prep",
      TRUE ~ "Routine"
    ),
    tier = factor(tier, names(pal_tiers))
  )

write_table(tiers, "tiers.csv")

by_country <- tiers |>
  dplyr::group_by(adm0, tier) |>
  dplyr::summarise(
    units = dplyr::n(),
    people_m = round(sum(pop_sum, na.rm = TRUE) / 1e6, 2),
    .groups = "drop"
  ) |>
  dplyr::arrange(adm0, tier)

write_table(by_country, "tiers_by_country.csv")

tiers |>
  dplyr::group_by(tier) |>
  dplyr::summarise(
    units = dplyr::n(),
    people_m = round(sum(pop_sum, na.rm = TRUE) / 1e6, 1),
    .groups = "drop"
  ) |>
  as.data.frame() |>
  print()

## ---------------------------------------------------------------------------##
# Map --------------------------------------------------------------------------
## ---------------------------------------------------------------------------##

cli::cli_h2("Tier map")

units <- read_units(paths$units, "adm2_id")

map_data <- units |>
  sf::st_simplify(preserveTopology = TRUE, dTolerance = 0.01) |>
  suppressWarnings() |>
  dplyr::left_join(dplyr::select(tiers, unit_id, tier), by = "unit_id") |>
  dplyr::mutate(
    tier = dplyr::coalesce(tier, factor("No estimate", names(pal_tiers)))
  )

p <- ggplot2::ggplot(map_data) +
  ggplot2::geom_sf(
    ggplot2::aes(fill = tier),
    colour = NA,
    show.legend = TRUE
  ) +
  ggplot2::geom_sf(
    data = country_lines(units),
    fill = NA,
    colour = ahadi[["grey_text"]],
    linewidth = 0.2
  ) +
  ggplot2::scale_fill_manual(values = pal_tiers, drop = FALSE, name = NULL) +
  ggplot2::guides(
    fill = ggplot2::guide_legend(
      nrow = 2,
      override.aes = list(colour = ahadi[["grey"]], linewidth = 0.3)
    )
  ) +
  ggplot2::labs(
    title = "Which El Ni\u00f1o response each district needs",
    subtitle = paste0(
      "Forecast ", format(min(target_dates), "%b %Y"), " to ",
      format(max(target_dates), "%b %Y"), ", tiers checked in legend order"
    ),
    caption = paste(
      "No estimate: outside P. falciparum limits, dry season, or no data."
    )
  ) +
  map_theme

save_fig(p, "map_tiers.png", 8, 8.5)

cli::cli_h1("05 complete")
