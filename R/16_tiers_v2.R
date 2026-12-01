#####  16 · Action tiers rebuilt on the monthly hazard and its context  #####

cli::cli_h1("16 Action tiers by unit")

source(here::here("R", "00_setup.R"))

# inputs : hazard_v2_africa.csv (09), process_season.csv (11),
#          context_units.csv (13), entomology_units.csv (07),
#          projection_v2_units.csv and gate.csv (14, 15)
# outputs: tiers_v2.csv, tiers_v2_by_country.csv, map_tiers_v2.png,
#          fig_tier_evidence.png, fig_rain_temp_quadrant.png
#
# 05 decides a tier from one number, the five-month mean rainfall anomaly,
# and from case numbers that did not survive their hindcast. this version
# uses the month that actually carries the signal, says when a district's
# rainy season is not in the window at all rather than calling it no
# estimate, refuses to raise a surge tier while the gate is shut, and adds
# the one case where the rainfall logic inverts: a container-breeding
# vector in a city, for which a dry spell fills water drums rather than
# emptying puddles
#
# every tier carries the evidence that raised it, so a district can be
# argued with

## ---------------------------------------------------------------------------##
# Parameters -------------------------------------------------------------------
## ---------------------------------------------------------------------------##

rules_v2 <- list(
  # a district whose rain falls outside the window is not being forecast
  min_window_coverage = 0.10,
  # thresholds now read the largest single month, not the season mean
  wet_z = 0.5,
  flood_z = 1.0,
  dry_z = -0.5,
  watch_pfpr = 5,
  dry_pfpr = 1,
  surge_rel = 0.10,
  surge_pfpr = 5,
  min_coverage = 0.25,
  # an urban district in a country where An. stephensi is established.
  # the tier exists because a container-breeding vector inverts the
  # rainfall logic, so it is raised only where the forecast is not wet:
  # a dry spell that fills household water drums is the case the ordinary
  # rules would read as a reprieve
  urban_share = 0.5,
  stephensi_max_z = 0
)

# the tiers are mutually exclusive and tested in order, so the number in
# each name is the rule that raised the district: the reader can see why a
# district is one colour and not another without being told the rules.
# the last two are not tiers at all but reasons a district was not scored,
# so they carry no number. "drier" rather than "drought": the threshold is
# half a standard deviation below normal, which is not a drought
#
# colour follows pal_dry_wet, which every other rainfall map in this
# pipeline uses: blue for the wet tier, the dry yellows for the dry one.
# tier 5 was a grey-blue, which put the drier tier on the wet side of a
# convention the audience has just been taught two slides earlier. tier 4
# is not a rainfall tier at all, so it takes the green and leaves the dry
# yellows to tier 5. routine programming darkens a step to separate it
# from the near-white class below it in the key
pal_tiers_v2 <- c(
  "1 Surge response" = "#0F2333",
  "2 Epidemic watch: low immunity" = "#FFC225",
  "3 Flood and access risk" = "#5EAADD",
  "4 Urban vector watch (An. stephensi)" = "#B3CB72",
  "5 Drier now, rebound risk later" = "#CDC07A",
  "6 Routine programming" = "#DAD9D9",
  "Rain falls outside these months" = "#F2F2F3",
  "No estimate" = "#FFFFFF"
)

## ---------------------------------------------------------------------------##
# Assemble the evidence --------------------------------------------------------
## ---------------------------------------------------------------------------##

cli::cli_h2("Evidence")

read_if <- function(name, cols) {
  f <- file.path(paths$tables, name)

  if (!file.exists(f)) {
    cli::cli_alert_warning("{.file {name}} not found; its columns stay empty")

    return(NULL)
  }

  read_table(name) |>
    dplyr::select(dplyr::any_of(cols))
}

hazard <- read_table("hazard_v2_africa.csv")

process <- read_if("process_season.csv", c("unit_id", "tp_change_mar", "tp_change_thm"))

context <- read_if(
  "context_units.csv",
  c("unit_id", "itn_use", "irs", "urban_share", "water_permanence")
)

ento <- read_if(
  "entomology_units.csv",
  c("unit_id", "ds_gam", "ds_ste", "vector_group", "stephensi_country")
)

projection <- read_if(
  "projection_v2_units.csv",
  c("unit_id", "excess_rel_unverified", "excess_rel", "gate_pass")
)

gate_pass <- if (!is.null(projection) && "gate_pass" %in% names(projection)) {
  isTRUE(projection$gate_pass[1])
} else {
  FALSE
}

tiers <- hazard |>
  dplyr::select(
    unit_id, adm0, adm2, pop_sum, pfpr_pct, pfpr_pop_coverage, z_peak,
    peak_month, z_weighted, window_coverage, confidence, skill_use,
    agree_season, n_wet_months, n_dry_months
  )

for (tbl in list(process, context, ento, projection)) {
  if (!is.null(tbl)) tiers <- dplyr::left_join(tiers, tbl, by = "unit_id")
}

missing_cols <- setdiff(
  c("tp_change_thm", "tp_change_mar", "urban_share", "ds_gam",
    "vector_group", "stephensi_country", "excess_rel_unverified"),
  names(tiers)
)

for (nm in missing_cols) tiers[[nm]] <- NA

## ---------------------------------------------------------------------------##
# Tiers ------------------------------------------------------------------------
## ---------------------------------------------------------------------------##

cli::cli_h2("Tiers")

tiers <- tiers |>
  dplyr::mutate(
    stephensi_country = dplyr::coalesce(as.logical(stephensi_country), FALSE),
    tier = dplyr::case_when(
      is.na(z_peak) | is.na(pfpr_pct) ~ "No estimate",
      !is.na(window_coverage) & window_coverage < rules_v2$min_window_coverage ~
        "Rain falls outside these months",
      gate_pass & !is.na(excess_rel) & excess_rel >= rules_v2$surge_rel &
        pfpr_pct >= rules_v2$surge_pfpr ~ "1 Surge response",
      pfpr_pct < rules_v2$watch_pfpr &
        pfpr_pop_coverage >= rules_v2$min_coverage &
        z_peak >= rules_v2$wet_z ~ "2 Epidemic watch: low immunity",
      z_peak >= rules_v2$flood_z ~ "3 Flood and access risk",
      stephensi_country & !is.na(urban_share) &
        urban_share >= rules_v2$urban_share &
        z_peak <= rules_v2$stephensi_max_z &
        pfpr_pop_coverage >= rules_v2$min_coverage ~ "4 Urban vector watch (An. stephensi)",
      z_peak <= rules_v2$dry_z & pfpr_pct >= rules_v2$dry_pfpr ~
        "5 Drier now, rebound risk later",
      TRUE ~ "6 Routine programming"
    ),
    tier = factor(tier, names(pal_tiers_v2)),
    # whether the independent lines of evidence point the same way
    process_agrees = dplyr::case_when(
      is.na(tp_change_thm) | is.na(z_peak) ~ NA,
      sign(tp_change_thm) == sign(z_peak) ~ TRUE,
      TRUE ~ FALSE
    ),
    thermal_disagree = !is.na(tp_change_mar) & !is.na(tp_change_thm) &
      sign(tp_change_mar) != sign(tp_change_thm),
    evidence = paste0(
      "peak ", dplyr::if_else(is.na(z_peak), "NA", sprintf("%+.2f", z_peak)),
      " SD in ", dplyr::if_else(
        is.na(peak_month), "NA", format(peak_month, "%b")
      ),
      "; coverage ", scales::percent(window_coverage, accuracy = 1),
      "; skill ", sprintf("%.2f", dplyr::coalesce(skill_use, NA_real_)),
      dplyr::if_else(
        is.na(tp_change_thm), "",
        paste0("; process ", sprintf("%+.0f%%", 100 * tp_change_thm))
      ),
      dplyr::if_else(thermal_disagree, "; thermal models disagree", "")
    )
  )

write_table(tiers, "tiers_v2.csv")

counts <- tiers |>
  dplyr::group_by(tier) |>
  dplyr::summarise(
    units = dplyr::n(),
    people_m = round(sum(pop_sum, na.rm = TRUE) / 1e6, 1),
    median_pfpr = round(stats::median(pfpr_pct, na.rm = TRUE), 1),
    agree = round(mean(process_agrees, na.rm = TRUE), 2),
    .groups = "drop"
  )

print(as.data.frame(counts), row.names = FALSE)

by_country <- tiers |>
  dplyr::group_by(adm0, tier) |>
  dplyr::summarise(
    units = dplyr::n(),
    people_m = round(sum(pop_sum, na.rm = TRUE) / 1e6, 2),
    .groups = "drop"
  ) |>
  dplyr::arrange(adm0, tier)

write_table(by_country, "tiers_v2_by_country.csv")

cli::cli_alert_info(
  "Districts where the two thermal formulations disagree in sign:
  {sum(tiers$thermal_disagree, na.rm = TRUE)}
  ({round(sum(tiers$pop_sum[tiers$thermal_disagree], na.rm = TRUE) / 1e6)}M people)"
)

## ---------------------------------------------------------------------------##
# Map --------------------------------------------------------------------------
## ---------------------------------------------------------------------------##

cli::cli_h2("Map")

units <- read_units(paths$units, "adm2_id")

map_data <- simplify_for_map(units) |>
  dplyr::left_join(dplyr::select(tiers, unit_id, tier), by = "unit_id") |>
  dplyr::mutate(
    tier = dplyr::coalesce(tier, factor("No estimate", names(pal_tiers_v2)))
  )

# the whole ladder is drawn, empty tiers included, with "none" written into
# the label. dropping the empty tier left the legend starting at 2, which
# reads as a fault in the figure; naming it says the rule was applied and
# nothing met it, which for tier 1 is the result rather than an omission
tier_counts <- table(map_data$tier)

tier_label <- function(x) {
  n <- as.integer(tier_counts[x])

  dplyr::if_else(is.na(n) | n == 0, paste0(x, " \u2014 none"), x)
}

p_tiers <- ggplot2::ggplot(map_data) +
  # show.legend forces a key for a tier no district fell into, which the
  # layer's own data cannot supply; the borders layer is told to stay out
  # of the key, or its fill = NA is drawn over every swatch
  ggplot2::geom_sf(ggplot2::aes(fill = tier), colour = NA, show.legend = TRUE) +
  ggplot2::geom_sf(
    data = country_lines(units), fill = NA, show.legend = FALSE,
    colour = ahadi[["grey_text"]], linewidth = 0.2
  ) +
  ggplot2::scale_fill_manual(
    values = pal_tiers_v2, labels = tier_label, drop = FALSE, name = NULL
  ) +
  ggplot2::guides(
    # a level with no district behind it draws a key with nothing in it,
    # not even a border, which is the rendering fault the reader sees
    # before they read the word "none". naming every key's fill here paints
    # the empty tier too, so the ladder is unbroken and the swatch is the
    # colour tier 1 would have taken had anything earned it
    fill = ggplot2::guide_legend(
      nrow = 4,
      override.aes = list(
        fill = unname(pal_tiers_v2),
        colour = ahadi[["grey"]],
        linewidth = 0.3
      )
    )
  ) +
  ggplot2::labs(
    title = "Action tier by district",
    subtitle = paste0(
      "Largest forecast month ", format(min(target_dates), "%b %Y"), " to ",
      format(max(target_dates), "%b %Y"),
      ". Each district takes the first rule it matches, 1 to 6"
    ),
    # the legend says which tier a district is in; the caption says what
    # earned it. the thresholds answer "why is this district not that
    # colour", and they were nowhere on the figure before
    caption = paste0(
      "Rules in order: 1 projected rise in cases of 10%+ where PfPR is 5%+.",
      "  2 PfPR under 5% and +0.5 SD or wetter.\n",
      "3 +1.0 SD or wetter.  4 urban, An. stephensi country, not wetter.",
      "  5 \u22120.5 SD or drier.  6 everything else.\n",
      "Tier 1 is empty: no specification cleared its held-out test.",
      " The last two classes are not tiers."
    )
  ) +
  map_theme

save_fig(p_tiers, "map_tiers_v2.png", 8, 8.5)

ev <- tiers |>
  dplyr::filter(!tier %in% c("No estimate")) |>
  dplyr::select(tier, `Largest month (SD)` = z_peak,
    `Window coverage` = window_coverage, `Skill` = skill_use) |>
  tidyr::pivot_longer(-tier, names_to = "measure", values_to = "value") |>
  dplyr::filter(is.finite(value))

p_ev <- ggplot2::ggplot(ev, ggplot2::aes(value, tier)) +
  ggplot2::geom_vline(xintercept = 0, colour = ahadi[["grey"]]) +
  ggplot2::geom_boxplot(
    outlier.shape = NA, fill = ahadi[["light_blue"]],
    colour = ahadi[["navy"]], linewidth = 0.3, width = 0.6
  ) +
  ggplot2::facet_wrap(~measure, scales = "free_x") +
  ggplot2::labs(
    title = "Forecast anomaly, window coverage and skill by tier",
    subtitle = "Districts with an estimate",
    x = NULL,
    y = NULL,
    caption = paste(
      "Skill is the cross-validated correlation from 08."
    )
  ) +
  plot_theme +
  ggplot2::theme(
    strip.text = ggplot2::element_text(face = "bold", colour = ahadi[["navy"]])
  )

save_fig(p_ev, "fig_tier_evidence.png", 10, 5)

## ---------------------------------------------------------------------------##
# Rainfall against thermal suitability -----------------------------------------
## ---------------------------------------------------------------------------##

# this lived in 07, which runs before 09 and before this script, so it could
# only ever plot 02's five-month mean against 05's tiers while every other
# forecast figure had moved to the largest month and the tiers below. here
# it reads the same z_peak and the same ladder as the map above it

cli::cli_h2("Rainfall and thermal suitability quadrant")

have_ento <- all(c("ds_gam", "vector_group") %in% names(tiers)) &&
  any(!is.na(tiers$ds_gam))

if (!have_ento) {
  cli::cli_alert_warning(
    "No thermal suitability from 07; the quadrant figure is skipped"
  )
} else {
  not_a_tier <- c(
    "6 Routine programming", "Rain falls outside these months", "No estimate"
  )

  backdrop <- tiers |>
    dplyr::filter(!is.na(z_peak), !is.na(ds_gam), !is.na(pfpr_pct))

  # the districts a response plan would actually look at: anything a tier
  # raised, plus high-burden districts with a clear rainfall signal
  focus <- backdrop |>
    dplyr::filter(
      !as.character(tier) %in% not_a_tier |
        (pfpr_pct >= 25 & abs(z_peak) >= rules_v2$wet_z)
    ) |>
    dplyr::arrange(dplyr::desc(pop_sum))

  cli::cli_alert_info(
    "{nrow(focus)} districts on the quadrant,
    {round(sum(focus$pop_sum, na.rm = TRUE) / 1e6, 1)}M people"
  )

  qx <- max(abs(backdrop$z_peak)) * 0.98

  qy <- max(abs(backdrop$ds_gam)) * 0.92

  quad_labels <- data.frame(
    z_peak = c(-qx, qx, -qx, qx),
    ds_gam = c(qy, qy, -qy, -qy),
    hjust = c(0, 1, 0, 1),
    label = c(
      "Drier, but warming into the window:\nfewer sites, faster parasite",
      "Wetter and warming into the window:\nmore sites and faster parasite",
      "Drier and hotter than the window:\nsuppression now, rebound later",
      "Wetter but too hot to gain:\nhabitat up, survival down"
    )
  )

  top_label <- focus |>
    dplyr::slice_max(pop_sum, n = 14)

  p_quad <- ggplot2::ggplot(focus, ggplot2::aes(z_peak, ds_gam)) +
    ggplot2::geom_hline(yintercept = 0, colour = ahadi[["grey"]]) +
    ggplot2::geom_vline(xintercept = 0, colour = ahadi[["grey"]]) +
    ggplot2::geom_point(
      data = backdrop, colour = "#E6E6E6", size = 0.5, alpha = 0.5
    ) +
    ggplot2::geom_text(
      data = quad_labels,
      ggplot2::aes(label = label, hjust = hjust),
      colour = ahadi[["grey_text"]], size = 2.9, lineheight = 1,
      fontface = "italic"
    ) +
    ggplot2::geom_point(
      ggplot2::aes(
        size = pop_sum / 1e6, colour = vector_group, shape = stephensi_country
      ),
      alpha = 0.8
    ) +
    ggplot2::geom_text(
      data = top_label, ggplot2::aes(label = adm2),
      size = 2.6, colour = ahadi[["grey_text"]], vjust = -1.1,
      check_overlap = TRUE
    ) +
    ggplot2::scale_colour_manual(
      values = pal_vectors, name = "Vector group recorded nearby"
    ) +
    ggplot2::scale_shape_manual(
      values = c("FALSE" = 16, "TRUE" = 17),
      labels = c("FALSE" = "No", "TRUE" = "Yes"),
      name = "An. stephensi reported in country"
    ) +
    ggplot2::scale_size_area(max_size = 9, name = "Population (m)") +
    ggplot2::labs(
      title = "Forecast rainfall anomaly against change in thermal suitability",
      subtitle = paste(
        "Each point is a district, coloured if a tier raised it or it carries",
        "25% prevalence with a strong rainfall signal"
      ),
      x = "Forecast rainfall anomaly, largest month (SD of the 1993-2016 normal)",
      y = "Change in An. gambiae thermal suitability",
      caption = paste0(
        "The window is the temperature range in which An. gambiae transmits",
        " best.\n",
        "Pale grey: every other district with an estimate."
      )
    ) +
    plot_theme +
    ggplot2::theme(legend.box = "vertical")

  save_fig(p_quad, "fig_rain_temp_quadrant.png", 9.5, 8)
}

cli::cli_h1("16 complete")
