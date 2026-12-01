#####  15 · Projected burden, only where it survived the gate  #####

cli::cli_h1("15 Gate-checked projection by unit")

source(here::here("R", "00_setup.R"))

# inputs : gate.csv, conformal.csv (14); hazard_v2_africa.csv (09);
#          response_curve.csv, response_pooled.csv (12);
#          process_season.csv (11); projection_units.csv (04) for the
#          baseline cases and the prevalence-to-incidence elasticity
# outputs: projection_v2_units.csv, projection_v2_country.csv,
#          map_projection_v2.png, fig_reconciliation.png
#
# three things differ from 04. the shock each district carries is the
# lag-weighted monthly one from 09 rather than a five-month average; the
# interval round a district comes from how wrong the model was on held-out
# events rather than from the standard errors of a model that failed its
# own hindcast; and district and country estimates are reconciled, because
# a country's districts are better measured together than apart
#
# if no specification cleared the bar in 14, the case numbers are written
# to the unverified columns only and the headline columns are left empty.
# that is the point of the gate: the pipeline can still be read, but it
# cannot hand anyone a number it could not earn

## ---------------------------------------------------------------------------##
# Parameters -------------------------------------------------------------------
## ---------------------------------------------------------------------------##

# the interval reported round each district, read off the conformal table
report_level <- 0.8

# which fitted response to apply, in order of preference, if it passed
spec_preference <- c("dlnm_recal", "dlnm", "linear", "cumulative", "process")

## ---------------------------------------------------------------------------##
# The gate ---------------------------------------------------------------------
## ---------------------------------------------------------------------------##

cli::cli_h2("Gate")

gate <- read_table("gate.csv")

passed <- gate$spec[gate$pass]

use_spec <- spec_preference[spec_preference %in% passed][1]

gate_pass <- !is.na(use_spec)

if (gate_pass) {
  cli::cli_alert_success("Using the {use_spec} response, which cleared the bar")
} else {
  cli::cli_alert_warning(
    "No specification cleared the bar in 14. Case numbers go to the
    unverified columns and the headline columns stay empty"
  )

  use_spec <- "dlnm"
}

conformal <- read_table("conformal.csv")

cw <- conformal |>
  dplyr::filter(spec == use_spec, level == report_level)

half_width <- if (nrow(cw) == 1) cw$half_width_log[1] else NA_real_

if (is.na(half_width)) {
  cli::cli_alert_warning("No conformal width for {use_spec}; intervals left empty")
} else {
  cli::cli_alert_info(
    "Held-out error at the {100 * report_level}% level: a district's ratio is
    within a factor of {round(exp(half_width), 2)}, realised coverage
    {round(cw$realised_coverage[1], 2)}"
  )
}

## ---------------------------------------------------------------------------##
# Shock to prevalence ----------------------------------------------------------
## ---------------------------------------------------------------------------##

cli::cli_h2("Response applied")

hazard <- read_table("hazard_v2_africa.csv")

curve <- read_table("response_curve.csv")

# the fitted curve is a lookup: a district's lag-weighted shock is read off
# it, held flat outside the range the panel covered rather than
# extrapolated
curve_fun <- stats::approxfun(
  curve$shock, log(curve$pr_ratio), rule = 2
)

# if the specification that cleared the gate is the recalibrated one, the
# same amplitude correction has to be applied here. using the raw curve
# while claiming the recalibrated specification passed would be claiming a
# score the numbers did not earn
recal <- if (file.exists(file.path(paths$tables, "recal_coefficients.csv"))) {
  read_table("recal_coefficients.csv")
} else {
  NULL
}

apply_recal <- grepl("_recal$", use_spec) && !is.null(recal) &&
  nrow(recal) == 1

if (apply_recal) {
  cli::cli_alert_info(
    "Applying the held-out amplitude correction through the origin: slope
    {round(recal$slope[1], 2)} ({round(recal$slope_lo[1], 2)} to
    {round(recal$slope_hi[1], 2)}), on a fit explaining
    {round(100 * recal$r2[1])}% of the held-out variance"
  )
}

old <- read_table("projection_units.csv") |>
  dplyr::select(unit_id, base_window, elasticity, excess_med_v1 = excess_med)

process <- read_table("process_season.csv") |>
  dplyr::select(unit_id, tp_change_mar, tp_change_thm)

# the wet and dry halves of the lag-weighted shock are the hazard's own
# summary from 09, which is what the response was fitted on
units_tbl <- hazard |>
  dplyr::select(
    unit_id, adm0, adm2, pop_sum, pfpr_pct, z_peak, z_weighted, z_season_cal,
    shock_peak, shock_pos_max, shock_neg_min, window_coverage, confidence,
    skill_use
  ) |>
  dplyr::left_join(old, by = "unit_id") |>
  dplyr::left_join(process, by = "unit_id") |>
  dplyr::mutate(
    shock_used = shock_peak,
    log_pr_raw = dplyr::if_else(is.na(shock_used), NA_real_, curve_fun(shock_used)),
    log_pr = if (apply_recal) {
      recal$slope[1] * log_pr_raw
    } else {
      log_pr_raw
    },
    pr_ratio = exp(log_pr),
    # clinical cases move with prevalence through the local elasticity that
    # 04 read off the MAP surfaces
    log_inc = log_pr * dplyr::coalesce(elasticity, 1),
    inc_ratio = exp(log_inc),
    excess_unverified = base_window * (inc_ratio - 1)
  )

cli::cli_alert_info(
  "Shock applied: {sum(!is.na(units_tbl$shock_used))} districts, median
  {round(stats::median(units_tbl$shock_used, na.rm = TRUE), 3)} SD, prevalence
  ratio median {round(stats::median(units_tbl$pr_ratio, na.rm = TRUE), 3)}"
)

## ---------------------------------------------------------------------------##
# Reconciling district and country ---------------------------------------------
## ---------------------------------------------------------------------------##

cli::cli_h2("Reconciliation")

# the districts of a country and the country itself are two forecasts of
# the same thing, made with different amounts of data. summing the
# districts ignores that the country effect is better measured; taking the
# country effect ignores where inside it the rain fell. a variance-weighted
# reconciliation, the diagonal case of the minimum-trace method used for
# hierarchical forecasts, keeps both and lands between them
pooled <- read_table("response_pooled.csv") |>
  dplyr::select(adm0, country_effect = estimate_shrunk, country_se = se_shrunk)

# a country-level base forecast: its own shrunken effect applied to the
# population-weighted shock of its districts
country_base <- units_tbl |>
  dplyr::filter(!is.na(shock_used), !is.na(base_window)) |>
  dplyr::group_by(adm0) |>
  dplyr::summarise(
    shock_country = stats::weighted.mean(shock_used, pmax(base_window, 1)),
    base_window = sum(base_window),
    district_sum = sum(excess_unverified, na.rm = TRUE),
    districts = dplyr::n(),
    .groups = "drop"
  ) |>
  dplyr::left_join(pooled, by = "adm0") |>
  dplyr::mutate(
    country_excess = dplyr::if_else(
      is.na(country_effect), NA_real_,
      base_window * (exp(country_effect * shock_country) - 1)
    )
  )

# weights: the district path carries the held-out error, the country path
# its own standard error. each country lands between the two in proportion
# to the precision of each
# the two paths are not on the same footing. the district path's variance
# is the error it actually made on held-out events; the country effect's
# standard error is a within-sample one, which is always the smaller of
# the two and would therefore win every time. the country path has never
# been scored out of sample at all, so it is allowed to adjust the
# district sum and never to replace it, and the ratio it implies is held
# inside the same amplitude band the gate uses
recon <- country_base |>
  dplyr::mutate(
    country_excess = dplyr::if_else(
      is.na(country_excess), NA_real_,
      pmax(pmin(country_excess, base_window * 1.5), -base_window * 0.6)
    ),
    v_district = (dplyr::coalesce(half_width, 0.5) / 1.28)^2,
    v_country = dplyr::coalesce(country_se, 1)^2,
    w_district = (1 / v_district) / (1 / v_district + 1 / v_country),
    w_district = pmax(w_district, 0.5),
    w_district = dplyr::if_else(is.na(country_excess), 1, w_district),
    # with the gate shut nothing here has earned the right to move the
    # district numbers, so the country path is reported and not blended
    w_district = if (gate_pass) w_district else 1,
    country_reconciled = w_district * district_sum +
      (1 - w_district) * dplyr::coalesce(country_excess, district_sum),
    # the gap is handed back to districts in proportion to how many cases
    # they carry, not in proportion to their own excess. excess cases can
    # be negative and can nearly cancel within a country, and a
    # multiplicative rescaling of a near-zero sum flips signs and
    # explodes: Uganda's districts summed close to zero and the ratio came
    # out at -4.2 before this was additive
    adjustment = country_reconciled - district_sum
  )

cli::cli_alert_info(
  "{sum(!is.na(recon$country_excess))} countries have their own estimate;
  median district weight {round(stats::median(recon$w_district, na.rm = TRUE), 2)},
  median adjustment {format(round(stats::median(recon$adjustment, na.rm = TRUE)), big.mark = ',')}
  cases"
)

## ---------------------------------------------------------------------------##
# Intervals and the withheld columns -------------------------------------------
## ---------------------------------------------------------------------------##

cli::cli_h2("Intervals")

country_base_total <- units_tbl |>
  dplyr::filter(!is.na(shock_used), !is.na(base_window)) |>
  dplyr::group_by(adm0) |>
  dplyr::summarise(base_total = sum(base_window), .groups = "drop")

projection <- units_tbl |>
  dplyr::left_join(
    dplyr::select(recon, adm0, adjustment, w_district), by = "adm0"
  ) |>
  dplyr::left_join(country_base_total, by = "adm0") |>
  dplyr::mutate(
    adjustment = dplyr::coalesce(adjustment, 0),
    share = dplyr::if_else(
      !is.na(base_total) & base_total > 0, base_window / base_total, 0
    ),
    excess_reconciled = excess_unverified + adjustment * dplyr::coalesce(share, 0),
    # a district whose shock is larger than anything the response was
    # fitted on is held at the end of the curve, which is where the panel
    # has least to say. the flag travels with the number
    outside_fitted_range = !is.na(shock_used) &
      (shock_used < min(curve$shock) | shock_used > max(curve$shock)),
    # the interval is the held-out error of the whole chain, not the
    # standard error of one coefficient in it
    excess_lo_unverified = base_window *
      (exp(log_inc - dplyr::coalesce(half_width, NA_real_)) - 1),
    excess_hi_unverified = base_window *
      (exp(log_inc + dplyr::coalesce(half_width, NA_real_)) - 1),
    excess_rel_unverified = dplyr::if_else(
      base_window > 0, excess_reconciled / base_window, NA_real_
    ),
    gate_pass = gate_pass,
    spec_used = use_spec,
    # the headline columns exist only if something earned them
    excess_med = dplyr::if_else(gate_pass, excess_reconciled, NA_real_),
    excess_lo = dplyr::if_else(gate_pass, excess_lo_unverified, NA_real_),
    excess_hi = dplyr::if_else(gate_pass, excess_hi_unverified, NA_real_),
    excess_rel = dplyr::if_else(gate_pass, excess_rel_unverified, NA_real_),
    withheld_reason = dplyr::if_else(
      gate_pass, NA_character_,
      "No response specification cleared the held-out bar in 14"
    )
  ) |>
  dplyr::relocate(unit_id, adm0, adm2)

write_table(projection, "projection_v2_units.csv")

country <- projection |>
  dplyr::group_by(adm0) |>
  dplyr::summarise(
    units = dplyr::n(),
    units_outside_range = sum(outside_fitted_range, na.rm = TRUE),
    base_window = sum(base_window, na.rm = TRUE),
    excess_unverified = sum(excess_reconciled, na.rm = TRUE),
    excess_lo_unverified = sum(excess_lo_unverified, na.rm = TRUE),
    excess_hi_unverified = sum(excess_hi_unverified, na.rm = TRUE),
    excess_v1 = sum(excess_med_v1, na.rm = TRUE),
    tp_change_thm = stats::median(tp_change_thm, na.rm = TRUE),
    .groups = "drop"
  ) |>
  dplyr::mutate(
    excess_rel_unverified = dplyr::if_else(
      base_window > 0, excess_unverified / base_window, NA_real_
    ),
    # gate_pass is one value for the whole run, not one per country
    excess = if (gate_pass) excess_unverified else NA_real_
  ) |>
  dplyr::arrange(dplyr::desc(excess_unverified))

write_table(country, "projection_v2_country.csv")

cli::cli_alert_info(
  "Continental total, unverified: {format(round(sum(country$excess_unverified)), big.mark = ',')}
  excess cases on a base of {format(round(sum(country$base_window)), big.mark = ',')}
  ({round(100 * sum(country$excess_unverified) / sum(country$base_window), 2)}%)"
)

print(as.data.frame(utils::head(
  dplyr::select(country, adm0, units, base_window, excess_unverified,
    excess_rel_unverified, excess_v1), 12
)), row.names = FALSE)

## ---------------------------------------------------------------------------##
# Map and figure ---------------------------------------------------------------
## ---------------------------------------------------------------------------##

cli::cli_h2("Map")

units <- read_units(paths$units, "adm2_id")

map_base <- simplify_for_map(units)

rel_breaks <- c(-Inf, -0.10, -0.03, -0.01, 0.01, 0.03, 0.10, Inf)

rel_labels <- c(
  "Down over 10%", "Down 3 to 10%", "Down 1 to 3%", "Within 1%",
  "Up 1 to 3%", "Up 3 to 10%", "Up over 10%"
)

pal_rel <- stats::setNames(
  c("#5EAADD", "#AADEE9", "#D7EEF4", "#F2F2F3", "#F6E1A8", "#FFC225",
    "#AA9B33", "#FFFFFF"),
  c(rel_labels, "No estimate")
)

map_rel <- map_base |>
  dplyr::left_join(
    dplyr::select(projection, unit_id, excess_rel_unverified), by = "unit_id"
  ) |>
  dplyr::mutate(
    cls = as.character(cut(excess_rel_unverified, rel_breaks, labels = rel_labels)),
    cls = factor(dplyr::coalesce(cls, "No estimate"), names(pal_rel))
  )

p_rel <- ggplot2::ggplot(map_rel) +
  ggplot2::geom_sf(ggplot2::aes(fill = cls), colour = NA) +
  ggplot2::geom_sf(
    data = country_lines(units), fill = NA,
    colour = ahadi[["grey_text"]], linewidth = 0.15
  ) +
  ggplot2::scale_fill_manual(values = pal_rel, drop = FALSE, name = NULL) +
  ggplot2::guides(
    fill = ggplot2::guide_legend(
      nrow = 1, override.aes = list(colour = ahadi[["grey"]], linewidth = 0.3)
    )
  ) +
  ggplot2::labs(
    title = "Modelled change in cases over the forecast window",
    subtitle = paste0(
      "Lag-weighted shock through the ", use_spec, " response, reconciled",
      " with country estimates, ",
      format(min(target_dates), "%b %Y"), " to ",
      format(max(target_dates), "%b %Y")
    ),
    caption = if (gate_pass) {
      "The response used here cleared the held-out bar in 14."
    } else {
      paste(
        "No response cleared the held-out bar in 14, so these are the",
        "unverified columns: a model output,\nnot a forecast anyone should",
        "allocate against."
      )
    }
  ) +
  map_theme

save_fig(p_rel, "map_projection_v2.png", 8, 8.5)

recon_plot <- recon |>
  dplyr::filter(is.finite(district_sum), is.finite(country_reconciled)) |>
  dplyr::mutate(adm0 = stats::reorder(adm0, district_sum))

p_recon <- ggplot2::ggplot(recon_plot) +
  ggplot2::geom_hline(yintercept = 0, colour = ahadi[["grey"]]) +
  ggplot2::geom_segment(
    ggplot2::aes(x = adm0, xend = adm0, y = district_sum / 1e3,
      yend = country_reconciled / 1e3),
    colour = ahadi[["grey"]]
  ) +
  ggplot2::geom_point(
    ggplot2::aes(adm0, district_sum / 1e3, colour = "Sum of districts"), size = 1.8
  ) +
  ggplot2::geom_point(
    ggplot2::aes(adm0, country_reconciled / 1e3, colour = "After reconciling"),
    size = 1.8
  ) +
  ggplot2::scale_colour_manual(
    values = c(`Sum of districts` = ahadi[["grey_blue"]],
      `After reconciling` = ahadi[["navy"]]),
    name = NULL
  ) +
  ggplot2::coord_flip() +
  ggplot2::labs(
    title = "Country excess cases, districts summed and reconciled",
    subtitle = "Against a variance-weighted blend with the country's own effect",
    x = NULL,
    y = "Excess cases over the window (thousands)",
    caption = paste(
      "The blend weights each path by its own precision: the held-out error",
      "for districts, the standard error\nfor the country effect."
    )
  ) +
  plot_theme

save_fig(p_recon, "fig_reconciliation.png", 8, 8)

cli::cli_h1("15 complete")
