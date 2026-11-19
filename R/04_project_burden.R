#####  04 · Projected excess malaria cases from the El Niño forecast  #####

cli::cli_h1("04 Projected El Niño excess cases by unit")

source(here::here("R", "00_setup.R"))

# inputs : hazard_members_africa.csv, hazard_africa.csv (02);
#          response_vcov.csv, response_meta.csv, response_by_class.csv (03);
#          rain_africa.csv, tele_africa.csv (01); MAP PfPR and Pf incidence
#          surfaces and the WorldPop mosaic; data/baseline_cases.csv
#          (unit_id, annual_cases) optionally overrides the MAP baseline
# outputs: elasticity.csv, projection_units.csv, projection_country.csv,
#          map_projected_change.png
#
# the survey response gives the change in prevalence per SD of rainfall
# anomaly, by lag. for each forecast centre and each draw of the response,
# the monthly prevalence change is exp(sum over lags of beta x lagged
# anomaly); clinical cases move by that log change times the local
# prevalence-to-incidence elasticity, read off MAP's own 2025 surfaces.
# excess = baseline cases x (relative change - 1) over the forecast months
# plus the lag tail; months outside the forecast count as normal

set.seed(2026)

## ---------------------------------------------------------------------------##
# Inputs -----------------------------------------------------------------------
## ---------------------------------------------------------------------------##

hazard <- read_table("hazard_africa.csv")

members <- read_table("hazard_members_africa.csv")

rv <- read_table("response_vcov.csv")

lag_terms <- rv$term

beta <- stats::setNames(rv$estimate, lag_terms)

vcov_beta <- as.matrix(rv[, lag_terms])

rownames(vcov_beta) <- lag_terms

pos_terms <- lag_terms[startsWith(lag_terms, "pos")]

neg_terms <- lag_terms[startsWith(lag_terms, "neg")]

unit_ids <- hazard$unit_id

n_u <- length(unit_ids)

units <- read_units(paths$units, "adm2_id")

units <- units[match(unit_ids, units$unit_id), ]

proj_dates <- seq(
  target_dates[1],
  by = "month",
  length.out = length(target_dates) + max_lag
)

n_p <- length(proj_dates)

unit_row <- rep(seq_len(n_u), times = n_p)

## ---------------------------------------------------------------------------##
# Response draws, transfer and transmission level ------------------------------
## ---------------------------------------------------------------------------##

cli::cli_h2("Response function draws")

# rows of delta ~ N(0, V): beta draws are beta + delta
delta <- matrix(stats::rnorm(n_draws * length(beta)), n_draws) %*%
  chol(vcov_beta + diag(1e-12, length(beta)))

colnames(delta) <- lag_terms

meta <- read_table("response_meta.csv")

est_adm0 <- meta$adm0[meta$n_surveys >= min_surveys_country]

transferred <- !hazard$adm0 %in% est_adm0

sd_scale <- ifelse(transferred, sqrt(transfer_inflation), 1)

cli::cli_alert_info(
  "{length(est_adm0)} countr{?y/ies} with >= {min_surveys_country} surveys;
  {sum(transferred)} of {n_u} units borrow the pooled effect"
)

# effect by transmission level, applied as a ratio to the main cumulative
# effect, only where the main effect is clearly positive; capped at 0.25-4x
scale_pos <- rep(1, n_u)

scale_neg <- rep(1, n_u)

class_file <- file.path(paths$tables, "response_by_class.csv")

if (file.exists(class_file)) {
  main_cum <- c(pos = sum(beta[pos_terms]), neg = sum(beta[neg_terms]))

  main_se <- c(
    pos = sqrt(sum(vcov_beta[pos_terms, pos_terms])),
    neg = sqrt(sum(vcov_beta[neg_terms, neg_terms]))
  )

  ratios <- readr::read_csv(class_file, show_col_types = FALSE) |>
    dplyr::mutate(
      ok = main_cum[shock] / main_se[shock] > 2 & estimate > 0,
      ratio = dplyr::if_else(
        ok,
        pmin(pmax(estimate / main_cum[shock], 0.25), 4),
        1
      )
    )

  unit_class <- as.character(
    cut(
      hazard$pfpr_pct,
      c(-Inf, 5, 25, Inf),
      labels = c("PfPR <5%", "PfPR 5-25%", "PfPR >=25%"),
      right = FALSE
    )
  )

  pick_ratio <- function(s) {
    r <- ratios[ratios$shock == s, ]

    dplyr::coalesce(r$ratio[match(unit_class, r$trans_class)], 1)
  }

  scale_pos <- pick_ratio("pos")

  scale_neg <- pick_ratio("neg")

  print(as.data.frame(dplyr::select(ratios, trans_class, shock, ratio)))
}

## ---------------------------------------------------------------------------##
# MAP incidence: case conversion and baseline cases ----------------------------
## ---------------------------------------------------------------------------##

cli::cli_h2("MAP prevalence-incidence relationship")

if (!file.exists(paths$inc_raster) && !test_mode) {
  inc_id <- sub("Parasite_Rate", "Incidence_Rate", pfpr_dataset_id)

  res <- try(
    malariaAtlas::getRaster(
      dataset_id = inc_id,
      year = pfpr_year,
      extent = matrix(c(-20, -36, 55, 38), nrow = 2)
    ),
    silent = TRUE
  )

  if (inherits(res, "try-error")) {
    cli::cli_alert_warning(
      "Could not download {inc_id}; check the id in malariaAtlas::listRaster()"
    )
  } else {
    terra::writeRaster(res, paths$inc_raster, overwrite = TRUE)
  }
}

have_inc <- file.exists(paths$inc_raster) && file.exists(paths$pfpr_raster)

elasticity <- data.frame(pfpr = c(0, 1), elasticity = c(1, 1))

if (have_inc) {
  pf <- terra::rast(paths$pfpr_raster)[[1]]

  inc <- terra::rast(paths$inc_raster)[[1]]

  if (!terra::compareGeom(pf, inc, stopOnError = FALSE)) {
    inc <- terra::resample(inc, pf, method = "bilinear")
  }

  px <- data.frame(
    p = terra::values(pf, mat = FALSE),
    i = terra::values(inc, mat = FALSE)
  ) |>
    dplyr::filter(p > 0.001, p < 0.95, i > 0)

  # MAP publishes cases per 1,000 population per year
  inc_scale <- if (stats::quantile(px$i, 0.99) > 5) 1000 else 1

  # slope of log incidence on log prevalence across pixels, binned then
  # smoothed: the % change in cases per 1% change in prevalence
  elasticity <- px |>
    dplyr::mutate(
      lp = log(p),
      li = log(i / inc_scale),
      bin = dplyr::ntile(lp, 40)
    ) |>
    dplyr::group_by(bin) |>
    dplyr::summarise(lp = mean(lp), li = mean(li), .groups = "drop") |>
    dplyr::arrange(lp) |>
    dplyr::mutate(
      slope = (dplyr::lead(li) - dplyr::lag(li)) /
        (dplyr::lead(lp) - dplyr::lag(lp)),
      slope = dplyr::coalesce(slope, dplyr::lead(slope), dplyr::lag(slope)),
      smooth = as.numeric(stats::filter(slope, rep(1 / 5, 5), sides = 2)),
      elasticity = pmin(pmax(dplyr::coalesce(smooth, slope), 0), 1.5),
      pfpr = exp(lp)
    ) |>
    dplyr::select(pfpr, elasticity)

  write_table(elasticity, "elasticity.csv")
} else {
  cli::cli_alert_warning(
    "No MAP incidence surface: cases assumed to move with prevalence"
  )
}

elas <- stats::approx(
  elasticity$pfpr,
  elasticity$elasticity,
  xout = hazard$pfpr_pct / 100,
  rule = 2
)$y |>
  dplyr::coalesce(1)

# baseline: your override, else MAP incidence x population, else none
annual <- if (file.exists(paths$baseline)) {
  readr::read_csv(
    paths$baseline,
    col_types = readr::cols(unit_id = "c", .default = "?"),
    show_col_types = FALSE
  )
} else if (have_inc && file.exists(paths$pop_raster)) {
  pop_on_inc <- terra::project(
    terra::rast(paths$pop_raster)[[1]],
    inc,
    method = "sum"
  )

  rate <- exactextractr::exact_extract(
    inc / inc_scale,
    units,
    "weighted_mean",
    weights = pop_on_inc,
    progress = FALSE
  )

  data.frame(unit_id = unit_ids, annual_cases = rate * hazard$pop_sum)
} else {
  NULL
}

has_baseline <- !is.null(annual)

if (!has_baseline) {
  cli::cli_alert_warning("No baseline cases: reporting relative change only")

  annual <- data.frame(unit_id = unit_ids, annual_cases = 1)
}

# monthly share of annual cases follows rainfall one month earlier, with a
# floor so dry months still carry some cases
weights <- read_table("rain_africa.csv") |>
  dplyr::distinct(unit_id, month, clim_mean) |>
  dplyr::mutate(month_cases = month %% 12 + 1) |>
  dplyr::group_by(unit_id) |>
  dplyr::mutate(
    w = clim_mean + 0.1 * mean(clim_mean),
    w = w / sum(w)
  ) |>
  dplyr::ungroup() |>
  dplyr::select(unit_id, month = month_cases, w)

base <- tidyr::expand_grid(unit_id = unit_ids, date = proj_dates) |>
  dplyr::mutate(month = as.integer(format(date, "%m"))) |>
  dplyr::left_join(weights, by = c("unit_id", "month")) |>
  dplyr::left_join(
    dplyr::select(annual, unit_id, annual_cases),
    by = "unit_id"
  ) |>
  dplyr::mutate(cases = dplyr::coalesce(annual_cases * w, 0))

base_mat <- matrix(
  base$cases[
    order(match(base$date, proj_dates), match(base$unit_id, unit_ids))
  ],
  nrow = n_u
)

base_window <- rowSums(base_mat)

## ---------------------------------------------------------------------------##
# Projection -------------------------------------------------------------------
## ---------------------------------------------------------------------------##

cli::cli_h2("Monte Carlo projection")

shift_right <- function(m, l) {
  if (l == 0) return(m)

  cbind(matrix(0, nrow(m), l), m[, seq_len(ncol(m) - l), drop = FALSE])
}

# prevalence change (central) and excess cases (central and per draw) from
# a unit x month matrix of rainfall anomalies
project <- function(shock) {
  x_pos <- sapply(0:max_lag, function(l) {
    as.vector(pmax(shift_right(shock, l), 0))
  })

  x_neg <- sapply(0:max_lag, function(l) {
    as.vector(pmin(shift_right(shock, l), 0))
  })

  lp_hat <- as.vector(
    (x_pos %*% beta[pos_terms]) * scale_pos[unit_row] +
      (x_neg %*% beta[neg_terms]) * scale_neg[unit_row]
  )

  lr_hat <- lp_hat * elas[unit_row]

  lr_dev <- (
    (x_pos %*% t(delta[, pos_terms])) * scale_pos[unit_row] +
      (x_neg %*% t(delta[, neg_terms])) * scale_neg[unit_row]
  ) * (elas * sd_scale)[unit_row]

  list(
    prev = matrix(lp_hat, nrow = n_u),
    central = rowsum(as.vector(base_mat) * (exp(lr_hat) - 1), unit_row),
    draws = rowsum(as.vector(base_mat) * (exp(lr_hat + lr_dev) - 1), unit_row)
  )
}

shock_matrix <- function(df) {
  s <- matrix(0, n_u, n_p)

  idx <- cbind(match(df$unit_id, unit_ids), match(df$date, proj_dates))

  ok <- stats::complete.cases(idx)

  s[idx[ok, , drop = FALSE]] <- dplyr::coalesce(df$z[ok], 0)

  s
}

centres <- unique(members$centre)

runs <- lapply(centres, function(cc) {
  project(shock_matrix(members[members$centre == cc, ]))
})

sims <- do.call(cbind, lapply(runs, `[[`, "draws"))

central <- rowMeans(do.call(cbind, lapply(runs, `[[`, "central")))

# largest monthly prevalence change (signed), averaged over centres
prev_mean <- Reduce(`+`, lapply(runs, `[[`, "prev")) / length(runs)

prev_peak <- apply(prev_mean, 1, function(v) v[which.max(abs(v))])

# empirical cross-check: teleconnection x CPC RONI outlook instead of the
# dynamical forecast
emp <- read_table("tele_africa.csv") |>
  dplyr::select(unit_id, month, b_smooth) |>
  dplyr::inner_join(
    data.frame(
      date = target_dates,
      month = as.integer(format(target_dates, "%m")),
      roni = roni_outlook
    ),
    by = "month",
    relationship = "many-to-many"
  ) |>
  dplyr::mutate(z = b_smooth * roni)

central_emp <- project(shock_matrix(emp))$central

q <- matrixStats::rowQuantiles(sims, probs = c(0.1, 0.5, 0.9))

rel <- sims / base_window

projection <- hazard |>
  dplyr::select(unit_id, adm0, adm2, pop_sum, pfpr_pct, z_season, confidence) |>
  dplyr::mutate(
    pfpr_change_peak = exp(prev_peak) - 1,
    elasticity = elas,
    base_window = base_window,
    excess_central = as.vector(central),
    excess_p10 = q[, 1],
    excess_med = q[, 2],
    excess_p90 = q[, 3],
    excess_rel = q[, 2] / base_window,
    excess_rel_emp = as.vector(central_emp) / base_window,
    p_exceed = rowMeans(rel > tier_rules$surge_rel),
    p_decrease = rowMeans(rel < -tier_rules$surge_rel),
    transferred = transferred
  )

# without a baseline, absolute cases are meaningless; keep relative columns
if (!has_baseline) {
  projection <- projection |>
    dplyr::mutate(dplyr::across(
      c(base_window, excess_central, excess_p10, excess_med, excess_p90),
      \(x) NA_real_
    ))
}

write_table(projection, "projection_units.csv")

# country totals with uncertainty (sum the draws, then take quantiles)
if (has_baseline) {
  country <- lapply(split(seq_len(n_u), hazard$adm0), function(i) {
    tot <- colSums(sims[i, , drop = FALSE])

    data.frame(
      units = length(i),
      base_window = sum(base_window[i]),
      excess_p10 = stats::quantile(tot, 0.1),
      excess_med = stats::quantile(tot, 0.5),
      excess_p90 = stats::quantile(tot, 0.9)
    )
  }) |>
    dplyr::bind_rows(.id = "adm0") |>
    dplyr::mutate(excess_rel = excess_med / base_window) |>
    dplyr::arrange(dplyr::desc(excess_med))

  write_table(country, "projection_country.csv")

  print(utils::head(as.data.frame(country), 10))
}

## ---------------------------------------------------------------------------##
# Map --------------------------------------------------------------------------
## ---------------------------------------------------------------------------##

cli::cli_h2("Projection map")

rel_breaks <- c(-Inf, -0.2, -0.1, -0.02, 0.02, 0.1, 0.2, Inf)

rel_labels <- c(
  "Down 20% or more", "Down 10-20%", "Down 2-10%", "Within 2%",
  "Up 2-10%", "Up 10-20%", "Up 20% or more"
)

map_data <- units |>
  sf::st_simplify(preserveTopology = TRUE, dTolerance = 0.01) |>
  suppressWarnings() |>
  dplyr::left_join(
    dplyr::select(projection, unit_id, excess_rel),
    by = "unit_id"
  ) |>
  dplyr::mutate(rel_class = cut(excess_rel, rel_breaks, labels = rel_labels))

p <- ggplot2::ggplot(map_data) +
  ggplot2::geom_sf(
    ggplot2::aes(fill = rel_class),
    colour = NA,
    show.legend = TRUE
  ) +
  ggplot2::geom_sf(
    data = country_lines(map_data),
    fill = NA,
    colour = ahadi[["grey_text"]],
    linewidth = 0.2
  ) +
  ggplot2::scale_fill_manual(
    values = pal_dry_wet,
    drop = FALSE,
    na.value = "white",
    na.translate = FALSE,
    name = NULL
  ) +
  ggplot2::guides(
    fill = ggplot2::guide_legend(
      nrow = 2,
      override.aes = list(colour = ahadi[["grey"]], linewidth = 0.3)
    )
  ) +
  ggplot2::labs(
    title = "Projected change in malaria cases if nothing extra is done",
    subtitle = paste0(
      format(min(proj_dates), "%b %Y"), " to ",
      format(max(proj_dates), "%b %Y"),
      "; median of ", length(centres), " centres x ", n_draws, " response draws"
    ),
    caption = paste(
      "Response estimated from survey prevalence; converted to cases with",
      "MAP's prevalence-incidence surface."
    )
  ) +
  map_theme

save_fig(p, "map_projected_change.png", 8, 8.5)

cli::cli_h1("04 complete")
