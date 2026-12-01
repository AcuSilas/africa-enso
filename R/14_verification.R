#####  14 · Does any of it beat doing nothing  #####

cli::cli_h1("14 Held-out verification and decision value")

source(here::here("R", "00_setup.R"))

# inputs : surveys_panel.csv (03b), rain_africa.csv (01), the ADM2 layer
# outputs: hindcast_specs.csv     every specification scored on held-out
#                                 events
#          gate.csv               pass or fail against the bar set here,
#                                 which 15 reads before writing numbers
#          value_curves.csv       relative economic value by cost-loss
#                                 ratio
#          fss_scales.csv         neighbourhood skill by radius
#          conformal.csv          interval width and realised coverage
#          analogues.csv          what happened in past events
#          fig_hindcast_specs.png, fig_value_curves.png, fig_fss.png
#
# 06 scored one specification and failed. this script scores four, on the
# same held-out events, and adds the three things a correlation cannot
# say: whether acting on the warning beats acting on climatology for a
# programme with a given cost of acting, whether the forecast is right at
# a scale larger than the district even when wrong at the district, and
# how wide an honest interval round a district's prediction has to be
#
# the bar below is set before the scores are read, and 16 refuses to write
# a projection for a specification that does not clear it

## ---------------------------------------------------------------------------##
# Parameters -------------------------------------------------------------------
## ---------------------------------------------------------------------------##

# a district counts as having had an upsurge if its observed prevalence
# ran this far above what its own baseline implied
surge_ratio <- 1.2

# the bar. a specification clears it only on all three at once
gate_bar <- list(
  spearman = 0.15,
  auc = 0.55,
  calibration_lo = 0.5,
  calibration_hi = 2.0,
  # a fourth condition, because the three above can all be met by a model
  # whose implied effect sizes are not credible: the largest prevalence
  # ratio the specification implies anywhere must stay inside this band
  amplitude_lo = 0.4,
  amplitude_hi = 2.5
)

# cost-to-loss ratios a programme might face: the cost of acting divided
# by the loss avoided when action lands on a real upsurge
cost_loss <- seq(0.02, 0.9, by = 0.02)

# neighbourhood radii for the scale test, in kilometres
fss_radii <- c(0, 100, 250, 500, 1000)

# the same crossbasis settings as 12
shock_knots <- c(-0.35, 0, 0.35)

lag_df <- 2

# country and year rather than country by year, so a held-out event keeps
# fixed effects it can be predicted from
fe_hind <- "unit_id + adm0 + year + adm0^month + method + age_band"

set.seed(2026)

## ---------------------------------------------------------------------------##
# Panel ------------------------------------------------------------------------
## ---------------------------------------------------------------------------##

cli::cli_h2("Panel")

panel <- read_table("surveys_panel.csv")

lags <- 0:max_lag

for (l in lags) {
  panel[[paste0("shock_l", l)]] <-
    panel[[paste0("pos_l", l)]] + panel[[paste0("neg_l", l)]]
}

shock_cols <- paste0("shock_l", lags)

lag_terms <- c(paste0("pos_l", lags), paste0("neg_l", lags))

panel <- panel[stats::complete.cases(panel[c(shock_cols, lag_terms)]), ]

panel$shock_cum <- rowSums(panel[shock_cols])

shock_range <- stats::quantile(
  unlist(panel[shock_cols]), c(0.005, 0.995), names = FALSE
)

basis_x <- function(x) {
  splines::ns(
    pmin(pmax(x, shock_range[1]), shock_range[2]),
    knots = shock_knots, Boundary.knots = shock_range
  )
}

b_lag <- splines::ns(lags, df = lag_df)

n_x <- ncol(basis_x(0))

cb_names <- paste0("cb", seq_len(n_x * lag_df))

cb <- matrix(0, nrow = nrow(panel), ncol = n_x * lag_df)

for (l in lags) {
  bx <- basis_x(panel[[paste0("shock_l", l)]])

  for (k in seq_len(lag_df)) {
    cols <- ((k - 1) * n_x + 1):(k * n_x)

    cb[, cols] <- cb[, cols] + bx * b_lag[l + 1, k]
  }
}

colnames(cb) <- cb_names

panel[cb_names] <- cb

events <- panel |>
  dplyr::filter(rel_month %in% event_score) |>
  dplyr::count(event) |>
  dplyr::filter(!is.na(event), n >= 30) |>
  dplyr::pull(event)

cli::cli_alert_info(
  "{length(events)} events with enough held-out surveys:
  {paste(events, collapse = ', ')}"
)

## ---------------------------------------------------------------------------##
# A structural predictor that is not fitted at all -----------------------------
## ---------------------------------------------------------------------------##

cli::cli_h2("Water-store predictor")

# the process model of 11 run on observed rainfall: a leaky bucket filled
# by what actually fell, against the same bucket filled by the normal.
# nothing is fitted to prevalence, so it cannot overfit the events
water_decay <- 0.5

hab_half <- 120

rain <- readr::read_csv(
  file.path(paths$tables, "rain_africa.csv"),
  col_types = readr::cols_only(
    unit_id = "c", date = "D", year = "i", month = "i", rain_mm = "d",
    clim_mean = "d"
  ),
  show_col_types = FALSE
) |>
  dplyr::arrange(unit_id, date)

habitat <- rain |>
  dplyr::group_by(unit_id) |>
  dplyr::mutate(
    store_obs = Reduce(
      \(prev, r) water_decay * prev + dplyr::coalesce(r, 0),
      rain_mm, accumulate = TRUE
    ),
    store_clim = Reduce(
      \(prev, r) water_decay * prev + dplyr::coalesce(r, 0),
      clim_mean, accumulate = TRUE
    ),
    hab_obs = store_obs / (store_obs + hab_half),
    hab_clim = store_clim / (store_clim + hab_half),
    hab_ratio = dplyr::lag(hab_obs, 1) / dplyr::lag(hab_clim, 1)
  ) |>
  dplyr::ungroup() |>
  dplyr::select(unit_id, date, hab_ratio)

panel <- dplyr::left_join(panel, habitat, by = c("unit_id", "date"))

## ---------------------------------------------------------------------------##
# Hindcast, four specifications ------------------------------------------------
## ---------------------------------------------------------------------------##

cli::cli_h2("Leave-one-event-out")

fit_spec <- function(spec, train) {
  rhs <- switch(
    spec,
    linear = paste(lag_terms, collapse = " + "),
    cumulative = "shock_cum",
    dlnm = paste(cb_names, collapse = " + "),
    NULL
  )

  if (is.null(rhs)) return(NULL)

  tryCatch(
    fixest::fepois(
      stats::as.formula(paste("positive ~", rhs, "|", fe_hind)),
      data = train, offset = ~ log(examined), notes = FALSE
    ),
    error = function(e) NULL
  )
}

spec_terms <- list(
  linear = lag_terms,
  cumulative = "shock_cum",
  dlnm = cb_names
)

# the prediction with and without the shock, so the ratio is what the
# model says the anomaly did rather than what the district is like
hindcast_spec <- function(spec) {
  lapply(events, function(e) {
    train <- dplyr::filter(panel, !(event %in% e & rel_month >= -5))

    held <- dplyr::filter(panel, event %in% e, rel_month %in% event_score)

    if (nrow(held) == 0) return(NULL)

    if (spec == "process") {
      held$xb <- log(pmax(dplyr::coalesce(held$hab_ratio, 1), 0.2))

      base <- held$examined * sum(held$positive) / sum(held$examined)
    } else {
      fit <- fit_spec(spec, train)

      if (is.null(fit)) return(NULL)

      cf <- stats::coef(fit)

      tt <- intersect(spec_terms[[spec]], names(cf))

      held$xb <- as.vector(as.matrix(held[tt]) %*% cf[tt])

      pred <- suppressMessages(stats::predict(fit, newdata = held))

      base <- pred / exp(held$xb)
    }

    held$base <- base

    held |>
      dplyr::filter(is.finite(base), base > 0) |>
      dplyr::group_by(unit_id, adm0, event) |>
      dplyr::summarise(
        n_surveys = dplyr::n(),
        examined = sum(examined),
        ratio_obs = sum(positive) / sum(base),
        ratio_pred = sum(base * exp(xb)) / sum(base),
        .groups = "drop"
      ) |>
      dplyr::mutate(spec = spec)
  }) |>
    dplyr::bind_rows()
}

specs <- c("linear", "cumulative", "dlnm", "process")

hindcast <- lapply(specs, hindcast_spec) |>
  dplyr::bind_rows() |>
  dplyr::filter(is.finite(ratio_obs), is.finite(ratio_pred), ratio_obs > 0)

# a model can rank districts well and still be wrong about how big the
# change is. the amplitude is refitted on the events the model was not
# scored on, so the correction never sees the event it is applied to
recal_spec <- function(base_spec) {
  d <- hindcast[hindcast$spec == base_spec, ]

  lapply(events, function(e) {
    train <- d[d$event != e, ]

    test <- d[d$event == e, ]

    if (nrow(train) < 50 || nrow(test) == 0) return(NULL)

    # through the origin: a district the model says is unchanged must come
    # out unchanged. with a free intercept the fit absorbs the average
    # level of an event window, which is not something the forecast knows
    # and would hand every district a blanket shift
    fit <- try(
      stats::lm(log(ratio_obs) ~ 0 + log(ratio_pred), data = train,
        weights = train$n_surveys),
      silent = TRUE
    )

    if (inherits(fit, "try-error")) return(NULL)

    test$ratio_pred <- exp(suppressWarnings(
      stats::predict(fit, newdata = test)
    ))

    test$spec <- paste0(base_spec, "_recal")

    test
  }) |>
    dplyr::bind_rows()
}

hindcast <- dplyr::bind_rows(hindcast, recal_spec("dlnm")) |>
  dplyr::filter(is.finite(ratio_pred), ratio_pred > 0)

specs <- c(specs, "dlnm_recal")

# the amplitude correction to carry forward. the leave-one-event-out
# version above is how it is scored; this one is fitted on every held-out
# prediction at once and is what 15 applies to the live forecast
recal_fit <- local({
  d <- hindcast[hindcast$spec == "dlnm", ]

  fit <- stats::lm(log(ratio_obs) ~ 0 + log(ratio_pred), data = d,
    weights = d$n_surveys)

  ci <- stats::confint(fit)

  data.frame(
    spec = "dlnm_recal",
    intercept = 0,
    slope = unname(stats::coef(fit)[1]),
    slope_lo = ci[1, 1],
    slope_hi = ci[1, 2],
    r2 = summary(fit)$r.squared,
    sd_log_pred = stats::sd(log(d$ratio_pred)),
    sd_log_obs = stats::sd(log(d$ratio_obs)),
    n = nrow(d)
  )
})

write_table(recal_fit, "recal_coefficients.csv")

readr::write_csv(
  dplyr::select(hindcast, spec, unit_id, adm0, event, n_surveys, examined,
    ratio_obs, ratio_pred),
  file.path(paths$tables, "hindcast_pairs.csv"),
  na = ""
)

cli::cli_alert_success("Saved {.file hindcast_pairs.csv}")

auc <- function(score, y) {
  if (length(unique(y)) < 2) return(NA_real_)

  r <- rank(score)

  n1 <- sum(y)

  (sum(r[y]) - n1 * (n1 + 1) / 2) / (n1 * sum(!y))
}

score_one <- function(d, label) {
  ok <- d$ratio_obs > 0 & d$ratio_pred > 0

  fit <- try(
    stats::lm(log(ratio_obs) ~ log(ratio_pred), data = d[ok, ],
      weights = d$n_surveys[ok]),
    silent = TRUE
  )

  slope <- if (inherits(fit, "try-error")) NA_real_ else unname(stats::coef(fit)[2])

  data.frame(
    spec = label,
    districts = nrow(d),
    surveys = sum(d$n_surveys),
    spearman = suppressWarnings(
      stats::cor(d$ratio_pred, d$ratio_obs, method = "spearman")
    ),
    calibration_slope = slope,
    auc = auc(d$ratio_pred, d$ratio_obs >= surge_ratio),
    mss = 1 - sum((log(d$ratio_obs) - log(pmax(d$ratio_pred, 0.05)))^2) /
      sum(log(d$ratio_obs)^2)
  )
}

scores <- lapply(specs, function(s) {
  d <- hindcast[hindcast$spec == s, ]

  if (nrow(d) < 30) return(NULL)

  score_one(d, s)
}) |>
  dplyr::bind_rows()

by_event <- hindcast |>
  dplyr::group_split(spec, event) |>
  lapply(function(d) {
    out <- score_one(d, d$spec[1])

    out$event <- d$event[1]

    out
  }) |>
  dplyr::bind_rows()

write_table(dplyr::bind_rows(dplyr::mutate(scores, event = "pooled"), by_event),
  "hindcast_specs.csv")

print(as.data.frame(scores), row.names = FALSE)

## ---------------------------------------------------------------------------##
# The gate ---------------------------------------------------------------------
## ---------------------------------------------------------------------------##

cli::cli_h2("Gate")

amplitude <- hindcast |>
  dplyr::group_by(spec) |>
  dplyr::summarise(
    amp_lo = stats::quantile(ratio_pred, 0.01, names = FALSE),
    amp_hi = stats::quantile(ratio_pred, 0.99, names = FALSE),
    .groups = "drop"
  )

gate <- scores |>
  dplyr::left_join(amplitude, by = "spec") |>
  dplyr::mutate(
    pass_spearman = !is.na(spearman) & spearman >= gate_bar$spearman,
    pass_auc = !is.na(auc) & auc >= gate_bar$auc,
    pass_calibration = !is.na(calibration_slope) &
      calibration_slope >= gate_bar$calibration_lo &
      calibration_slope <= gate_bar$calibration_hi,
    pass_amplitude = !is.na(amp_lo) & amp_lo >= gate_bar$amplitude_lo &
      amp_hi <= gate_bar$amplitude_hi,
    pass = pass_spearman & pass_auc & pass_calibration & pass_amplitude,
    bar_spearman = gate_bar$spearman,
    bar_auc = gate_bar$auc,
    bar_calibration = paste(gate_bar$calibration_lo, "to", gate_bar$calibration_hi)
  )

write_table(gate, "gate.csv")

if (any(gate$pass)) {
  cli::cli_alert_success(
    "Clears the bar: {paste(gate$spec[gate$pass], collapse = ', ')}"
  )
} else {
  cli::cli_alert_warning(
    "No specification clears the bar; 15 will withhold district case numbers"
  )
}

## ---------------------------------------------------------------------------##
# Is it worth acting on --------------------------------------------------------
## ---------------------------------------------------------------------------##

cli::cli_h2("Relative economic value")

# the cost-loss model: acting costs C whatever happens, not acting costs L
# if an upsurge arrives. value is measured against the better of always
# acting and never acting, on the same events
value_for <- function(d, alpha, thresh) {
  obs <- d$ratio_obs >= surge_ratio

  warn <- d$ratio_pred >= thresh

  n <- length(obs)

  hits <- sum(warn & obs) / n

  false <- sum(warn & !obs) / n

  miss <- sum(!warn & obs) / n

  s <- mean(obs)

  e_forecast <- alpha * (hits + false) + miss

  e_climate <- min(alpha, s)

  e_perfect <- alpha * s

  if (e_climate == e_perfect) return(NA_real_)

  (e_climate - e_forecast) / (e_climate - e_perfect)
}

value_curves <- lapply(unique(hindcast$spec), function(s) {
  d <- hindcast[hindcast$spec == s, ]

  if (nrow(d) < 30) return(NULL)

  # the warning threshold is chosen per cost-loss ratio, as a programme
  # would: act more readily when acting is cheap
  thresholds <- stats::quantile(
    d$ratio_pred, seq(0.02, 0.98, by = 0.02), names = FALSE
  )

  lapply(cost_loss, function(a) {
    v <- vapply(thresholds, function(th) value_for(d, a, th), numeric(1))

    data.frame(
      spec = s,
      cost_loss = a,
      value = suppressWarnings(max(v, na.rm = TRUE)),
      best_threshold = thresholds[which.max(v)]
    )
  }) |>
    dplyr::bind_rows()
}) |>
  dplyr::bind_rows() |>
  dplyr::mutate(value = dplyr::if_else(is.finite(value), value, NA_real_))

write_table(value_curves, "value_curves.csv")

best_value <- value_curves |>
  dplyr::group_by(spec) |>
  dplyr::summarise(
    peak_value = max(value, na.rm = TRUE),
    at_cost_loss = cost_loss[which.max(value)],
    share_positive = mean(value > 0, na.rm = TRUE),
    .groups = "drop"
  )

print(as.data.frame(best_value), row.names = FALSE)

## ---------------------------------------------------------------------------##
# Right at what scale ----------------------------------------------------------
## ---------------------------------------------------------------------------##

cli::cli_h2("Neighbourhood skill")

units <- read_units(paths$units, "adm2_id")

cent <- local({
  use_s2 <- sf::sf_use_s2()

  suppressMessages(sf::sf_use_s2(FALSE))

  on.exit(suppressMessages(sf::sf_use_s2(use_s2)))

  suppressWarnings(sf::st_coordinates(
    sf::st_centroid(sf::st_make_valid(sf::st_geometry(units)))
  ))
})

xy <- data.frame(unit_id = units$unit_id, lon = cent[, 1], lat = cent[, 2])

# a forecast can place an upsurge in the wrong district and still be right
# about the region. the fractions skill score asks, at each radius,
# whether the share of neighbouring districts warned matches the share
# that went on to have an upsurge
fss_for <- function(d, radius_km) {
  d <- dplyr::inner_join(d, xy, by = "unit_id")

  if (nrow(d) < 30) return(NA_real_)

  obs <- as.numeric(d$ratio_obs >= surge_ratio)

  warn <- as.numeric(d$ratio_pred >= stats::quantile(d$ratio_pred, 1 - mean(obs)))

  if (radius_km == 0) {
    fo <- obs
    fw <- warn
  } else {
    pts <- sf::st_as_sf(d, coords = c("lon", "lat"), crs = 4326)

    dist <- sf::st_distance(pts)

    near <- units::drop_units(dist) <= radius_km * 1000

    fo <- as.vector(near %*% obs) / rowSums(near)

    fw <- as.vector(near %*% warn) / rowSums(near)
  }

  num <- mean((fw - fo)^2)

  den <- mean(fw^2) + mean(fo^2)

  if (den == 0) return(NA_real_)

  1 - num / den
}

fss <- lapply(unique(hindcast$spec), function(s) {
  d <- hindcast[hindcast$spec == s, ]

  data.frame(
    spec = s,
    radius_km = fss_radii,
    fss = vapply(fss_radii, function(r) fss_for(d, r), numeric(1))
  )
}) |>
  dplyr::bind_rows()

write_table(fss, "fss_scales.csv")

print(as.data.frame(tidyr::pivot_wider(
  fss, names_from = radius_km, values_from = fss
)), row.names = FALSE)

## ---------------------------------------------------------------------------##
# How wide an honest interval is -----------------------------------------------
## ---------------------------------------------------------------------------##

cli::cli_h2("Conformal intervals")

# split conformal: half the held-out districts set the interval width, the
# other half says whether that width actually covers. no distributional
# assumption, and the coverage it reports is the coverage it has
conformal <- lapply(unique(hindcast$spec), function(s) {
  d <- hindcast[hindcast$spec == s, ]

  if (nrow(d) < 60) return(NULL)

  idx <- sample(nrow(d))

  half <- floor(nrow(d) / 2)

  cal <- d[idx[1:half], ]

  test <- d[idx[(half + 1):nrow(d)], ]

  resid <- abs(log(cal$ratio_obs) - log(pmax(cal$ratio_pred, 0.05)))

  lapply(c(0.5, 0.8, 0.9), function(level) {
    q <- stats::quantile(resid, level, names = FALSE)

    covered <- abs(log(test$ratio_obs) - log(pmax(test$ratio_pred, 0.05))) <= q

    data.frame(
      spec = s,
      level = level,
      half_width_log = q,
      multiplicative_width = exp(q),
      realised_coverage = mean(covered),
      n_test = nrow(test)
    )
  }) |>
    dplyr::bind_rows()
}) |>
  dplyr::bind_rows()

write_table(conformal, "conformal.csv")

print(as.data.frame(conformal), row.names = FALSE)

## ---------------------------------------------------------------------------##
# What actually happened last time ---------------------------------------------
## ---------------------------------------------------------------------------##

cli::cli_h2("Analogues")

# the storyline product: no model at all, just the observed ratio in each
# past event, so a district can be told what happened there before
analogues <- hindcast |>
  dplyr::filter(spec == "linear") |>
  dplyr::group_by(event) |>
  dplyr::summarise(
    districts = dplyr::n(),
    median_ratio = stats::median(ratio_obs),
    share_up_20 = mean(ratio_obs >= surge_ratio),
    share_down_20 = mean(ratio_obs <= 1 / surge_ratio),
    p10 = stats::quantile(ratio_obs, 0.1, names = FALSE),
    p90 = stats::quantile(ratio_obs, 0.9, names = FALSE),
    .groups = "drop"
  )

write_table(analogues, "analogues.csv")

print(as.data.frame(analogues), row.names = FALSE)

## ---------------------------------------------------------------------------##
# Figures ----------------------------------------------------------------------
## ---------------------------------------------------------------------------##

cli::cli_h2("Figures")

spec_labels <- c(
  linear = "One coefficient per lag",
  cumulative = "Cumulative shock",
  dlnm = "Spline in shock and lag",
  dlnm_recal = "Spline, amplitude refitted out of sample",
  process = "Water store, nothing fitted"
)

score_long <- dplyr::bind_rows(
  dplyr::mutate(scores, event = "All events"),
  by_event
) |>
  dplyr::select(spec, event, spearman, auc, calibration_slope) |>
  tidyr::pivot_longer(
    c(spearman, auc, calibration_slope), names_to = "measure", values_to = "value"
  ) |>
  dplyr::mutate(
    spec = factor(spec_labels[spec], unname(spec_labels)),
    measure = factor(
      measure,
      c("spearman", "auc", "calibration_slope"),
      c("Rank correlation", "Area under the curve", "Calibration slope")
    )
  ) |>
  dplyr::filter(!is.na(value))

bars <- data.frame(
  measure = factor(
    c("Rank correlation", "Area under the curve"),
    levels = levels(score_long$measure)
  ),
  bar = c(gate_bar$spearman, gate_bar$auc)
)

p_specs <- ggplot2::ggplot(
  score_long, ggplot2::aes(value, spec, colour = event == "All events")
) +
  ggplot2::geom_vline(xintercept = 0, colour = ahadi[["grey"]]) +
  ggplot2::geom_vline(
    data = bars, ggplot2::aes(xintercept = bar),
    colour = ahadi[["golden"]], linetype = "dashed"
  ) +
  ggplot2::geom_point(
    ggplot2::aes(size = event == "All events"), alpha = 0.85
  ) +
  ggplot2::scale_colour_manual(
    values = c(`FALSE` = ahadi[["grey_blue"]], `TRUE` = ahadi[["navy"]]),
    labels = c(`FALSE` = "Single event", `TRUE` = "All events pooled"),
    name = NULL
  ) +
  ggplot2::scale_size_manual(values = c(`FALSE` = 1.6, `TRUE` = 3), guide = "none") +
  ggplot2::facet_wrap(~measure, scales = "free_x") +
  ggplot2::labs(
    title = "Held-out score by specification and measure",
    subtitle = "Each El Nino withheld from the fit in turn",
    x = NULL,
    y = NULL,
    caption = paste(
      "Dashed lines are the bar set before the scores were read. A",
      "calibration slope of 1 would mean the size of the\npredicted change",
      "is right as well as its order."
    )
  ) +
  plot_theme +
  ggplot2::theme(
    strip.text = ggplot2::element_text(face = "bold", colour = ahadi[["navy"]])
  )

save_fig(p_specs, "fig_hindcast_specs.png", 10, 5)

p_value <- ggplot2::ggplot(
  dplyr::filter(value_curves, is.finite(value)),
  ggplot2::aes(cost_loss, value, colour = spec_labels[spec])
) +
  ggplot2::geom_hline(yintercept = 0, colour = ahadi[["grey"]]) +
  ggplot2::geom_line(linewidth = 0.7) +
  ggplot2::scale_colour_manual(values = stats::setNames(
    unname(ahadi[c("navy", "golden", "bright_blue", "dark_yellow",
      "light_green")]),
    unname(spec_labels)
  ), name = NULL) +
  ggplot2::coord_cartesian(ylim = c(-0.3, 1)) +
  ggplot2::guides(colour = ggplot2::guide_legend(nrow = 3)) +
  ggplot2::labs(
    title = "Relative economic value by the cost of acting",
    subtitle = paste0(
      "Value against the better of always acting and never acting, upsurge",
      " defined as ", surge_ratio, " times expected"
    ),
    x = "Cost of acting divided by loss avoided",
    y = "Relative economic value",
    caption = paste(
      "Zero is no better than acting on climatology; one is a perfect",
      "forecast. The warning threshold is chosen\nfor each cost-loss ratio."
    )
  ) +
  plot_theme

save_fig(p_value, "fig_value_curves.png", 8, 6)

p_fss <- ggplot2::ggplot(
  dplyr::filter(fss, is.finite(fss)),
  ggplot2::aes(radius_km, fss, colour = spec_labels[spec])
) +
  ggplot2::geom_line(linewidth = 0.7) +
  ggplot2::geom_point(size = 1.8) +
  ggplot2::scale_colour_manual(values = stats::setNames(
    unname(ahadi[c("navy", "golden", "bright_blue", "dark_yellow",
      "light_green")]),
    unname(spec_labels)
  ), name = NULL) +
  ggplot2::guides(colour = ggplot2::guide_legend(nrow = 3)) +
  ggplot2::labs(
    title = "Fractions skill score by neighbourhood radius",
    subtitle = "Share of districts warned against share with an upsurge, within each radius",
    x = "Radius (km)",
    y = "Fractions skill score",
    caption = paste(
      "A forecast that puts the upsurge in the wrong district but the right",
      "region improves as the radius grows."
    )
  ) +
  plot_theme

save_fig(p_fss, "fig_fss.png", 8, 6)

cli::cli_h1("14 complete")
