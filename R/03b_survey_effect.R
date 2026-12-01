#####  03b · El Niño effect on infection, from survey prevalence  #####

cli::cli_h1("03b El Niño effect on observed parasite prevalence")

source(here::here("R", "00_setup.R"))

# inputs : MAP open Pf survey points (malariaAtlas::getPR, cached on the
#          first run); DHS/MIS clusters from 03a (data/dhs_clusters.csv);
#          the Africa ADM2 layer and table; tele_africa.csv and
#          rain_africa.csv from 01
# outputs: surveys_panel.csv, response_function.csv, response_vcov.csv,
#          response_by_class.csv, response_meta.csv, diagnostics.csv,
#          response_cumulative.png
#
# each survey counts positives among those examined at one place and month.
# the ENSO shock is the rainfall anomaly El Niño implies for that district
# in the 0 to max_lag months before (teleconnection x RONI), wet and dry
# separately. a Poisson model of positives with log(examined) as offset
# gives the change in prevalence (log ratio) per SD of shock. district,
# country x year and country x calendar-month fixed effects remove place,
# national scale-up and the usual survey season; test method and age band
# are absorbed too. no routine data are needed

## ---------------------------------------------------------------------------##
# Survey points ----------------------------------------------------------------
## ---------------------------------------------------------------------------##

cli::cli_h2("Survey points")

pr_cols <- c(
  "dhs_id", "latitude", "longitude", "month_start", "year_start",
  "month_end", "year_end", "lower_age", "upper_age", "examined",
  "positive", "method", "country_id"
)

if (!file.exists(paths$pr_surveys)) {
  if (test_mode) cli::cli_abort("Run R/99_simulate_test_data.R first")

  cli::cli_alert_info("Downloading MAP open Pf survey points for Africa")

  malariaAtlas::getPR(continent = "Africa", species = "Pf") |>
    as.data.frame() |>
    dplyr::select(dplyr::any_of(pr_cols)) |>
    readr::write_csv(paths$pr_surveys)
}

read_points <- function(f) {
  readr::read_csv(
    f,
    col_types = readr::cols(
      .default = "?", dhs_id = "c", method = "c", country_id = "c"
    ),
    show_col_types = FALSE
  ) |>
    suppressWarnings()
}

surveys <- read_points(paths$pr_surveys) |>
  dplyr::mutate(source = "MAP")

for (v in c("dhs_id", "country_id")) {
  if (!v %in% names(surveys)) surveys[[v]] <- NA_character_
}

n_dup <- 0

# DHS/MIS clusters from 03a. MAP's open points can hold copies of DHS
# clusters, so MAP rows tagged with a DHS id in a country and year that 03a
# downloaded are dropped
if (file.exists(paths$dhs_clusters)) {
  dhs <- read_points(paths$dhs_clusters) |>
    dplyr::mutate(source = "DHS/MIS")

  dup <- !is.na(surveys$dhs_id) &
    paste(surveys$country_id, surveys$year_start) %in%
      paste(dhs$country_id, dhs$year_start)

  n_dup <- sum(dup)

  surveys <- dplyr::bind_rows(surveys[!dup, ], dhs)

  cli::cli_alert_info(
    "Added {nrow(dhs)} DHS/MIS clusters; dropped {n_dup} MAP cop{?y/ies}"
  )
}

roni <- read_roni()

mid_age <- function(lo, up) (lo + pmin(up, 15)) / 2

surveys <- surveys |>
  dplyr::filter(
    !is.na(latitude), !is.na(longitude),
    !is.na(month_start), !is.na(year_start),
    year_start >= min(tele_years),
    !is.na(examined), examined >= min_examined[source],
    !is.na(positive), positive >= 0, positive <= examined
  ) |>
  dplyr::mutate(
    month_end = dplyr::coalesce(month_end, month_start),
    year_end = dplyr::coalesce(year_end, year_start),
    span = 12 * (year_end - year_start) + month_end - month_start + 1,
    date = as.Date(sprintf("%d-%02d-01", year_start, month_start)),
    year = year_start,
    month = month_start,
    method = dplyr::coalesce(method, "Unknown"),
    age_band = dplyr::case_when(
      is.na(lower_age) | is.na(upper_age) ~ "unknown",
      upper_age >= 99 ~ "all ages",
      mid_age(lower_age, upper_age) < 5 ~ "under 5",
      mid_age(lower_age, upper_age) < 10 ~ "5 to 9",
      TRUE ~ "10 to 15"
    )
  ) |>
  dplyr::filter(span <= max_survey_months, date <= max(roni$date))

# points to districts (GEOS on the plane, as in africa_enso_vs_pfpr_adm2.R)
units <- read_units(paths$units, "adm2_id")

use_s2 <- sf::sf_use_s2()

suppressMessages(sf::sf_use_s2(FALSE))

surveys <- surveys |>
  sf::st_as_sf(
    coords = c("longitude", "latitude"),
    crs = 4326,
    remove = FALSE
  ) |>
  sf::st_join(dplyr::select(units, unit_id, adm0), join = sf::st_within) |>
  suppressMessages() |>
  sf::st_drop_geometry() |>
  dplyr::filter(!is.na(unit_id))

suppressMessages(sf::sf_use_s2(use_s2))

if (nrow(surveys) == 0) cli::cli_abort("No usable survey points")

## ---------------------------------------------------------------------------##
# Shocks before (and, as a placebo, after) each survey -------------------------
## ---------------------------------------------------------------------------##

cli::cli_h2("ENSO shocks per survey")

tele <- read_table("tele_africa.csv") |>
  dplyr::select(unit_id, month, b_smooth)

z_obs <- read_table("rain_africa.csv") |>
  dplyr::select(unit_id, date, z)

key_tele <- paste(tele$unit_id, tele$month)

key_z <- paste(z_obs$unit_id, z_obs$date)

# ENSO-driven and observed (all-cause) rainfall anomaly k months from the
# survey month; dry months carry no anomaly
shock_at <- function(k) {
  d <- shift_months(surveys$date, k)

  b <- tele$b_smooth[
    match(paste(surveys$unit_id, as.integer(format(d, "%m"))), key_tele)
  ]

  list(
    enso = dplyr::coalesce(b, 0) * roni$roni[match(d, roni$date)],
    obs = dplyr::coalesce(z_obs$z[match(paste(surveys$unit_id, d), key_z)], 0)
  )
}

for (l in 0:max_lag) {
  s <- shock_at(-l)

  surveys[[paste0("pos_l", l)]] <- pmax(s$enso, 0)

  surveys[[paste0("neg_l", l)]] <- pmin(s$enso, 0)

  surveys[[paste0("obs_pos_l", l)]] <- pmax(s$obs, 0)

  surveys[[paste0("obs_neg_l", l)]] <- pmin(s$obs, 0)
}

for (l in 1:3) {
  s <- shock_at(l)

  surveys[[paste0("pos_f", l)]] <- pmax(s$enso, 0)

  surveys[[paste0("neg_f", l)]] <- pmin(s$enso, 0)
}

lag_terms <- c(paste0("pos_l", 0:max_lag), paste0("neg_l", 0:max_lag))

lead_terms <- c(paste0("pos_f", 1:3), paste0("neg_f", 1:3))

obs_terms <- paste0("obs_", lag_terms)

# position relative to each El Niño onset (for the hindcast)
rel <- lapply(seq_along(enso_onsets), function(i) {
  months_between(enso_onsets[i], surveys$date)
}) |>
  do.call(what = cbind)

hit <- apply(rel, 1, function(x) which(x %in% event_window)[1])

adm2 <- readr::read_csv(
  paths$adm2_csv,
  col_types = readr::cols(adm2_id = "c", adm0 = "c", .default = "?"),
  show_col_types = FALSE
)

surveys <- surveys |>
  dplyr::mutate(
    event = format(enso_onsets, "%Y")[hit],
    rel_month = rel[cbind(seq_len(nrow(rel)), dplyr::coalesce(hit, 1L))],
    rel_month = dplyr::if_else(is.na(hit), NA_real_, rel_month),
    pos_cum = rowSums(dplyr::pick(dplyr::all_of(lag_terms[1:(max_lag + 1)]))),
    neg_cum = rowSums(dplyr::pick(dplyr::all_of(lag_terms[-(1:(max_lag + 1))])))
  ) |>
  dplyr::left_join(
    dplyr::select(adm2, unit_id = adm2_id, pfpr_pct),
    by = "unit_id"
  ) |>
  dplyr::mutate(
    trans_class = cut(
      pfpr_pct,
      c(-Inf, 5, 25, Inf),
      labels = c("PfPR <5%", "PfPR 5-25%", "PfPR >=25%"),
      right = FALSE
    )
  )

write_table(
  dplyr::select(
    surveys, source, unit_id, adm0, date, year, month, method, age_band,
    examined, positive, pfpr_pct, event, rel_month, dplyr::all_of(lag_terms)
  ),
  "surveys_panel.csv"
)

cli::cli_alert_info(
  "{nrow(surveys)} surveys, {format(sum(surveys$examined), big.mark = ',')}
  people examined, {dplyr::n_distinct(surveys$unit_id)} districts,
  {dplyr::n_distinct(surveys$adm0)} countries"
)

## ---------------------------------------------------------------------------##
# Prevalence response ----------------------------------------------------------
## ---------------------------------------------------------------------------##

cli::cli_h2("Prevalence response to ENSO shocks")

fe_main <- "unit_id + adm0^year + adm0^month + method + age_band"

fe_loose <- "unit_id + adm0 + year + adm0^month + method + age_band"

fit_pois <- function(rhs, fe = fe_main, data = surveys) {
  fixest::fepois(
    stats::as.formula(paste("positive ~", rhs, "|", fe)),
    data = data,
    offset = ~ log(examined),
    cluster = ~unit_id,
    notes = FALSE
  )
}

wald_p <- function(fit, terms) {
  b <- stats::coef(fit)[terms]

  v <- stats::vcov(fit)[terms, terms]

  stat <- tryCatch(
    as.numeric(t(b) %*% solve(v, b)),
    error = function(e) NA_real_
  )

  stats::pchisq(stat, df = length(terms), lower.tail = FALSE)
}

lag_rhs <- paste(lag_terms, collapse = " + ")

fits <- list(
  main = fit_pois(lag_rhs),
  loose = fit_pois(lag_rhs, fe_loose),
  leads = fit_pois(paste(c(lag_terms, lead_terms), collapse = " + ")),
  observed = fit_pois(paste(obs_terms, collapse = " + "))
)

# each source alone, when it has enough surveys: they should agree
for (src in c("MAP", "DHS/MIS")) {
  if (sum(surveys$source == src) >= 500) {
    fits[[paste0("source_", tolower(gsub("[^A-Za-z]", "", src)))]] <-
      fit_pois(lag_rhs, data = surveys[surveys$source == src, ])
  }
}

leads_p <- wald_p(fits$leads, lead_terms)

cli::cli_alert_info(
  "Placebo test, future shocks jointly zero: p = {signif(leads_p, 2)}"
)

# lag coefficients and the cumulative (summed) effect with its SE
tidy_lags <- function(fit, spec, terms) {
  b <- stats::coef(fit)[terms]

  v <- stats::vcov(fit)[terms, terms]

  type <- sub("_l[0-9]+$", "", terms)

  lags <- data.frame(
    spec = spec,
    shock = sub("^obs_", "", type),
    lag = sub("^.*_l", "", terms),
    estimate = unname(b),
    se = sqrt(diag(v))
  )

  cum <- lapply(unique(type), function(s) {
    k <- type == s

    data.frame(
      spec = spec,
      shock = sub("^obs_", "", s),
      lag = "cumulative",
      estimate = sum(b[k]),
      se = sqrt(sum(v[k, k]))
    )
  })

  dplyr::bind_rows(lags, cum)
}

response <- lapply(names(fits), function(s) {
  tidy_lags(fits[[s]], s, if (s == "observed") obs_terms else lag_terms)
}) |>
  dplyr::bind_rows() |>
  dplyr::mutate(
    pr_ratio_per_sd = exp(estimate),
    lo = exp(estimate - 1.96 * se),
    hi = exp(estimate + 1.96 * se)
  )

write_table(response, "response_function.csv")

vcov_main <- stats::vcov(fits$main)[lag_terms, lag_terms]

write_table(
  data.frame(term = lag_terms, estimate = stats::coef(fits$main)[lag_terms]) |>
    dplyr::bind_cols(as.data.frame(vcov_main)),
  "response_vcov.csv"
)

write_table(
  dplyr::count(surveys, adm0, name = "n_surveys"),
  "response_meta.csv"
)

response |>
  dplyr::filter(lag == "cumulative") |>
  dplyr::mutate(dplyr::across(c(estimate, se, pr_ratio_per_sd, lo, hi), \(x) {
    round(x, 3)
  })) |>
  as.data.frame() |>
  print()

# effect by transmission level; pos_cum sums max_lag + 1 lags, so the
# coefficient is rescaled to a cumulative effect
fit_class <- fit_pois("i(trans_class, pos_cum) + i(trans_class, neg_cum)")

ct <- fixest::coeftable(fit_class)

by_class <- data.frame(term = rownames(ct), estimate = ct[, 1], se = ct[, 2]) |>
  dplyr::mutate(
    shock = dplyr::if_else(grepl("pos_cum", term), "pos", "neg"),
    trans_class = sub("^trans_class::(.*):(pos|neg)_cum$", "\\1", term),
    estimate = estimate * (max_lag + 1),
    se = se * (max_lag + 1)
  ) |>
  dplyr::select(trans_class, shock, estimate, se)

write_table(by_class, "response_by_class.csv")

print(as.data.frame(by_class), row.names = FALSE)

write_table(
  data.frame(
    check = c(
      "placebo_leads_p", "surveys", "dhs_clusters", "map_dhs_copies_dropped",
      "examined", "districts", "countries"
    ),
    value = c(
      leads_p, nrow(surveys), sum(surveys$source == "DHS/MIS"), n_dup,
      sum(surveys$examined), dplyr::n_distinct(surveys$unit_id),
      dplyr::n_distinct(surveys$adm0)
    )
  ),
  "diagnostics.csv"
)

## ---------------------------------------------------------------------------##
# Figure -----------------------------------------------------------------------
## ---------------------------------------------------------------------------##

# single lags are collinear (RONI is persistent), so the figure shows the
# decision-relevant quantity: the summed effect of a 1 SD anomaly sustained
# over lags 0 to max_lag, across specifications and transmission levels
spec_label <- c(
  main = "Main model",
  loose = "Country and year effects",
  leads = "With placebo leads",
  observed = "Observed rainfall, all causes",
  source_map = "MAP surveys only",
  source_dhsmis = "DHS/MIS clusters only"
)

forest <- dplyr::bind_rows(
  response |>
    dplyr::filter(lag == "cumulative") |>
    dplyr::mutate(row = spec_label[spec]) |>
    dplyr::select(row, shock, estimate, se),
  by_class |>
    dplyr::mutate(row = paste("Main model,", trans_class)) |>
    dplyr::select(row, shock, estimate, se)
) |>
  dplyr::mutate(
    sign = dplyr::if_else(shock == "pos", 1, -1),
    direction = dplyr::if_else(shock == "pos", "1 SD wetter", "1 SD drier"),
    pct = 100 * (exp(sign * estimate) - 1),
    lo = 100 * (exp(sign * estimate - 1.96 * se) - 1),
    hi = 100 * (exp(sign * estimate + 1.96 * se) - 1),
    row = factor(row, rev(unique(row)))
  )

p <- ggplot2::ggplot(forest, ggplot2::aes(pct, row, colour = direction)) +
  ggplot2::geom_vline(xintercept = 0, colour = ahadi[["grey_text"]]) +
  ggplot2::geom_errorbar(
    ggplot2::aes(xmin = pmin(lo, hi), xmax = pmax(lo, hi)),
    width = 0,
    orientation = "y",
    position = ggplot2::position_dodge(width = 0.5)
  ) +
  ggplot2::geom_point(
    size = 2,
    position = ggplot2::position_dodge(width = 0.5)
  ) +
  ggplot2::scale_colour_manual(
    values = c(
      "1 SD wetter" = ahadi[["navy"]],
      "1 SD drier" = ahadi[["dark_yellow"]]
    ),
    name = NULL
  ) +
  ggplot2::labs(
    title = "Prevalence change per standard deviation of rainfall anomaly",
    subtitle = paste0(
      "Sustained across lags 0 to ", max_lag, " months, ",
      format(nrow(surveys), big.mark = ","), " surveys"
    ),
    caption = paste0(
      "Bars are 95% intervals. Placebo test on future shocks: p = ",
      signif(leads_p, 2), "."
    ),
    x = "Change in Parasite Prevalence (%)",
    y = NULL
  ) +
  plot_theme

save_fig(p, "response_cumulative.png", 9.5, 4.8)

cli::cli_h1("03 complete")
