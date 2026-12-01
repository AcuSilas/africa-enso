#####  12 · The survey response: shape, pooling, and what it depends on  #####

cli::cli_h1("12 Re-estimating the response function")

source(here::here("R", "00_setup.R"))

# inputs : surveys_panel.csv (03b)
# outputs: response_dlnm.csv        crossbasis coefficients
#          response_curve.csv       cumulative response by shock size
#          response_pooled.csv      per country, raw and shrunk
#          response_modifiers.csv   effect by burden, age and region
#          response_matched.csv     matched event-study estimates
#          fig_response_curve.png, fig_response_pooling.png,
#          fig_response_modifiers.png
#
# 03b fits one coefficient per lag, linear in the shock, one effect for
# every district, and gives countries with few surveys the pooled effect
# with its variance multiplied by four. three things are wrong with that.
# rain does not act linearly, because a little more water makes habitat
# and a lot washes it away; a flat pooled effect with inflated variance is
# not the same as borrowing strength, which shrinks each country toward
# the mean by how well it is measured; and an effect that is identical in
# a district at 1% prevalence and one at 50% is not plausible, since the
# second has immunity the first does not
#
# nothing here rescues the data. the panel is 33,923 surveys spread over
# forty years, and 14 scores every specification below on held-out events

## ---------------------------------------------------------------------------##
# Parameters -------------------------------------------------------------------
## ---------------------------------------------------------------------------##

# internal knots for the shock, placed either side of zero rather than at
# quantiles, because most district-months carry no shock at all
shock_knots <- c(-0.35, 0, 0.35)

# degrees of freedom for the lag dimension, over lags 0 to max_lag
lag_df <- 2

# the fixed effects of 03b: district, national scale-up by year, the usual
# survey season, and the test and age band a survey used
fe_main <- "unit_id + adm0^year + adm0^month + method + age_band"

# the response is reported over the range the basis is actually fitted on,
# set below from the data: asking the curve for a shock larger than any in
# the panel returns the boundary value and reads as a flat tail

## ---------------------------------------------------------------------------##
# Panel ------------------------------------------------------------------------
## ---------------------------------------------------------------------------##

cli::cli_h2("Panel")

panel <- read_table("surveys_panel.csv")

lags <- 0:max_lag

# 03b splits the shock into its wet and dry halves; put them back together
# so the spline can find its own shape across zero
for (l in lags) {
  panel[[paste0("shock_l", l)]] <-
    panel[[paste0("pos_l", l)]] + panel[[paste0("neg_l", l)]]
}

shock_cols <- paste0("shock_l", lags)

panel$shock_cum <- rowSums(panel[shock_cols], na.rm = TRUE)

panel <- panel |>
  dplyr::filter(
    !is.na(examined), examined > 0, !is.na(positive),
    stats::complete.cases(panel[shock_cols])
  ) |>
  dplyr::mutate(
    burden_band = cut(
      pfpr_pct, c(-Inf, 5, 25, Inf),
      labels = c("PfPR under 5%", "PfPR 5-25%", "PfPR 25% and over")
    ),
    region = dplyr::case_when(
      adm0 %in% c("KEN", "ETH", "SOM", "UGA", "TZA", "RWA", "BDI", "ERI",
        "DJI", "SSD", "SDN") ~ "East and Horn",
      adm0 %in% c("ZMB", "ZWE", "MOZ", "MWI", "MDG", "ZAF", "BWA", "NAM",
        "AGO", "SWZ", "LSO") ~ "Southern",
      adm0 %in% c("NGA", "GHA", "BFA", "MLI", "NER", "SEN", "CIV", "BEN",
        "TGO", "GIN", "SLE", "LBR", "GMB", "GNB", "MRT", "CPV") ~ "West",
      TRUE ~ "Central and other"
    )
  )

# net coverage from 13, as a district characteristic rather than a
# time-varying one: the MAP surface used is a single recent year, so this
# stratifies districts by how well protected they are now, not by what
# they had at the time each survey was taken. a time-varying version needs
# one MAP raster per survey year
ctx_file <- file.path(paths$tables, "context_units.csv")

if (file.exists(ctx_file)) {
  ctx <- read_table("context_units.csv") |>
    dplyr::select(unit_id, dplyr::any_of(c("itn_use", "urban_share")))

  panel <- dplyr::left_join(panel, ctx, by = "unit_id")

  if ("itn_use" %in% names(panel)) {
    br <- stats::quantile(panel$itn_use, c(1 / 3, 2 / 3), na.rm = TRUE)

    panel$itn_band <- cut(
      panel$itn_use, c(-Inf, br, Inf),
      labels = c("Net use, lowest third", "Net use, middle third",
        "Net use, highest third")
    )
  }

  if ("urban_share" %in% names(panel)) {
    panel$urban_band <- cut(
      panel$urban_share, c(-Inf, 0.1, 0.4, Inf),
      labels = c("Rural", "Mixed", "Mostly urban")
    )
  }
} else {
  cli::cli_alert_warning(
    "{.file context_units.csv} not found; the net-use and urban modifiers
    are skipped. Run 13 first"
  )
}

cli::cli_alert_info(
  "{nrow(panel)} surveys, {dplyr::n_distinct(panel$unit_id)} districts,
  {dplyr::n_distinct(panel$adm0)} countries,
  {sum(panel$examined)} examined"
)

cli::cli_alert_info(
  "Cumulative shock: {round(stats::quantile(panel$shock_cum, 0.01), 2)} to
  {round(stats::quantile(panel$shock_cum, 0.99), 2)} between the 1st and
  99th percentile"
)

## ---------------------------------------------------------------------------##
# Distributed lag, non-linear --------------------------------------------------
## ---------------------------------------------------------------------------##

cli::cli_h2("Crossbasis in shock and lag")

# the exposure basis is shared by every lag, and the lag basis says how the
# effect decays. their products are the crossbasis: each column is the
# exposure basis at one lag weighted by the lag basis, summed over lags
shock_range <- stats::quantile(
  unlist(panel[shock_cols]), c(0.005, 0.995), na.rm = TRUE, names = FALSE
)

basis_x <- function(x) {
  splines::ns(
    pmin(pmax(x, shock_range[1]), shock_range[2]),
    knots = shock_knots,
    Boundary.knots = shock_range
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

fit_dlnm <- fixest::fepois(
  stats::as.formula(paste(
    "positive ~", paste(cb_names, collapse = " + "), "|", fe_main
  )),
  data = panel,
  offset = ~ log(examined),
  notes = FALSE
)

beta <- stats::coef(fit_dlnm)[cb_names]

vcov_cb <- stats::vcov(fit_dlnm)[cb_names, cb_names]

readr::write_csv(
  data.frame(
    term = cb_names,
    estimate = as.vector(beta),
    se = sqrt(diag(vcov_cb))
  ) |>
    cbind(as.data.frame(vcov_cb)),
  file.path(paths$tables, "response_dlnm.csv"),
  na = ""
)

cli::cli_alert_success("Saved {.file response_dlnm.csv}")

# the cumulative effect of holding a shock at one size across all lags,
# against no shock at all
lag_sum <- colSums(b_lag)

design_row <- function(x) {
  bx <- as.vector(basis_x(x))

  as.vector(vapply(seq_len(lag_df), function(k) bx * lag_sum[k], numeric(n_x)))
}

# the shocks the panel actually contains, so nothing is read off a clamped
# boundary
report_shocks <- round(seq(shock_range[1], shock_range[2], length.out = 21), 3)

cli::cli_alert_info(
  "Response reported from {report_shocks[1]} to
  {report_shocks[length(report_shocks)]} SD, the range the basis covers"
)

ref <- design_row(0)

curve <- lapply(report_shocks, function(x) {
  d <- design_row(x) - ref

  est <- sum(d * beta)

  se <- sqrt(as.numeric(t(d) %*% vcov_cb %*% d))

  data.frame(
    shock = x,
    log_rr = est,
    se = se,
    pr_ratio = exp(est),
    lo = exp(est - 1.96 * se),
    hi = exp(est + 1.96 * se)
  )
}) |>
  dplyr::bind_rows()

write_table(curve, "response_curve.csv")

hi_row <- which.max(curve$shock)

lo_row <- which.min(curve$shock)

cli::cli_alert_info(
  "Cumulative prevalence ratio at the wettest end ({curve$shock[hi_row]} SD):
  {round(curve$pr_ratio[hi_row], 3)} ({round(curve$lo[hi_row], 3)} to
  {round(curve$hi[hi_row], 3)}); at the driest ({curve$shock[lo_row]} SD):
  {round(curve$pr_ratio[lo_row], 3)} ({round(curve$lo[lo_row], 3)} to
  {round(curve$hi[lo_row], 3)})"
)

## ---------------------------------------------------------------------------##
# Borrowing strength properly --------------------------------------------------
## ---------------------------------------------------------------------------##

cli::cli_h2("Country effects, shrunk")

# one linear cumulative effect per country, then a random-effects pooling
# that shrinks each country toward the mean in proportion to how well it
# is measured. this replaces giving small countries the pooled effect with
# its variance multiplied by four, which is neither their estimate nor an
# honest statement of what is known about them
lag_terms <- c(paste0("pos_l", lags), paste0("neg_l", lags))

country_effect <- function(cc) {
  d <- panel[panel$adm0 == cc, ]

  if (nrow(d) < min_surveys_country || dplyr::n_distinct(d$unit_id) < 3) {
    return(NULL)
  }

  fit <- tryCatch(
    fixest::fepois(
      stats::as.formula(paste(
        "positive ~", paste(lag_terms, collapse = " + "),
        "| unit_id + year + month + method + age_band"
      )),
      data = d,
      offset = ~ log(examined),
      notes = FALSE
    ),
    error = function(e) NULL
  )

  if (is.null(fit)) return(NULL)

  cf <- stats::coef(fit)

  vc <- stats::vcov(fit)

  have <- intersect(paste0("pos_l", lags), names(cf))

  if (length(have) == 0) return(NULL)

  w <- rep(1, length(have))

  data.frame(
    adm0 = cc,
    surveys = nrow(d),
    districts = dplyr::n_distinct(d$unit_id),
    estimate = sum(cf[have]),
    se = sqrt(as.numeric(t(w) %*% vc[have, have, drop = FALSE] %*% w))
  )
}

countries <- sort(unique(panel$adm0))

raw <- lapply(countries, country_effect) |>
  dplyr::bind_rows() |>
  dplyr::filter(is.finite(estimate), is.finite(se), se > 0, se < 5)

cli::cli_alert_info("{nrow(raw)} countries with their own estimate")

# DerSimonian and Laird: the spread between countries beyond what their
# own standard errors explain
w_fe <- 1 / raw$se^2

mu_fe <- sum(w_fe * raw$estimate) / sum(w_fe)

q <- sum(w_fe * (raw$estimate - mu_fe)^2)

tau2 <- max(
  0,
  (q - (nrow(raw) - 1)) / (sum(w_fe) - sum(w_fe^2) / sum(w_fe))
)

w_re <- 1 / (raw$se^2 + tau2)

mu_re <- sum(w_re * raw$estimate) / sum(w_re)

se_re <- sqrt(1 / sum(w_re))

pooled <- raw |>
  dplyr::mutate(
    shrink_weight = tau2 / (tau2 + se^2),
    estimate_shrunk = shrink_weight * estimate + (1 - shrink_weight) * mu_re,
    se_shrunk = sqrt(shrink_weight * se^2),
    pooled_mean = mu_re,
    pooled_se = se_re,
    tau2 = tau2,
    i2 = if (q > 0) max(0, (q - (nrow(raw) - 1)) / q) else 0
  )

write_table(pooled, "response_pooled.csv")

cli::cli_alert_info(
  "Pooled wet effect {round(mu_re, 3)} (SE {round(se_re, 3)}), between-country
  variance {round(tau2, 4)}, I2 {round(100 * pooled$i2[1])}%; median shrinkage
  weight {round(stats::median(pooled$shrink_weight), 2)}"
)

## ---------------------------------------------------------------------------##
# Who the effect depends on ----------------------------------------------------
## ---------------------------------------------------------------------------##

cli::cli_h2("Effect modification")

# the same cumulative shock, allowed to act differently by current burden,
# by the age the survey covered and by region. an El Nino effect that is
# real should not be the same size in a district with no immunity and one
# where most children carry parasites
modifier_fit <- function(var, label) {
  d <- panel[!is.na(panel[[var]]), ]

  d$grp <- droplevels(factor(d[[var]]))

  if (dplyr::n_distinct(d$grp) < 2) return(NULL)

  fit <- tryCatch(
    fixest::fepois(
      stats::as.formula(paste(
        "positive ~ grp:shock_pos + grp:shock_neg |", fe_main
      )),
      data = dplyr::mutate(
        d,
        shock_pos = pmax(shock_cum, 0),
        shock_neg = pmin(shock_cum, 0)
      ),
      offset = ~ log(examined),
      notes = FALSE
    ),
    error = function(e) NULL
  )

  if (is.null(fit)) return(NULL)

  cf <- stats::coef(fit)

  se <- sqrt(diag(stats::vcov(fit)))

  data.frame(
    modifier = label,
    term = names(cf),
    estimate = as.vector(cf),
    se = as.vector(se)
  )
}

modifiers <- dplyr::bind_rows(
  modifier_fit("burden_band", "Current burden"),
  modifier_fit("age_band", "Age examined"),
  modifier_fit("region", "Region"),
  if ("itn_band" %in% names(panel)) modifier_fit("itn_band", "Net use"),
  if ("urban_band" %in% names(panel)) modifier_fit("urban_band", "Settlement")
) |>
  dplyr::mutate(
    shock = dplyr::if_else(grepl("shock_pos", term), "Wetter", "Drier"),
    level = sub("^grp", "", sub(":shock_(pos|neg)$", "", term)),
    pr_ratio = exp(estimate),
    lo = exp(estimate - 1.96 * se),
    hi = exp(estimate + 1.96 * se)
  )

write_table(modifiers, "response_modifiers.csv")

## ---------------------------------------------------------------------------##
# Matched event-study ----------------------------------------------------------
## ---------------------------------------------------------------------------##

cli::cli_h2("Matched event-study")

# a design that does not lean on the functional form at all: inside each
# event, districts that took a wet shock are compared with districts in
# the same country that took none, matched on their current burden. the
# pre-event window is the placebo, and should show nothing
district_event <- panel |>
  dplyr::filter(!is.na(event)) |>
  dplyr::mutate(window = dplyr::if_else(rel_month %in% event_score, "event", "pre")) |>
  dplyr::filter(rel_month >= -12, rel_month <= max(event_score)) |>
  dplyr::group_by(adm0, unit_id, event, window) |>
  dplyr::summarise(
    examined = sum(examined),
    positive = sum(positive),
    shock = mean(shock_cum, na.rm = TRUE),
    pfpr_pct = stats::median(pfpr_pct, na.rm = TRUE),
    .groups = "drop"
  ) |>
  dplyr::filter(examined >= 50)

baseline <- panel |>
  dplyr::filter(is.na(event)) |>
  dplyr::group_by(unit_id) |>
  dplyr::summarise(
    base_rate = sum(positive) / sum(examined),
    base_examined = sum(examined),
    .groups = "drop"
  ) |>
  dplyr::filter(base_examined >= 50, base_rate > 0)

matched <- district_event |>
  dplyr::inner_join(baseline, by = "unit_id") |>
  dplyr::mutate(
    rate = positive / examined,
    log_ratio = log(pmax(rate, 1e-4) / base_rate),
    arm = dplyr::case_when(
      shock >= 0.5 ~ "Wet shock",
      abs(shock) <= 0.1 ~ "No shock",
      TRUE ~ NA_character_
    )
  ) |>
  dplyr::filter(!is.na(arm), !is.na(pfpr_pct))

match_one <- function(d) {
  treated <- d[d$arm == "Wet shock", ]

  control <- d[d$arm == "No shock", ]

  if (nrow(treated) == 0 || nrow(control) == 0) return(NULL)

  # nearest control on current burden, with replacement
  idx <- vapply(
    treated$pfpr_pct,
    function(p) which.min(abs(control$pfpr_pct - p)),
    integer(1)
  )

  data.frame(
    event = treated$event,
    window = treated$window,
    adm0 = treated$adm0,
    unit_treated = treated$unit_id,
    unit_control = control$unit_id[idx],
    diff = treated$log_ratio - control$log_ratio[idx],
    w = pmin(treated$examined, control$examined[idx])
  )
}

pairs <- matched |>
  dplyr::group_split(adm0, event, window) |>
  lapply(match_one) |>
  dplyr::bind_rows()

event_study <- pairs |>
  dplyr::group_by(window) |>
  dplyr::summarise(
    pairs = dplyr::n(),
    estimate = stats::weighted.mean(diff, w),
    se = sqrt(stats::var(diff) / dplyr::n()),
    .groups = "drop"
  ) |>
  dplyr::mutate(
    pr_ratio = exp(estimate),
    lo = exp(estimate - 1.96 * se),
    hi = exp(estimate + 1.96 * se)
  )

write_table(event_study, "response_matched.csv")

print(as.data.frame(event_study), row.names = FALSE)

## ---------------------------------------------------------------------------##
# Figures ----------------------------------------------------------------------
## ---------------------------------------------------------------------------##

cli::cli_h2("Figures")

p_curve <- ggplot2::ggplot(curve, ggplot2::aes(shock, pr_ratio)) +
  ggplot2::geom_hline(yintercept = 1, colour = ahadi[["grey"]]) +
  ggplot2::geom_ribbon(
    ggplot2::aes(ymin = lo, ymax = hi),
    fill = ahadi[["light_blue"]], alpha = 0.5
  ) +
  ggplot2::geom_line(colour = ahadi[["navy"]], linewidth = 0.7) +
  ggplot2::scale_y_continuous(trans = "log", breaks = c(0.5, 0.75, 1, 1.5, 2, 3)) +
  ggplot2::labs(
    title = "Prevalence ratio by size of the rainfall shock",
    subtitle = paste0(
      "Cumulative over lags 0 to ", max_lag,
      ", against a district-month with no shock"
    ),
    x = "Rainfall shock (SD of the district's normal)",
    y = "Prevalence ratio",
    caption = paste(
      "Natural splines in shock and in lag, Poisson with district, country",
      "by year and country by month fixed effects.\nShaded band is 95%."
    )
  ) +
  plot_theme

save_fig(p_curve, "fig_response_curve.png", 7.5, 5)

pool_long <- pooled |>
  dplyr::select(adm0, surveys, Own = estimate, Shrunk = estimate_shrunk) |>
  tidyr::pivot_longer(c(Own, Shrunk), names_to = "kind", values_to = "estimate") |>
  dplyr::mutate(adm0 = stats::reorder(adm0, estimate))

p_pool <- ggplot2::ggplot(
  pool_long, ggplot2::aes(estimate, adm0, colour = kind, size = surveys)
) +
  ggplot2::geom_vline(xintercept = 0, colour = ahadi[["grey"]]) +
  ggplot2::geom_vline(
    xintercept = mu_re, colour = ahadi[["golden"]], linetype = "dashed"
  ) +
  ggplot2::geom_point(alpha = 0.85) +
  ggplot2::scale_colour_manual(
    values = c(Own = ahadi[["grey_blue"]], Shrunk = ahadi[["navy"]]), name = NULL
  ) +
  ggplot2::scale_size_area(max_size = 4, name = "Surveys") +
  ggplot2::labs(
    title = "Cumulative log prevalence ratio per standard deviation, by country",
    subtitle = "Own estimate and after shrinkage toward the random-effects mean",
    x = "Cumulative log prevalence ratio",
    y = NULL,
    caption = paste(
      "Dashed line is the random-effects mean."
    )
  ) +
  plot_theme

save_fig(p_pool, "fig_response_pooling.png", 8, 8)

mod_plot <- modifiers |>
  dplyr::filter(is.finite(lo), is.finite(hi), hi / lo < 1e3)

p_mod <- ggplot2::ggplot(
  mod_plot, ggplot2::aes(pr_ratio, level, colour = shock)
) +
  ggplot2::geom_vline(xintercept = 1, colour = ahadi[["grey"]]) +
  ggplot2::geom_pointrange(
    ggplot2::aes(xmin = lo, xmax = hi),
    position = ggplot2::position_dodge(width = 0.5), size = 0.3
  ) +
  ggplot2::scale_colour_manual(
    values = c(Wetter = ahadi[["bright_blue"]], Drier = ahadi[["dark_yellow"]]),
    name = NULL
  ) +
  # breaks inside the range the estimates actually occupy, or the axis
  # carries a single tick at 1 and says nothing about size
  ggplot2::scale_x_continuous(
    trans = "log", breaks = c(0.5, 0.7, 1, 1.5, 2, 3)
  ) +
  ggplot2::facet_grid(modifier ~ ., scales = "free_y", space = "free_y") +
  ggplot2::labs(
    title = "Prevalence ratio per standard deviation of rainfall shock",
    subtitle = "By current burden, age examined, region, net use and settlement",
    x = "Prevalence ratio per SD",
    y = NULL,
    caption = "Bars are 95% intervals. Scales are logarithmic."
  ) +
  plot_theme +
  ggplot2::theme(
    strip.text.y = ggplot2::element_text(angle = 0, face = "bold",
      colour = ahadi[["navy"]])
  )

save_fig(p_mod, "fig_response_modifiers.png", 8, 6.5)

cli::cli_h1("12 complete")
