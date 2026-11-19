#####  06 · Hindcast: would the response have called past events?  #####

cli::cli_h1("06 Leave-one-event-out hindcast on held-out surveys")

source(here::here("R", "00_setup.R"))

# inputs : surveys_panel.csv (03)
# outputs: hindcast_units.csv, hindcast_metrics.csv, hindcast.png
#
# for each El Niño with surveys in the Nov-Jun after onset, refit the
# response without that event's surveys, predict their prevalence with and
# without the ENSO shock, and compare the predicted ratio with the observed
# one per district. pre-register the bar before looking at projections.
# the WHO national and declared-outbreak checks are two small tables you
# build by hand (see the README)

panel <- read_table("surveys_panel.csv")

lag_terms <- c(paste0("pos_l", 0:max_lag), paste0("neg_l", 0:max_lag))

# country and year effects (not country x year) so held-out surveys keep
# their fixed effects
fe_hind <- "unit_id + adm0 + year + adm0^month + method + age_band"

auc <- function(score, y) {
  if (length(unique(y)) < 2) return(NA_real_)

  r <- rank(score)

  n1 <- sum(y)

  (sum(r[y]) - n1 * (n1 + 1) / 2) / (n1 * sum(!y))
}

events <- panel |>
  dplyr::filter(rel_month %in% event_score) |>
  dplyr::count(event) |>
  dplyr::filter(n >= 30) |>
  dplyr::pull(event)

if (length(events) == 0) {
  cli::cli_abort("No El Ni\u00f1o has 30 or more surveys in its Nov-Jun window")
}

hindcast <- lapply(events, function(e) {
  train <- dplyr::filter(panel, !(event %in% e & rel_month >= -5))

  held <- dplyr::filter(panel, event %in% e, rel_month %in% event_score)

  fit <- fixest::fepois(
    stats::as.formula(paste(
      "positive ~", paste(lag_terms, collapse = " + "), "|", fe_hind
    )),
    data = train,
    offset = ~ log(examined),
    notes = FALSE
  )

  xb <- as.vector(as.matrix(held[lag_terms]) %*% stats::coef(fit)[lag_terms])

  held |>
    dplyr::mutate(
      pred = suppressMessages(stats::predict(fit, newdata = held)),
      base = pred / exp(xb),
      xb = xb
    ) |>
    dplyr::filter(!is.na(base)) |>
    dplyr::group_by(unit_id, event) |>
    dplyr::summarise(
      n_surveys = dplyr::n(),
      ratio_obs = sum(positive) / sum(base),
      ratio_pred = sum(base * exp(xb)) / sum(base),
      .groups = "drop"
    )
}) |>
  dplyr::bind_rows()

score <- function(d, label) {
  d <- as.data.frame(d)

  ok <- d$ratio_obs > 0

  fit <- stats::lm(
    log(ratio_obs) ~ log(ratio_pred),
    data = d[ok, ],
    weights = n_surveys
  )

  tibble::tibble(
    event = as.character(label),
    districts = nrow(d),
    surveys = sum(d$n_surveys),
    spearman = stats::cor(d$ratio_pred, d$ratio_obs, method = "spearman"),
    calibration_slope = unname(stats::coef(fit)[2]),
    auc_ratio_1.2 = auc(d$ratio_pred, d$ratio_obs >= 1.2)
  )
}

metrics <- c(
  lapply(unique(hindcast$event), function(e) {
    score(hindcast[hindcast$event == e, ], e)
  }),
  list(score(hindcast, "pooled"))
) |>
  dplyr::bind_rows()

write_table(hindcast, "hindcast_units.csv")

write_table(metrics, "hindcast_metrics.csv")

print(as.data.frame(metrics), row.names = FALSE)

p <- hindcast |>
  dplyr::filter(ratio_obs > 0) |>
  ggplot2::ggplot(ggplot2::aes(ratio_pred, ratio_obs)) +
  ggplot2::geom_abline(slope = 1, intercept = 0, colour = ahadi[["grey"]]) +
  ggplot2::geom_point(
    ggplot2::aes(colour = event, shape = event, size = n_surveys),
    alpha = 0.7
  ) +
  ggplot2::scale_colour_manual(
    values = unname(ahadi[c("navy", "golden", "bright_blue", "dark_yellow")]),
    name = "Held-out event"
  ) +
  ggplot2::scale_shape_manual(
    values = c(16, 17, 15, 18),
    name = "Held-out event"
  ) +
  ggplot2::scale_size_area(max_size = 4, name = "Surveys") +
  ggplot2::scale_x_log10() +
  ggplot2::scale_y_log10() +
  ggplot2::labs(
    title = "Predicted vs observed prevalence change, held-out El Ni\u00f1o",
    subtitle = paste(
      "Per district, Nov to Jun after onset; response refitted without",
      "the held-out event"
    ),
    x = "Predicted Prevalence Ratio (log scale)",
    y = "Observed / Expected (log scale)"
  ) +
  plot_theme

save_fig(p, "hindcast.png", 7, 5)

cli::cli_h1("06 complete")
