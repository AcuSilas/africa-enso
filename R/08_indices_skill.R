#####  08 · Several climate indices, and how well each district is predicted  #####

cli::cli_h1("08 Multi-index teleconnections and cross-validated skill")

source(here::here("R", "00_setup.R"))

# inputs : rain_africa.csv (01), CPC RONI, HadISST Dipole Mode Index and
#          CPC South Atlantic SST anomaly, all downloaded once
# outputs: indices_monthly.csv      the three indices, standardised
#          tele_multi_africa.csv    per unit and calendar month, rainfall
#                                   response to each index
#          skill_africa.csv         per unit, leave-one-event-out skill of
#                                   the RONI-only and multi-index models
#          map_index_skill.png, map_index_dominant.png
#
# 01 regresses district rainfall on RONI alone. El Nino is not the only
# thing moving African rainfall in those months: the Indian Ocean Dipole
# leads the East African short rains and the tropical Atlantic matters in
# the west, and the three co-vary, so a single-index fit attributes to
# ENSO whatever the others were doing. this script fits all three together
# and then asks, by holding each El Nino out in turn, how much of a
# district's rainfall anomaly any of it actually predicts. that skill is
# what 09 uses to decide how far to trust the forecast in each district

## ---------------------------------------------------------------------------##
# Parameters -------------------------------------------------------------------
## ---------------------------------------------------------------------------##

# the South Atlantic series starts in 1982, so the joint fit does too
index_years <- 1982:2025

# months scored when an event is held out: the onset October through the
# following June, matching event_score in 00_setup.R
hold_out_months <- 0:8

# the neighbourhood a district is pooled into when asking at what scale the
# indices predict anything
cell_deg <- 2.5

index_urls <- c(
  dmi = "https://psl.noaa.gov/gcos_wgsp/Timeseries/Data/dmi.had.long.data",
  satl = "https://www.cpc.ncep.noaa.gov/data/indices/sstoi.atl.indices"
)

## ---------------------------------------------------------------------------##
# Indices ----------------------------------------------------------------------
## ---------------------------------------------------------------------------##

cli::cli_h2("Climate indices")

index_file <- function(name) file.path(paths$climate, basename(index_urls[[name]]))

for (nm in names(index_urls)) {
  if (!file.exists(index_file(nm))) {
    ok <- safe_download(index_urls[[nm]], index_file(nm))

    if (!ok) cli::cli_abort("Could not download {nm}: {attr(ok, 'msg')}")
  }
}

# PSL's long format: a header line of start and end year, one row per year
# of twelve monthly values, then free text. missing values are large and
# negative
read_dmi <- function() {
  raw <- readLines(index_file("dmi"))

  span <- as.integer(strsplit(trimws(raw[1]), "\\s+")[[1]])

  body <- raw[2:(1 + span[2] - span[1] + 1)]

  m <- utils::read.table(text = body)

  out <- data.frame(
    date = as.Date(sprintf("%d-%02d-01", rep(m[[1]], each = 12), rep(1:12, nrow(m)))),
    dmi = as.vector(t(as.matrix(m[, -1])))
  )

  out$dmi[out$dmi < -9] <- NA

  out
}

# CPC's Atlantic file: year, month, then SST and anomaly for the north
# tropical, south tropical and whole tropical Atlantic. the south tropical
# anomaly is the one that moves rainfall over the Gulf of Guinea
read_satl <- function() {
  m <- utils::read.table(index_file("satl"), header = TRUE)

  data.frame(
    date = as.Date(sprintf("%d-%02d-01", m$YR, m$MON)),
    satl = m[[6]]
  )
}

indices <- read_roni() |>
  dplyr::full_join(read_dmi(), by = "date") |>
  dplyr::full_join(read_satl(), by = "date") |>
  dplyr::filter(!is.na(date)) |>
  dplyr::arrange(date) |>
  dplyr::mutate(year = as.integer(format(date, "%Y")), month = as.integer(format(date, "%m")))

# standardised over the fit years so a coefficient reads as rainfall SD per
# index SD, and the three are directly comparable
fit_rows <- indices$year %in% index_years

for (v in c("roni", "dmi", "satl")) {
  mu <- mean(indices[[v]][fit_rows], na.rm = TRUE)

  sdv <- stats::sd(indices[[v]][fit_rows], na.rm = TRUE)

  indices[[paste0(v, "_z")]] <- (indices[[v]] - mu) / sdv

  cli::cli_alert_info("{v}: mean {round(mu, 2)}, SD {round(sdv, 2)}")
}

write_table(indices, "indices_monthly.csv")

## ---------------------------------------------------------------------------##
# District rainfall ------------------------------------------------------------
## ---------------------------------------------------------------------------##

cli::cli_h2("District rainfall anomalies")

rain <- readr::read_csv(
  file.path(paths$tables, "rain_africa.csv"),
  col_types = readr::cols_only(
    unit_id = "c", year = "i", month = "i", z = "d"
  ),
  show_col_types = FALSE
) |>
  dplyr::filter(year %in% index_years)

units_all <- sort(unique(rain$unit_id))

cli::cli_alert_info("{length(units_all)} units, {nrow(rain)} unit-months")

# one years x units matrix of rainfall z per calendar month, so every
# district is fitted in a single least-squares solve rather than one
# regression at a time
z_matrix <- function(m, keep_years) {
  d <- rain[rain$month == m & rain$year %in% keep_years, ]

  out <- matrix(
    NA_real_,
    nrow = length(keep_years),
    ncol = length(units_all),
    dimnames = list(as.character(keep_years), units_all)
  )

  out[cbind(match(d$year, keep_years), match(d$unit_id, units_all))] <- d$z

  out
}

design <- function(m, keep_years, cols) {
  i <- indices[indices$month == m & indices$year %in% keep_years, ]

  i <- i[match(keep_years, i$year), ]

  cbind(`(Intercept)` = 1, as.matrix(i[, cols, drop = FALSE]))
}

# least squares for every district at once; columns that are all missing
# (dry months) come back as NA
fit_months <- function(m, keep_years, cols) {
  x <- design(m, keep_years, cols)

  y <- z_matrix(m, keep_years)

  ok <- stats::complete.cases(x)

  x <- x[ok, , drop = FALSE]

  y <- y[ok, , drop = FALSE]

  full <- colSums(is.na(y)) == 0

  b <- matrix(
    NA_real_, nrow = ncol(x), ncol = ncol(y),
    dimnames = list(colnames(x), colnames(y))
  )

  if (any(full)) b[, full] <- qr.coef(qr(x), y[, full, drop = FALSE])

  list(b = b, x = x, y = y, years = keep_years[ok], full = full)
}

## ---------------------------------------------------------------------------##
# Joint fit --------------------------------------------------------------------
## ---------------------------------------------------------------------------##

cli::cli_h2("Joint fit on three indices")

cols_multi <- c("roni_z", "dmi_z", "satl_z")

tele_multi <- lapply(1:12, function(m) {
  f <- fit_months(m, index_years, cols_multi)

  resid <- f$y - f$x %*% f$b

  sst <- colSums(sweep(f$y, 2, colMeans(f$y), "-")^2)

  r2 <- 1 - colSums(resid^2) / sst

  data.frame(
    unit_id = units_all,
    month = m,
    b_roni = f$b["roni_z", ],
    b_dmi = f$b["dmi_z", ],
    b_satl = f$b["satl_z", ],
    r2 = ifelse(f$full, r2, NA_real_),
    row.names = NULL
  )
}) |>
  dplyr::bind_rows()

write_table(tele_multi, "tele_multi_africa.csv")

cli::cli_alert_info(
  "Median |b| across wet unit-months: RONI
  {round(stats::median(abs(tele_multi$b_roni), na.rm = TRUE), 3)}, DMI
  {round(stats::median(abs(tele_multi$b_dmi), na.rm = TRUE), 3)}, SATL
  {round(stats::median(abs(tele_multi$b_satl), na.rm = TRUE), 3)}"
)

## ---------------------------------------------------------------------------##
# Leave one year out -----------------------------------------------------------
## ---------------------------------------------------------------------------##

cli::cli_h2("Leave-one-year-out correlation")

# the anomaly correlation the calibration in 09 needs: how well the index
# model predicts a year it did not see. for ordinary least squares the
# leave-one-out prediction is exact from one fit, y - e / (1 - h), so this
# costs a single solve per calendar month rather than one per year
colwise_cor <- function(a, b) {
  ac <- sweep(a, 2, colMeans(a))

  bc <- sweep(b, 2, colMeans(b))

  d <- sqrt(colSums(ac^2) * colSums(bc^2))

  ifelse(d > 0, colSums(ac * bc) / d, NA_real_)
}

loo_acc <- function(cols, label) {
  lapply(1:12, function(m) {
    f <- fit_months(m, index_years, cols)

    if (!any(f$full)) return(NULL)

    y <- f$y[, f$full, drop = FALSE]

    q <- qr(f$x)

    h <- rowSums(qr.Q(q)^2)

    e <- y - f$x %*% qr.coef(q, y)

    loo <- y - e / (1 - h)

    data.frame(
      unit_id = colnames(y),
      month = m,
      acc = colwise_cor(loo, y),
      row.names = NULL
    )
  }) |>
    dplyr::bind_rows() |>
    stats::setNames(c("unit_id", "month", paste0("acc_", label)))
}

# months the forecast covers, including the initialisation month
window_months <- sort(unique(c(
  init_month, as.integer(format(target_dates, "%m"))
)))

acc_monthly <- loo_acc(cols_multi, "multi") |>
  dplyr::left_join(loo_acc("roni_z", "roni"), by = c("unit_id", "month"))

write_table(acc_monthly, "acc_monthly_africa.csv")

acc_window <- acc_monthly |>
  dplyr::filter(month %in% window_months) |>
  dplyr::group_by(unit_id) |>
  dplyr::summarise(
    acc_multi = mean(acc_multi, na.rm = TRUE),
    acc_roni = mean(acc_roni, na.rm = TRUE),
    n_months_acc = sum(!is.na(acc_multi)),
    .groups = "drop"
  ) |>
  dplyr::mutate(dplyr::across(
    dplyr::where(is.numeric), \(x) dplyr::if_else(is.finite(x), x, NA_real_)
  ))

cli::cli_alert_info(
  "Leave-one-year-out correlation over the forecast months: RONI only
  {round(stats::median(acc_window$acc_roni, na.rm = TRUE), 3)}, three indices
  {round(stats::median(acc_window$acc_multi, na.rm = TRUE), 3)};
  {sum(acc_window$acc_multi >= 0.3, na.rm = TRUE)} units at 0.3 or more"
)

## ---------------------------------------------------------------------------##
# At what scale is anything predictable ----------------------------------------
## ---------------------------------------------------------------------------##

cli::cli_h2("Skill by spatial and seasonal scale")

# a district-month anomaly is mostly weather, and weather is not what a
# seasonal forecast predicts. the same leave-one-year-out test is repeated
# on rainfall averaged over a 2.5 degree neighbourhood, and again on the
# whole forecast window, to find the scale at which the indices carry
# anything. whatever survives aggregation is what 09 may calibrate on
units_xy <- read_units(paths$units, "adm2_id")

# with s2 on, geoBoundaries polygons that hold duplicate vertices stop
# sf::st_centroid(), as they stop st_simplify() in 00_setup.R
cent <- local({
  use_s2 <- sf::sf_use_s2()

  suppressMessages(sf::sf_use_s2(FALSE))

  on.exit(suppressMessages(sf::sf_use_s2(use_s2)))

  suppressWarnings(sf::st_coordinates(
    sf::st_centroid(sf::st_make_valid(sf::st_geometry(units_xy)))
  ))
})

cells <- data.frame(
  unit_id = units_xy$unit_id,
  cell = sprintf(
    "%+06.1f%+06.1f",
    floor(cent[, 1] / cell_deg) * cell_deg,
    floor(cent[, 2] / cell_deg) * cell_deg
  )
)

cell_of <- stats::setNames(cells$cell, cells$unit_id)

cell_ids <- sort(unique(cells$cell))

cli::cli_alert_info(
  "{length(cell_ids)} cells of {cell_deg} degrees across {nrow(cells)} units"
)

# years x cells, the mean rainfall z of the districts in each cell
cell_matrix <- function(m, keep_years) {
  z <- z_matrix(m, keep_years)

  idx <- cell_of[colnames(z)]

  out <- vapply(cell_ids, function(cc) {
    cols <- which(idx == cc)

    if (length(cols) == 0) return(rep(NA_real_, nrow(z)))

    rowMeans(z[, cols, drop = FALSE], na.rm = TRUE)
  }, numeric(length(keep_years)))

  out[!is.finite(out)] <- NA_real_

  dimnames(out) <- list(as.character(keep_years), cell_ids)

  out
}

# the forecast window straddles the new year, so Oct to Dec of one year and
# Jan to Mar of the next are one season, labelled by the earlier year
season_matrix <- function(keep_years) {
  parts <- lapply(window_months, function(m) {
    yrs <- if (m >= init_month) keep_years else keep_years + 1

    z <- cell_matrix(m, yrs)

    rownames(z) <- as.character(keep_years)

    z
  })

  Reduce(`+`, lapply(parts, function(p) ifelse(is.na(p), 0, p))) /
    Reduce(`+`, lapply(parts, function(p) !is.na(p)))
}

loo_cor_matrix <- function(y, x) {
  ok <- stats::complete.cases(x)

  x <- x[ok, , drop = FALSE]

  y <- y[ok, , drop = FALSE]

  full <- colSums(is.na(y)) == 0

  out <- rep(NA_real_, ncol(y))

  names(out) <- colnames(y)

  if (!any(full)) return(out)

  yf <- y[, full, drop = FALSE]

  q <- qr(x)

  h <- rowSums(qr.Q(q)^2)

  e <- yf - x %*% qr.coef(q, yf)

  out[full] <- colwise_cor(yf - e / (1 - h), yf)

  out
}

acc_cell_month <- lapply(window_months, function(m) {
  data.frame(
    cell = cell_ids,
    month = m,
    acc = loo_cor_matrix(
      cell_matrix(m, index_years), design(m, index_years, cols_multi)
    ),
    row.names = NULL
  )
}) |>
  dplyr::bind_rows()

season_years <- index_years[index_years < max(index_years)]

x_season <- Reduce(`+`, lapply(window_months, function(m) {
  yrs <- if (m >= init_month) season_years else season_years + 1

  design(m, yrs, cols_multi)
})) / length(window_months)

acc_cell_season <- data.frame(
  cell = cell_ids,
  acc_season = loo_cor_matrix(season_matrix(season_years), x_season),
  row.names = NULL
)

scale_skill <- cells |>
  dplyr::left_join(
    dplyr::summarise(
      dplyr::group_by(acc_cell_month, cell),
      acc_cell = mean(acc, na.rm = TRUE), .groups = "drop"
    ),
    by = "cell"
  ) |>
  dplyr::left_join(acc_cell_season, by = "cell") |>
  dplyr::mutate(dplyr::across(
    dplyr::where(is.numeric), \(x) dplyr::if_else(is.finite(x), x, NA_real_)
  ))

cli::cli_alert_info(
  "Median leave-one-year-out correlation: district-month
  {round(stats::median(acc_window$acc_multi, na.rm = TRUE), 3)}, {cell_deg}-degree
  cell-month {round(stats::median(scale_skill$acc_cell, na.rm = TRUE), 3)},
  cell-season {round(stats::median(scale_skill$acc_season, na.rm = TRUE), 3)}"
)

## ---------------------------------------------------------------------------##
# Leave one event out ----------------------------------------------------------
## ---------------------------------------------------------------------------##

cli::cli_h2("Leave-one-event-out skill")

# the months each event is scored on, and the years a fit must not see when
# that event is held out
event_frame <- lapply(enso_onsets, function(onset) {
  d <- shift_months(onset, hold_out_months)

  data.frame(
    event = format(onset, "%Y"),
    date = d,
    year = as.integer(format(d, "%Y")),
    month = as.integer(format(d, "%m"))
  )
}) |>
  dplyr::bind_rows() |>
  dplyr::filter(year %in% index_years)

# predictions for every held-out event month, for both index sets
predict_held <- function(cols) {
  lapply(unique(event_frame$event), function(e) {
    held <- event_frame[event_frame$event == e, ]

    train_years <- setdiff(index_years, unique(held$year))

    lapply(sort(unique(held$month)), function(m) {
      f <- fit_months(m, train_years, cols)

      if (!any(f$full)) return(NULL)

      hy <- held$year[held$month == m]

      xh <- design(m, hy, cols)

      obs <- z_matrix(m, hy)

      pred <- xh %*% f$b

      data.frame(
        unit_id = rep(units_all, each = length(hy)),
        event = e,
        year = rep(hy, times = length(units_all)),
        month = m,
        obs = as.vector(obs),
        pred = as.vector(pred),
        row.names = NULL
      )
    }) |>
      dplyr::bind_rows()
  }) |>
    dplyr::bind_rows()
}

held_multi <- predict_held(cols_multi)

held_roni <- predict_held("roni_z")

score_skill <- function(d, label) {
  d |>
    dplyr::filter(!is.na(obs), !is.na(pred)) |>
    dplyr::group_by(unit_id) |>
    dplyr::summarise(
      n = dplyr::n(),
      r = if (dplyr::n() >= 8 && stats::sd(pred) > 0 && stats::sd(obs) > 0) {
        stats::cor(pred, obs)
      } else {
        NA_real_
      },
      # a skill score against climatology: positive means the prediction
      # beats predicting zero anomaly every time
      mss = 1 - sum((obs - pred)^2) / sum(obs^2),
      .groups = "drop"
    ) |>
    stats::setNames(c("unit_id", paste0(c("n_", "r_", "mss_"), label)))
}

skill <- score_skill(held_multi, "multi") |>
  dplyr::left_join(score_skill(held_roni, "roni"), by = "unit_id") |>
  dplyr::full_join(acc_window, by = "unit_id") |>
  dplyr::left_join(scale_skill, by = "unit_id") |>
  dplyr::mutate(
    r_gain = r_multi - r_roni,
    acc_gain = acc_multi - acc_roni,
    # what 09 calibrates with. the variance calibration is defined on an
    # anomaly correlation, and the one to use is measured at the scale the
    # indices actually predict: the cell-season correlation, falling back
    # to cell-month. the district-month figures above are kept because the
    # difference between them is the finding. none of these is the
    # dynamical forecast's own skill, which needs the C3S hindcast
    # archive, so this is a floor on what to trust
    skill_use = pmin(pmax(dplyr::coalesce(acc_season, acc_cell, 0), 0), 0.9)
  )

# which index carries the district, over the months that are not dry
dominant <- tele_multi |>
  dplyr::filter(!is.na(r2)) |>
  dplyr::group_by(unit_id) |>
  dplyr::summarise(
    b_roni = mean(abs(b_roni)),
    b_dmi = mean(abs(b_dmi)),
    b_satl = mean(abs(b_satl)),
    r2 = mean(r2),
    .groups = "drop"
  ) |>
  dplyr::mutate(
    dominant_index = c("RONI (ENSO)", "Dipole Mode Index", "South Atlantic SST")[
      max.col(cbind(b_roni, b_dmi, b_satl), ties.method = "first")
    ]
  )

skill <- dplyr::left_join(skill, dominant, by = "unit_id")

write_table(skill, "skill_africa.csv")

cli::cli_alert_info(
  "Median held-out correlation: RONI only
  {round(stats::median(skill$r_roni, na.rm = TRUE), 3)}, three indices
  {round(stats::median(skill$r_multi, na.rm = TRUE), 3)}"
)

cli::cli_alert_info(
  "Dominant index: {paste(names(table(skill$dominant_index)),
  table(skill$dominant_index), collapse = ', ')}"
)

## ---------------------------------------------------------------------------##
# Maps -------------------------------------------------------------------------
## ---------------------------------------------------------------------------##

cli::cli_h2("Maps")

units <- read_units(paths$units, "adm2_id")

map_base <- simplify_for_map(units)

r_breaks <- c(-Inf, -0.2, 0, 0.2, 0.4, 0.6, Inf)

r_labels <- c(
  "Below -0.2", "-0.2 to 0", "0 to 0.2", "0.2 to 0.4", "0.4 to 0.6",
  "Above 0.6"
)

pal_r <- c(
  "Below -0.2" = "#AA9B33",
  "-0.2 to 0" = "#E8E1BC",
  "0 to 0.2" = "#F2F2F3",
  "0.2 to 0.4" = "#AADEE9",
  "0.4 to 0.6" = "#5EAADD",
  "Above 0.6" = "#0F2333",
  "Dry season or no fit" = "#FFFFFF"
)

map_skill <- map_base |>
  dplyr::left_join(dplyr::select(skill, unit_id, acc_multi), by = "unit_id") |>
  dplyr::mutate(
    cls = as.character(cut(acc_multi, r_breaks, labels = r_labels)),
    cls = factor(dplyr::coalesce(cls, "Dry season or no fit"), names(pal_r))
  )

p_skill <- ggplot2::ggplot(map_skill) +
  ggplot2::geom_sf(ggplot2::aes(fill = cls), colour = NA) +
  ggplot2::geom_sf(
    data = country_lines(units), fill = NA,
    colour = ahadi[["grey_text"]], linewidth = 0.15
  ) +
  ggplot2::scale_fill_manual(values = pal_r, drop = FALSE, name = NULL) +
  ggplot2::guides(
    fill = ggplot2::guide_legend(
      nrow = 1, override.aes = list(colour = ahadi[["grey"]], linewidth = 0.3)
    )
  ) +
  ggplot2::labs(
    title = "Correlation between predicted and observed rainfall anomaly",
    subtitle = paste0(
      "Each El Nino held out of the fit in turn, Oct to Jun scored, ",
      min(index_years), "-", max(index_years)
    ),
    caption = paste(
      "Prediction is monthly rainfall z regressed on RONI, the Dipole Mode",
      "Index and South Atlantic SST."
    )
  ) +
  map_theme

save_fig(p_skill, "map_index_skill.png", 8, 8.5)

pal_dom <- c(
  "RONI (ENSO)" = "#0F2333",
  "Dipole Mode Index" = "#FFC225",
  "South Atlantic SST" = "#5EAADD",
  "Dry season or no fit" = "#FFFFFF"
)

map_dom <- map_base |>
  dplyr::left_join(dplyr::select(skill, unit_id, dominant_index), by = "unit_id") |>
  dplyr::mutate(
    dominant_index = factor(
      dplyr::coalesce(dominant_index, "Dry season or no fit"), names(pal_dom)
    )
  )

p_dom <- ggplot2::ggplot(map_dom) +
  ggplot2::geom_sf(ggplot2::aes(fill = dominant_index), colour = NA) +
  ggplot2::geom_sf(
    data = country_lines(units), fill = NA,
    colour = ahadi[["grey_text"]], linewidth = 0.15
  ) +
  ggplot2::scale_fill_manual(values = pal_dom, drop = FALSE, name = NULL) +
  ggplot2::guides(
    fill = ggplot2::guide_legend(
      nrow = 1, override.aes = list(colour = ahadi[["grey"]], linewidth = 0.3)
    )
  ) +
  ggplot2::labs(
    title = "Index with the largest standardised rainfall coefficient",
    subtitle = paste0(
      "Monthly rainfall z on RONI, the Dipole Mode Index and South Atlantic",
      " SST, ", min(index_years), "-", max(index_years)
    ),
    caption = "Averaged over the calendar months that are not climatologically dry."
  ) +
  map_theme

save_fig(p_dom, "map_index_dominant.png", 8, 8.5)

scale_long <- dplyr::bind_rows(
  data.frame(
    level = "District, single month",
    acc = acc_window$acc_multi
  ),
  data.frame(
    level = sprintf("%s degree cell, single month", cell_deg),
    acc = dplyr::summarise(
      dplyr::group_by(acc_cell_month, cell),
      a = mean(acc, na.rm = TRUE), .groups = "drop"
    )$a
  ),
  data.frame(
    level = sprintf("%s degree cell, whole window", cell_deg),
    acc = acc_cell_season$acc_season
  )
) |>
  dplyr::filter(is.finite(acc)) |>
  dplyr::mutate(
    level = factor(level, c(
      "District, single month",
      sprintf("%s degree cell, single month", cell_deg),
      sprintf("%s degree cell, whole window", cell_deg)
    ))
  )

p_scale <- ggplot2::ggplot(scale_long, ggplot2::aes(acc, level)) +
  ggplot2::geom_vline(xintercept = 0, colour = ahadi[["grey"]]) +
  ggplot2::geom_violin(
    fill = ahadi[["light_blue"]], colour = ahadi[["navy"]], linewidth = 0.3
  ) +
  ggplot2::geom_boxplot(
    width = 0.12, outlier.shape = NA, fill = "white",
    colour = ahadi[["navy"]], linewidth = 0.3
  ) +
  ggplot2::labs(
    title = "Leave-one-year-out correlation at three levels of aggregation",
    subtitle = paste0(
      "Rainfall anomaly predicted from RONI, the Dipole Mode Index and South",
      " Atlantic SST, ", min(index_years), "-", max(index_years)
    ),
    x = "Correlation between held-out prediction and observation",
    y = NULL,
    caption = paste(
      "Zero is what predicting no anomaly at all would score. Only the",
      "forecast window's calendar months are included."
    )
  ) +
  plot_theme

save_fig(p_scale, "fig_skill_by_scale.png", 8.5, 4.5)

cli::cli_h1("08 complete")
