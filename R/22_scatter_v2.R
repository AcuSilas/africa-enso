#####  22 · Prevalence across the forecast anomaly, rebuilt  #####

cli::cli_h1("22 Deck v2 scatterplots")

source(here::here("R", "00_setup.R"))

source(here::here("R", "00_setup_v2.R"))

# inputs : the MAP PfPR surface for the reference year, the WorldPop
#          mosaic, and the two C3S multi-model mean rasters that
#          africa_enso_vs_pfpr_adm2.R wrote (c3s_mme_prate_anom_mm_day.tif
#          and c3s_mme_t2m_anom_c.tif). nothing is downloaded
# outputs: scatter_bins_v2.csv       the binned summary under each choice
#                                    of central statistic
#          fig_scatter_variants_*.png   the four choices side by side, a
#                                    working figure rather than a slide
#          scatter_rain_v2.png, scatter_temp_v2.png   the deck versions
#
# three things were wrong with the first version of these panels.
#
# the shaded band was the population-weighted interquartile range of
# pixels in each anomaly bin, which is a spread and not a confidence
# interval. it was never labelled as either, so it read as uncertainty
# around the line and did not behave like it.
#
# a confidence interval here cannot be taken from the pixel count. the
# forecast is constant inside each 1 degree cell, and PfPR is smooth over
# tens of kilometres, so neighbouring pixels carry almost no independent
# information. treating two million pixels as two million observations
# would give an interval a hair wide and wrong. the interval below is a
# cluster bootstrap over 1 degree cells, which is the unit the forecast
# actually varies on.
#
# and the line itself was a population-weighted median taken over pixels,
# which lets a handful of dense urban pixels decide a whole bin. the
# variants figure shows what each choice does before one is picked

## ---------------------------------------------------------------------------##
# Parameters -------------------------------------------------------------------
## ---------------------------------------------------------------------------##

# bin width on the anomaly axis
rain_step <- 0.1

temp_step <- 0.1

# a bin holding less than this share of the sample is too thin to
# summarise and is dropped
min_share <- 0.002

# cluster bootstrap draws for the interval on the central line
n_boot <- 300

# the outermost share of the sample dropped from each end of the axis
trim <- 0.005

set.seed(20261201)

mme_paths <- list(
  rain = file.path(pfpr_dir, "c3s_mme_prate_anom_mm_day.tif"),
  temp = file.path(pfpr_dir, "c3s_mme_t2m_anom_c.tif")
)

## ---------------------------------------------------------------------------##
# The pixel table ---------------------------------------------------------------
## ---------------------------------------------------------------------------##

cli::cli_h2("Pixels")

pfpr <- terra::rast(paths$pfpr_raster)[[1]]

pop_raw <- terra::rast(paths$pop_raster)

# people are counted, not interpolated: a 5 km cell keeps the people in it
pop <- terra::resample(pop_raw, pfpr, method = "sum")

pixel_table <- function(which_var) {
  f <- mme_paths[[which_var]]

  if (!file.exists(f)) {
    cli::cli_abort("Missing {.file {basename(f)}}")
  }

  anom <- terra::rast(f) |>
    terra::app(mean) |>
    terra::resample(pfpr, method = "bilinear")

  xy <- terra::xyFromCell(pfpr, seq_len(terra::ncell(pfpr)))

  out <- data.frame(
    pfpr = terra::values(pfpr, mat = FALSE),
    pop = terra::values(pop, mat = FALSE),
    anom = terra::values(anom, mat = FALSE),
    # the forecast is constant inside a 1 degree cell, so that cell is the
    # unit the bootstrap resamples
    cell = paste(floor(xy[, 1]), floor(xy[, 2]), sep = "_")
  ) |>
    dplyr::filter(
      !is.na(pfpr), pfpr > 0, !is.na(anom), !is.na(pop), pop > 0
    ) |>
    dplyr::mutate(pfpr = 100 * pfpr)

  keep <- weighted_quantile(out$anom, out$pop, c(trim, 1 - trim))

  dplyr::filter(out, anom >= keep[1], anom <= keep[2])
}

# population-weighted quantile, lower type
weighted_quantile <- function(x, w, probs) {
  o <- order(x)

  cum_w <- cumsum(w[o]) / sum(w)

  x[o][vapply(probs, function(p) which(cum_w >= p)[1], integer(1))]
}

## ---------------------------------------------------------------------------##
# The four choices of central line ----------------------------------------------
## ---------------------------------------------------------------------------##

# each takes the pixels of one bin and returns one number
central <- list(
  "Population-weighted median" = function(y, w) {
    matrixStats::weightedMedian(y, w, interpolate = TRUE)
  },
  "Unweighted median" = function(y, w) stats::median(y),
  "Population-weighted mean" = function(y, w) stats::weighted.mean(y, w),
  "Unweighted mean" = function(y, w) mean(y)
)

bin_summary <- function(px, step, fun) {
  px |>
    dplyr::mutate(bin = floor(anom / step)) |>
    dplyr::group_by(bin) |>
    dplyr::summarise(
      anom = mean(anom),
      pixels = dplyr::n(),
      people = sum(pop),
      y = fun(pfpr, pop),
      .groups = "drop"
    )
}

# a bin is kept on the share of pixels, not of people, so population
# weighting cannot decide which bins exist as well as what they say
keep_bins <- function(d, n_total) dplyr::filter(d, pixels >= min_share * n_total)

## ---------------------------------------------------------------------------##
# The interval ------------------------------------------------------------------
## ---------------------------------------------------------------------------##

# resample whole 1 degree cells with replacement and recompute the line.
# the interval this gives is wide, because the number of cells carrying
# independent forecast information is in the thousands and not in the
# millions
boot_interval <- function(px, step, fun, bins_kept) {
  cells <- unique(px$cell)

  idx <- split(seq_len(nrow(px)), px$cell)

  t0 <- Sys.time()

  draws <- vapply(seq_len(n_boot), function(b) {
    take <- unlist(idx[sample(cells, length(cells), replace = TRUE)],
      use.names = FALSE)

    d <- bin_summary(px[take, , drop = FALSE], step, fun)

    out <- d$y[match(bins_kept$bin, d$bin)]

    if (b %% 50 == 0) progress_line("bootstrap", b, n_boot, t0)

    out
  }, numeric(nrow(bins_kept)))

  data.frame(
    bin = bins_kept$bin,
    lower = apply(draws, 1, stats::quantile, 0.025, na.rm = TRUE),
    upper = apply(draws, 1, stats::quantile, 0.975, na.rm = TRUE)
  )
}

## ---------------------------------------------------------------------------##
# Build both variables ----------------------------------------------------------
## ---------------------------------------------------------------------------##

variants <- list()

summaries <- list()

for (v in c("rain", "temp")) {
  cli::cli_h2(toupper(v))

  step <- if (v == "rain") rain_step else temp_step

  px <- pixel_table(v)

  cli::cli_alert_info(
    "{v}: {nrow(px)} pixels in {dplyr::n_distinct(px$cell)} one-degree
    cells, {round(sum(px$pop) / 1e6)}M people"
  )

  rho_w <- stats::cor(px$anom, px$pfpr, method = "spearman")

  cli::cli_alert_info("{v}: Spearman rho over pixels = {round(rho_w, 3)}")

  for (nm in names(central)) {
    d <- bin_summary(px, step, central[[nm]]) |>
      keep_bins(nrow(px)) |>
      dplyr::mutate(variable = v, statistic = nm)

    variants[[length(variants) + 1]] <- d
  }

  summaries[[v]] <- list(px = px, step = step, rho = rho_w)
}

variants <- dplyr::bind_rows(variants)

write_table(variants, "scatter_bins_v2.csv")

## ---------------------------------------------------------------------------##
# The working figure: four choices side by side ---------------------------------
## ---------------------------------------------------------------------------##

cli::cli_h2("Variants figure")

axis_label <- c(
  rain = "Forecast rainfall anomaly, Nov 2026 to Mar 2027 (mm/day)",
  temp = "Forecast temperature anomaly, Nov 2026 to Mar 2027 (°C)"
)

for (v in c("rain", "temp")) {
  d <- dplyr::filter(variants, variable == v) |>
    dplyr::mutate(statistic = factor(statistic, names(central)))

  p <- ggplot2::ggplot(d, ggplot2::aes(anom, y)) +
    ggplot2::geom_vline(xintercept = 0, linetype = "dashed",
      colour = ahadi[["grey_text"]]) +
    ggplot2::geom_line(colour = ahadi[["navy"]], linewidth = 0.9) +
    ggplot2::facet_wrap(~statistic, nrow = 2, scales = "free_y") +
    ggplot2::labs(
      title = paste0(
        "Prevalence across the forecast ",
        if (v == "rain") "rainfall" else "temperature",
        " anomaly: four ways of drawing the line"
      ),
      subtitle = paste(
        "The same pixels in the same bins. Population weighting lets a few",
        "dense urban pixels decide a bin; the mean is pulled by the long",
        "tail of high-prevalence pixels."
      ),
      x = axis_label[[v]],
      y = paste0("PfPR 2-10, ", pfpr_year, " (%)")
    ) +
    plot_theme +
    ggplot2::theme(
      strip.text = ggplot2::element_text(
        face = "bold", colour = ahadi[["navy"]]
      )
    )

  save_fig_v2(p, sprintf("fig_scatter_variants_%s.png", v), 11, 7)
}

## ---------------------------------------------------------------------------##
# The deck version --------------------------------------------------------------
## ---------------------------------------------------------------------------##

# the four variants are all equally jagged, so the statistic was never the
# problem: 0.1 wide bins are. there are fewer than two thousand 1 degree
# cells carrying independent forecast information, spread over twenty-odd
# bins, and each bin draws its pixels from parts of Africa that have
# nothing else in common. bins of equal population put a comparable number
# of people behind every point, and the cluster bootstrap says how much of
# what is left is signal
n_people_bins <- 12

equal_population_bins <- function(px, n) {
  edges <- weighted_quantile(px$anom, px$pop, seq(0, 1, length.out = n + 1))

  edges <- unique(c(min(px$anom), edges, max(px$anom)))

  px$bin <- as.integer(cut(px$anom, edges, include.lowest = TRUE))

  list(px = px, edges = edges)
}

# one weighted median per bin, over whichever rows are handed in
bin_median <- function(y, w, bin, n_bin) {
  vapply(seq_len(n_bin), function(b) {
    k <- which(bin == b)

    if (length(k) < 2) return(NA_real_)

    matrixStats::weightedMedian(y[k], w[k], interpolate = TRUE)
  }, numeric(1))
}

deck_panel <- function(v) {
  info <- summaries[[v]]

  px <- info$px

  b <- equal_population_bins(px, n_people_bins)

  px <- b$px

  n_bin <- length(b$edges) - 1L

  centre <- data.frame(
    bin = seq_len(n_bin),
    y = bin_median(px$pfpr, px$pop, px$bin, n_bin)
  )

  # the x position of a bin is where its people sit, not its midpoint
  pos <- px |>
    dplyr::group_by(bin) |>
    dplyr::summarise(
      anom = stats::weighted.mean(anom, pop),
      people_m = sum(pop) / 1e6,
      pixels = dplyr::n(),
      .groups = "drop"
    )

  centre <- dplyr::inner_join(centre, pos, by = "bin")

  cli::cli_alert_info(
    "{v}: {n_bin} equal-population bins, {round(min(centre$people_m))} to
    {round(max(centre$people_m))}M people each"
  )

  # cluster bootstrap over 1 degree cells, on fixed bin edges
  cells <- unique(px$cell)

  idx <- split(seq_len(nrow(px)), px$cell)

  t0 <- Sys.time()

  draws <- vapply(seq_len(n_boot), function(i) {
    take <- unlist(idx[sample(cells, length(cells), replace = TRUE)],
      use.names = FALSE)

    out <- bin_median(px$pfpr[take], px$pop[take], px$bin[take], n_bin)

    if (i %% 100 == 0) progress_line(paste(v, "bootstrap"), i, n_boot, t0)

    out
  }, numeric(n_bin))

  centre$lower <- apply(draws, 1, stats::quantile, 0.025, na.rm = TRUE)[centre$bin]

  centre$upper <- apply(draws, 1, stats::quantile, 0.975, na.rm = TRUE)[centre$bin]

  list(centre = centre, px = px, rho = info$rho)
}

# people per tile of anomaly x prevalence, the background of the panel
tile_layer <- function(px) {
  x_width <- diff(range(px$anom)) / 70

  y_width <- max(px$pfpr) / 60

  px |>
    dplyr::mutate(
      x = (floor(anom / x_width) + 0.5) * x_width,
      y = (floor(pfpr / y_width) + 0.5) * y_width
    ) |>
    dplyr::group_by(x, y) |>
    dplyr::summarise(people = sum(pop) / 1e3, .groups = "drop") |>
    dplyr::mutate(w = x_width, h = y_width)
}

pal_people <- c("#AADEE9", "#5EAADD", "#628DA5", "#0F2333")

for (v in c("rain", "temp")) {
  cli::cli_h2(paste("Deck panel:", v))

  res <- deck_panel(v)

  tiles <- tile_layer(res$px)

  fill_range <- stats::quantile(tiles$people, c(0.05, 0.99))

  write_table(
    dplyr::mutate(res$centre, variable = v),
    sprintf("scatter_centre_%s_v2.csv", v)
  )

  p <- ggplot2::ggplot() +
    ggplot2::geom_tile(
      data = tiles,
      ggplot2::aes(x, y, fill = people, width = w, height = h)
    ) +
    # zero is marked only where the data straddle it; every endemic
    # district is forecast warmer, so the temperature panel has no zero to
    # mark and a line at the far left would only stretch the axis
    ggplot2::geom_vline(
      xintercept = if (min(res$px$anom) < 0 && max(res$px$anom) > 0) {
        0
      } else {
        NA_real_
      },
      linetype = "dashed", colour = ahadi[["grey_text"]], na.rm = TRUE
    ) +
    ggplot2::geom_ribbon(
      data = res$centre,
      ggplot2::aes(x = anom, ymin = lower, ymax = upper),
      inherit.aes = FALSE, fill = ahadi[["golden"]], alpha = 0.35
    ) +
    ggplot2::geom_line(
      data = res$centre, ggplot2::aes(anom, y),
      colour = ahadi[["navy"]], linewidth = 1.8
    ) +
    ggplot2::geom_line(
      data = res$centre, ggplot2::aes(anom, y),
      colour = ahadi[["golden"]], linewidth = 1
    ) +
    ggplot2::geom_point(
      data = res$centre, ggplot2::aes(anom, y),
      colour = ahadi[["navy"]], fill = ahadi[["golden"]], shape = 21,
      size = 1.8, stroke = 0.7
    ) +
    ggplot2::scale_fill_gradientn(
      colours = pal_people,
      transform = "log10",
      limits = fill_range,
      oob = scales::squish,
      breaks = scales::breaks_log(5),
      labels = scales::label_number(big.mark = ",", drop0trailing = TRUE),
      name = "People per tile (thousands)"
    ) +
    ggplot2::scale_y_continuous(limits = c(0, NA)) +
    ggplot2::labs(
      title = paste0(
        "Prevalence across the forecast ",
        if (v == "rain") "rainfall" else "temperature", " anomaly"
      ),
      subtitle = paste0(
        "Line: population-weighted median PfPR in each of ",
        n_people_bins, " bins holding equal numbers of people. Band: 95% ",
        "interval from a bootstrap\nover 1 degree forecast cells, which is ",
        "the unit the forecast varies on. Spearman rho = ",
        sprintf("%.2f", res$rho), "."
      ),
      x = axis_label[[v]],
      y = paste0("PfPR 2-10, ", pfpr_year, " (%)")
    ) +
    plot_theme +
    ggplot2::theme(
      legend.key.width = ggplot2::unit(1.5, "cm"),
      plot.subtitle = ggplot2::element_text(
        colour = ahadi[["grey_text"]], size = 9
      )
    )

  save_fig_v2(p, sprintf("scatter_%s_v2.png", v), 8, 6)
}

cli::cli_h1("22 complete")
