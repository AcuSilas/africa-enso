#####  Shared additions for the second deck (18 to 21)  #####

# sourced after 00_setup.R by the scripts that build the second version of
# the presentation. it adds three things and changes nothing that the
# first eighteen scripts rely on:
#
#   1. anomaly scales that carry an explicit zero break, because zero is
#      the turning point between drier and wetter and the first deck's
#      classes hid it inside a "near normal" band
#   2. numeric class labels in place of "Much drier" to "Much wetter", so
#      a district map reads on the same scale as the mm/day map beside it
#   3. the WHO subregions of the African Region, taken from the World
#      malaria report Annex 3, which replace the country rankings
#
# nothing here overwrites an object from 00_setup.R: the old z_breaks,
# z_labels, pal_z and hazard_class() keep their values so scripts 02, 09
# and 17 still produce the figures they produced before

## ---------------------------------------------------------------------------##
# Anomaly scales with an explicit zero --------------------------------------
## ---------------------------------------------------------------------------##

# the dry-to-wet ramp, ten classes, cut at zero. it is BrBG with the two
# classes that touch zero pulled most of the way back to white: the break
# at zero has to be visible on the colour bar, but a district whose
# anomaly is a tenth of a millimetre a day must not look like a signal on
# the map. the pale pair differ in hue, not in weight
pal_dry_wet_v2 <- c(
  "#543005", "#8C510A", "#BF812D", "#DFC27D", "#F4EDDF",
  "#E2F0EE", "#80CDC1", "#35978F", "#01665E", "#003C30"
)

# rainfall in mm/day. the first deck broke at -0.2 and 0.2 and left the
# bin between them unlabelled, so the reader could not see where the sign
# changes. splitting that bin at zero puts the turning point on the bar
rain_mm_breaks <- c(-2, -1, -0.5, -0.2, 0, 0.2, 0.5, 1, 2)

rain_mm_limits <- c(-3, 3)

rain_mm_mid <- c(-2.5, -1.5, -0.75, -0.35, -0.1, 0.1, 0.35, 0.75, 1.5, 2.5)

# temperature in degrees C. every endemic district is forecast warmer than
# its 1993-2016 normal, so the zero break sits at the left-hand end of the
# scale rather than in the middle; it is there to mark the line the
# forecast does not cross, which is itself the finding
temp_breaks_v2 <- c(-1, -0.5, 0, 0.5, 1, 1.5, 2, 2.5)

temp_limits_v2 <- c(-1.5, 3)

# one RdBu colour per class, placed at the class midpoint (nine classes
# for eight breaks), symmetric about zero
temp_mid_v2 <- c(-1.25, -0.75, -0.25, 0.25, 0.75, 1.25, 1.75, 2.25, 2.75)

temp_cols_v2 <- c(
  "#2166AC", "#67A9CF", "#D1E5F0", "#FDDBC7", "#F4A582",
  "#EF8A62", "#D6604D", "#B2182B", "#67001F"
)

# the district anomaly in standard deviations of that district's own
# 1993-2016 rainfall. same shape as the mm/day breaks, in SD units
z_breaks_v2 <- c(-2, -1, -0.5, -0.25, 0, 0.25, 0.5, 1, 2)

z_limits_v2 <- c(-2.5, 2.5)

z_mid_v2 <- c(
  -2.25, -1.5, -0.75, -0.375, -0.125, 0.125, 0.375, 0.75, 1.5, 2.25
)

# break labels without the trailing zeros a two-decimal default would add
num_label <- function(x) formatC(x, format = "g", drop0trailing = TRUE)

# brown = drier, teal = wetter, matching the mm/day map so the two read
# as one scale at two resolutions
scale_rain_mm_v2 <- function(name = "Rainfall anomaly (mm/day)") {
  ggplot2::scale_fill_stepsn(
    colours = pal_dry_wet_v2,
    values = scales::rescale(rain_mm_mid, from = rain_mm_limits),
    breaks = rain_mm_breaks,
    labels = num_label,
    limits = rain_mm_limits,
    oob = scales::squish,
    na.value = "grey85",
    name = name
  )
}

scale_temp_v2 <- function(name = "Temperature anomaly (°C)") {
  ggplot2::scale_fill_stepsn(
    colours = temp_cols_v2,
    values = scales::rescale(temp_mid_v2, from = temp_limits_v2),
    breaks = temp_breaks_v2,
    labels = num_label,
    limits = temp_limits_v2,
    oob = scales::squish,
    na.value = "grey85",
    name = name
  )
}

scale_z_v2 <- function(name = "Rainfall anomaly (SD of the district's normal)") {
  ggplot2::scale_fill_stepsn(
    colours = pal_dry_wet_v2,
    values = scales::rescale(z_mid_v2, from = z_limits_v2),
    breaks = z_breaks_v2,
    labels = num_label,
    limits = z_limits_v2,
    oob = scales::squish,
    na.value = "#FFFFFF",
    name = name
  )
}

## ---------------------------------------------------------------------------##
# Transmission bands ---------------------------------------------------------
## ---------------------------------------------------------------------------##

# WHO's transmission categories, named as WHO names them. moderate at
# 10-35% and high above 35% are WHO's own; the split of everything below
# 10% into very low and low at 1% is the common national adaptation and is
# labelled as such on the figure
band_breaks_v2 <- c(-Inf, 1, 10, 35, Inf)

band_labels_v2 <- c(
  "Very low, under 1%", "Low, 1 to 10%", "Moderate, 10 to 35%",
  "High, over 35%"
)

pal_bands_v2 <- c(
  "Very low, under 1%" = "#F2F2F3",
  "Low, 1 to 10%" = "#AADEE9",
  "Moderate, 10 to 35%" = "#FFC225",
  "High, over 35%" = "#AA9B33",
  "Outside P. falciparum limits" = "#FFFFFF"
)

band_of_v2 <- function(x) {
  out <- as.character(cut(x, band_breaks_v2, labels = band_labels_v2))

  factor(
    dplyr::coalesce(out, "Outside P. falciparum limits"),
    c(band_labels_v2, "Outside P. falciparum limits")
  )
}

## ---------------------------------------------------------------------------##
# WHO subregions -------------------------------------------------------------
## ---------------------------------------------------------------------------##

# the subregions the World malaria report uses in Annex 3 for the WHO
# African Region. the membership below is the 2024 edition's, which is
# the last one to print the lists: it names the counts in each profile
# and names the countries within them. the 2025 edition keeps the same
# four subregions but its profiles were restructured around key
# highlights and no longer restate which countries are in each, so it
# cannot be used to check the lists. the funding figures quoted in 21 do
# come from the 2025 edition, and the two editions are cited separately
# on the slides that use them
#
#   a. west Africa                                        17 countries
#   b. central Africa                                     10
#   c. countries with high transmission in east and       11
#      southern Africa
#   d. countries with low transmission in east and         6
#      southern Africa
#
# the African countries that are not in the WHO African Region sit in the
# WHO Eastern Mediterranean Region and are reported there, so they are
# kept as their own group rather than folded into a neighbour. Lesotho,
# Mauritius and Seychelles are in the African Region but carry no malaria
# profile, and Western Sahara is not a member state
who_subregions <- list(
  "West Africa" = c(
    "BEN", "BFA", "CIV", "CPV", "DZA", "GHA", "GIN", "GMB", "GNB", "LBR",
    "MLI", "MRT", "NER", "NGA", "SEN", "SLE", "TGO"
  ),
  "Central Africa" = c(
    "AGO", "BDI", "CAF", "CMR", "COD", "COG", "GAB", "GNQ", "STP", "TCD"
  ),
  "East and southern Africa, high transmission" = c(
    "ETH", "KEN", "MDG", "MOZ", "MWI", "RWA", "SSD", "TZA", "UGA", "ZMB",
    "ZWE"
  ),
  "East and southern Africa, low transmission" = c(
    "BWA", "COM", "ERI", "NAM", "SWZ", "ZAF"
  ),
  "Eastern Mediterranean Region" = c(
    "DJI", "EGY", "LBY", "MAR", "SDN", "SOM", "TUN"
  )
)

subregion_levels <- c(names(who_subregions), "Not in a WHO malaria subregion")

# short names for axis labels, where the full subregion name is too long
# to sit beside a bar
subregion_short <- c(
  "West Africa" = "West Africa",
  "Central Africa" = "Central Africa",
  "East and southern Africa, high transmission" = "East & southern Africa\n(high transmission)",
  "East and southern Africa, low transmission" = "East & southern Africa\n(low transmission)",
  "Eastern Mediterranean Region" = "Eastern Mediterranean\nRegion",
  "Not in a WHO malaria subregion" = "No malaria subregion"
)

pal_subregion <- c(
  "West Africa" = "#FFC225",
  "Central Africa" = "#AA9B33",
  "East and southern Africa, high transmission" = "#5EAADD",
  "East and southern Africa, low transmission" = "#AADEE9",
  "Eastern Mediterranean Region" = "#628DA5",
  "Not in a WHO malaria subregion" = "#DAD9D9"
)

# ISO3 country code to subregion
subregion_of <- function(iso3) {
  lookup <- unlist(
    lapply(names(who_subregions), function(nm) {
      stats::setNames(rep(nm, length(who_subregions[[nm]])), who_subregions[[nm]])
    })
  )

  out <- unname(lookup[iso3])

  factor(
    dplyr::coalesce(out, "Not in a WHO malaria subregion"),
    subregion_levels
  )
}

## ---------------------------------------------------------------------------##
# El Nino events -------------------------------------------------------------
## ---------------------------------------------------------------------------##

# events are named by the two calendar years they straddle. the peak is
# the largest RONI over the Nov to Mar window, read from the CPC series by
# read_roni() rather than typed in, so only the list of events lives here.
# 1993 is the start because it is the first year of the C3S hindcast
# climatology the rest of this pipeline uses
enso_events_v2 <- data.frame(
  event = c(
    "1994-95", "1997-98", "2002-03", "2004-05", "2006-07", "2009-10",
    "2014-15", "2015-16", "2018-19", "2023-24", "2026-27"
  ),
  onset_year = c(1994, 1997, 2002, 2004, 2006, 2009, 2014, 2015, 2018, 2023, 2026),
  stringsAsFactors = FALSE
)

# the strength classes the CPC uses on the Oceanic Nino Index, applied
# here to RONI
roni_class <- function(peak) {
  dplyr::case_when(
    is.na(peak) ~ NA_character_,
    peak >= 2.0 ~ "Very strong",
    peak >= 1.5 ~ "Strong",
    peak >= 1.0 ~ "Moderate",
    peak >= 0.5 ~ "Weak",
    TRUE ~ "Not an El Nino"
  )
}

pal_strength <- c(
  "Very strong" = "#0F2333",
  "Strong" = "#5EAADD",
  "Moderate" = "#AADEE9",
  "Weak" = "#DAD9D9",
  "Not an El Nino" = "#F2F2F3"
)

## ---------------------------------------------------------------------------##
# Figure output --------------------------------------------------------------
## ---------------------------------------------------------------------------##

# the second deck's figures are written to their own folder, so the first
# deck can still be rebuilt from the figures it was made with
figures_v2 <- file.path(paths$figures, "deck_v2")

dir.create(figures_v2, recursive = TRUE, showWarnings = FALSE)

save_fig_v2 <- function(p, name, width, height, dpi = 300) {
  ggplot2::ggsave(
    file.path(figures_v2, name),
    p,
    width = width,
    height = height,
    dpi = dpi,
    bg = "white",
    limitsize = FALSE
  )

  cli::cli_alert_success("Saved {.file deck_v2/{name}}")
}

# every figure in the second deck carries the same title block
annot_v2 <- function(title, subtitle = NULL, caption = NULL) {
  patchwork::plot_annotation(
    title = title,
    subtitle = subtitle,
    caption = caption,
    theme = ggplot2::theme(
      plot.title = ggplot2::element_text(
        face = "bold", colour = ahadi[["navy"]], size = 13
      ),
      plot.subtitle = ggplot2::element_text(colour = ahadi[["grey_text"]]),
      plot.caption = ggplot2::element_text(colour = ahadi[["grey_text"]])
    )
  )
}
