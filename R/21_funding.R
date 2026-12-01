#####  21 · Malaria funding behind the people this forecast puts at risk  #####

cli::cli_h1("21 Funding by WHO subregion")

source(here::here("R", "00_setup.R"))

source(here::here("R", "00_setup_v2.R"))

# inputs : anomaly_mm_units_v2.csv and at_risk_subregion_v2.csv (19), and
#          published funding figures, typed in below with their source
# outputs: funding_subregion_v2.csv   funding per subregion beside the
#                                     people this forecast puts at risk
#          fig_funding_subregion.png
#
# nothing in this repository measures money, so the funding figures are
# quoted rather than computed. they are kept in one block, each with the
# document and the year it came from, so a reader can check them and a
# later run can replace them without touching the figure code
#
# the honest reading of these numbers matters more than the numbers. the
# 2024 totals in the World malaria report do not include United States
# country-level allocations, because PMI's Malaria Operational Plans were
# not published for 2024 after United States global health programming
# was suspended; US$ 813 million of United States bilateral funding could
# not be assigned to any country and is recorded as unspecified. a
# subregion whose total falls by half between 2015 and 2024 therefore did
# not necessarily lose half its money: part of the fall is money that
# exists but cannot be placed. west Africa's doubling is distorted the
# other way, by unusually high reported domestic figures from the Niger

## ---------------------------------------------------------------------------##
# Published figures ------------------------------------------------------------
## ---------------------------------------------------------------------------##

# World malaria report 2025, Annex 3, the funding panel of each subregion
# profile. totals in constant 2024 US dollars, millions
funding_subregion <- data.frame(
  subregion = c(
    "West Africa",
    "Central Africa",
    "East and southern Africa, high transmission",
    "East and southern Africa, low transmission",
    "Eastern Mediterranean Region"
  ),
  usd_m_2015 = c(676.6, 450.7, 878.5, 31.1, 152.1),
  usd_m_2024 = c(1388.0, 220.3, 439.1, 32.5, 110.8),
  domestic_2015 = c(9.1, 19.8, 9.5, 61.1, 35.5),
  domestic_2024 = c(63.8, 8.8, 14.1, 83.5, 20.8),
  stringsAsFactors = FALSE
)

# the global envelope. each row is what was available against what the
# same thing was before, or against what is needed
envelope <- data.frame(
  item = c(
    "All malaria funding",
    "Global Fund 8th Replenishment",
    "Global Fund country allocations",
    "Global Fund malaria allocation"
  ),
  have_label = c(
    "US$ 3.9bn in 2024", "US$ 12.64bn pledged",
    "US$ 10.78bn for 2026-28", "US$ 3.54bn for 2026-28"
  ),
  ref_label = c(
    "US$ 9.3bn a year needed by 2025", "US$ 18bn target",
    "US$ 13.1bn for 2023-25", "US$ 4.18bn for 2023-25"
  ),
  have = c(3.9, 12.64, 10.783, 3.540),
  ref = c(9.3, 18.0, 13.128, 4.178),
  stringsAsFactors = FALSE
)

# the United States is the largest single contributor and is not in the
# chart because its FY2026 appropriation is not a cut: Congress held
# bilateral malaria at about US$ 805 million after a request to drop it
# to US$ 424 million. the disruption is in delivery rather than in the
# line, which is why the 2024 country allocations are missing from the
# subregion totals above

# sources, printed under the figure so the numbers can be traced
funding_caption <- paste(
  "Subregion totals: World malaria report 2025, Annex 3 (constant 2024",
  "US$). Global envelope: World malaria report 2025 Chapter 4; Global Fund,",
  "Grant Cycle 8 Allocation and\nCatalytic Investments, 25 March 2026;",
  "Global Fund 8th Replenishment; KFF, President's Malaria Initiative,",
  "FY2026 enacted. The 2024 subregion totals exclude United States\ncountry",
  "allocations (US$ 813 million recorded as unspecified after Malaria",
  "Operational Plans were not published), so part of every fall shown here",
  "is money that could not be placed."
)

## ---------------------------------------------------------------------------##
# The people behind the money ---------------------------------------------------
## ---------------------------------------------------------------------------##

cli::cli_h2("People at risk by subregion")

units_tbl <- read_table("anomaly_mm_units_v2.csv")

at_risk <- read_table("at_risk_subregion_v2.csv")

# the denominator is everyone living inside MAP's P. falciparum limits,
# not only the moderate and high bands. a subregion that has driven its
# transmission down still has to fund the programme that keeps it down,
# and dividing its budget by its few remaining high-burden districts
# would report hundreds of dollars a head for exactly the places that
# succeeded
people <- units_tbl |>
  dplyr::filter(band_now != "Outside P. falciparum limits") |>
  dplyr::group_by(subregion) |>
  dplyr::summarise(
    units = dplyr::n(),
    people = sum(pop_sum, na.rm = TRUE),
    people_mod_high = sum(
      pop_sum[band_now %in% band_labels_v2[3:4]], na.rm = TRUE
    ),
    .groups = "drop"
  ) |>
  dplyr::mutate(subregion = as.character(subregion))

wetter <- at_risk |>
  dplyr::filter(panel == "Forecast wetter") |>
  dplyr::group_by(subregion) |>
  dplyr::summarise(people_wetter = sum(people), .groups = "drop") |>
  dplyr::mutate(subregion = as.character(subregion))

fund <- funding_subregion |>
  dplyr::left_join(people, by = "subregion") |>
  dplyr::left_join(wetter, by = "subregion") |>
  dplyr::mutate(
    people = dplyr::coalesce(people, 0),
    people_wetter = dplyr::coalesce(people_wetter, 0),
    change_pct = 100 * (usd_m_2024 - usd_m_2015) / usd_m_2015,
    usd_per_person_2015 = dplyr::if_else(people > 0, 1e6 * usd_m_2015 / people, NA_real_),
    usd_per_person_2024 = dplyr::if_else(people > 0, 1e6 * usd_m_2024 / people, NA_real_),
    label = subregion_short[subregion]
  )

write_table(fund, "funding_subregion_v2.csv")

print(
  as.data.frame(
    dplyr::select(fund, subregion, usd_m_2015, usd_m_2024, change_pct,
      people, people_wetter, usd_per_person_2024)
  ),
  row.names = FALSE, digits = 4
)

## ---------------------------------------------------------------------------##
# Figure ------------------------------------------------------------------------
## ---------------------------------------------------------------------------##

cli::cli_h2("Figure")

order_by <- fund |>
  dplyr::arrange(usd_m_2024) |>
  dplyr::pull(label)

fund$label <- factor(fund$label, order_by)

pal_years <- c("2015" = ahadi[["grey_blue"]], "2024" = ahadi[["golden"]])

long <- fund |>
  dplyr::select(label, `2015` = usd_m_2015, `2024` = usd_m_2024) |>
  tidyr::pivot_longer(-label, names_to = "year", values_to = "usd_m")

p_fund <- ggplot2::ggplot(long, ggplot2::aes(usd_m, label, fill = year)) +
  ggplot2::geom_col(position = ggplot2::position_dodge(width = 0.72),
    width = 0.68) +
  ggplot2::geom_text(
    data = fund,
    ggplot2::aes(
      pmax(usd_m_2015, usd_m_2024), label,
      label = sprintf("%+.0f%%", change_pct)
    ),
    inherit.aes = FALSE, hjust = -0.18, size = 3.1,
    colour = ahadi[["grey_text"]]
  ) +
  ggplot2::scale_x_continuous(
    expand = ggplot2::expansion(mult = c(0, 0.22)),
    labels = scales::label_comma()
  ) +
  ggplot2::scale_fill_manual(values = pal_years, name = NULL) +
  ggplot2::labs(
    subtitle = "Total malaria funding by WHO subregion (US$ millions, constant 2024)",
    x = NULL, y = NULL
  ) +
  plot_theme +
  ggplot2::theme(panel.grid.major.y = ggplot2::element_blank())

p_per <- ggplot2::ggplot(
  dplyr::filter(fund, people > 0),
  ggplot2::aes(usd_per_person_2024, label)
) +
  ggplot2::geom_col(fill = ahadi[["bright_blue"]], width = 0.6) +
  ggplot2::geom_text(
    ggplot2::aes(
      usd_per_person_2024,
      label = sprintf(
        "%.2f  ·  %.0fM at risk, %.0fM forecast wetter",
        usd_per_person_2024, people / 1e6, people_wetter / 1e6
      )
    ),
    hjust = -0.06, size = 2.9, colour = ahadi[["grey_text"]]
  ) +
  ggplot2::scale_x_continuous(
    expand = ggplot2::expansion(mult = c(0, 1.5))
  ) +
  ggplot2::labs(
    subtitle = "2024 funding per person inside P. falciparum limits (US$)",
    x = NULL, y = NULL
  ) +
  plot_theme +
  ggplot2::theme(panel.grid.major.y = ggplot2::element_blank())

env <- envelope |>
  dplyr::mutate(
    item = factor(item, rev(envelope$item)),
    share = 100 * have / ref
  )

p_env <- ggplot2::ggplot(env, ggplot2::aes(y = item)) +
  ggplot2::geom_col(
    ggplot2::aes(x = ref), fill = ahadi[["grey"]], width = 0.6
  ) +
  ggplot2::geom_col(
    ggplot2::aes(x = have), fill = ahadi[["navy"]], width = 0.34
  ) +
  ggplot2::geom_text(
    ggplot2::aes(x = ref, label = paste0("  ", ref_label)),
    hjust = 0, size = 2.9, colour = ahadi[["grey_text"]]
  ) +
  ggplot2::geom_text(
    ggplot2::aes(x = 0, label = paste0(" ", have_label)),
    hjust = 0, size = 2.9, colour = "#FFFFFF", fontface = "bold"
  ) +
  ggplot2::scale_x_continuous(
    expand = ggplot2::expansion(mult = c(0, 0.45))
  ) +
  ggplot2::labs(
    subtitle = paste(
      "Dark bar: what is committed. Pale bar: what it is measured against",
      "- the previous cycle, or what the Global technical strategy needs"
    ),
    x = "US$ billions", y = NULL
  ) +
  plot_theme +
  ggplot2::theme(
    panel.grid.major.y = ggplot2::element_blank(),
    axis.text.x = ggplot2::element_blank()
  )

p_all <- patchwork::wrap_plots(
  patchwork::wrap_plots(p_fund, p_per, nrow = 1, widths = c(1, 1.1)),
  p_env,
  ncol = 1,
  heights = c(1, 0.85)
) +
  annot_v2(
    "Malaria Funding Against the Population at Risk",
    caption = funding_caption
  )

save_fig_v2(p_all, "fig_funding_subregion.png", 14, 8.6)

cli::cli_h1("21 complete")
