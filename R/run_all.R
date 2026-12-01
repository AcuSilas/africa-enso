#####  Run the El Niño burden pipeline (01 to 17) in order  #####

# Rscript R/run_all.R          real data
# Rscript R/run_all.R --test   synthetic data (simulates it first)
#
# 01 to 06 are the original chain: teleconnections, forecast hazard,
# surveys, projection, tiers, hindcast. 07 onwards were added later and
# leave every output of the first six untouched, writing their own files
# alongside them, so the two versions can be compared rather than one
# replacing the other.
#
#   07 thermal suitability and the vector recorded in each district
#   08a lead-1 forecast files the main download skipped (needs the CDS)
#   08  several climate indices, and cross-validated skill per district
#   09  the forecast month by month, downscaled and calibrated
#   10  sub-monthly rainfall structure from CHIRPS dekads
#   11  a process model of transmission potential
#   12  the survey response re-estimated
#   13  nets, spraying, cities and water permanence
#   14  held-out verification, the gate, and decision value
#   15  the projection, written only where it cleared the gate
#   16  action tiers rebuilt on all of the above
#   17  transmission bands and the people in them, against 2015
#
# 18 to 21 build the figures for the second version of the presentation.
# they read what 01 to 17 wrote and re-cut it: every anomaly scale carries
# an explicit zero, the district classes are numbers rather than "Much
# drier" to "Much wetter", the median of the forecast window is reported
# beside its largest month, countries are replaced by the WHO subregions
# of the World malaria report, and the El Nino history, net use and
# funding slides are added. they write to figures/deck_v2 and leave every
# figure of the first deck untouched
#
#   18  the forecast maps, re-cut
#   19  people across the anomaly scale, and the WHO subregions
#   20  prevalence and net use through every El Nino since 1993
#   21  malaria funding against the people at risk
#
# then, outside R:  python scripts/build_deck_v2.py

args <- commandArgs(trailingOnly = TRUE)

if ("--test" %in% args) Sys.setenv(ENSO_TEST_MODE = "true")

test_run <- tolower(Sys.getenv("ENSO_TEST_MODE", "false")) == "true"

# scripts that read data the simulator does not write, or that need a
# download, are skipped in a test run
network_scripts <- c(
  "07_entomology.R", "08a_c3s_lead1.R", "10_rain_metrics.R",
  "13_context_layers.R", "17_risk_bands.R", "18_deck_v2_maps.R",
  "19_deck_v2_bars.R", "20_enso_history.R", "21_funding.R"
)

scripts <- c(
  if (test_run) "99_simulate_test_data.R",
  "01_teleconnection.R",
  "02_forecast_hazard.R",
  "03a_dhs_surveys.R",
  "03b_survey_effect.R",
  "04_project_burden.R",
  "05_tiers_maps.R",
  "06_hindcast.R",
  "07_entomology.R",
  "08a_c3s_lead1.R",
  "08_indices_skill.R",
  "09_hazard_monthly.R",
  "10_rain_metrics.R",
  "11_process_model.R",
  "12_response_upgrades.R",
  "13_context_layers.R",
  "14_verification.R",
  "15_projection_v2.R",
  "16_tiers_v2.R",
  "17_risk_bands.R",
  "18_deck_v2_maps.R",
  "19_deck_v2_bars.R",
  "20_enso_history.R",
  "21_funding.R",
  "22_scatter_v2.R"
)

if (test_run) scripts <- setdiff(scripts, network_scripts)

for (s in scripts) {
  source(here::here("R", s), local = new.env())
}
