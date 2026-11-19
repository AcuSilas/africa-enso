#####  Run the El Niño burden pipeline (01 to 06) in order  #####

# Rscript R/run_all.R          real data
# Rscript R/run_all.R --test   synthetic data (simulates it first)

args <- commandArgs(trailingOnly = TRUE)

if ("--test" %in% args) Sys.setenv(ENSO_TEST_MODE = "true")

test_run <- tolower(Sys.getenv("ENSO_TEST_MODE", "false")) == "true"

scripts <- c(
  if (test_run) "99_simulate_test_data.R",
  "01_teleconnection.R",
  "02_forecast_hazard.R",
  "03a_dhs_surveys.R",
  "03b_survey_effect.R",
  "04_project_burden.R",
  "05_tiers_maps.R",
  "06_hindcast.R"
)

for (s in scripts) {
  source(here::here("R", s), local = new.env())
}
