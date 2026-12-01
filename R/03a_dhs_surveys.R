#####  03a · DHS/MIS malaria test results by survey cluster  #####

cli::cli_h1("03a DHS/MIS malaria tests by survey cluster")

source(here::here("R", "00_setup.R"))

# needs a DHS Program account whose approved project covers the household
# member (PR) and GPS (GE) datasets of the surveys you want. put DHS_EMAIL,
# DHS_PROJECT and RDHS_USER_PASS (your DHS password) in .Renviron, which is
# git-ignored, and run from the project root; rdhs writes rdhs.json there.
# files already in the rdhs cache are used without logging in
#
# inputs : DHS API (Sub-Saharan surveys with malaria RDT or microscopy),
#          PR datasets (hv001 cluster, hv006-hv008 interview date, hc1 and
#          hv105 age, hml32 microscopy, hml35 RDT) and GE GPS points
# outputs: data/dhs_clusters.csv  one row per cluster in MAP's survey
#                                 columns, read by 03b with MAP's points
#          dhs_surveys.csv        survey-level summary (safe to share)
#
# DHS data may not be redistributed and GPS points are restricted even
# though displaced: never commit data/, rdhs.json or the rdhs cache

## ---------------------------------------------------------------------------##
# Process one survey -----------------------------------------------------------
## ---------------------------------------------------------------------------##

# cluster number and coordinates from a GE file (zip of a shapefile, or an
# .rds written by rdhs)
read_ge <- function(path) {
  if (grepl("\\.rds$", path, ignore.case = TRUE)) {
    g <- readRDS(path)

    g <- if (inherits(g, "sf")) sf::st_drop_geometry(g) else as.data.frame(g)
  } else {
    dir <- file.path(tempdir(), tools::file_path_sans_ext(basename(path)))

    utils::unzip(path, exdir = dir)

    shp <- list.files(dir, "\\.shp$", full.names = TRUE, recursive = TRUE)[1]

    g <- sf::st_drop_geometry(sf::st_read(shp, quiet = TRUE))
  }

  names(g) <- toupper(names(g))

  data.frame(
    cluster = as.integer(g$DHSCLUST),
    latitude = as.numeric(g$LATNUM),
    longitude = as.numeric(g$LONGNUM)
  )
}

# children tested and positive per cluster, with interview month and GPS.
# microscopy is used when it covers at least half as many children as RDT,
# otherwise RDT; codes other than 0 (negative) and 1 (positive) are dropped
process_survey <- function(survey_id, country_code, iso3, pr_path, ge_path) {
  pr <- readRDS(pr_path)

  names(pr) <- tolower(names(pr))

  # rdhs returns haven_labelled columns (codes with value labels), which
  # haven won't turn into integers directly; the labels are dropped first
  pick <- function(v) {
    if (!v %in% names(pr)) return(rep(NA_integer_, nrow(pr)))

    x <- pr[[v]]

    if (is.factor(x)) x <- as.character(x)

    suppressWarnings(as.integer(as.numeric(unclass(x))))
  }

  d <- data.frame(
    cluster = pick("hv001"),
    cmc = pick("hv008"),
    month = pick("hv006"),
    year = pick("hv007"),
    age_m = pick("hc1"),
    age_y = pick("hv105"),
    micro = pick("hml32"),
    rdt = pick("hml35")
  )

  rm(pr)

  n_micro <- sum(d$micro %in% 0:1)

  n_rdt <- sum(d$rdt %in% 0:1)

  method <- if (n_micro > 0 && n_micro >= 0.5 * n_rdt) {
    "Microscopy"
  } else if (n_rdt > 0) {
    "RDT"
  } else {
    return(NULL)
  }

  d$result <- if (method == "Microscopy") d$micro else d$rdt

  d <- d[d$result %in% 0:1 & !is.na(d$cluster), ]

  # century-month code of interview; two-digit years in old surveys;
  # Ethiopian-calendar dates are 7 years 8 months behind (92 months)
  d$cmc <- dplyr::coalesce(
    d$cmc,
    12L * ifelse(d$year < 100, d$year, d$year - 1900L) + d$month
  )

  if (identical(country_code, "ET")) d$cmc <- d$cmc + 92L

  d$age <- dplyr::coalesce(d$age_m / 12, d$age_y + 0.5)

  first_finite <- function(x) if (is.finite(x)) x else NA_real_

  d |>
    dplyr::group_by(cluster) |>
    dplyr::summarise(
      examined = dplyr::n(),
      positive = sum(result == 1L),
      cmc = round(stats::median(cmc, na.rm = TRUE)),
      lower_age = first_finite(suppressWarnings(min(age, na.rm = TRUE))),
      upper_age = first_finite(suppressWarnings(max(age, na.rm = TRUE))),
      .groups = "drop"
    ) |>
    dplyr::inner_join(read_ge(ge_path), by = "cluster") |>
    dplyr::filter(
      !is.na(latitude), !is.na(longitude), !is.na(cmc),
      abs(latitude) > 1e-6 | abs(longitude) > 1e-6
    ) |>
    dplyr::mutate(
      dhs_id = paste0(survey_id, "_", cluster),
      survey_id = survey_id,
      country_id = iso3,
      year_start = 1900L + (cmc - 1L) %/% 12L,
      month_start = (cmc - 1L) %% 12L + 1L,
      year_end = year_start,
      month_end = month_start,
      method = method
    ) |>
    dplyr::select(
      dhs_id, survey_id, country_id, latitude, longitude, month_start,
      year_start, month_end, year_end, lower_age, upper_age, examined,
      positive, method
    )
}

## ---------------------------------------------------------------------------##
# Check the DHS login --------------------------------------------------------
## ---------------------------------------------------------------------------##

# rdhs reports any login problem as "credentials not recognised", including
# a correct login whose DHS_PROJECT text matches none of your projects (it
# matches the first 30 characters exactly, case-sensitive, against the
# page's HTML). this repeats rdhs's login request and says which part failed
check_dhs_login <- function() {
  r <- httr::POST(
    "https://dhsprogram.com/data/dataset_admin/login_main.cfm",
    body = list(
      UserName = Sys.getenv("DHS_EMAIL"),
      UserPass = Sys.getenv("RDHS_USER_PASS"),
      Submitted = 1,
      UserType = 2
    )
  )

  page <- httr::content(r, as = "text", encoding = "UTF-8")

  projects <- regmatches(
    page,
    gregexpr("<option value=\"[0-9]+\">[^<]*", page)
  )[[1]] |>
    sub(pattern = "^<option value=\"[0-9]+\">", replacement = "") |>
    trimws()

  if (length(projects) == 0) {
    cli::cli_abort(c(
      "The DHS website did not accept the email and password",
      "i" = "R sees a {nchar(Sys.getenv('RDHS_USER_PASS'))}-character
      password for {.val {Sys.getenv('DHS_EMAIL')}}",
      "i" = "In .Renviron a $ or \\ in the password can be altered; check
      the login works at dhsprogram.com"
    ))
  }

  wanted <- substr(Sys.getenv("DHS_PROJECT"), 1, 30)

  if (!any(grepl(wanted, projects, fixed = TRUE))) {
    cli::cli_abort(c(
      "Logged in, but DHS_PROJECT matches none of your projects",
      "i" = "Your projects as the site lists them: {.val {projects}}",
      "i" = "Set DHS_PROJECT to one of these exactly, or to a plain part of
      one (no accents, & or quotes, which the page encodes)"
    ))
  }

  cli::cli_alert_success("DHS login and project recognised")
}

## ---------------------------------------------------------------------------##
# Find and download surveys (rdhs) ---------------------------------------------
## ---------------------------------------------------------------------------##

# dataset files already in the rdhs cache (rdhs keeps each download in
# <cache>/datasets/ under the dataset name, e.g. KEPR7AFL.rds, KEGE7AFL.zip)
local_dhs_files <- function() {
  f <- list.files(
    paths$dhs_cache, "\\.(rds|zip)$",
    recursive = TRUE, full.names = TRUE, ignore.case = TRUE
  )

  data.frame(
    file_key = toupper(tools::file_path_sans_ext(basename(f))),
    ext = tolower(tools::file_ext(f)),
    path = f
  )
}

# Sub-Saharan surveys with malaria microscopy (90) or RDT (89), and their PR
# and GE files. the survey list comes from the public DHS API (no login);
# files already on disk are used as they are, files your project was not
# approved for on an earlier run are skipped (unless dhs_recheck_unavailable
# is TRUE), and only the rest are downloaded, after logging in
download_dhs <- function() {
  surveys <- lapply(c(89, 90), function(id) {
    rdhs::dhs_surveys(surveyCharacteristicIds = id, surveyYearStart = 2000)
  }) |>
    dplyr::bind_rows() |>
    dplyr::distinct(SurveyId, .keep_all = TRUE) |>
    dplyr::filter(RegionName == "Sub-Saharan Africa")

  cli::cli_alert_info("{nrow(surveys)} surveys with malaria testing")

  # the API is queried in chunks to keep request URLs short
  chunks <- split(surveys$SurveyId, ceiling(seq_along(surveys$SurveyId) / 25))

  sets <- lapply(chunks, function(ids) {
    dplyr::bind_rows(
      rdhs::dhs_datasets(surveyIds = ids, fileFormat = "FL", fileType = "PR"),
      rdhs::dhs_datasets(surveyIds = ids, fileType = "GE")
    )
  }) |>
    dplyr::bind_rows() |>
    dplyr::mutate(
      kind = substr(toupper(FileName), 3, 4),
      file_key = toupper(tools::file_path_sans_ext(FileName))
    ) |>
    dplyr::filter(kind %in% c("PR", "GE")) |>
    dplyr::distinct(FileName, .keep_all = TRUE)

  # what is already on disk: parsed .rds for PR, .zip for GE
  local <- local_dhs_files()

  want <- paste(sets$file_key, ifelse(sets$kind == "PR", "rds", "zip"))

  sets$path <- local$path[match(want, paste(local$file_key, local$ext))]

  unavailable_file <- file.path(paths$dhs_cache, "unavailable.csv")

  skip <- if (file.exists(unavailable_file) && !dhs_recheck_unavailable) {
    readr::read_csv(unavailable_file, col_types = "c")$file_key
  } else {
    character()
  }

  to_fetch <- sets[is.na(sets$path) & !sets$file_key %in% skip, ]

  cli::cli_alert_info(paste0(
    sum(!is.na(sets$path)), " of ", nrow(sets), " survey files already on ",
    "disk; ", sum(is.na(sets$path) & sets$file_key %in% skip),
    " not approved on earlier runs (skipped); ", nrow(to_fetch),
    " to download"
  ))

  has_login <- nzchar(Sys.getenv("DHS_EMAIL")) &&
    nzchar(Sys.getenv("DHS_PROJECT")) && nzchar(Sys.getenv("RDHS_USER_PASS"))

  # without a login, carry on with what is on disk
  if (nrow(to_fetch) > 0 && !has_login) {
    cli::cli_alert_warning(paste0(
      nrow(to_fetch), " files need a DHS login: add DHS_EMAIL, DHS_PROJECT ",
      "and RDHS_USER_PASS to .Renviron. Using the files on disk"
    ))

    to_fetch <- to_fetch[0, ]
  }

  if (nrow(to_fetch) > 0) {
    rdhs::set_rdhs_config(
      email = Sys.getenv("DHS_EMAIL"),
      project = Sys.getenv("DHS_PROJECT"),
      config_path = "rdhs.json",
      cache_path = paths$dhs_cache,
      global = FALSE,
      timeout = 300,
      password_prompt = FALSE
    )

    check_dhs_login()

    fetch <- function(files, option) {
      if (length(files) == 0) return(character())

      # clear_cache refreshes rdhs's list of datasets your project may
      # download, so newly approved countries are picked up
      got <- rdhs::get_datasets(
        files,
        download_option = option,
        clear_cache = TRUE
      )

      out <- vapply(got, function(p) {
        ok <- is.character(p) && length(p) == 1 && file.exists(p)

        if (ok) p else NA_character_
      }, character(1))

      stats::setNames(out, toupper(names(got)))
    }

    got <- c(
      fetch(to_fetch$FileName[to_fetch$kind == "PR"], "rds"),
      fetch(to_fetch$FileName[to_fetch$kind == "GE"], "zip")
    )

    fill <- is.na(sets$path)

    sets$path[fill] <- got[sets$file_key[fill]]

    # remember what the project may not download, so later runs skip it
    still_missing <- to_fetch$file_key[is.na(got[to_fetch$file_key])]

    readr::write_csv(
      data.frame(file_key = sort(unique(c(skip, still_missing)))),
      unavailable_file
    )
  } else {
    cli::cli_alert_success("Nothing to download; DHS login skipped")
  }

  countries <- rdhs::dhs_countries() |>
    as.data.frame() |>
    dplyr::select(dplyr::any_of(c("DHS_CountryCode", "ISO3_CountryCode")))

  file_for <- function(kind) {
    sets[sets$kind == kind & !is.na(sets$path), c("SurveyId", "path")] |>
      dplyr::distinct(SurveyId, .keep_all = TRUE)
  }

  surveys |>
    dplyr::select(SurveyId, DHS_CountryCode) |>
    dplyr::inner_join(
      dplyr::rename(file_for("PR"), pr_path = path),
      by = "SurveyId"
    ) |>
    dplyr::inner_join(
      dplyr::rename(file_for("GE"), ge_path = path),
      by = "SurveyId"
    ) |>
    dplyr::left_join(countries, by = "DHS_CountryCode") |>
    dplyr::transmute(
      survey_id = SurveyId,
      country_code = DHS_CountryCode,
      iso3 = if ("ISO3_CountryCode" %in% names(countries)) {
        ISO3_CountryCode
      } else {
        NA_character_
      },
      pr_path,
      ge_path
    )
}

## ---------------------------------------------------------------------------##
# Run --------------------------------------------------------------------------
## ---------------------------------------------------------------------------##

manifest_file <- file.path(paths$dhs_cache, "manifest.csv")

manifest <- if (test_mode) {
  readr::read_csv(manifest_file, col_types = "ccccc")
} else {
  dir.create(paths$dhs_cache, recursive = TRUE, showWarnings = FALSE)

  download_dhs()
}

if (!is.null(manifest)) {
  cli::cli_alert_info(
    "{nrow(manifest)} survey{?s} with both test results and GPS available"
  )

  clusters <- lapply(seq_len(nrow(manifest)), function(i) {
    m <- manifest[i, ]

    out <- tryCatch(
      process_survey(m$survey_id, m$country_code, m$iso3, m$pr_path, m$ge_path),
      error = function(e) {
        cli::cli_alert_warning("{m$survey_id}: {conditionMessage(e)}")

        NULL
      }
    )

    gc(verbose = FALSE)

    out
  }) |>
    dplyr::bind_rows()

  dir.create(
    dirname(paths$dhs_clusters),
    recursive = TRUE,
    showWarnings = FALSE
  )

  readr::write_csv(clusters, paths$dhs_clusters)

  cli::cli_alert_success(
    "Saved {nrow(clusters)} clusters to {.file {paths$dhs_clusters}}"
  )

  clusters |>
    dplyr::group_by(survey_id, country_id, method) |>
    dplyr::summarise(
      clusters = dplyr::n(),
      examined = sum(examined),
      prevalence = round(sum(positive) / sum(examined), 3),
      first_month = min(sprintf("%d-%02d", year_start, month_start)),
      last_month = max(sprintf("%d-%02d", year_start, month_start)),
      .groups = "drop"
    ) |>
    write_table("dhs_surveys.csv")
}

cli::cli_h1("03a complete")
