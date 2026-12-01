#####  08a · Fetch the lead-1 rainfall forecast the main run skipped  #####

cli::cli_h1("08a C3S lead 1")

source(here::here("R", "00_setup.R"))

# inputs : the lead 2-6 files already in outputs/enso_pfpr/c3s, which name
#          each centre and the system it was run with
# outputs: prate_anom_<centre>_s<system>_<yyyymm>_l1.nc, one per centre, and
#          pending_jobs_l1_<yyyymm>.csv while they sit in the queue
#
# africa_enso_vs_pfpr_adm2.R requests lead_months 2:6, so the initialisation
# month itself is missing. that matters twice over: October is the peak of
# the East African short rains, and 04 gives the November outcome a zero
# shock at every lag because nothing earlier than November exists. this
# script asks the CDS for lead 1 only, in files of their own, so nothing
# already downloaded is touched. re-run it to collect jobs still queued

# how long one run waits on the CDS queue, as in
# africa_enso_vs_pfpr_adm2.R; jobs still queued are left for the next run
c3s_timeout_hours <- 3

lead1_file <- function(centre, system) {
  file.path(
    paths$c3s,
    sprintf("prate_anom_%s_s%s_%d%02d_l1.nc", centre, system, init_year,
      init_month)
  )
}

pending_file <- file.path(
  paths$c3s, sprintf("pending_jobs_l1_%d%02d.csv", init_year, init_month)
)

# centre and system are read off the files the main run downloaded, so this
# asks for the same system versions and never guesses one
existing <- list.files(
  paths$c3s,
  sprintf("^prate_anom_(.+)_s([0-9]+)_%d%02d\\.nc$", init_year, init_month)
)

if (length(existing) == 0) cli::cli_abort("No lead 2-6 files to read systems from")

centres <- data.frame(
  centre = sub("^prate_anom_(.+)_s[0-9]+_[0-9]{6}\\.nc$", "\\1", existing),
  system = sub("^prate_anom_.+_s([0-9]+)_[0-9]{6}\\.nc$", "\\1", existing)
)

centres$file <- lead1_file(centres$centre, centres$system)

cli::cli_alert_info("{nrow(centres)} centre{?s} on disk: {paste(centres$centre, collapse = ', ')}")

## ---------------------------------------------------------------------------##
# CDS helpers ------------------------------------------------------------------
## ---------------------------------------------------------------------------##

cds_key <- ecmwfr::wf_get_key(user = "ecmwfr")

# as in africa_enso_vs_pfpr_adm2.R: the job address is polled directly, so a
# run that times out leaves the job queued rather than resubmitting it
cds_status <- function(job_url) {
  res <- tryCatch(
    httr::GET(
      job_url,
      httr::add_headers(`PRIVATE-TOKEN` = cds_key),
      httr::timeout(120)
    ),
    error = function(e) NULL
  )

  if (is.null(res)) return(NA_character_)

  if (httr::status_code(res) == 404) return("gone")

  if (httr::http_error(res)) return(NA_character_)

  status <- httr::content(res, as = "parsed")$status

  if (is.null(status)) NA_character_ else status
}

cds_fetch <- function(job_url, dest) {
  res <- tryCatch(
    httr::GET(
      paste0(job_url, "/results"),
      httr::add_headers(`PRIVATE-TOKEN` = cds_key),
      httr::timeout(120)
    ),
    error = function(e) NULL
  )

  if (is.null(res) || httr::http_error(res)) return(FALSE)

  href <- httr::content(res, as = "parsed")$asset$value$href

  part <- paste0(dest, ".part")

  ok <- tryCatch(
    {
      utils::download.file(href, part, mode = "wb", quiet = TRUE)
      TRUE
    },
    error = function(e) FALSE,
    warning = function(w) FALSE
  )

  if (!ok) {
    unlink(part)
    return(FALSE)
  }

  if (grepl("\\.zip$", href)) {
    nc <- utils::unzip(part, exdir = tempfile())

    nc <- nc[grepl("\\.nc$", nc)]

    unlink(part)

    if (length(nc) != 1) return(FALSE)

    return(file.copy(nc, dest, overwrite = TRUE))
  }

  file.rename(part, dest)
}

## ---------------------------------------------------------------------------##
# Submit -----------------------------------------------------------------------
## ---------------------------------------------------------------------------##

pending <- if (file.exists(pending_file)) {
  readr::read_csv(pending_file, col_types = readr::cols(.default = "c"))
} else {
  data.frame(centre = character(), system = character(), job_url = character())
}

todo <- centres[!file.exists(centres$file), ]

todo <- todo[!todo$centre %in% pending$centre, ]

if (nrow(todo) == 0 && nrow(pending) == 0) {
  cli::cli_alert_success("All lead-1 files already downloaded")
} else {
  cli::cli_alert_info("Submitting {nrow(todo)} lead-1 request{?s}")
}

for (i in seq_len(nrow(todo))) {
  req <- list(
    dataset_short_name = "seasonal-postprocessed-single-levels",
    originating_centre = todo$centre[i],
    system = todo$system[i],
    variable = "total_precipitation_anomalous_rate_of_accumulation",
    product_type = "ensemble_mean",
    year = init_year,
    month = init_month,
    leadtime_month = "1",
    area = c(38, -26, -36, 60),
    data_format = "netcdf",
    target = basename(todo$file[i])
  )

  job <- tryCatch(
    suppressWarnings(
      ecmwfr::wf_request(req, path = paths$c3s, transfer = FALSE,
        verbose = FALSE)
    ),
    error = function(e) {
      cli::cli_alert_warning(
        "{todo$centre[i]}: request rejected ({conditionMessage(e)})"
      )

      NULL
    }
  )

  if (is.null(job)) next

  pending <- dplyr::bind_rows(
    pending,
    data.frame(
      centre = todo$centre[i],
      system = todo$system[i],
      job_url = job$get_url()
    )
  )

  readr::write_csv(pending, pending_file)
}

## ---------------------------------------------------------------------------##
# Collect ----------------------------------------------------------------------
## ---------------------------------------------------------------------------##

deadline <- Sys.time() + c3s_timeout_hours * 3600

n_polls <- 0

while (nrow(pending) > 0) {
  if (n_polls %% 15 == 0) {
    cli::cli_alert_info(
      "{format(Sys.time(), '%H:%M')} waiting on {nrow(pending)} lead-1
      job{?s}: {paste(pending$centre, collapse = ', ')}"
    )
  }

  for (i in rev(seq_len(nrow(pending)))) {
    status <- cds_status(pending$job_url[i])

    if (identical(status, "successful")) {
      dest <- lead1_file(pending$centre[i], pending$system[i])

      if (cds_fetch(pending$job_url[i], dest)) {
        cli::cli_alert_success("{pending$centre[i]}: lead 1 downloaded")

        pending <- pending[-i, ]
      }
    } else if (!is.na(status) && status %in% c("failed", "dismissed", "gone")) {
      cli::cli_alert_warning("{pending$centre[i]}: job {status}")

      pending <- pending[-i, ]
    }
  }

  readr::write_csv(pending, pending_file)

  if (nrow(pending) == 0) break

  if (Sys.time() > deadline) {
    cli::cli_alert_warning(
      "Timed out with {nrow(pending)} job{?s} still queued; re-run 08a later
      to collect them"
    )

    break
  }

  n_polls <- n_polls + 1

  Sys.sleep(60)
}

got <- sum(file.exists(centres$file))

cli::cli_alert_info("{got} of {nrow(centres)} centres have lead 1")

cli::cli_h1("08a complete")
