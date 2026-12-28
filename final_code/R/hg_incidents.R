# Requires hg_core.R, hg_hazard.R (hg_read), hg_acquire.R (hg_workbook) and hg_inventory.R (hg_qa_rows)

# ==== Evidence-status vocabulary shared by all incident and review records ====
hg_evidence_levels <- c("source_record", "programmatic_candidate", "provisional_llm_review", "pending_human_review", "human_verified")

hg_evidence <- function(x, status, basis) {
  if (!all(status %in% hg_evidence_levels)) stop("Unknown evidence status")
  x$evidence_status <- status; x$evidence_basis <- basis
  # No record here establishes whether a release occurred: NA means not independently confirmed, never confirmed absence
  x$confirmed_release <- NA; x$release_verification <- "not_independently_verified"
  x
}

# Confirmed releases only; unknown confirmation is not treated as presence or absence
hg_release_confirmed <- function(x) {
  if (!"release_verification" %in% names(x)) stop("Records lack release_verification; confirmation state unknown")
  x$confirmed_release %in% TRUE & x$release_verification %in% "independently_verified"
}

hg_count_table <- function(v) data.frame(metric = names(v), count = unname(v))

hg_rn_valid <- function(rn, rules) !is.na(rn) & grepl(rules$rn_pattern, rn) & !rn %in% rules$rn_invalid

# ==== NRC workbook loading with schema checks and quarantine of empty or malformed rows ====
hg_nrc_required <- list(
  INCIDENT_COMMONS = c("SEQNOS", "TYPE_OF_INCIDENT", "INCIDENT_CAUSE", "POTENTIAL_FLAG", "DESCRIPTION_OF_INCIDENT", "LOCATION_STATE", "INCIDENT_DATE_TIME",
                       "LAT_DEG", "LAT_MIN", "LAT_SEC", "LAT_QUAD", "LONG_DEG", "LONG_MIN", "LONG_SEC", "LONG_QUAD"),
  INCIDENT_DETAILS = "SEQNOS",
  MATERIAL_INVOLVED = c("SEQNOS", "NAME_OF_MATERIAL", "CAS_NUMBER", "AMOUNT_OF_MATERIAL", "UNIT_OF_MEASURE"),
  CALLS = c("SEQNOS", "RESPONSIBLE_COMPANY"))

hg_nrc_load <- function(workbook, rules) {
  hg_workbook(workbook, rules$sheets)
  x <- lapply(stats::setNames(rules$sheets, rules$sheets), function(s) as.data.frame(readxl::read_excel(workbook, sheet = s, col_types = "text")))
  audit <- quarantine <- list()
  for (s in names(x)) {
    d <- x[[s]]; names(d) <- hg_clean_names(names(d), "upper")
    miss <- setdiff(hg_nrc_required[[s]], names(d))
    if (length(miss)) stop(basename(workbook), " ", s, " missing fields: ", paste(miss, collapse = ", "))
    empty <- Reduce(`&`, lapply(d, function(v) is.na(v) | trimws(v) == ""))
    id <- trimws(d$SEQNOS); bad <- !empty & (is.na(id) | !grepl("^[0-9]+$", id)); drop <- empty | bad
    if (any(bad) && !s %in% rules$quarantine_malformed_ids) stop(basename(workbook), " ", s, ": ", sum(bad), " malformed report IDs require review")
    q <- d[drop, , drop = FALSE]
    if (nrow(q)) { q$source_excel_row <- which(drop) + 1L; q$quarantine_reason <- ifelse(empty[drop], "EMPTY_ROW", "MALFORMED_ID") }
    quarantine[[s]] <- q
    audit[[s]] <- data.frame(sheet = s, original_rows = nrow(d), empty_rows = sum(empty), malformed_ids = sum(bad), retained_rows = sum(!drop))
    d <- d[!drop, , drop = FALSE]; d$SEQNOS <- trimws(d$SEQNOS); x[[s]] <- d
  }
  attr(x, "audit") <- do.call(rbind, audit); attr(x, "quarantine") <- quarantine
  x
}

# Referential integrity between reports, details, materials and calls
hg_nrc_integrity <- function(x) {
  a <- x$INCIDENT_COMMONS$SEQNOS; b <- x$INCIDENT_DETAILS$SEQNOS; m <- x$MATERIAL_INVOLVED$SEQNOS; cl <- x$CALLS$SEQNOS
  qa <- c(reports = length(a), detail_rows = length(b), material_rows = length(m), duplicate_reports = sum(duplicated(a)), duplicate_details = sum(duplicated(b)),
          missing_details = length(setdiff(a, b)), orphan_details = length(setdiff(b, a)), missing_materials = length(setdiff(a, m)), orphan_materials = length(setdiff(m, a)),
          multiple_material_rows = sum(table(m) > 1), call_rows = length(cl), duplicate_calls = sum(duplicated(cl)), reports_without_call = length(setdiff(a, cl)))
  crit <- c("duplicate_reports", "duplicate_details", "orphan_details", "orphan_materials")
  if (any(qa[crit] != 0)) stop("NRC referential integrity failure: ", paste(crit[qa[crit] != 0], collapse = ", "))
  qa
}

# Report-level fields: dates, coordinates and identifiers
hg_nrc_reports <- function(d, rules, workbook_year) {
  d$report_id <- d$SEQNOS
  dt <- hg_parse_date(d$INCIDENT_DATE_TIME, rules$date_formats, rules$excel_origin)
  d$incident_date <- dt; d$date_parse_method <- attr(dt, "method")
  d$incident_year <- as.integer(format(dt, "%Y")); d$workbook_year <- as.integer(workbook_year)
  d$cross_year <- !is.na(d$incident_year) & d$incident_year != d$workbook_year
  d$latitude <- hg_dms(d$LAT_DEG, d$LAT_MIN, d$LAT_SEC, d$LAT_QUAD, "lat")
  d$longitude <- hg_dms(d$LONG_DEG, d$LONG_MIN, d$LONG_SEC, d$LONG_QUAD, "lon")
  d
}

# Update links: parent extraction, self-reference audit and cycle detection
hg_nrc_links <- function(reports, pattern, on_cycle = c("stop", "quarantine")) {
  on_cycle <- match.arg(on_cycle)
  desc <- ifelse(is.na(reports$DESCRIPTION_OF_INCIDENT), "", reports$DESCRIPTION_OF_INCIDENT)
  hit <- regmatches(desc, regexec(pattern, desc, perl = TRUE))
  parent <- stats::setNames(vapply(hit, function(z) if (length(z) > 1L) z[2] else NA_character_, ""), reports$report_id)
  self <- !is.na(parent) & parent == reports$report_id; parent[self] <- NA_character_
  root <- character(length(parent)); cyc <- character()
  for (i in seq_along(parent)) {
    id <- names(parent)[i]; seen <- character()
    repeat {
      if (id %in% seen) { cyc <- c(cyc, names(parent)[i]); id <- NA_character_; break }
      seen <- c(seen, id); nx <- unname(parent[id])
      if (is.na(nx)) break
      id <- nx
    }
    root[i] <- id
  }
  if (length(cyc) && on_cycle == "stop") stop("Cyclic update links for reports: ", paste(utils::head(cyc, 10), collapse = ", "))
  data.frame(report_id = names(parent), parent_report_id = unname(parent), incident_id = ifelse(is.na(root), paste0("CYCLE_", names(parent)), root),
             self_reference = self, in_cycle = names(parent) %in% cyc, root_in_workbook = root %in% reports$report_id, stringsAsFactors = FALSE)
}

# Hurricane-related screening; the official cause and the narrative mention are kept as separate flags
hg_nrc_screen <- function(d, rules) {
  d$storm_mention <- grepl(rules$storm_pattern, d$DESCRIPTION_OF_INCIDENT, ignore.case = TRUE)
  d$official_hurricane <- !is.na(d$INCIDENT_CAUSE) & d$INCIDENT_CAUSE == rules$screen_cause
  d$screened <- d$TYPE_OF_INCIDENT %in% rules$screen_types & (d$official_hurricane | d$storm_mention)
  d
}

# Material records: quantities, units and CAS checksum validity without imputation
hg_cas_valid <- function(z) vapply(trimws(z), function(v) {
  if (is.na(v) || !grepl("^[0-9]{2,7}-[0-9]{2}-[0-9]$", v)) return(FALSE)
  d <- as.integer(strsplit(gsub("-", "", v), "")[[1]])
  sum(rev(utils::head(d, -1)) * seq_len(length(d) - 1)) %% 10 == utils::tail(d, 1)
}, logical(1), USE.NAMES = FALSE)

hg_nrc_materials <- function(m) {
  q <- suppressWarnings(as.numeric(trimws(m$AMOUNT_OF_MATERIAL))); unit <- toupper(trimws(m$UNIT_OF_MEASURE))
  m$material_seq <- stats::ave(seq_len(nrow(m)), m$SEQNOS, FUN = seq_along)
  m$quantity_numeric <- q; m$quantity_positive <- is.finite(q) & q > 0; m$unit_normalized <- unit
  m$unit_nonplaceholder <- !is.na(unit) & nzchar(unit) & !unit %in% c("UNKNOWN", "UNK", "N/A", "NA", "NONE", "NOT REPORTED")
  m$material_nonplaceholder <- !is.na(m$NAME_OF_MATERIAL) & !toupper(trimws(m$NAME_OF_MATERIAL)) %in% c("", "UNKNOWN", "UNK", "N/A", "NONE")
  m$cas_format_checksum_valid <- hg_cas_valid(m$CAS_NUMBER)
  m$quantity_review_candidate <- m$quantity_positive & m$unit_nonplaceholder
  m
}

# One NRC workbook: reports, distinct incidents, linked reports, materials, review table and QA
hg_nrc_year <- function(workbook, year, rules, regression = NULL) {
  x <- hg_nrc_load(workbook, rules); qa <- hg_nrc_integrity(x)
  d <- hg_nrc_screen(hg_nrc_reports(x$INCIDENT_COMMONS, rules, year), rules)
  links <- hg_nrc_links(d, rules$update_pattern, rules$on_cycle)
  d <- cbind(d, links[match(d$report_id, links$report_id), c("parent_report_id", "incident_id", "self_reference", "in_cycle", "root_in_workbook")])
  d$update_flag <- !is.na(d$parent_report_id)
  h <- d[d$screened, , drop = FALSE]; linked <- d[d$incident_id %in% h$incident_id, , drop = FALSE]
  latest <- function(z) { z <- z[order(as.numeric(z$report_id), decreasing = TRUE), , drop = FALSE]; z[!duplicated(z$incident_id), , drop = FALSE] }
  inc <- latest(linked); scr <- latest(h)
  mat <- hg_nrc_materials(x$MATERIAL_INVOLVED[x$MATERIAL_INVOLVED$SEQNOS %in% linked$report_id, , drop = FALSE])
  ms <- mat[mat$SEQNOS %in% h$report_id, , drop = FALSE]
  calls <- x$CALLS[x$CALLS$SEQNOS %in% linked$report_id, intersect(c("SEQNOS", "RESPONSIBLE_COMPANY", "RESPONSIBLE_ORG_TYPE", "RESPONSIBLE_STATE"), names(x$CALLS)), drop = FALSE]
  if (anyDuplicated(calls$SEQNOS)) stop("Multiple CALLS records require review: ", year)
  inc$responsible_company <- calls$RESPONSIBLE_COMPANY[match(inc$report_id, calls$SEQNOS)]
  inc$release_status <- ifelse(inc$POTENTIAL_FLAG %in% "N", "NON_POTENTIAL_REPORTED", ifelse(inc$POTENTIAL_FLAG %in% "Y", "POTENTIAL_REPORTED", "UNKNOWN"))
  inc$detail_available <- inc$report_id %in% x$INCIDENT_DETAILS$SEQNOS
  inc <- hg_evidence(inc, "source_record", "NRC initial notification; not an independently confirmed release")
  qa <- c(qa, official_stationary = sum(h$official_hurricane), extra_text_candidates = sum(!h$official_hurricane), screened_reports = nrow(h),
          explicit_updates = sum(h$update_flag), screened_incidents = nrow(scr), flag_N = sum(scr$POTENTIAL_FLAG == "N", na.rm = TRUE), flag_Y = sum(scr$POTENTIAL_FLAG == "Y", na.rm = TRUE),
          flag_unknown = sum(!scr$POTENTIAL_FLAG %in% c("N", "Y")), screened_material_rows = nrow(ms), screened_reports_with_material = length(unique(ms$SEQNOS)),
          linked_reports = nrow(linked), linked_incidents = nrow(inc), missing_root_reports = sum(!inc$root_in_workbook), self_referencing_updates = sum(links$self_reference),
          cyclic_reports = sum(links$in_cycle), unparsed_dates = sum(d$date_parse_method == "unparsed", na.rm = TRUE), excel_serial_dates = sum(d$date_parse_method == "excel_serial", na.rm = TRUE),
          cross_year_reports = sum(d$cross_year), positive_numeric_quantity_rows = sum(mat$quantity_positive), quantity_review_candidates = sum(mat$quantity_review_candidate),
          valid_cas_checksum_rows = sum(mat$cas_format_checksum_valid), screened_missing_details = sum(!h$report_id %in% x$INCIDENT_DETAILS$SEQNOS),
          linked_missing_details = sum(!linked$report_id %in% x$INCIDENT_DETAILS$SEQNOS))
  reg <- if (!is.null(regression)) hg_regression(qa, regression)
  if (!is.null(reg) && !all(reg$pass)) stop("NRC ", year, " regression mismatch: ", paste(reg$metric[!reg$pass], collapse = ", "))
  message("NRC ", year, ": ", nrow(d), " reports, ", nrow(inc), " screened incidents")
  list(reports = d, screened_reports = h, linked_reports = linked, incidents = inc, materials = mat, details = x$INCIDENT_DETAILS[x$INCIDENT_DETAILS$SEQNOS %in% linked$report_id, , drop = FALSE],
       calls = calls, links = links, qa = hg_count_table(qa), regression = reg, load_audit = attr(x, "audit"), quarantine = attr(x, "quarantine"),
       provenance = data.frame(year = year, workbook = basename(workbook), md5 = hg_md5(workbook), sha256 = hg_sha256(workbook)))
}

# National consolidation: cross-year duplicates and update chains resolved only where report links exist
hg_nrc_national <- function(years) {
  cols <- c("incident_id", "report_id", "workbook_year", "INCIDENT_DATE_TIME", "incident_date", "date_parse_method", "incident_year", "cross_year", "LOCATION_STATE", "LOCATION_NEAREST_CITY",
            "LOCATION_ADDRESS", "LOCATION_ZIP", "LAT_DEG", "LONG_DEG", "DESCRIPTION_OF_INCIDENT", "POTENTIAL_FLAG", "release_status", "responsible_company", "evidence_status",
            "confirmed_release", "release_verification")
  inc <- do.call(rbind, lapply(years, function(y) y$incidents[, cols]))
  all <- do.call(rbind, lapply(years, function(y) y$links[, c("report_id", "parent_report_id")]))
  dup_reports <- unique(all$report_id[duplicated(all$report_id)])
  parent <- stats::setNames(all$parent_report_id, all$report_id)[!duplicated(all$report_id)]
  inc$national_incident_id <- vapply(inc$incident_id, function(id) { seen <- character(); while (!is.na(id) && !id %in% seen && !is.na(parent[id])) { seen <- c(seen, id); id <- unname(parent[id]) }; id }, "")
  inc$cross_workbook_link <- inc$national_incident_id != inc$incident_id
  inc$duplicate_report_across_workbooks <- inc$report_id %in% dup_reports
  inc <- inc[order(inc$national_incident_id, -as.numeric(inc$report_id)), ]
  inc$national_duplicate <- duplicated(inc$national_incident_id)
  qa <- c(incidents = nrow(inc), excel_serial_dates = sum(inc$date_parse_method == "excel_serial", na.rm = TRUE), unparsed_dates = sum(inc$date_parse_method == "unparsed", na.rm = TRUE),
          cross_year = sum(inc$cross_year), cross_workbook_links = sum(inc$cross_workbook_link), duplicate_reports_across_workbooks = length(dup_reports), national_duplicates = sum(inc$national_duplicate))
  message("National NRC table: ", nrow(inc), " incident rows, ", sum(!inc$national_duplicate), " distinct after cross-workbook links")
  list(incidents = inc, qa = hg_count_table(qa))
}

# ==== TCEQ emergency response spills: one row per incident-material record ====
hg_tceq_spills <- function(path, rules) {
  x <- hg_read(path)
  need <- c("incid_track_num", "rn", "start_dt", "rcvd_dt", "material_name", "amt_num", "uom_cd", "media_name")
  if (length(setdiff(need, names(x)))) stop("TCEQ spill fields missing: ", paste(setdiff(need, names(x)), collapse = ", "))
  x$incident_id <- hg_id(x$incid_track_num, upper = FALSE); x <- x[!is.na(x$incident_id), , drop = FALSE]
  x$incident_date <- as.Date(substr(x$start_dt, 1, 10)); x$received_date <- as.Date(substr(x$rcvd_dt, 1, 10))
  x$rn <- hg_id(x$rn); x$rn_valid <- hg_rn_valid(x$rn, rules)
  x$quantity <- hg_num(x$amt_num); x$unit <- toupper(hg_chr(x$uom_cd)); x$material_recorded <- !is.na(hg_chr(x$material_name))
  x <- hg_evidence(x, "source_record", "TCEQ emergency response spill report")
  inc <- x[!duplicated(x$incident_id), c("incident_id", "rn", "rn_valid", "incident_date", "received_date", "evidence_status", "confirmed_release", "release_verification"), drop = FALSE]
  qa <- hg_qa_rows("tceq_spills", c(rows = nrow(x), incidents = nrow(inc), invalid_rn = sum(!inc$rn_valid), missing_start_date = sum(is.na(inc$incident_date)), material_rows = sum(x$material_recorded)))
  message("TCEQ spills: ", nrow(inc), " incidents, ", nrow(x), " records")
  list(records = x, incidents = inc, qa = qa)
}

# ==== TCEQ air emission events from the pinned scrape: incidents and contaminant records ====
hg_tceq_air <- function(incidents_zip, contaminants_zip = NULL, rules) {
  old <- Sys.getlocale("LC_TIME"); on.exit(Sys.setlocale("LC_TIME", old)); Sys.setlocale("LC_TIME", "C")
  dt <- function(v) as.POSIXct(strptime(v, "%m/%d/%Y %I:%M %p", tz = "UTC"))
  rd <- function(f) as.data.frame(readr::read_csv(f, col_types = readr::cols(.default = "c"), na = "", progress = FALSE))
  # Source rows are reports keyed by incident and report type (INITIAL, FINAL and others)
  x <- rd(incidents_zip); x$report_key <- paste(x$incident_id, toupper(x$report_type))
  if (anyDuplicated(x$report_key)) stop("Duplicate TCEQ air reports for one incident and report type")
  x$rn <- hg_id(x$rn); x$rn_valid <- hg_rn_valid(x$rn, rules)
  x$event_start_local <- dt(x$event_start); x$event_end_local <- dt(x$event_end); x$event_time_zone <- "not recorded in source"
  x$incident_date <- as.Date(x$event_start_local); x$report_date <- as.Date(strptime(x$report_date, "%m/%d/%Y", tz = "UTC"))
  x$latitude <- hg_num(x$latitude); x$longitude <- hg_num(x$longitude)
  x$coordinate_basis <- paste0("scrape_geocode:", ifelse(is.na(x$geocode_source), "unknown", x$geocode_source))
  x <- x[order(x$incident_id, toupper(x$report_type) != "FINAL", -as.numeric(x$report_date)), , drop = FALSE]
  x$report_count <- as.integer(stats::ave(seq_len(nrow(x)), x$incident_id, FUN = length)); x$current_report <- !duplicated(x$incident_id)
  x <- hg_evidence(x, "source_record", "TCEQ air emission event report as captured by the pinned third-party scrape")
  inc <- x[x$current_report, , drop = FALSE]
  qa <- hg_qa_rows("tceq_air", c(reports = nrow(x), incidents = nrow(inc), multi_report_incidents = sum(inc$report_count > 1), final_reports = sum(toupper(x$report_type) == "FINAL"),
                                 invalid_rn = sum(!inc$rn_valid), unparsed_event_start = sum(is.na(inc$event_start_local)), end_before_start = sum(inc$event_end_local < inc$event_start_local, na.rm = TRUE)))
  out <- list(reports = x, incidents = inc, qa = qa)
  if (!is.null(contaminants_zip)) {
    m <- rd(contaminants_zip); m$report_key <- paste(m$incident_id, toupper(m$report_type))
    m$quantity <- hg_num(m$est_quantity); m$unit <- toupper(hg_chr(m$units)); m$limit <- hg_num(m$emission_limit)
    m$material_seq <- as.integer(stats::ave(seq_len(nrow(m)), m$report_key, FUN = seq_along))
    out$contaminants <- m
    out$qa <- rbind(qa, hg_qa_rows("tceq_air", c(contaminant_rows = nrow(m), orphan_contaminant_rows = sum(!m$report_key %in% x$report_key), unparsed_quantities = hg_unparsed(m$est_quantity))))
  }
  message("TCEQ air events: ", nrow(inc), " incidents from ", nrow(x), " reports")
  out
}

# ==== Provisional review records keep their original labels and gain explicit evidence status ====
hg_review_records <- function(path, kind = c("benchmark", "tceq_queue", "tceq_positive")) {
  kind <- match.arg(kind); x <- hg_read(path)
  if (kind == "benchmark") {
    if (!all(c("review_id", "review_status", "review_stage", "human_review") %in% names(x))) stop("Benchmark review fields missing")
    x$original_review_status <- x$review_status
    pending <- is.na(x$human_review) | tolower(trimws(x$human_review)) == "pending"
    x <- hg_evidence(x, ifelse(pending, "provisional_llm_review", "pending_human_review"), paste("review_stage:", x$review_stage, "| human_review:", x$human_review))
  } else {
    if (!all(c("REGISTRY_ID", "storm_id") %in% names(x))) stop("TCEQ review fields missing")
    x$original_verification <- x$verification %||% rep(NA_character_, nrow(x))
    x <- hg_evidence(x, "programmatic_candidate", if (kind == "tceq_queue") paste("verification:", x$verification) else "programmatic FINAL-report positive-mass facility-storm pair")
  }
  x$independently_verified <- FALSE
  x
}
