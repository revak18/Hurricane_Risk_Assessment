# Requires hg_core.R (%||%). hg_cohort_inputs also needs hg_vintage, which is not defined in any file I have seen.

hg_kt_to_ms <- 0.514444

# ==== HURDAT2 parsing: header counts audited; negative sentinels are missing values, reported zero radii stay zero ====
hg_hurdat2 <- function(file, header_pattern = "^[A-Z]{2}[0-9]{6},") {
  h <- readLines(file, warn = FALSE); idx <- grep(header_pattern, h)
  if (!length(idx) || idx[1] != 1L) stop("HURDAT2 file must begin with a storm header")
  g <- function(z, k) trimws(vapply(z, function(a) if (length(a) >= k) a[k] else NA_character_, ""))
  hdr <- strsplit(h[idx], ",", fixed = TRUE)
  audit <- data.frame(storm_id = g(hdr, 1), name = g(hdr, 2), declared = as.integer(g(hdr, 3)), actual = diff(c(idx, length(h) + 1L)) - 1L, stringsAsFactors = FALSE)
  audit$pass <- audit$declared == audit$actual
  if (!all(audit$pass) || anyDuplicated(audit$storm_id)) stop("HURDAT2 header counts or storm identifiers are inconsistent")
  z <- strsplit(h[-idx], ",", fixed = TRUE)
  coord <- function(x) suppressWarnings(as.numeric(sub("[NSEW]$", "", x))) * ifelse(grepl("[SW]$", x), -1, 1)
  num <- function(k) { v <- suppressWarnings(as.numeric(g(z, k))); v[!is.na(v) & v < 0] <- NA; v }
  tr <- data.frame(storm_id = rep(audit$storm_id, audit$actual), name = rep(audit$name, audit$actual), date = as.Date(g(z, 1), "%Y%m%d"), time = g(z, 2),
                   record_id = g(z, 3), status = g(z, 4), latitude = coord(g(z, 5)), longitude = coord(g(z, 6)), wind_kt = num(7), pressure_mb = num(8), stringsAsFactors = FALSE)
  radii <- paste0("r", rep(c(34, 50, 64), each = 4), "_", c("ne", "se", "sw", "nw"))
  for (k in seq_along(radii)) tr[[radii[k]]] <- num(8 + k)
  tr$rmw_nm <- num(21)
  tr$datetime_utc <- as.POSIXct(paste(tr$date, sprintf("%04d", as.integer(tr$time))), format = "%Y-%m-%d %H%M", tz = "UTC")
  tr$year <- as.integer(substr(tr$storm_id, 5, 8))
  bad <- is.na(tr$date) | is.na(tr$datetime_utc) | !is.finite(tr$latitude) | !is.finite(tr$longitude) | abs(tr$latitude) > 90 | abs(tr$longitude) > 180
  if (any(bad)) stop("HURDAT2 contains ", sum(bad), " fixes with invalid time or position")
  tr$radii_reported <- rowSums(!is.na(tr[radii])) > 0
  message("HURDAT2 parsed: ", nrow(audit), " storms, ", nrow(tr), " fixes")
  list(tracks = tr, audit = audit)
}

# One storm's track ordered in time, with its line geometry for corridor screening
hg_storm_track <- function(h, storm_id) {
  tr <- h$tracks[h$tracks$storm_id == storm_id, , drop = FALSE]
  if (!nrow(tr)) stop("Storm not found in HURDAT2: ", storm_id)
  tr <- tr[order(tr$datetime_utc), , drop = FALSE]; rownames(tr) <- NULL
  if (anyDuplicated(tr$datetime_utc)) stop("Duplicate fix times for ", storm_id)
  attr(tr, "line") <- sf::st_sf(storm_id = storm_id, name = tr$name[1], geometry = sf::st_sfc(sf::st_linestring(as.matrix(tr[c("longitude", "latitude")])), crs = 4326))
  tr
}

# Observed intensity classes from maximum sustained wind (knots)
hg_storm_category <- function(wind_kt, breaks = c(-Inf, 34, 64, 83, 96, 113, 137, Inf), labels = c("TD", "TS", "H1", "H2", "H3", "H4", "H5")) {
  as.character(cut(wind_kt, breaks = breaks, labels = labels, right = FALSE))
}

# Storm catalog: distance of each fix to the contiguous United States, landfalls and geographic screening thresholds
hg_storm_catalog <- function(h, states, years, regions = c(setdiff(datasets::state.abb, c("AK", "HI")), "DC"), thresholds_km = c(0, 100, 200, 300), study_km = 300) {
  if (!"STUSPS" %in% names(states)) stop("State boundaries need STUSPS")
  recent <- h$tracks[h$tracks$year >= years[1] & h$tracks$year <= years[2], , drop = FALSE]
  old <- sf::sf_use_s2(); on.exit(sf::sf_use_s2(old), add = TRUE); sf::sf_use_s2(TRUE)
  boundary <- sf::st_union(sf::st_transform(states[states$STUSPS %in% regions, ], 4326))
  recent$distance_km <- as.numeric(sf::st_distance(sf::st_as_sf(recent, coords = c("longitude", "latitude"), crs = 4326), boundary)) / 1000
  ext <- function(v, f) if (all(is.na(v))) NA_real_ else f(v, na.rm = TRUE)
  cat <- do.call(rbind, lapply(split(recent, recent$storm_id), function(g) data.frame(storm_id = g$storm_id[1], year = g$year[1], name = g$name[1],
    start_date = min(g$date), end_date = max(g$date), max_wind_kt = ext(g$wind_kt, max), min_pressure_mb = ext(g$pressure_mb, min),
    min_distance_km = min(g$distance_km), landfalls = sum(g$record_id == "L"), stringsAsFactors = FALSE)))
  rownames(cat) <- NULL
  cat$hurricane <- cat$max_wind_kt >= 64; cat$peak_category <- hg_storm_category(cat$max_wind_kt)
  thr <- do.call(rbind, lapply(thresholds_km, function(k) data.frame(km = k, storms = sum(cat$min_distance_km <= k), hurricanes = sum(cat$min_distance_km <= k & cat$hurricane, na.rm = TRUE))))
  land <- recent[recent$record_id == "L", , drop = FALSE]
  metrics <- c(all_storms = nrow(h$audit), all_tracks = nrow(h$tracks), recent_storms = nrow(cat), hurricanes = sum(cat$hurricane, na.rm = TRUE), landfall_observations = nrow(land),
               landfall_storms = length(unique(land$storm_id)), missing_wind = sum(is.na(recent$wind_kt)), missing_pressure = sum(is.na(recent$pressure_mb)), states = nrow(states))
  message("Storm catalog: ", nrow(cat), " storms ", years[1], "-", years[2], "; ", sum(cat$min_distance_km <= study_km), " within ", study_km, " km")
  list(catalog = cat, study = cat[cat$min_distance_km <= study_km, , drop = FALSE], recent = recent, landfalls = land, thresholds = thr, metrics = metrics)
}

# States passed within a distance of each storm fix (geographic exposure screening, not measured impact)
hg_state_exposure <- function(tracks, states, km = 200) {
  old <- sf::sf_use_s2(); on.exit(sf::sf_use_s2(old), add = TRUE); sf::sf_use_s2(TRUE)
  pts <- sf::st_as_sf(tracks, coords = c("longitude", "latitude"), crs = 4326)
  near <- sf::st_is_within_distance(pts, sf::st_transform(states, 4326), dist = units::set_units(km, "km"))
  x <- unique(data.frame(storm_id = rep(tracks$storm_id, lengths(near)), track_date = rep(as.Date(tracks$date), lengths(near)), LOCATION_STATE = states$STUSPS[unlist(near)], stringsAsFactors = FALSE))
  rownames(x) <- NULL
  x
}

# Configurable study cohort; every cohort records how it was chosen and whether outcome data influenced it
hg_storm_cohort <- function(catalog, rule, state_exposure = NULL) {
  keep <- rep(TRUE, nrow(catalog))
  if (!is.null(rule$storm_ids)) keep <- keep & catalog$storm_id %in% rule$storm_ids
  if (!is.null(rule$years)) keep <- keep & catalog$year >= rule$years[1] & catalog$year <= rule$years[2]
  if (!is.null(rule$max_distance_km)) keep <- keep & !is.na(catalog$min_distance_km) & catalog$min_distance_km <= rule$max_distance_km
  if (!is.null(rule$min_wind_kt)) keep <- keep & !is.na(catalog$max_wind_kt) & catalog$max_wind_kt >= rule$min_wind_kt
  if (!is.null(rule$states)) {
    if (is.null(state_exposure)) stop("State-based cohort rules need state exposure")
    keep <- keep & catalog$storm_id %in% state_exposure$storm_id[state_exposure$LOCATION_STATE %in% rule$states]
  }
  out <- catalog[keep, , drop = FALSE]
  if (!is.null(rule$storm_ids) && length(miss <- setdiff(rule$storm_ids, out$storm_id))) stop("Cohort storms absent from catalog or excluded by other rules: ", paste(miss, collapse = ", "))
  out$selection_basis <- rule$basis %||% "configured rule"; out$outcome_dependent_selection <- isTRUE(rule$outcome_dependent)
  message("Storm cohort: ", nrow(out), " storms (", out$selection_basis[1], if (isTRUE(rule$outcome_dependent)) "; outcome-dependent selection" else "", ")")
  out
}

# Temporal eligibility window for associating records with a storm
hg_storm_window <- function(catalog, lag_days) {
  catalog$window_start <- as.Date(catalog$start_date); catalog$window_end <- as.Date(catalog$end_date) + lag_days
  catalog
}

# ==== Surface station observations (IEM ASOS): request for the shared HTTP adapter and peak summaries in m/s ====
hg_asos_query <- function(stations, start, end, variables = c("sknt", "gust"), report_types = c(3, 4)) {
  s <- as.Date(start); e <- as.Date(end); rep_q <- function(k, v) stats::setNames(as.list(v), rep(k, length(v)))
  c(rep_q("station", stations), rep_q("data", variables),
    list(year1 = format(s, "%Y"), month1 = as.integer(format(s, "%m")), day1 = as.integer(format(s, "%d")), year2 = format(e, "%Y"), month2 = as.integer(format(e, "%m")),
         day2 = as.integer(format(e, "%d")), tz = "Etc/UTC", format = "onlycomma", latlon = "yes", missing = "M"), rep_q("report_type", report_types))
}

hg_wind_obs <- function(path, knots_to_ms = hg_kt_to_ms) {
  x <- as.data.frame(readr::read_csv(path, na = c("M", "", "NA"), col_types = readr::cols(station = "c", valid = "c", .default = "d"), progress = FALSE))
  if (!all(c("station", "valid", "lat", "lon", "sknt", "gust") %in% names(x))) stop("ASOS file lacks station, time, position or wind fields")
  peak <- function(v) if (all(is.na(v))) NA_real_ else max(v, na.rm = TRUE)
  out <- do.call(rbind, lapply(split(x, factor(x$station, levels = unique(x$station))), function(d) data.frame(station = d$station[1], glat = d$lat[1], glon = d$lon[1],
    observations = sum(!is.na(d$sknt)), obs_sust = peak(d$sknt) * knots_to_ms, obs_gust = peak(d$gust) * knots_to_ms, first_utc = min(d$valid), last_utc = max(d$valid), stringsAsFactors = FALSE)))
  rownames(out) <- NULL
  out$measurement <- "ASOS reported wind speed (sknt) and gust, peak over request window"; out$evidence_status <- "source_record"
  message("Station observations summarised: ", nrow(out), " stations")
  out
}

# Field-campaign peaks (StickNet): values carried with their source and evidence status; never treated as raw verified observations
hg_field_peaks <- function(path) {
  x <- utils::read.csv(path, colClasses = c(station = "character"), stringsAsFactors = FALSE)
  need <- c("station", "lat", "lon", "sustained", "gust", "unit", "sustained_averaging", "gust_averaging", "height_m", "source", "evidence_status")
  if (length(setdiff(need, names(x)))) stop("Field-peak table lacks: ", paste(setdiff(need, names(x)), collapse = ", "))
  conv <- unname(c(kt = hg_kt_to_ms, `m/s` = 1)[x$unit])
  if (anyNA(conv)) stop("Unsupported wind unit in field-peak table")
  if (any(x$evidence_status %in% "human_verified")) stop("Field peaks cannot be marked verified without the raw observation record")
  x$obs_sust <- x$sustained * conv; x$obs_gust <- x$gust * conv
  x
}

# ==== Outcome-independent cohort: every HURDAT2 system with a fix within the distance of the state, any status, inside the year range ====
hg_independent_cohort <- function(h, states, rule, borderline_km = 1) {
  if (isTRUE(rule$outcome_dependent)) stop("An independent cohort cannot use an outcome-dependent rule")
  cat <- hg_storm_catalog(h, states, rule$years, regions = rule$states, thresholds_km = rule$max_distance_km, study_km = rule$max_distance_km)$catalog
  out <- hg_storm_cohort(cat, rule[c("years", "max_distance_km", "basis")])
  out$fixes <- as.integer(table(h$tracks$storm_id)[out$storm_id])
  out$days <- as.integer(as.Date(out$end_date) - as.Date(out$start_date)) + 1L
  near <- cat[abs(cat$min_distance_km - rule$max_distance_km) <= borderline_km, c("storm_id", "min_distance_km")]
  out$borderline <- abs(out$min_distance_km - rule$max_distance_km) <= borderline_km; attr(out, "borderline") <- near
  message("Independent cohort: ", nrow(out), " storms, ", sum(out$days), " storm-days, ", nrow(near), " within ", borderline_km, " km of the cutoff")
  out[order(out$start_date), ]
}

# Inputs each storm may use under the historical cutoff: data vintages fixed before the storm start, rainfall dates inside the storm window
hg_cohort_inputs <- function(cohort, census_vintages = c(2000L, 2010L, 2020L), cutover = "07-01") {
  s <- as.Date(cohort$start_date); e <- as.Date(cohort$end_date); ys <- format(s, "%Y"); ye <- format(e, "%Y")
  data.frame(storm_id = cohort$storm_id, start_date = s, end_date = e, cutoff = s,
             tri_reporting_year = hg_vintage(s, rule = "report_year_lag", cutover = cutover), population_vintage = hg_vintage(s, census_vintages, "latest_before_year"),
             frs_rule = "registry CREATE_DATE <= storm start", nrc_workbooks = ifelse(ys == ye, ys, paste(ys, ye, sep = ";")), rainfall_dates = as.integer(e - s) + 1L, stringsAsFactors = FALSE)
}

# Rainfall dates the cohort needs, one per calendar day of any storm window
hg_cohort_dates <- function(cohort) {
  if (!nrow(cohort)) return(as.Date(character()))
  sort(unique(do.call(c, lapply(seq_len(nrow(cohort)), function(i) seq(as.Date(cohort$start_date[i]), as.Date(cohort$end_date[i]), by = "day")))))
}
