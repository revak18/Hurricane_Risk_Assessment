# ==== Shared constants and helpers ====
hg_frs_id_pattern <- "^[0-9]{12}$"
hg_frs_pivot <- 26L

hg_qa_rows <- function(stage, v) hg_qa(stage, names(v), unname(v))

# ==== TRI basic data: numbered EPA fields mapped to facility and chemical tables ====
hg_tri_tables <- function(raw_file, year, state, bounds = list(lat = c(24, 50), lon = c(-125, -66)), positive_longitude = "negate_and_flag") {
  tri <- as.data.frame(readr::read_csv(raw_file, col_types = readr::cols(.default = "c"), name_repair = "minimal", progress = FALSE))
  names(tri) <- sub("^\ufeff", "", names(tri))
  num <- suppressWarnings(as.integer(sub("^\\s*([0-9]+)\\..*$", "\\1", names(tri))))
  f <- function(n, required = TRUE) {
    i <- which(num == n)
    if (length(i) != 1) { if (required) stop("TRI field ", n, " not found"); return(rep(NA_character_, nrow(tri))) }
    v <- tri[[i]]; v[!nzchar(trimws(v))] <- NA; v
  }
  o <- function(n) f(n, FALSE)
  q <- function(n) suppressWarnings(as.numeric(gsub("[^0-9eE+.-]", "", gsub(",", "", o(n)))))
  any_sum <- function(...) { v <- cbind(...); out <- rowSums(v, na.rm = TRUE); out[rowSums(!is.na(v)) == 0] <- NA; out }
  if (any(!is.na(f(1)) & as.integer(f(1)) != year)) stop("TRI source contains other reporting years")
  st <- unique(toupper(trimws(stats::na.omit(f(8)))))
  if (length(st) && any(st != toupper(state))) stop("TRI source contains other states")
  co <- hg_coords(f(12), f(13), bounds, positive_longitude); id <- trimws(f(2))
  if (all(is.na(id))) stop("TRI facility IDs are missing")
  base <- data.frame(tri_facility_id = id, frs_registry_id = hg_id(o(3)), facility_name = f(4), street_address = f(5), city = f(6), county = f(7),
                     state = f(8), zip = f(9), latitude = co$latitude, longitude = co$longitude, parent_company = o(15),
                     source_file = basename(raw_file), valid_coordinates = co$valid_coordinates, longitude_sign_corrected = co$longitude_sign_corrected, stringsAsFactors = FALSE)
  facilities <- base[!duplicated(base$tri_facility_id), ]
  air <- any_sum(q(51), q(52)); water <- q(53); underground <- any_sum(q(55), q(56)); land <- any_sum(q(58), q(59), q(60), q(62), q(63), q(64))
  onsite <- q(65); calc <- any_sum(air, water, underground, land); onsite[is.na(onsite)] <- calc[is.na(onsite)]
  offsite <- q(88); path <- cbind(air = air, water = water, land = land, offsite = offsite)
  dominant <- apply(path, 1, function(x) if (all(is.na(x))) NA_character_ else names(x)[which.max(replace(x, is.na(x), -Inf))])
  chemicals <- data.frame(reporting_year = year, doc_ctrl_num = o(36), tri_facility_id = id, chemical_name = o(37), tri_chem_id = o(39), cas_number = o(40),
    classification = o(43), carcinogen = o(46), pbt = o(47), pfas = o(48), form_type = o(49), unit_of_measure = o(50), industry_sector = o(23), sic_code = o(24),
    naics_code = o(30), fugitive_air = q(51), stack_air = q(52), total_air = air, water = water, underground = underground, land = land, onsite_release = onsite,
    offsite_release = offsite, transfer_total = q(106), recycling_transfer = q(94), treatment_transfer = q(104), recovery_transfer = q(97),
    production_waste = q(119), dominant_pathway = dominant, stringsAsFactors = FALSE)
  if (all(is.na(chemicals$tri_chem_id))) stop("TRI chemical IDs are empty")
  qa <- hg_qa_rows("tri", c(raw_rows = nrow(tri), facilities = nrow(facilities), chemical_records = nrow(chemicals), invalid_coordinates = sum(!facilities$valid_coordinates),
                            longitude_sign_corrected = sum(facilities$longitude_sign_corrected), missing_frs_id = sum(is.na(facilities$frs_registry_id))))
  message("TRI tables built: ", nrow(facilities), " facilities, ", nrow(chemicals), " chemical records")
  list(facilities = facilities, chemicals = chemicals, qa = qa)
}

# County assignment for point facilities; mode and boundary recovery reproduce the original variants
hg_facility_counties <- function(fac, counties, crs, target = NULL, boundary_recovery = FALSE, valid = "valid_coordinates") {
  ok <- fac[[valid]] %in% TRUE
  pts <- sf::st_drop_geometry(hg_county_join(hg_points(fac[ok, , drop = FALSE]), counties, crs, target, boundary_recovery))
  for (k in c("county_geoid", "census_county", "state_fips", "county_geoids", "county_count", if (!is.null(target)) "intersects_target")) { fac[[k]] <- NA; fac[[k]][ok] <- pts[[k]] }
  fac$county_fips <- substr(fac$county_geoid, 3, 5)
  fac
}

# ==== Inventory layer specifications: declarative rules live in config/layers.yml; derive functions stay in R ====
hg_layer_specs <- function(root = hg_root()) {
  s <- yaml::read_yaml(file.path(root, "config", "layers.yml"))$layers
  s$SRC08$derive <- hg_afo_classify
  s$SRC11$derive <- function(x) { x$asbuilt_flow_mgd <- x$asbuilt_flow_gpd / 1e6; x }
  s$SRC14$derive <- function(x) { x$trauma_designated <- !is.na(x$trauma); x }
  s
}

# Animal-group and permit-program classification of AFO permits (script 20 rules)
hg_afo_classify <- function(x) {
  pats <- c(swine = "SWINE|HOG|PIG", cattle = "CATTLE|DAIRY|BOVINE|COW", poultry = "POULTRY|CHICKEN|TURKEY", horse = "HORSE|EQUINE", sheep_goat = "SHEEP|OVINE|GOAT|CAPRINE")
  txt <- toupper(paste(x$animal_type_raw, x$permit_type_raw, x$facility_name))
  m <- matrix(vapply(pats, grepl, logical(nrow(x)), x = txt), nrow = nrow(x), dimnames = list(NULL, names(pats))); hits <- rowSums(m)
  x$animal_group <- ifelse(hits > 1, "mixed_animals", ifelse(hits == 1, colnames(m)[max.col(m, ties.method = "first")], "other_or_unknown"))
  ps <- toupper(paste(x$permit_type_raw, x$permit_status_raw))
  flags <- c(npdes = "NPDES", state_permit = "STATE", digester = "DIGESTER|BIOGAS", individual_permit = "INDIVIDUAL")
  for (k in names(flags)) x[[paste0(k, "_flag")]] <- grepl(flags[[k]], ps)
  x$permit_program <- ifelse(x$npdes_flag, "npdes", ifelse(x$state_permit_flag, "state", "other_or_unknown"))
  x
}

# Generic inventory standardisation: identifiers, fields, statuses, flags, geometry checks and county assignment
hg_hazard_layer <- function(file, source_id, counties, crs, target = NULL, snapshot = sub(".*_([0-9]{8})\\..*$", "\\1", basename(file)),
                            variant = c("original", "corrected"), bounds = NULL, spec = hg_layer_specs()[[source_id]]) {
  if (is.null(spec)) stop("No inventory specification for ", source_id)
  variant <- match.arg(variant); stem <- spec$stem; csv <- spec$geometry == "csv_point"
  if (variant == "corrected") spec$fields[names(spec$corrected_fields)] <- spec$corrected_fields
  if (!grepl("^[0-9]{8}$", snapshot)) stop("Snapshot date not resolvable from ", basename(file))
  raw <- if (csv) hg_read(file) else sf::st_read(file, quiet = TRUE, stringsAsFactors = FALSE)
  qa <- hg_qa(stem, "raw_records", nrow(raw))
  if (csv) {
    if (is.null(bounds)) stop(stem, ": coordinate bounds must be supplied from the study profile")
    co <- hg_coords(raw$latitude, raw$longitude, bounds)
    qa <- rbind(qa, hg_qa(stem, "invalid_coordinates_removed", sum(!co$valid_coordinates)))
    raw <- hg_points(cbind(raw[setdiff(names(raw), c("latitude", "longitude"))], co[c("latitude", "longitude")])[co$valid_coordinates, , drop = FALSE])
  } else {
    g <- hg_geom_validate(raw, if (spec$geometry == "point") c("POINT", "MULTIPOINT") else c("POLYGON", "MULTIPOLYGON"))
    raw <- g$x; qa <- rbind(qa, hg_qa(stem, g$qa$check, g$qa$value))
  }
  na <- spec$na_tokens %||% ""; attrs <- sf::st_drop_geometry(raw)
  val <- function(f) if (!is.null(f) && !is.na(f) && f %in% names(attrs)) hg_chr(hg_text(attrs[[f]]), na = na) else rep(NA_character_, nrow(raw))
  x <- as.data.frame(lapply(spec$fields, val), stringsAsFactors = FALSE)
  for (n in spec$numeric) {
    v <- hg_num(x[[n]]); bad <- if (identical(spec$sentinel, "negative")) v < 0 else v %in% spec$sentinel
    qa <- rbind(qa, hg_qa(stem, paste0(n, "_sentinels_removed"), sum(bad, na.rm = TRUE))); v[bad %in% TRUE] <- NA; x[[n]] <- v
  }
  for (n in names(spec$flags)) {
    fl <- spec$flags[[n]]; v <- toupper(val(fl$field))
    x[[n]] <- if (isTRUE(fl$na_false)) v %in% fl$match_true else ifelse(is.na(v), NA, ifelse(v %in% fl$match_true, TRUE, if (is.null(fl$match_false) || isTRUE(fl$false_other)) FALSE else ifelse(v %in% fl$match_false, FALSE, NA)))
  }
  if (!is.null(st <- spec$status)) {
    s <- toupper(ifelse(is.na(x[[st$field]]), "", x[[st$field]])); grp <- rep("other_or_unknown", length(s)); rx <- !is.null(st$regex); rules <- if (rx) st$regex else st$exact
    for (k in rev(names(rules))) grp[if (rx) grepl(rules[[k]], s) else s == rules[[k]]] <- k
    x[[st$target]] <- grp
  }
  id <- spec$id; idv <- function(k) if (k %in% names(id)) id[[k]]
  fv <- val(id[["field"]]); oid <- val(idv("oid") %||% id[["field"]]); alt <- paste0("OID_", oid)
  if (!is.null(idv("fallback_field"))) { fb <- val(idv("fallback_field")); alt <- ifelse(!is.na(fb), paste0(idv("fallback"), fb), alt) }
  key <- ifelse(!is.na(fv), paste0(id[["prefix"]], fv), alt)
  dup <- duplicated(key) | duplicated(key, fromLast = TRUE)
  if (!isTRUE(spec$dissolve)) key[dup] <- paste0(key[dup], "_OID_", oid[dup])
  x <- sf::st_sf(x, geometry = sf::st_geometry(raw))
  if (isTRUE(spec$dissolve)) {
    proj <- hg_transform(x, crs); grp <- split(seq_len(nrow(proj)), key)
    x <- sf::st_sf(sf::st_drop_geometry(x)[vapply(grp, `[`, 1L, 1L), , drop = FALSE], source_polygon_count = lengths(grp),
                   geometry = sf::st_transform(sf::st_sfc(lapply(grp, function(i) sf::st_union(sf::st_geometry(proj)[i])[[1]]), crs = crs), sf::st_crs(raw)))
    key <- names(grp); qa <- rbind(qa, hg_qa(stem, "dissolved_projects", length(grp)))
  }
  if (is.function(spec$derive)) x <- spec$derive(x)
  x <- sf::st_sf(data.frame(site_id = key, source_id = source_id, snapshot_access_date = snapshot, sf::st_drop_geometry(x), stringsAsFactors = FALSE, check.names = FALSE), geometry = sf::st_geometry(x))
  if (spec$geometry != "polygon") { xy <- sf::st_coordinates(sf::st_transform(sf::st_centroid(sf::st_geometry(x)), 4326)); x$longitude <- xy[, 1]; x$latitude <- xy[, 2] }
  x <- hg_county_join(x, counties, crs, target, boundary_recovery = FALSE)
  if (isTRUE(spec$area)) x$boundary_area_km2 <- as.numeric(sf::st_area(hg_transform(x, crs))) / 1e6
  cn <- function(v) gsub("[^A-Z0-9]", "", gsub("\\bCOUNTY\\b|\\bCO\\.?\\b", "", toupper(ifelse(is.na(v), "", v))))
  rc <- cn(x$reported_county %||% rep(NA_character_, nrow(x)))
  x$county_discrepancy <- !is.na(x$census_counties) & nzchar(rc) & vapply(seq_len(nrow(x)), function(i) !rc[i] %in% cn(strsplit(x$census_counties[i] %||% "", ";")[[1]]), logical(1))
  inside <- if (spec$join == "within") !is.na(x$county_geoid) else x$county_count > 0
  qa <- rbind(qa, hg_qa(stem, "records", sum(inside)), hg_qa(stem, "duplicate_site_ids", sum(duplicated(x$site_id)), 0),
              hg_qa_rows(stem, c(outside_region_records = sum(!inside), multiple_county_records = sum(x$county_count > 1), reported_county_discrepancies = sum(x$county_discrepancy[inside], na.rm = TRUE))))
  hg_qa_stop(qa)
  message(stem, " inventory standardised: ", sum(inside), " records inside the region from snapshot ", snapshot, " (", variant, " field rules)")
  list(data = x[inside, ], outside = x[!inside, ], qa = qa)
}

# ==== Resource classification of USGS MRDS deposit records ====
hg_mrds_classify <- function(x) {
  for (f in c("dep_type", "site_type", "dev_status")) if (is.null(x[[f]])) x[[f]] <- NA_character_
  txt <- apply(x[, c("commod1", "commod2", "commod3")], 1, function(v) { v <- toupper(trimws(v)); paste(unique(v[!is.na(v) & v != ""]), collapse = " | ") })
  pats <- c(precious = "GOLD|SILVER|PLATINUM|PALLADIUM", base = "COPPER|LEAD|ZINC|NICKEL|COBALT|TIN", ferrous = "IRON|MANGANESE|CHROMIUM|CHROMITE",
            aggregate = "STONE|CRUSHED|SAND AND GRAVEL|GRANITE|LIMESTONE|DOLOMITE|MARBLE|DIMENSION STONE", industrial = "MICA|FELDSPAR|KAOLIN|CLAY|QUARTZ|TALC|BARITE|GRAPHITE|PHOSPHATE|GYPSUM|SILICA")
  g <- matrix(vapply(pats, grepl, logical(nrow(x)), x = txt, ignore.case = TRUE), nrow = nrow(x), dimnames = list(NULL, names(pats)))
  metal <- rowSums(g[, 1:3, drop = FALSE]); nonmetal <- rowSums(g[, 4:5, drop = FALSE]); cls <- rep("other_or_unknown", nrow(x))
  m1 <- c(precious = "precious_metal", base = "base_metal", ferrous = "ferrous_metal"); m2 <- c(aggregate = "construction_aggregate", industrial = "industrial_mineral")
  for (k in names(m1)) cls[g[, k] & metal == 1 & nonmetal == 0] <- m1[[k]]
  for (k in names(m2)) cls[g[, k] & metal == 0 & nonmetal == 1] <- m2[[k]]
  cls[metal > 1 & nonmetal == 0] <- "mixed_metal"; cls[metal + nonmetal > 1 & nonmetal > 0] <- "mixed_resource"
  cbind(x, commodity_text = txt, resource_category = cls, precious_metal_flag = g[, "precious"], base_metal_flag = g[, "base"], ferrous_metal_flag = g[, "ferrous"],
        construction_aggregate_flag = g[, "aggregate"], industrial_mineral_flag = g[, "industrial"])
}

hg_mrds <- function(archive, counties, crs, state_fips, state_abbr, target = NULL) {
  tmp <- tempfile(); on.exit(unlink(tmp, recursive = TRUE))
  x <- hg_read(hg_extract(archive, "mrds\\.csv$|^mrds[^/]*\\.csv$", exdir = tmp))
  req <- c("dep_id", "site_name", "latitude", "longitude", "state", "county", "commod1", "commod2", "commod3")
  if (length(setdiff(req, names(x)))) stop("MRDS fields missing: ", paste(setdiff(req, names(x)), collapse = ", "))
  co <- hg_coords(x$latitude, x$longitude)
  x$latitude <- co$latitude; x$longitude <- co$longitude; x$valid_coordinates <- co$valid_coordinates
  bb <- sf::st_bbox(hg_transform(counties, 4326)); ok <- x$valid_coordinates
  near <- ok & x$longitude >= bb["xmin"] & x$longitude <= bb["xmax"] & x$latitude >= bb["ymin"] & x$latitude <= bb["ymax"]
  y <- hg_facility_counties(x[near, , drop = FALSE], counties, crs, target, boundary_recovery = TRUE)
  inside <- x$dep_id %in% y$dep_id[y$state_fips %in% state_fips]
  # Source-reported versus spatial state membership (script 40 reconciliation)
  norm <- function(v) { v <- gsub("[^A-Z0-9]", "", toupper(trimws(v))); v[is.na(v) | v == ""] <- NA; v }
  src_state <- norm(x$state); avail <- !is.na(src_state)
  reported <- avail & src_state %in% norm(c(state_abbr, state.name[match(toupper(state_abbr), state.abb)], state_fips))
  rec <- data.frame(stage = c("raw_records", "valid_coordinates", "failed_coordinate_qa", "source_state_available", "source_reports_state", "spatially_inside_state",
                              "spatially_outside_state", "source_state_not_spatial", "spatial_not_source_state", "spatial_without_source_state", "target_county_records"),
                    records = c(nrow(x), sum(ok), sum(!ok), sum(avail), sum(reported), sum(inside), sum(ok & !inside), sum(ok & reported & !inside),
                                sum(ok & avail & !reported & inside), sum(inside & !avail), if (is.null(target)) NA else sum(y$intersects_target[y$state_fips %in% state_fips] %in% TRUE)))
  y <- hg_mrds_classify(y[y$state_fips %in% state_fips, , drop = FALSE])
  if (anyDuplicated(y$dep_id)) stop("Duplicate MRDS dep_id values")
  message("MRDS records classified: ", nrow(y), "; source-state disagreements recorded")
  list(data = y, reconciliation = rec)
}

# ==== EPA FRS registry inventory with explicit creation-year handling ====
hg_frs_year <- function(create_date, pivot = hg_frs_pivot) {
  d <- toupper(trimws(create_date)); four <- grepl("^[0-9]{2}-[A-Z]{3}-[0-9]{4}$", d) | grepl("^[0-9]{4}-", d)
  yy <- suppressWarnings(as.integer(sub("^[0-9]{2}-[A-Z]{3}-([0-9]{2})$", "\\1", d)))
  y <- ifelse(four, suppressWarnings(as.integer(sub("^.*?([0-9]{4}).*$", "\\1", d, perl = TRUE))), ifelse(!is.na(yy), ifelse(yy <= pivot, 2000L + yy, 1900L + yy), NA_integer_))
  data.frame(registry_year = as.integer(y), registry_year_rule = ifelse(four, "four_digit", ifelse(is.na(yy), "unparsed", paste0("two_digit_pivot_", pivot))))
}

# Registry creation date with the same two-digit-year pivot; creation is not evidence of operation
hg_frs_date <- function(create_date, pivot = hg_frs_pivot) {
  d <- toupper(trimws(create_date)); y <- hg_frs_year(d, pivot)$registry_year
  old <- Sys.getlocale("LC_TIME"); on.exit(Sys.setlocale("LC_TIME", old)); Sys.setlocale("LC_TIME", "C")
  md <- ifelse(grepl("^[0-9]{4}-[0-9]{2}-[0-9]{2}", d), substr(d, 6, 10), format(as.Date(paste0(substr(d, 1, 6), "-2000"), "%d-%b-%Y"), "%m-%d"))
  as.Date(ifelse(is.na(y) | is.na(md), NA, paste0(y, "-", md)))
}

hg_frs_inventory <- function(path, states, fields = c("REGISTRY_ID", "PRIMARY_NAME", "LOCATION_ADDRESS", "CITY_NAME", "COUNTY_NAME", "STATE_CODE", "POSTAL_CODE",
                             "LATITUDE83", "LONGITUDE83", "CREATE_DATE", "NAICS_CODES", "PGM_SYS_ACRNMS", "INTEREST_TYPES"), pivot = hg_frs_pivot, chunk = 1e5) {
  tmp <- tempfile(); on.exit(unlink(tmp, recursive = TRUE))
  csv <- if (grepl("\\.zip$", path, ignore.case = TRUE)) hg_extract(path, "NATIONAL_SINGLE\\.CSV$", exdir = tmp) else path
  parts <- list()
  readr::read_csv_chunked(csv, readr::SideEffectChunkCallback$new(function(x, pos) {
    z <- x[x$STATE_CODE %in% states, intersect(fields, names(x)), drop = FALSE]
    if (nrow(z)) parts[[length(parts) + 1L]] <<- z
  }), chunk_size = chunk, col_types = readr::cols(.default = "c"), progress = FALSE)
  if (!length(parts)) stop("No FRS records for ", paste(states, collapse = ", "))
  f <- as.data.frame(do.call(rbind, parts)); miss <- setdiff(fields, names(f))
  if (length(miss)) warning("FRS fields absent: ", paste(miss, collapse = ", "))
  f$REGISTRY_ID <- hg_id(f$REGISTRY_ID)
  f <- cbind(f, hg_frs_year(f$CREATE_DATE, pivot), hg_coords(f$LATITUDE83, f$LONGITUDE83)["valid_coordinates"])
  qa <- do.call(rbind, lapply(split(f, f$STATE_CODE), function(d)
    hg_qa_rows("frs", setNames(c(nrow(d), sum(duplicated(d$REGISTRY_ID)), sum(grepl("two_digit", d$registry_year_rule))),
                               paste0(d$STATE_CODE[1], c("_records", "_duplicate_ids", "_two_digit_years"))))))
  message("FRS inventory: ", nrow(f), " records for ", paste(states, collapse = ", "))
  list(data = f, qa = qa)
}

hg_program_flags <- function(frs, programs = c(tri = "TRIS", rmp = "RMP")) {
  acr <- toupper(ifelse(is.na(frs$PGM_SYS_ACRNMS), "", frs$PGM_SYS_ACRNMS))
  for (k in names(programs)) frs[[paste0(k, "_program")]] <- grepl(paste0("(^|[^A-Z])", programs[[k]], "([^A-Z]|$)"), acr)
  frs
}

# Historical eligibility: eligible only when the registry year is known and not after the analysis year
hg_facility_eligibility <- function(fac, year, year_col = "registry_year") {
  y <- fac[[year_col]]
  fac$eligible <- !is.na(y) & y <= year
  fac$eligibility_reason <- ifelse(is.na(y), "registry_year_unknown", ifelse(y <= year, "registered_by_year", "registered_after_year"))
  fac
}

# ==== Historical TRI reporters from US_1A files with time-respecting identifier recovery ====
hg_tri_history_records <- function(archive, year, state) {
  tmp <- tempfile(); on.exit(unlink(tmp, recursive = TRUE))
  lines <- readLines(hg_extract(archive, "US_1A_[0-9]{4}\\.txt$", exdir = tmp), encoding = "latin1", warn = FALSE)
  fields <- strsplit(paste0(lines, "\tEND"), "\t", fixed = TRUE)
  hdr <- utils::head(fields[[1]], -1); h <- gsub("[^A-Z0-9]", "", toupper(sub("^[0-9]+\\.\\s*", "", hdr)))
  sc <- which(h == "FACILITYSTATE"); fc <- which(h == "FRSFACILITYID"); tc <- which(h %in% c("TRIFD", "TRIFID", "TRIFACILITYID"))
  if (length(sc) != 1 || length(fc) != 1 || length(tc) != 1) stop("US_1A header lacks state, FRS or TRIFID field")
  x <- fields[-1]; w <- lengths(x) - 1L; col <- function(rows, i) vapply(rows, function(a) trimws(a[i]), "")
  valid <- w == length(hdr) | (w == length(hdr) + 1L & vapply(x, function(a) utils::tail(a, 2)[1] == "", logical(1)))
  st <- col(x, sc)
  if (any(!valid & (is.na(st) | st %in% c("", state)))) stop("Malformed US_1A rows may belong to state ", state)
  sel <- x[which(valid & st == state)]
  out <- data.frame(tri_year = year, trifid = col(sel, tc), REGISTRY_ID = col(sel, fc), stringsAsFactors = FALSE)
  ok <- grepl(hg_frs_id_pattern, out$REGISTRY_ID)
  attr(out, "audit") <- data.frame(tri_year = year, source_rows = length(x), malformed_rows = sum(!valid), state_rows = nrow(out),
                                   state_facilities = length(unique(out$REGISTRY_ID[ok])), invalid_ids = sum(!ok), md5 = hg_md5(archive))
  message("US_1A ", year, " records extracted for ", state, ": ", nrow(out))
  out
}

hg_tri_history <- function(records, years) {
  r <- records
  r$valid_id <- grepl(hg_frs_id_pattern, r$REGISTRY_ID)
  r$valid_trifid <- !is.na(r$trifid) & nzchar(r$trifid) & !toupper(r$trifid) %in% c("NA", "NULL", "N/A")
  out <- lapply(years, function(y) {
    cw <- unique(r[r$tri_year <= y & r$valid_id & r$valid_trifid, c("trifid", "REGISTRY_ID")])
    cw <- cw[!cw$trifid %in% cw$trifid[duplicated(cw$trifid)], ]
    d <- r[r$tri_year == y, ]; rec <- cw$REGISTRY_ID[match(d$trifid, cw$trifid)]
    d$final_id <- ifelse(d$valid_id, d$REGISTRY_ID, ifelse(d$valid_trifid & !is.na(rec), rec, NA))
    d$id_source <- ifelse(d$valid_id, "reported", ifelse(is.na(d$final_id), "unresolved", "recovered_from_prior_or_same_year_trifid"))
    h <- unique(d[!is.na(d$final_id), c("final_id", "id_source")]); h <- h[order(h$final_id, h$id_source != "reported"), ]; h <- h[!duplicated(h$final_id), ]
    a <- data.frame(tri_year = y, original_facilities = length(unique(d$REGISTRY_ID[d$valid_id])), missing_records = sum(!d$valid_id),
                    recovered_records = sum(!d$valid_id & !is.na(d$final_id)), unresolved_records = sum(is.na(d$final_id)),
                    unresolved_trifids = length(unique(d$trifid[is.na(d$final_id) & d$valid_trifid])), final_facilities = nrow(h))
    a$additional_facilities <- a$final_facilities - a$original_facilities
    list(data = data.frame(REGISTRY_ID = h$final_id, tri_year = y, tri_reporter = TRUE, id_source = h$id_source, stringsAsFactors = FALSE), audit = a)
  })
  message("Historical TRI reporters reconstructed for ", length(years), " years")
  list(data = do.call(rbind, lapply(out, `[[`, "data")), audit = do.call(rbind, lapply(out, `[[`, "audit")))
}
