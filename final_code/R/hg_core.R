# ==== Shared helpers ====
`%||%` <- function(a, b) if (is.null(a)) b else a


hg_sha256 <- function(path) vapply(path, function(p) digest::digest(file = p, algo = "sha256"), "", USE.NAMES = FALSE)


hg_md5 <- function(path) unname(tools::md5sum(path))


hg_verify <- function(path, sha256 = NULL, md5 = NULL, bytes = NULL) {
  if (!file.exists(path)) stop("Integrity check failed for ", basename(path), ": file missing")
  obs <- list(bytes = file.size(path), sha256 = if (!is.null(sha256)) hg_sha256(path), md5 = if (!is.null(md5)) hg_md5(path))
  ok <- c(bytes = is.null(bytes) || is.na(bytes) || isTRUE(obs$bytes == bytes),
          sha256 = is.null(sha256) || identical(tolower(obs$sha256), tolower(sha256)),
          md5 = is.null(md5) || identical(tolower(obs$md5), tolower(md5)))
  if (!all(ok)) stop("Integrity check failed for ", basename(path), ": ", paste(names(ok)[!ok], collapse = ", "))
  invisible(obs)
}


# ==== Root and configuration ====
hg_root <- function(start = getwd()) {
  root <- Sys.getenv("HG_ROOT", "")
  if (nzchar(root)) return(normalizePath(root, mustWork = TRUE))
  r <- rprojroot::find_root(rprojroot::has_file("config/study.yml") | rprojroot::has_file("reproducible/config/study.yml"), path = start)
  if (file.exists(file.path(r, "config", "study.yml"))) r else file.path(r, "reproducible")
}


hg_is_colab <- function() nzchar(Sys.getenv("COLAB_RELEASE_TAG")) || dir.exists("/content/sample_data")


hg_profile <- function(profiles, name, seen = character()) {
  if (name %in% seen || !name %in% names(profiles)) stop("Unknown or circular profile: ", name, "; available: ", paste(names(profiles), collapse = ", "))
  pr <- profiles[[name]]; base <- pr$extends; pr$extends <- NULL
  if (is.null(base)) pr else utils::modifyList(hg_profile(profiles, base, c(seen, name)), pr)
}


hg_config <- function(profile, root = hg_root()) {
  cfg <- yaml::read_yaml(file.path(root, "config", "study.yml"))
  hg_validate_config(list(name = profile, root = root, universal = cfg$universal, profile = hg_profile(cfg$profiles, profile)))
}


hg_validate_config <- function(cfg) {
  u <- cfg$universal; p <- cfg$profile; id <- "^AL[0-9]{6}$"
  crs <- c(u$crs$projected_epsg, u$crs$geographic_epsg)
  checks <- c(
    crs = length(crs) == 2 && is.numeric(crs) && !anyNA(crs) && all(crs == round(crs)),
    seed = length(u$random_seed) == 1 && u$random_seed == as.integer(u$random_seed),
    amadeus_commit = grepl("^[0-9a-f]{40}$", u$runtime$amadeus_commit),
    buffers = is.null(p$buffers_m) || (all(p$buffers_m > 0) && !is.unsorted(p$buffers_m, strictly = TRUE)),
    storms = is.null(p$storms) || all(grepl(id, vapply(p$storms, `[[`, "", "id"))),
    storm_id = is.null(p$storm_id) || grepl(id, p$storm_id),
    years = is.null(p$years) || (length(p$years) == 2 && p$years[1] <= p$years[2]),
    protected = length(u$storage$protected_drive_prefixes) > 0)
  if (!all(checks)) stop("Invalid configuration: ", paste(names(checks)[!checks], collapse = ", "))
  cfg
}


# ==== Runtime report and Drive authentication ====
hg_runtime_report <- function(cfg) {
  rt <- cfg$universal$runtime
  os <- if (file.exists("/etc/os-release")) readLines("/etc/os-release", warn = FALSE) else character()
  codename <- sub("^VERSION_CODENAME=", "", grep("^VERSION_CODENAME=", os, value = TRUE))
  gdal <- if (requireNamespace("sf", quietly = TRUE)) unname(sf::sf_extSoftVersion()["GDAL"]) else NA_character_
  cmds <- vapply(rt$system_commands, function(x) nzchar(Sys.which(x)), logical(1))
  r <- data.frame(check = c("r_version", "os_codename", "gdal_version", paste0("command_", names(cmds))),
                  expected = c(rt$r_version, rt$os_codename, rt$gdal_version, rep("present", length(cmds))),
                  observed = c(as.character(getRversion()), if (length(codename)) codename else NA, gdal, ifelse(cmds, "present", "missing")),
                  stringsAsFactors = FALSE)
  r$status <- ifelse(!is.na(r$observed) & r$expected == r$observed, "PASS", "MISMATCH")
  r
}


hg_drive_auth <- function(cfg, email = NULL, cache = file.path(path.expand("~"), ".cache", "gargle")) {
  if (!requireNamespace("googledrive", quietly = TRUE)) stop("googledrive is required for Drive access")
  if (fs::path_has_parent(fs::path_abs(cache), fs::path_abs(cfg$root))) stop("Token cache must be outside the repository")
  options(gargle_oauth_cache = cache)
  if (!googledrive::drive_has_token()) googledrive::drive_auth(email = email, cache = cache, use_oob = hg_is_colab())
  invisible(googledrive::drive_user())
}


# ==== PROJ and GDAL state ====
# Call once at session start, before any coordinate transformation (GDAL caches the first transformation per CRS pair).
# Path is set via GDAL (shared by sf and terra); terra's own setter overruns its path array and is not used.
hg_proj_grids <- function(dir, manifest) {
  f <- file.path(dir, manifest$grid)
  if (any(miss <- !file.exists(f))) stop("Pinned PROJ grids missing: ", paste(manifest$grid[miss], collapse = ", "))
  if (any(bad <- hg_sha256(f) != manifest$sha256)) stop("Pinned PROJ grids fail their checksum: ", paste(manifest$grid[bad], collapse = ", "))
  dir <- normalizePath(dir); was <- getOption("hg.proj_grids")
  if (!is.null(was) && !identical(was, dir)) stop("PROJ grids are already pinned from ", was, " in this session")
  sf::sf_proj_search_paths(unique(c(dir, sf::sf_proj_search_paths()))); options(hg.proj_grids = dir)
  invisible(f)
}


hg_proj_state <- function() {
  db <- file.path(sf::sf_proj_search_paths(), "proj.db"); db <- db[file.exists(db)][1]
  list(proj = unname(sf::sf_extSoftVersion()["PROJ"]), proj_db = db, proj_db_sha256 = if (is.na(db)) NA_character_ else hg_sha256(db),
       network = sf::sf_proj_network(), grids = getOption("hg.proj_grids", ""), search_paths = sf::sf_proj_search_paths())
}


hg_proj_network <- function(enable = FALSE) {
  sf::sf_proj_network(enable)
  f <- if (requireNamespace("terra", quietly = TRUE)) get0("_terra_PROJ_network", envir = asNamespace("terra")) else NULL
  if (!is.null(f)) .Call(f, enable, "")
  invisible(c(sf = sf::sf_proj_network(), terra_set = !is.null(f)))
}


# ==== Artifact names ====
hg_artifact_name <- function(stem, profile, version = NULL, ext = "csv") {
  stopifnot(grepl("^[a-z0-9_]+$", stem), grepl("^[a-z0-9_]+$", profile))
  paste0(paste(c(stem, profile, version), collapse = "__"), ".", ext)
}


# ==== Text, number, logical and identifier conversions ====
hg_na_tokens <- c("", "NA", "N/A", "NULL", "NONE", "UNKNOWN", "UNK", "NOT AVAILABLE", "NOT REPORTED")


hg_text <- function(v) {
  if (inherits(v, "Date")) return(format(v, "%Y-%m-%d"))
  if (inherits(v, "POSIXt")) return(as.character(`attr<-`(as.POSIXct(v), "tzone", "UTC")))
  if (is.numeric(v)) return(ifelse(is.na(v), NA_character_, sprintf("%.15g", v)))
  as.character(v)
}


hg_chr <- function(x, na = hg_na_tokens) {
  x <- trimws(as.character(x))
  x[is.na(x) | toupper(x) %in% na] <- NA_character_
  x
}


hg_num <- function(x, na = hg_na_tokens) suppressWarnings(as.numeric(gsub(",", "", hg_chr(x, na))))


hg_unparsed <- function(x, na = hg_na_tokens) sum(!is.na(hg_chr(x, na)) & is.na(hg_num(x, na)))


hg_lgl <- function(x, true = c("TRUE", "T", "Y", "YES", "1"), false = c("FALSE", "F", "N", "NO", "0")) {
  x <- toupper(hg_chr(x))
  ifelse(x %in% true, TRUE, ifelse(x %in% false, FALSE, NA))
}


hg_id <- function(x, pattern = NULL, upper = TRUE, width = NULL) {
  x <- hg_chr(x, na = c("", "NA", "NULL"))
  if (upper) x <- toupper(x)
  if (!is.null(width)) {
    num <- !is.na(x) & grepl("^[0-9]+$", x)
    z <- sub("^0+(?=.)", "", x[num], perl = TRUE)
    x[num] <- paste0(strrep("0", pmax(0, width - nchar(z))), z)
  }
  if (!is.null(pattern)) attr(x, "invalid") <- sum(!is.na(x) & !grepl(pattern, x))
  x
}


hg_clean_names <- function(x, case = c("keep", "upper", "snake")) {
  x <- trimws(sub("^\ufeff", "", x)); u <- gsub("[^A-Za-z0-9]+", "_", x)
  switch(match.arg(case), keep = x, upper = toupper(u), snake = tolower(gsub("^_+|_+$", "", u)))
}


# Dates from text, ISO strings and Excel serials; parsing route kept in attr "method"
hg_parse_date <- function(x, formats = c("%m/%d/%Y %H:%M", "%m/%d/%Y", "%Y-%m-%d"), excel_origin = "1899-12-30") {
  x <- hg_chr(x); n <- length(x)
  out <- as.Date(rep(NA_real_, n), origin = "1970-01-01"); method <- rep(NA_character_, n)
  serial <- !is.na(x) & grepl("^[0-9]+(\\.[0-9]+)?$", x)
  out[serial] <- as.Date(floor(as.numeric(x[serial])), origin = excel_origin); method[serial] <- "excel_serial"
  for (f in formats) {
    i <- is.na(out) & !is.na(x) & !serial
    d <- as.Date(strptime(x[i], f, tz = "UTC"))
    out[i] <- d; method[i][!is.na(d)] <- f
  }
  method[!is.na(x) & is.na(out)] <- "unparsed"
  attr(out, "method") <- method
  out
}


# ==== Schema contracts: type conversion, non-nullable column checks and key checks (missing or duplicate keys stop) ====
hg_schema <- function(name, root = hg_root()) {
  s <- yaml::read_yaml(file.path(root, "config", "schemas.yml"))$tables[[name]]
  if (is.null(s)) stop("Unknown schema: ", name)
  s$columns <- lapply(s$columns, function(z) if (is.list(z)) z else list(type = z, nullable = FALSE))
  s
}


hg_check_key <- function(x, key) {
  if (!length(key)) return(invisible(x))
  k <- as.data.frame(x)[key]; lab <- paste(key, collapse = "+")
  bad <- Reduce(`|`, lapply(k, is.na))
  if (any(bad)) stop("Missing key values in ", sum(bad), " rows for key ", lab)
  dup <- duplicated(k) | duplicated(k, fromLast = TRUE)
  if (any(dup)) stop(sum(duplicated(k)), " duplicate keys for ", lab, "; first: ", paste(unlist(k[which(dup)[1], ]), collapse = "|"))
  invisible(x)
}


hg_conform <- function(x, schema, extra = c("keep", "drop", "error"), chr_na = FALSE) {
  extra <- match.arg(extra); cols <- schema$columns
  miss <- setdiff(names(cols), names(x))
  if (length(miss)) stop("Missing columns: ", paste(miss, collapse = ", "))
  cast <- list(chr = if (chr_na) hg_chr else as.character, int = function(v) as.integer(hg_num(v)), dbl = hg_num, lgl = hg_lgl,
               date = function(v) if (inherits(v, "Date")) v else hg_parse_date(v), datetime = function(v) as.POSIXct(v, tz = "UTC"))
  for (n in names(cols)) if (!is.null(f <- cast[[cols[[n]]$type]])) x[[n]] <- f(x[[n]])
  for (n in names(cols)) if (!isTRUE(cols[[n]]$nullable) && anyNA(x[[n]])) stop("Non-nullable column contains missing values: ", n)
  other <- setdiff(names(x), names(cols))
  if (length(other) && extra == "error") stop("Unexpected columns: ", paste(other, collapse = ", "))
  if (extra == "drop") x <- x[, c(names(cols), if (inherits(x, "sf")) attr(x, "sf_column")), drop = FALSE]
  hg_check_key(x, schema$key)
  x
}


# ==== Coordinates, geometry and projections ====
hg_coords <- function(lat, lon, bounds = list(lat = c(-90, 90), lon = c(-180, 180)), positive_longitude = c("keep", "negate_and_flag")) {
  lat <- hg_num(lat); lon <- hg_num(lon)
  flip <- match.arg(positive_longitude) == "negate_and_flag" & !is.na(lon) & lon > 0
  lon[flip] <- -lon[flip]
  valid <- !is.na(lat) & !is.na(lon) & lat >= bounds$lat[1] & lat <= bounds$lat[2] & lon >= bounds$lon[1] & lon <= bounds$lon[2]
  data.frame(latitude = lat, longitude = lon, valid_coordinates = valid, longitude_sign_corrected = flip)
}


hg_dms <- function(deg, min, sec, quad, axis = c("lat", "lon")) {
  lat <- match.arg(axis) == "lat"; q <- toupper(trimws(quad))
  d <- hg_num(deg); m <- hg_num(min); s <- hg_num(sec); v <- d + m / 60 + s / 3600
  allowed <- if (lat) c("N", "S", "NORTH", "SOUTH") else c("E", "W", "EAST", "WEST")
  ok <- is.finite(v) & d >= 0 & m >= 0 & m < 60 & s >= 0 & s < 60 & v <= (if (lat) 90 else 180) & q %in% allowed
  v[!ok] <- NA_real_
  neg <- q %in% c("S", "SOUTH", "W", "WEST")
  v[neg] <- -v[neg]
  v
}


hg_geom_validate <- function(x, types = NULL, drop_empty = TRUE) {
  before <- sum(!sf::st_is_valid(x), na.rm = TRUE)
  x <- sf::st_make_valid(x); empty <- sf::st_is_empty(x)
  if (drop_empty) x <- x[!empty, ]
  gt <- as.character(sf::st_geometry_type(x))
  qa <- data.frame(check = c("invalid_before_repair", "invalid_after_repair", "empty_geometries", "unexpected_geometry_types"),
                   value = c(before, sum(!sf::st_is_valid(x), na.rm = TRUE), sum(empty), if (is.null(types)) 0L else sum(!gt %in% types)))
  if (qa$value[2] > 0 || qa$value[4] > 0) stop("Geometry validation failed: ", paste(qa$check[qa$value > 0], collapse = ", "))
  list(x = x, qa = qa)
}


hg_transform <- function(x, crs) {
  if (is.na(sf::st_crs(x))) stop("Input has no coordinate reference system")
  sf::st_transform(x, crs)
}


# ==== QA table, QA gate and regression comparison ====
hg_qa <- function(stage, check, value, expected = NA, status = NULL, note = "") {
  expected <- rep_len(expected, length(value))
  status <- status %||% ifelse(is.na(expected), "INFO", ifelse(as.character(value) == as.character(expected), "PASS", "FAIL"))
  data.frame(stage = stage, check = check, value = as.numeric(value), expected = as.character(expected), status = status, note = note, stringsAsFactors = FALSE)
}


hg_qa_stop <- function(qa) {
  bad <- qa[qa$status %in% "FAIL" | is.na(qa$status), , drop = FALSE]
  if (nrow(bad)) stop("QA failed: ", paste0(bad$stage, ":", bad$check, " observed ", bad$value, " expected ", bad$expected, collapse = "; "))
  invisible(qa)
}


hg_regression <- function(observed, expected) {
  expected <- unlist(expected)
  r <- data.frame(metric = names(expected), expected = as.numeric(expected), observed = as.numeric(observed[names(expected)]), row.names = NULL)
  r$pass <- !is.na(r$observed) & r$expected == r$observed
  r
}


# ==== Matching text; "pilot" and "v5" reproduce the two historical rule sets ====
hg_norm_text <- function(x) trimws(gsub(" +", " ", gsub("[^A-Z0-9 ]", " ", toupper(ifelse(is.na(x), "", x)))))


hg_norm_address <- function(x, style = c("v5", "pilot")) {
  style <- match.arg(style); x <- hg_norm_text(x)
  rules <- if (style == "v5") c(STREET = "ST", ROAD = "RD", AVENUE = "AVE", DRIVE = "DR", BOULEVARD = "BLVD", HIGHWAY = "HWY", LANE = "LN", COURT = "CT", NORTH = "N", SOUTH = "S", EAST = "E", WEST = "W")
           else c(WEST = "W", EAST = "E", NORTH = "N", SOUTH = "S", STREET = "ST", ROAD = "RD", AVENUE = "AVE", DRIVE = "DR")
  for (k in names(rules)) x <- gsub(paste0("\\b", k, "\\b"), rules[[k]], x)
  if (style == "pilot") x <- sub(" (ST|RD|AVE|DR)$", "", x)
  x
}


hg_norm_company <- function(x, style = c("v5", "pilot")) {
  x <- hg_norm_text(x)
  if (match.arg(style) == "v5") trimws(gsub("\\s+", " ", gsub("\\b(INC|LLC|CORP|CORPORATION|COMPANY|CO|LTD)\\b", "", x)))
  else gsub(" ", "", gsub("\\b(INCORPORATED|INC|COMPANY|CO|LLC|CORPORATION|CORP|OIL)\\b", " ", x))
}


hg_similarity <- function(a, b) stringdist::stringsim(a, b, method = "lv")


# ==== Deterministic ranking ====
hg_rank <- function(score, id) order(order(-score, id, method = "radix"))
