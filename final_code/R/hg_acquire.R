# ==== Source registry and frozen snapshot registry ====
hg_sources <- function(root = hg_root()) {
  s <- utils::read.csv(file.path(root, "config", "sources.csv"), colClasses = "character", check.names = FALSE)
  s$params <- lapply(s$adapter_params, jsonlite::fromJSON, simplifyVector = TRUE)
  s
}

hg_snapshots <- function(ctx, include_local = TRUE) {
  rd <- function(f) utils::read.csv(f, colClasses = "character", na.strings = "")
  s <- rd(file.path(ctx$cfg$root, "manifests", "source_snapshots.csv"))
  local <- file.path(ctx$paths$manifests, "source_snapshots_local.csv")
  if (include_local && file.exists(local)) s <- rbind(s, rd(local)[names(s)])
  s
}

hg_snapshot <- function(ctx, source_id, file_pattern = NULL, snapshot_id = NULL) {
  s <- hg_snapshots(ctx); s <- s[s$source_id == source_id, , drop = FALSE]
  keep <- if (!is.null(snapshot_id)) s$snapshot_id == snapshot_id else s$status == "frozen_reference" & grepl(file_pattern %||% "", s$file_name)
  s <- s[keep, , drop = FALSE]
  if (nrow(s) != 1) stop(source_id, ": expected one registered snapshot, found ", nrow(s), if (!is.null(file_pattern)) paste0(" for pattern ", file_pattern))
  s
}

# ==== HTTP retrieval (httr2 >= 1.0.4) ====
# Download into a temporary file, then atomic rename; retries any HTTP error or connection failure
hg_fetch_http <- function(url, dest, query = list(), times = 4, min_bytes = 1) {
  dir.create(dirname(dest), recursive = TRUE, showWarnings = FALSE)
  tmp <- tempfile(tmpdir = dirname(dest)); on.exit(if (file.exists(tmp)) unlink(tmp))
  req <- httr2::request(url) |> httr2::req_url_query(!!!query) |> httr2::req_timeout(900) |>
    httr2::req_retry(max_tries = times, backoff = ~ 5 * .x, retry_on_failure = TRUE, is_transient = ~ httr2::resp_status(.x) >= 400)
  httr2::req_perform(req, path = tmp)
  if (file.size(tmp) < min_bytes) stop("empty response from ", req$url)
  if (!file.rename(tmp, dest)) stop("Cannot store ", dest)
  attr(dest, "url") <- req$url
  dest
}

hg_fetch_json <- function(url, query = list(), times = 4) {
  tmp <- tempfile(fileext = ".json"); on.exit(unlink(tmp))
  hg_fetch_http(url, tmp, query, times)
  j <- jsonlite::fromJSON(tmp, simplifyVector = FALSE)
  if (!is.null(j$error)) stop("Service error: ", jsonlite::toJSON(j$error, auto_unbox = TRUE))
  j
}

# ==== Adapters ====
# ArcGIS REST: object IDs first, then batched feature requests
hg_fetch_arcgis <- function(layer_url, dest, where = "1=1", out_fields = "*", out_sr = 4326, batch = 500, format = c("geojson", "json_csv")) {
  format <- match.arg(format); u <- paste0(layer_url, "/query")
  ids <- sort(unlist(hg_fetch_json(u, list(where = where, returnIdsOnly = "true", f = "json"))$objectIds))
  if (!length(ids)) stop("ArcGIS query returned no object IDs: ", layer_url)
  x <- do.call(rbind, lapply(split(ids, ceiling(seq_along(ids) / batch)), function(b) {
    q <- list(objectIds = paste(b, collapse = ","), outFields = out_fields, returnGeometry = "true", outSR = out_sr, f = if (format == "geojson") "geojson" else "json")
    if (format == "geojson") {
      tmp <- tempfile(fileext = ".geojson"); on.exit(unlink(tmp))
      hg_fetch_http(u, tmp, q)
      return(sf::st_read(tmp, quiet = TRUE, stringsAsFactors = FALSE))
    }
    j <- hg_fetch_json(u, q); g <- function(k) vapply(j$features, function(f) f$geometry[[k]] %||% NA_real_, 1)
    a <- do.call(rbind, lapply(j$features, function(f) as.data.frame(lapply(f$attributes, function(v) v %||% NA), stringsAsFactors = FALSE)))
    a$longitude <- g("x"); a$latitude <- g("y")
    a
  }))
  if (nrow(x) != length(ids)) stop("ArcGIS returned ", nrow(x), " features for ", length(ids), " object IDs")
  dir.create(dirname(dest), recursive = TRUE, showWarnings = FALSE)
  if (format == "geojson") sf::st_write(x, dest, quiet = TRUE, delete_dsn = TRUE) else utils::write.csv(x, dest, row.names = FALSE, na = "")
  attr(dest, "url") <- layer_url
  attr(dest, "query") <- paste0("where=", where, "; outSR=", out_sr, "; objectIds=", length(ids))
  dest
}

# Socrata: stable ordering and row-count verification
hg_fetch_socrata <- function(url, dest, select = "*, :id as soda_row_id", where = NULL, page_size = 10000) {
  w <- if (!is.null(where)) list("$where" = where); tmp <- tempfile(fileext = ".csv"); on.exit(unlink(tmp))
  total <- as.integer(utils::read.csv(hg_fetch_http(url, tmp, c(list("$select" = "count(*) as total"), w)))$total)
  x <- do.call(rbind, lapply(seq(0, max(total - 1, 0), by = page_size), function(o) {
    hg_fetch_http(url, tmp, c(list("$select" = select, "$limit" = page_size, "$offset" = o, "$order" = ":id"), w))
    utils::read.csv(tmp, colClasses = "character", check.names = FALSE, na.strings = "")
  }))
  if (nrow(x) != total) stop("Socrata returned ", nrow(x), " rows; expected ", total)
  dir.create(dirname(dest), recursive = TRUE, showWarnings = FALSE)
  utils::write.csv(x, dest, row.names = FALSE, na = "")
  attr(dest, "url") <- url
  attr(dest, "query") <- paste0("select=", select, "; where=", where %||% "", "; rows=", total)
  dest
}

# Index adapter: dated file links on a landing page
hg_resolve_links <- function(index_url, href_pattern = NULL, label_pattern = NULL) {
  a <- xml2::xml_find_all(xml2::read_html(index_url), ".//a")
  x <- unique(data.frame(label = trimws(xml2::xml_text(a)), url = xml2::url_absolute(xml2::xml_attr(a, "href"), index_url), stringsAsFactors = FALSE))
  if (!is.null(href_pattern)) x <- x[grepl(href_pattern, x$url), , drop = FALSE]
  if (!is.null(label_pattern)) x <- x[grepl(label_pattern, x$label), , drop = FALSE]
  x
}

# Git adapter: a file exactly as stored at a pinned commit
hg_fetch_git <- function(repository, commit, path, dest) {
  if (!grepl("^[0-9a-f]{40}$", commit)) stop("Git sources must be pinned to a full commit hash")
  hg_fetch_http(paste0("https://raw.githubusercontent.com/", repository, "/", commit, "/", path), dest)
}

# ==== Google Drive ====
hg_drive_ready <- function() {
  if (!requireNamespace("googledrive", quietly = TRUE) || !googledrive::drive_has_token())
    stop("Drive access needs an authenticated googledrive session (hg_drive_auth)")
}

hg_drive_restore <- function(file_id, dest) {
  hg_drive_ready()
  dir.create(dirname(dest), recursive = TRUE, showWarnings = FALSE)
  tmp <- tempfile(tmpdir = dirname(dest)); on.exit(if (file.exists(tmp)) unlink(tmp))
  googledrive::drive_download(googledrive::as_id(file_id), path = tmp, overwrite = TRUE)
  if (!file.rename(tmp, dest)) stop("Cannot store ", dest)
  dest
}

# Publication to a separate Drive destination; protected research folders are refused
hg_drive_publish <- function(ctx, path, drive_folder_path) {
  hg_drive_ready()
  if (!length(drive_folder_path) || !nzchar(drive_folder_path) || any(startsWith(drive_folder_path, ctx$cfg$universal$storage$protected_drive_prefixes)))
    stop("Refusing to publish into a protected or unspecified Drive folder")
  folder <- googledrive::drive_get(drive_folder_path)
  if (nrow(folder) != 1) stop("Publication folder must already exist exactly once: ", drive_folder_path)
  googledrive::drive_upload(path, path = folder, name = basename(path), overwrite = FALSE)
}

# ==== Archive and workbook helpers ====
hg_extract <- function(archive, pattern, exdir = tempfile(), n = 1) {
  m <- utils::unzip(archive, list = TRUE)$Name; hit <- m[grepl(pattern, m, ignore.case = TRUE)]
  if (!is.na(n) && length(hit) != n) stop(basename(archive), ": expected ", n, " member(s) matching ", pattern, ", found ", length(hit))
  utils::unzip(archive, files = hit, exdir = exdir)
}

hg_workbook <- function(path, required) {
  s <- readxl::excel_sheets(path); miss <- setdiff(required, s)
  if (length(miss)) stop(basename(path), " is missing sheets: ", paste(miss, collapse = ", "))
  s
}

# Schema signature of a retrieved file: archive members, workbook sheets or field names
hg_schema_signature <- function(f) {
  ext <- tolower(tools::file_ext(f)); sig <- function(p, v) paste0(p, ":", paste(v, collapse = "|"))
  switch(ext,
    zip = sig("members", utils::unzip(f, list = TRUE)$Name),
    xlsx = sig("sheets", readxl::excel_sheets(f)),
    csv = , txt = sig("fields", names(readr::read_csv(f, n_max = 0, col_types = readr::cols(.default = "c"), progress = FALSE))),
    geojson = , json = , gpkg = { g <- sf::st_read(f, quiet = TRUE); sig("fields", setdiff(names(g), attr(g, "sf_column"))) },
    paste0("format:", ext))
}

# ==== Acquisition ====
hg_acquisition_record <- function(source_id, request_id, file, url = NA, query = NA, status = "ok", upstream_checksum = NA, upstream_version = NA) {
  ok <- file.exists(file)
  data.frame(source_id = source_id, request_id = request_id, url = url, query = query, retrieved_utc = format(Sys.time(), "%Y-%m-%dT%H:%M:%SZ", tz = "UTC"),
             http_status = NA_integer_, file = file, bytes = if (ok) file.size(file) else NA, sha256 = if (ok) hg_sha256(file) else NA,
             upstream_checksum = upstream_checksum, upstream_version = upstream_version, status = status, stringsAsFactors = FALSE)
}

# Frozen reproduction: restore the registered snapshot and verify its checksum; live data is never substituted
hg_acquire_frozen <- function(ctx, source_id, file_pattern = NULL, snapshot_id = NULL, local_dir = NULL, drive = TRUE) {
  s <- hg_snapshot(ctx, source_id, file_pattern, snapshot_id)
  dest <- file.path(ctx$paths$cache, source_id, s$file_name); loc <- file.path(local_dir, s$file_name)
  verified <- !is.na(s$sha256) || !is.na(s$md5)
  if (!file.exists(dest) && !is.null(local_dir) && file.exists(loc)) { dir.create(dirname(dest), recursive = TRUE, showWarnings = FALSE); file.copy(loc, dest) }
  if (!file.exists(dest)) {
    if (drive && !is.na(s$drive_file_id)) hg_drive_restore(s$drive_file_id, dest)
    else if (!is.na(s$query) && grepl("^https?://", s$query) && verified) hg_fetch_http(s$query, dest)
    else stop(source_id, ": snapshot ", s$file_name, " is not available locally and Drive restore is disabled")
  }
  hg_verify(dest, sha256 = if (!is.na(s$sha256)) s$sha256, md5 = if (!is.na(s$md5)) s$md5, bytes = as.numeric(s$bytes))
  if (!verified) warning(source_id, ": ", s$file_name, " restored without a registered checksum (", s$verification, ")")
  attr(dest, "record") <- hg_acquisition_record(source_id, s$snapshot_id, dest, s$drive_path, s$query, if (verified) "frozen_verified" else "frozen_unverified",
                                                ifelse(is.na(s$md5), NA, paste0("md5:", s$md5)), s$verification)
  dest
}

# Refresh: retrieve new data intentionally and register it as a candidate snapshot
hg_acquire_refresh <- function(ctx, source_id, ..., values = list()) {
  src <- hg_sources(ctx$cfg$root); r <- src[src$source_id == source_id, ]
  if (nrow(r) != 1) stop("Unknown source ", source_id)
  p <- r$params[[1]]
  fill <- function(x) { for (k in names(values)) x <- gsub(paste0("{", k, "}"), values[[k]], x, fixed = TRUE); x }
  stamp <- format(Sys.time(), "%Y%m%dT%H%M%SZ", tz = "UTC")
  dir <- file.path(ctx$paths$cache, source_id, paste0("refresh_", stamp))
  dest <- switch(r$adapter,
    http = hg_fetch_http(fill(p$url), file.path(dir, basename(sub("\\?.*$", "", fill(p$url)))), lapply(p$query %||% list(), fill)),
    arcgis = hg_fetch_arcgis(p$url, file.path(dir, paste0(source_id, if (p$format == "geojson") ".geojson" else ".csv")), fill(p$where), format = p$format),
    socrata = hg_fetch_socrata(p$url, file.path(dir, paste0(source_id, ".csv")), select = p$select %||% "*, :id as soda_row_id", page_size = p$page_size, ...),
    git = lapply(p$paths, function(f) hg_fetch_git(p$repository, p$commit, f, file.path(dir, basename(f)))),
    index = {
      l <- hg_resolve_links(p$url, p$pattern, p$label_pattern)
      if (!nrow(l)) stop("No matching links at ", p$url)
      hg_fetch_http(fill(l$url[1]), file.path(dir, basename(l$url[1])))
    },
    amadeus = {
      d <- suppressWarnings(utils::packageDescription("amadeus")); sha <- if (is.list(d)) d$RemoteSha
      if (!identical(sha, ctx$cfg$universal$runtime$amadeus_commit)) stop("Installed amadeus (", sha %||% "unknown", ") is not the pinned commit")
      do.call(getExportedValue("amadeus", p[["function"]]), c(utils::modifyList(p[setdiff(names(p), "function")], values),
              list(directory_to_save = dir, acknowledgement = TRUE, hash = FALSE)))
      list.files(dir, pattern = "\\.(csv|zip|txt)$", recursive = TRUE, full.names = TRUE)
    },
    stop(source_id, ": adapter '", r$adapter, "' has no automated refresh (", r$provenance_status, ")"))
  items <- if (is.list(dest)) dest else if (length(dest) == 1) list(dest) else as.list(dest)
  files <- as.character(unlist(items))
  rec <- do.call(rbind, lapply(items, function(f) hg_acquisition_record(source_id, paste0(source_id, ":", stamp, ":", basename(f)), as.character(f),
                                                                       attr(f, "url") %||% r$endpoint_or_location, attr(f, "query") %||% NA, "refreshed_candidate")))
  reg <- data.frame(source_id = source_id, snapshot_id = rec$request_id, file_name = basename(files), bytes = rec$bytes, sha256 = rec$sha256, md5 = hg_md5(files),
                    drive_path = NA, drive_file_id = NA, drive_modified_utc = NA, query = rec$query, verification = "sha256_computed_at_refresh", status = "candidate",
                    note = paste0("refresh ", stamp, " | ", vapply(files, hg_schema_signature, "")))
  local <- file.path(ctx$paths$manifests, "source_snapshots_local.csv"); ex <- file.exists(local)
  utils::write.table(reg, local, sep = ",", row.names = FALSE, col.names = !ex, append = ex, qmethod = "double")
  message(source_id, ": refreshed ", length(files), " file(s); registered as candidate snapshots")
  attr(files, "record") <- rec
  files
}

hg_acquire <- function(ctx, source_id, mode = c("frozen", "refresh"), ...) {
  switch(match.arg(mode), frozen = hg_acquire_frozen(ctx, source_id, ...), refresh = hg_acquire_refresh(ctx, source_id, ...))
}

# ==== Source status ====
hg_source_status <- function(ctx) {
  src <- hg_sources(ctx$cfg$root); snap <- hg_snapshots(ctx, include_local = FALSE)
  do.call(rbind, lapply(seq_len(nrow(src)), function(i) {
    id <- src$source_id[i]; s <- snap[snap$source_id == id & snap$status == "frozen_reference", , drop = FALSE]; ok <- !is.na(s$sha256) | !is.na(s$md5)
    data.frame(source_id = id, dataset = src$dataset[i], adapter = src$adapter[i], provenance_status = src$provenance_status[i],
               frozen_snapshots = nrow(s), checksummed = sum(ok),
               authoritative_snapshots = sum(snap$source_id == id & snap$status %in% c("authoritative_snapshot", "mirror_snapshot") & !is.na(snap$sha256)),
               frozen_reproduction = if (!nrow(s)) "unavailable: no registered snapshot" else if (all(ok)) "available" else "partial: checksum pending",
               refresh = if (src$adapter[i] %in% c("http", "arcgis", "socrata", "git", "index")) "automated" else src$adapter[i], stringsAsFactors = FALSE)
  }))
}
