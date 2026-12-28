# County boundaries with the boundary product identified from its schema; the product is never substituted silently
hg_counties <- function(path, state_fips, crs, layer = NULL, expected = NULL, required_product = NULL) {
  x <- if (grepl("\\.zip$", path, ignore.case = TRUE)) {
    src <- paste0("/vsizip/", path)
    if (is.null(layer)) sf::st_read(src, quiet = TRUE) else sf::st_read(src, layer = layer, quiet = TRUE)
  } else hg_read(path, layer = layer)
  keep <- names(x) != attr(x, "sf_column"); names(x)[keep] <- toupper(names(x)[keep])
  if (!all(c("STATEFP", "GEOID", "NAME") %in% names(x))) stop("County layer lacks STATEFP, GEOID or NAME")
  product <- if (any(c("AFFGEOID", "STUSPS", "STATE_NAME") %in% names(x))) "cartographic_boundary" else if (any(c("MTFCC", "FUNCSTAT", "CLASSFP") %in% names(x))) "tiger_line" else "unidentified"
  if (!is.null(required_product) && product != required_product) stop("County boundary product is ", product, "; the configured method requires ", required_product)
  x <- x[x$STATEFP %in% state_fips, c("STATEFP", "GEOID", "NAME")]
  if (!nrow(x)) stop("No counties found for state FIPS: ", paste(state_fips, collapse = ", "))
  if (!is.null(expected) && nrow(x) != expected) stop("Expected ", expected, " counties, found ", nrow(x))
  if (anyDuplicated(x$GEOID)) stop("Duplicate county GEOIDs")
  x <- hg_transform(sf::st_make_valid(x), crs)
  attr(x, "boundary_product") <- product
  message("Counties loaded: ", nrow(x), " (", product, ")")
  x
}


# Records whose county assignment depends on the boundary product; county sets are compared order-insensitively
hg_boundary_compare <- function(points, a, b, crs, id) {
  ja <- hg_county_join(points, a, crs, boundary_recovery = FALSE); jb <- hg_county_join(points, b, crs, boundary_recovery = FALSE)
  norm <- function(v) vapply(v, function(z) paste(sort(trimws(unlist(strsplit(as.character(z), ";", fixed = TRUE)))), collapse = ";"), "", USE.NAMES = FALSE)
  na <- norm(ja$county_geoids); nb <- norm(jb$county_geoids); d <- which(na != nb)
  data.frame(id = points[[id]][d], county_geoids_a = na[d], county_geoids_b = nb[d],
             product_a = rep_len(attr(a, "boundary_product") %||% NA_character_, length(d)), product_b = rep_len(attr(b, "boundary_product") %||% NA_character_, length(d)), stringsAsFactors = FALSE)
}


# Data vintages available before an event; later information is never used for a historical assessment
hg_vintage <- function(event_date, vintages = NULL, rule = c("latest_before_year", "report_year_lag"), cutover = "07-01") {
  rule <- match.arg(rule); d <- as.Date(event_date); y <- as.integer(format(d, "%Y"))
  if (rule == "latest_before_year") {
    if (is.null(vintages)) stop("latest_before_year needs vintages")
    vapply(y, function(k) { v <- as.integer(vintages[vintages < k]); if (length(v)) max(v) else NA_integer_ }, integer(1))
  } else y - ifelse(format(d, "%m-%d") >= cutover, 1L, 2L)
}


# Census block population points for one vintage; state totals are checked against the published total
hg_census_blocks <- function(path, vintage, state_total = NULL, sf1_positions = NULL, crs = 5070, point_crs = 4269) {
  if (!vintage %in% c(2000, 2010, 2020)) stop("Unsupported census vintage: ", vintage)
  tmp <- tempfile("hg_blocks_"); on.exit(unlink(tmp, recursive = TRUE), add = TRUE)
  if (vintage == 2000) {
    p <- sf1_positions
    if (!all(c("sumlev", "geocomp", "pop100", "state", "county", "tract", "block", "intptlat", "intptlon") %in% names(p))) stop("sf1_positions lacks required fields")
    x <- readLines(hg_extract(path, "geo", exdir = tmp), encoding = "latin1", warn = FALSE)
    cut <- function(v, k) substr(v, p[[k]][1], p[[k]][2])
    total <- as.numeric(cut(x[cut(x, "sumlev") == "040" & cut(x, "geocomp") == "00"], "pop100"))
    x <- x[cut(x, "sumlev") == "101" & cut(x, "geocomp") == "00"]
    co <- function(v) { v <- as.numeric(v); ifelse(abs(v) > 180, v / 1e6, v) }
    b <- data.frame(GEOID = paste0(cut(x, "state"), cut(x, "county"), cut(x, "tract"), cut(x, "block")), population = as.numeric(cut(x, "pop100")),
                    lat = co(cut(x, "intptlat")), lon = co(cut(x, "intptlon")), stringsAsFactors = FALSE)
    pts <- sf::st_as_sf(b, coords = c("lon", "lat"), crs = point_crs); method <- "SF1 internal point"
  } else if (vintage == 2010) {
    b <- sf::st_read(paste0("/vsizip/", path), quiet = TRUE)
    if (!all(c("POP10", "BLOCKID10") %in% names(b))) stop("2010 block file lacks POP10 or BLOCKID10")
    total <- sum(b$POP10); b <- sf::st_transform(b, crs)
    pts <- sf::st_sf(GEOID = b$BLOCKID10, population = b$POP10, geometry = sf::st_point_on_surface(sf::st_geometry(b))); method <- "point on block surface"
  } else {
    db <- foreign::read.dbf(hg_extract(path, "\\.dbf$", exdir = tmp), as.is = TRUE)
    if (!all(c("POP20", "GEOID20", "INTPTLAT20", "INTPTLON20") %in% names(db))) stop("2020 block file lacks population or internal point fields")
    b <- data.frame(GEOID = db$GEOID20, population = db$POP20, lat = as.numeric(db$INTPTLAT20), lon = as.numeric(db$INTPTLON20), stringsAsFactors = FALSE); total <- sum(b$population)
    pts <- sf::st_as_sf(b, coords = c("lon", "lat"), crs = point_crs); method <- "TIGER internal point"
  }
  if (anyDuplicated(pts$GEOID) || anyNA(pts$population)) stop("Census blocks have duplicate identifiers or missing population")
  if (!is.null(state_total) && (length(total) != 1 || total != state_total || sum(pts$population) != state_total)) stop("Census ", vintage, " population does not match the published state total")
  pts <- hg_transform(pts[pts$population > 0, ], crs)
  attr(pts, "vintage") <- vintage; attr(pts, "point_method") <- method
  message("Census ", vintage, " blocks: ", nrow(pts), " populated blocks (", method, ")")
  pts
}


# Population of blocks whose representative point lies within a radius (buffer polygon reproduces the original method)
hg_population_within <- function(points, blocks, radius_m, crs, method = c("buffer_polygon", "distance")) {
  p <- hg_transform(points, crs)
  if (sf::st_is_longlat(p)) stop("A projected CRS in meters is required for radius_m")
  if (sf::st_crs(blocks) != sf::st_crs(p)) blocks <- sf::st_transform(blocks, sf::st_crs(p))
  hit <- if (match.arg(method) == "buffer_polygon") sf::st_intersects(sf::st_buffer(p, radius_m), blocks) else sf::st_is_within_distance(p, blocks, radius_m)
  vapply(hit, function(i) sum(blocks$population[i]), numeric(1))
}


# CDL broad classes from configuration: scalars are single codes, pairs are inclusive code ranges
hg_cdl_classes <- function(spec) lapply(spec, function(v) unlist(lapply(v, function(z) if (length(z) == 2) seq(z[[1]], z[[2]]) else z)))


# Land-cover composition within facility buffers (CDL); background (code 0) and unclassified area lower coverage instead of being treated as a class
hg_cdl_composition <- function(facilities, raster, buffers, classes, id = "tri_facility_id") {
  r <- if (inherits(raster, "SpatRaster")) raster else terra::rast(raster)
  pts <- terra::project(terra::vect(as.data.frame(sf::st_drop_geometry(facilities)), geom = c("longitude", "latitude"), crs = "EPSG:4326"), terra::crs(r))
  lv <- c(names(classes), "other_or_unknown"); cell <- abs(prod(terra::res(r)))
  grp <- function(code) { g <- rep("other_or_unknown", length(code)); for (k in names(classes)) g[code %in% classes[[k]]] <- k; g }
  out <- list(); cls <- list()
  for (radius in buffers) {
    e <- terra::extract(r, terra::buffer(pts, width = radius), exact = TRUE)
    val <- setdiff(names(e), c("ID", "fraction", "weight", "cell"))[1]
    if (!is.numeric(e[[val]])) stop("CDL values are not numeric codes; remove the raster's category table before extraction")
    e <- data.frame(ID = e$ID, code = as.integer(e[[val]]), w = if ("fraction" %in% names(e)) e$fraction else 1)
    e <- e[!is.na(e$code) & e$code != 0, ]; e$group <- grp(e$code)   # CDL 0 is background (no data): lowers coverage, not a class
    by_id <- split(e, factor(e$ID, levels = seq_along(pts)))
    for (i in seq_along(pts)) {
      v <- by_id[[i]]; tot <- sum(v$w)
      sh <- stats::setNames(rep(0, length(lv)), lv); dom_code <- NA_integer_; dom_group <- NA_character_
      if (nrow(v) && tot > 0) {
        cs <- stats::aggregate(w ~ code + group, v, sum); gs <- stats::aggregate(w ~ group, v, sum)
        sh[gs$group] <- gs$w / tot; dom_code <- cs$code[which.max(cs$w)]; dom_group <- gs$group[which.max(gs$w)]
        cls[[length(cls) + 1L]] <- data.frame(id = facilities[[id]][i], buffer_m = radius, cdl_code = cs$code, broad_class = cs$group, pixel_weight = cs$w, share = cs$w / tot)
      }
      out[[length(out) + 1L]] <- data.frame(id = facilities[[id]][i], buffer_m = radius, cdl_coverage_percent = round(min(100, 100 * tot * cell / (pi * radius^2)), 4),
                                            dominant_cdl_code = dom_code, dominant_broad_class = dom_group, t(sh), check.names = FALSE)
    }
  }
  f <- do.call(rbind, out); names(f)[names(f) == "id"] <- id
  names(f)[names(f) %in% lv] <- paste0(sub("other_or_unknown", "other_unknown", names(f)[names(f) %in% lv]), "_share")
  f$broad_share_sum <- rowSums(f[grep("_share$", names(f))])
  if (all(c("cropland_share", "pasture_hay_share") %in% names(f))) f$agriculture_share <- f$cropland_share + f$pasture_hay_share
  if (any(f$cdl_coverage_percent < 99)) warning(sum(f$cdl_coverage_percent < 99), " facility buffers have less than 99 percent CDL coverage")
  message("CDL composition: ", nrow(f), " facility buffers")
  list(features = f, classes = do.call(rbind, cls))
}


# PRISM daily precipitation through the prism package; files are acquisition outputs, not scientific inputs to edit
hg_prism_files <- function(dates, dir, resolution = "4km") {
  dates <- sort(unique(as.Date(dates))); old <- getOption("prism.path"); on.exit(options(prism.path = old), add = TRUE)
  prism::prism_set_dl_dir(dir)
  prism::get_prism_dailys(type = "ppt", dates = dates, resolution = resolution, keepZip = TRUE)
  pd <- prism::prism_archive_subset("ppt", "daily", dates = as.character(dates), resolution = resolution)
  got <- prism::pd_get_date(pd)
  if (!setequal(got, as.character(dates))) stop("PRISM archive lacks requested dates")
  prism::pd_to_file(pd)[match(as.character(dates), got)]
}


# PRISM daily grids from archived provider files (one zip per day); the grid inside each zip is read in place
hg_prism_snapshot <- function(dates, dir, pattern = "prism_%s.zip") {
  dates <- as.Date(dates); if (anyDuplicated(dates)) stop("Duplicate PRISM dates requested")
  f <- file.path(dir, sprintf(pattern, format(dates, "%Y%m%d")))
  if (any(miss <- !file.exists(f))) stop("PRISM archive lacks ", sum(miss), " date(s): ", paste(format(dates[miss]), collapse = ", "))
  vapply(f, function(z) { b <- grep("\\.bil$", utils::unzip(z, list = TRUE)$Name, value = TRUE); if (length(b) != 1) stop(basename(z), ": expected one .bil grid"); paste0("/vsizip/", z, "/", b) }, "", USE.NAMES = FALSE)
}


# Storm-period rainfall at facilities: total and maximum daily values; incomplete days stay missing
hg_rainfall <- function(points, files, ids) {
  if (length(ids) != nrow(points)) stop("ids must match the number of points")
  r <- terra::rast(files)
  v <- as.matrix(terra::extract(r, terra::project(terra::vect(sf::st_transform(points, 4326)), terra::crs(r)))[, -1, drop = FALSE])
  data.frame(id = ids, total_rain_mm = rowSums(v), max_daily_rain_mm = apply(v, 1, max), complete = stats::complete.cases(v), days = ncol(v), stringsAsFactors = FALSE)
}


# FEMA effective flood-zone designation at facilities (susceptibility, not observed storm flooding); one row per facility-zone pair, SFHA first where zones overlap
hg_flood_zones <- function(points, zones, ids, effective_note = "effective NFHL at acquisition date") {
  keep <- names(zones) != attr(zones, "sf_column"); names(zones)[keep] <- toupper(names(zones)[keep])
  if (!all(c("FLD_ZONE", "SFHA_TF") %in% names(zones))) stop("Flood layer lacks FLD_ZONE or SFHA_TF")
  p <- sf::st_transform(points, sf::st_crs(zones)); p$id <- ids
  j <- unique(sf::st_drop_geometry(sf::st_join(p["id"], sf::st_make_valid(zones[c("FLD_ZONE", "SFHA_TF")]), left = TRUE)))
  j$multiple_zones <- as.character(j$id) %in% names(which(table(j$id) > 1))
  j <- j[order(match(j$id, ids), !(j$SFHA_TF %in% "T"), j$FLD_ZONE), ]; rownames(j) <- NULL
  j$zone_mapped <- !is.na(j$FLD_ZONE); j$flood_measure <- "regulatory susceptibility"; j$temporal_basis <- effective_note
  j
}


# Raster crop to a projected region plus margin (meters, applied in the region's CRS), keeping the source resolution
hg_raster_crop <- function(raster, region, margin_m = 0) {
  r <- if (inherits(raster, "SpatRaster")) raster else terra::rast(raster)
  if (margin_m > 0 && sf::st_is_longlat(region)) stop("margin_m needs a projected region CRS")
  terra::crop(r, terra::vect(sf::st_transform(sf::st_buffer(sf::st_union(region), margin_m), terra::crs(r))), snap = "out")
}
