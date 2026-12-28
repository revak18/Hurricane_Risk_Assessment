# Requires hg_core.R to be sourced first (uses hg_clean_names, hg_schema, hg_conform, hg_transform)

hg_read <- function(path, schema = NULL, layer = NULL, ...) {
  x <- if (tolower(tools::file_ext(path)) %in% c("gpkg", "geojson", "json", "shp"))
    do.call(sf::st_read, c(list(path, quiet = TRUE, stringsAsFactors = FALSE), if (!is.null(layer)) list(layer = layer), list(...)))
  else as.data.frame(readr::read_csv(path, col_types = readr::cols(.default = "c"), na = "", progress = FALSE, ...))
  if (!inherits(x, "sf")) names(x) <- hg_clean_names(names(x))
  if (is.character(schema)) schema <- hg_schema(schema)
  if (!is.null(schema)) x <- hg_conform(x, schema)
  x
}

hg_points <- function(x, lon = "longitude", lat = "latitude", crs = 4326) sf::st_as_sf(x, coords = c(lon, lat), crs = crs, remove = FALSE)

hg_county_join <- function(x, counties, crs, target = NULL, boundary_recovery = TRUE) {
  xp <- hg_transform(x, crs); cp <- hg_transform(counties, crs)
  hits <- sf::st_intersects(xp, cp)
  collapse <- function(f) vapply(hits, function(i) if (length(i)) paste(sort(unique(as.character(cp[[f]][i]))), collapse = ";") else NA_character_, "")
  x$county_geoids <- collapse("GEOID"); x$census_counties <- collapse("NAME"); x$county_count <- lengths(hits)
  single <- vapply(sf::st_within(xp, cp), function(i) if (length(i) == 1) i else NA_integer_, 1L)
  rec <- is.na(single) & lengths(hits) == 1
  if (boundary_recovery && any(rec)) single[rec] <- unlist(hits[rec])
  x$county_geoid <- as.character(cp$GEOID[single]); x$census_county <- as.character(cp$NAME[single])
  x$state_fips <- substr(x$county_geoid, 1, 2)
  if (!is.null(target)) x$intersects_target <- vapply(hits, function(i) any(cp$GEOID[i] %in% target), logical(1))
  x
}
