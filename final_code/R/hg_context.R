# Context-adjusted factors, separate from cached consequence/release targets.
# Six yes/no factors. On site (REGISTRY_ID): RMP (SRC17), major/POTW wastewater (SRC16).
# Within 1 km in the configured projected CRS (includes on-site): Superfund & brownfields (SRC16),
#   hospitals (SRC14), mines (SRC06). Substations are left out: SRC13 has no Texas or Louisiana records.
# All are recent snapshots: they do not show activity or status at the time of a storm.
# Requires: readr, sf, RANN; hg_core.R (%||%, hg_lgl, hg_num, hg_coords); hg_scoring.R (hg_history_bounds, hg_priority);
#   hg_certification.R (hg_assignment_graph, hg_storm_states, hg_certify_storm);
#   hg_turnover.R (hg_turnover); hg_verification.R (hg_replay_turnover); hg_sensitivity.R (hg_monte_carlo, hg_combine)

.hg_context_flags <- paste0(c("rmp", "wastewater", "superfund", "brownfields", "hospitals", "mines"), "_flag")

.hg_chk_ready <- function(ready) {
  if (!is.character(ready) || length(ready) != 1L || is.na(ready) || !nzchar(ready)) stop("ready must name one column")
}

.hg_chk_ids <- function(x, label) {
  ids <- trimws(as.character(x))
  if (anyNA(ids) || any(ids == "") || anyDuplicated(ids)) stop(label, " needs unique, nonmissing REGISTRY_IDs")
  ids
}

.hg_chk_flags <- function(d, fl, label) {
  if (!all(fl %in% names(d))) stop(label, " lacks: ", paste(setdiff(fl, names(d)), collapse = ", "))
  if (!all(vapply(d[fl], function(v) (is.numeric(v) || is.logical(v)) && !anyNA(v) && all(v %in% 0:1), logical(1))))
    stop(label, " flags must be numeric/logical binary (0/1) with no NAs")
}

.hg_xy <- function(lat, lon, from, crs) {
  if (length(lat) != length(lon)) stop("Latitude and longitude lengths differ")
  z <- hg_coords(lat, lon); ok <- which(z$valid_coordinates)
  xy <- if (length(ok)) unname(sf::sf_project(
    sf::st_crs(from), sf::st_crs(crs), cbind(z$longitude[ok], z$latitude[ok]),
    keep = TRUE, warn = FALSE, authority_compliant = FALSE
  )) else matrix(numeric(), 0, 2)
  keep <- is.finite(xy[, 1]) & is.finite(xy[, 2])
  list(xy = xy[keep, , drop = FALSE], row = ok[keep], dropped = length(lat) - sum(keep))
}

.hg_align_context <- function(context, consequence, env) {
  key <- function(d, storm = "target_storm") {
    if (!all(c(storm, "REGISTRY_ID") %in% names(d))) stop("Missing facility-storm key columns")
    s <- trimws(as.character(d[[storm]])); id <- trimws(as.character(d$REGISTRY_ID))
    if (anyNA(s) || anyNA(id) || any(s == "") || any(id == "")) stop("Missing facility-storm keys")
    k <- paste(s, id, sep = "\r"); if (anyDuplicated(k)) stop("Duplicate facility-storm keys"); k
  }
  for (nm in c("context", "consequence")) {
    d <- if (nm == "context") context else consequence
    if (!all(c("formulation", "nominal_rank") %in% names(d)) || anyNA(d$formulation) || !all(d$formulation == nm))
      stop(nm, " must contain only its named formulation and nominal_rank")
    if (!is.numeric(d$nominal_rank) || any(!is.finite(d$nominal_rank))) stop("Invalid nominal_rank in ", nm)
  }
  kc <- key(context); kb <- key(consequence)
  if (length(kc) != length(kb) || !setequal(kc, kb)) stop("The two scores cover different facilities")
  b <- consequence[match(kc, kb), , drop = FALSE]
  for (nm in c("weighting", "beta")) {
    present <- c(nm %in% names(context), nm %in% names(b))
    if (any(present) && !all(present)) stop("Both score tables must include ", nm)
    if (all(present)) {
      x <- as.character(context[[nm]]); y <- as.character(b[[nm]])
      if (anyNA(x) || anyNA(y) || any(x != y)) stop("The two scores use different or missing ", nm)
    }
  }
  for (i in split(seq_len(nrow(context)), as.character(context$target_storm))) {
    n <- length(i)
    if (!all(sort(context$nominal_rank[i]) == seq_len(n)) || !all(sort(b$nominal_rank[i]) == seq_len(n)))
      stop("Nominal ranks must be permutations of 1:n within each storm")
  }
  m <- match(kc, key(env, "storm_id")); if (anyNA(m)) stop("Context facilities are missing from env")
  e <- env[m, , drop = FALSE]
  .hg_chk_flags(e, .hg_context_flags, "env")
  if (!"context_count" %in% names(e) || !is.numeric(e$context_count) ||
      any(!is.finite(e$context_count)) || any(e$context_count != rowSums(e[.hg_context_flags])))
    stop("env context_count must equal the sum of its factor flags")
  list(b = b, e = e)
}

# Unique REGISTRY_IDs with an RMP program token. Inspect schemas; never choose an ambiguous member silently.
hg_rmp_ids <- function(zip_path, member = NULL) {
  if (length(zip_path) != 1L || is.na(zip_path) || !file.exists(zip_path)) stop("Expected one existing FRS ZIP")
  csvs <- grep("\\.csv$", utils::unzip(zip_path, list = TRUE)$Name, value = TRUE, ignore.case = TRUE)
  if (!length(csvs)) stop("No CSV found inside ", basename(zip_path))
  if (!is.null(member)) {
    if (length(member) != 1L || is.na(member) || !member %in% csvs) stop("member must name one CSV inside the ZIP")
    csvs <- member
  }
  columns <- function(m) {
    con <- unz(zip_path, m); on.exit(try(close(con), silent = TRUE), add = TRUE)
    h <- names(readr::read_csv(con, n_max = 0, name_repair = "minimal", show_col_types = FALSE, progress = FALSE))
    u <- toupper(trimws(sub("^\ufeff", "", h)))
    id <- which(u == "REGISTRY_ID"); pg <- which(u %in% c("PGM_SYS_ACRNM", "PGM_SYS_ACRNMS"))
    if (length(id) == 1L && length(pg) == 1L) c(id = h[id], program = h[pg]) else NULL
  }
  schemas <- lapply(csvs, columns); valid <- which(!vapply(schemas, is.null, logical(1)))
  if (!length(valid)) stop("No CSV has REGISTRY_ID and PGM_SYS_ACRNM(S)")
  if (length(valid) > 1L) stop("Multiple compatible CSVs; specify member: ", paste(csvs[valid], collapse = ", "))

  cols <- schemas[[valid[1L]]]; types <- stats::setNames(rep(list(readr::col_character()), length(cols)), unname(cols))
  con <- unz(zip_path, csvs[valid[1L]]); on.exit(try(close(con), silent = TRUE), add = TRUE)
  x <- readr::read_csv(con, col_types = do.call(readr::cols_only, types), show_col_types = FALSE, progress = FALSE)
  if (nrow(probs <- readr::problems(x))) stop("FRS CSV reported ", nrow(probs), " parsing problem(s) in ", csvs[valid[1L]])

  ids <- trimws(x[[cols[["id"]]]]); pgm <- toupper(trimws(x[[cols[["program"]]]]))
  rmp <- !is.na(pgm) & grepl("(^|[,;[:space:]])RMP($|[,;[:space:]])", pgm)
  if (any(rmp & (is.na(ids) | ids == ""))) stop("RMP-linked rows have missing REGISTRY_IDs")
  sort(unique(ids[rmp]), method = "radix")
}

hg_near <- function(fac_xy, layer_xy, radius_m = 1000) {
  if (!is.numeric(radius_m) || length(radius_m) != 1L || !is.finite(radius_m) || radius_m < 0)
    stop("radius_m must be one finite, non-negative number")
  if (!nrow(layer_xy)) stop("Empty layer: missing data cannot be scored as absence")
  if (!nrow(fac_xy)) return(integer())
  as.integer(RANN::nn2(layer_xy, fac_xy, k = 1)$nn.dists[, 1] <= radius_m)
}

hg_program_points <- function(frs, program) {
  if (length(miss <- setdiff(c("PGM_SYS_ACRNMS", "LATITUDE83", "LONGITUDE83"), names(frs))))
    stop("program_frs lacks: ", paste(miss, collapse = ", "))
  k <- grepl(paste0("(^|,)\\s*", program, ":"), toupper(ifelse(is.na(frs$PGM_SYS_ACRNMS), "", frs$PGM_SYS_ACRNMS)))
  data.frame(latitude = frs$LATITUDE83[k], longitude = frs$LONGITUDE83[k])
}

hg_mine_points <- function(zip_path, status = c("PRODUCER", "PAST PRODUCER", "PLANT")) {
  m <- grep("mrds\\.csv$", utils::unzip(zip_path, list = TRUE)$Name, value = TRUE, ignore.case = TRUE)
  if (length(m) != 1L) stop("Expected one mrds.csv inside ", basename(zip_path))
  con <- unz(zip_path, m); on.exit(try(close(con), silent = TRUE), add = TRUE)
  x <- readr::read_csv(con, col_types = readr::cols(.default = "c"), show_col_types = FALSE, progress = FALSE)
  if (nrow(p <- readr::problems(x))) stop("mrds.csv reported ", nrow(p), " parsing problem(s)")
  x <- as.data.frame(x)
  if (length(miss <- setdiff(c("latitude", "longitude", "dev_stat"), names(x)))) stop("mrds.csv lacks: ", paste(miss, collapse = ", "))
  status <- toupper(trimws(as.character(status)))
  x[toupper(trimws(x$dev_stat)) %in% status, c("latitude", "longitude")]
}

hg_geojson_points <- function(path, keep = NULL) {
  x <- sf::st_read(path, quiet = TRUE, stringsAsFactors = FALSE)
  if (!is.null(keep)) {
    j <- which(toupper(names(x)) == toupper(keep[[1]])); if (length(j) != 1L) stop(basename(path), " lacks column ", keep[[1]])
    x <- x[toupper(trimws(x[[j]])) %in% toupper(keep[[2]]), ]
  }
  x <- x[!sf::st_is_empty(x), ]; if (!nrow(x)) stop("No usable records in ", basename(path))
  if (any(!as.character(sf::st_geometry_type(x)) %in% c("POINT", "MULTIPOINT")))
    stop(basename(path), " must contain POINT or MULTIPOINT geometries")
  xy <- sf::st_coordinates(sf::st_transform(sf::st_geometry(x), 4326))
  data.frame(latitude = xy[, 2], longitude = xy[, 1])
}

# One row per registry facility with a 0/1 flag for each factor. Empty layers or missing facility coords stop the run.
# Hospital, Superfund and brownfield points stop at the state line, so sites just across a border are missed.
# Only the mines file is national. program_frs coordinates must use point_crs.
hg_frs_context <- function(frs, rmp_zip, member = NULL, layers, radius_m = 1000, point_crs = 4269, crs = 5070, program_frs = frs) {
  if (length(miss <- setdiff(c("REGISTRY_ID", "INTEREST_TYPES", "LATITUDE83", "LONGITUDE83"), names(frs))))
    stop("frs lacks: ", paste(miss, collapse = ", "))
  if (!is.numeric(radius_m) || length(radius_m) != 1L || !is.finite(radius_m) || radius_m < 0)
    stop("radius_m must be one finite, non-negative number")
  target <- sf::st_crs(crs)
  if (is.na(target) || !isFALSE(sf::st_is_longlat(target)) || !isTRUE(target$units_gdal %in% c("metre", "meter", "metres", "meters")))
    stop("crs must be a projected CRS with metre units")

  required <- c("hospitals", "mines"); nm <- names(layers)
  if (!is.list(layers) || length(layers) != length(required) || is.null(nm) ||
      anyNA(nm) || any(!nzchar(nm)) || anyDuplicated(nm) || !setequal(nm, required))
    stop("layers must contain exactly: ", paste(required, collapse = ", "))
  layers <- layers[required]

  ids <- .hg_chk_ids(frs$REGISTRY_ID, "frs"); rmp <- hg_rmp_ids(rmp_zip, member)
  ww <- grepl("(^|,)\\s*(ICIS-NPDES MAJOR|POTW)\\s*(,|$)", toupper(ifelse(is.na(frs$INTEREST_TYPES), "", frs$INTEREST_TYPES)))
  flags <- data.frame(rmp_flag = as.integer(ids %in% rmp), wastewater_flag = as.integer(ww))
  info <- data.frame(factor = c("rmp", "wastewater"), rule = "on site", source_count = c(length(rmp), sum(ww)),
                     source_unit = c("registry_ids", "flagged_facilities"), without_coordinates = NA_integer_, stringsAsFactors = FALSE)

  layers <- c(list(superfund = hg_program_points(program_frs, "SEMS"), brownfields = hg_program_points(program_frs, "ACRES")), layers)
  fac <- .hg_xy(frs$LATITUDE83, frs$LONGITUDE83, point_crs, crs)
  if (fac$dropped) stop(fac$dropped, " facilities lack usable coordinates; proximity cannot be scored as absence")
  for (n in names(layers)) {
    z <- layers[[n]]
    if (!is.data.frame(z) || !all(c("latitude", "longitude") %in% names(z))) stop(n, " layer needs latitude and longitude columns")
    l <- .hg_xy(z$latitude, z$longitude, if (n %in% c("superfund", "brownfields")) point_crs else 4326, crs)
    if (!nrow(l$xy)) stop(n, " layer has no usable points; missing data cannot be scored as absence")
    if (l$dropped) warning(n, ": dropped ", l$dropped, " source points with unusable coordinates")
    flags[[paste0(n, "_flag")]] <- hg_near(fac$xy, l$xy, radius_m)
    info <- rbind(info, data.frame(factor = n, rule = paste("within", radius_m, "m (projected CRS)"), source_count = nrow(z),
                                   source_unit = "coordinate_rows", without_coordinates = l$dropped, stringsAsFactors = FALSE))
  }
  info$facilities_flagged <- unname(colSums(flags))
  info$pct_flagged <- if (length(ids)) round(100 * info$facilities_flagged / length(ids), 2) else NA_real_
  list(data = data.frame(REGISTRY_ID = ids, flags, context_count = as.numeric(rowSums(flags)), stringsAsFactors = FALSE), summary = info)
}

# Attach flags and rank within ready facilities of each storm; singletons stored as 0/1.
hg_attach_context <- function(facility_env, frs_context, ready = "rain_complete", unmatched = c("error", "zero")) {
  unmatched <- match.arg(unmatched); .hg_chk_ready(ready)
  if (!all(c("REGISTRY_ID", "storm_id", ready) %in% names(facility_env))) stop("facility_env lacks REGISTRY_ID, storm_id or ", ready)
  ctx <- frs_context$data; fl <- .hg_context_flags
  if (!all(c("REGISTRY_ID", "context_count") %in% names(ctx))) stop("Context table lacks required columns")
  ids <- .hg_chk_ids(ctx$REGISTRY_ID, "Context table"); .hg_chk_flags(ctx, fl, "Context table")
  if (!is.numeric(ctx$context_count) || any(!is.finite(ctx$context_count) | ctx$context_count < 0)) stop("context_count must be finite, non-negative numeric")
  if (any(ctx$context_count != rowSums(ctx[fl]))) stop("context_count is not the sum of the flags")

  idx <- match(trimws(as.character(facility_env$REGISTRY_ID)), ids); missing <- is.na(idx)
  if (any(missing) && unmatched == "error") stop(sum(missing), " facility_env rows have no context match")

  out <- facility_env; out$context_matched <- !missing
  for (n in fl) { out[[n]] <- as.integer(ctx[[n]][idx]); out[[n]][missing] <- 0L }
  out$context_count <- as.numeric(ctx$context_count[idx]); out$context_count[missing] <- 0
  out$context_rank <- out$context_num <- out$context_den <- rep(NA_real_, nrow(out))

  is_ready <- hg_lgl(out[[ready]]) %in% TRUE; storm <- as.character(out$storm_id)
  if (any(is_ready & (is.na(storm) | trimws(storm) == ""))) stop("Ready rows have missing storm_id")
  for (k in split(which(is_ready), storm[is_ready])) {
    num <- rank(out$context_count[k], ties.method = "min") - 1; den <- max(1, length(k) - 1)
    out$context_num[k] <- num; out$context_den[k] <- den; out$context_rank[k] <- num / den
  }
  out
}

# Five equal components: wind, rain, population, TRI and context. Singletons are skipped.
# rule "rank" (main score): context is the within-storm rank of the factor count.
# rule "share" (sensitivity check): context is the plain share of the factors present.
hg_context_score <- function(env, ready = "rain_complete", rule = c("rank", "share")) {
  rule <- match.arg(rule); .hg_chk_ready(ready); nf <- length(.hg_context_flags)
  req <- c("storm_id", "REGISTRY_ID", ready, "vmax_sust", "total_rain_mm", "population_1km",
           "tri_reporter_matched", "min_km", "context_count", "context_num", "context_den")
  if (length(miss <- setdiff(req, names(env)))) stop("env lacks: ", paste(miss, collapse = ", "))

  d <- env[hg_lgl(env[[ready]]) %in% TRUE, , drop = FALSE]
  storm <- as.character(d$storm_id); ids <- trimws(as.character(d$REGISTRY_ID))
  if (anyNA(storm) || any(trimws(storm) == "") || anyNA(ids) || any(ids == "")) stop("Ready rows need nonmissing storm_id and REGISTRY_ID")
  if (anyDuplicated(data.frame(storm = storm, id = ids))) stop("Duplicate facility-storm keys in ready rows")
  d$REGISTRY_ID <- ids

  rank_num <- function(v) rank(v, ties.method = "min") - 1
  out <- do.call(rbind, lapply(split(d, storm), function(s) {
    n <- nrow(s); label <- as.character(s$storm_id[1])
    if (n < 2L) { message("Skipping ", label, ": percent ranks need at least two facilities"); return(NULL) }
    a <- lapply(s[c("vmax_sust", "total_rain_mm", "population_1km")], hg_num)
    if (any(vapply(a, function(v) any(!is.finite(v)), logical(1)))) stop("Non-finite environmental inputs in storm ", label)
    cc <- hg_lgl(s$tri_reporter_matched); if (anyNA(cc)) stop("Missing or invalid TRI flag in storm ", label); cc <- as.integer(cc)
    v <- s$context_count; ctx <- s$context_num; cd <- s$context_den
    if (!is.numeric(v) || any(!is.finite(v) | v < 0)) stop("Invalid context_count in storm ", label)
    if (!is.numeric(ctx) || !is.numeric(cd) || any(!is.finite(ctx) | ctx < 0 | ctx > n - 1 | ctx != round(ctx)) || any(!is.finite(cd) | cd != n - 1))
      stop("Invalid context numerator/denominator in storm ", label)
    if (any(ctx != rank_num(v))) stop("Stale context ranks in storm ", label, "; rerun hg_attach_context")

    w <- rank_num(a[[1]]); r <- rank_num(a[[2]]); p <- rank_num(a[[3]])
    den <- n - 1; num <- w + r + p + cc * den + ctx; e_den <- 5 * den
    if (rule == "share") {
      if (any(v != round(v) | v > nf)) stop("context_count must be a whole number from 0 to ", nf, " in storm ", label)
      num <- nf * (w + r + p + cc * den) + v * den; e_den <- 5 * nf * den; ctx <- v; cd <- rep(nf, n)
    }
    data.frame(target_storm = s$storm_id, REGISTRY_ID = s$REGISTRY_ID, formulation = "context",
               W = w / den, R = r / den, C = cc, P = p / den, context_rule = rule, context_rank = ctx / cd, context_num = ctx, context_den = cd,
               w_num = w, r_num = r, p_num = p, rank_den = den, E_num = num, E_den = e_den, E = num / e_den,
               min_km = hg_num(s$min_km), stringsAsFactors = FALSE)
  }))
  if (is.null(out)) { message("No scoreable facilities for the requested storm(s)"); return(NULL) }
  rownames(out) <- NULL; out
}

# Exact certification and turnover of the context-adjusted score, primary history weighting only (beta = 1, fail-fast).
hg_context_study <- function(env, contributions, cfg, log = message, rule = "rank") {
  E <- hg_context_score(env, cfg[["ready"]], rule); if (is.null(E)) return(list())
  w <- cfg[["primary"]]; ks <- unlist(cfg[["ks"]]); k <- cfg[["turnover_k"]]
  B <- hg_history_bounds(contributions, w); graph <- hg_assignment_graph(contributions)
  hg_combine(lapply(split(E, E$target_storm), function(e) {
    s <- e$target_storm[1]
    G <- if (any(graph$target_storm == s)) hg_storm_states(graph, s, cfg[["max_component_rows"]] %||% 2e7) else list()
    r <- hg_certify_storm(hg_priority(e, B, 1, w), G, w, ks)
    tu <- hg_turnover(r, k); mc <- hg_monte_carlo(r, G, k, cfg[["mc_scenarios"]], cfg[["seed"]])$summary
    replay <- hg_replay_turnover(tu, G)$agree
    if (!isTRUE(replay)) stop("Context turnover replay failed for ", s)
    turnover <- cbind(tu$result, replay_agree = replay,
                      mc[c("scenarios", "pairs", "median_sampled", "p95_sampled", "maximum_sampled", "apparent_stable")],
                      exact_minus_sampled = tu$result$exact_maximum - mc$maximum_sampled)
    log(sprintf("Context score (%s) finished %s (replay_agree = %s)", rule, s, replay))
    list(certification = r$audit, facility = r$cert[setdiff(names(r$cert), "pos")], turnover = turnover)
  }))
}

# Nominal top-k membership changes after adding context, at fixed history settings.
hg_context_compare <- function(context, consequence, env, ks = c(50, 500)) {
  if (!is.numeric(ks) || !length(ks) || any(!is.finite(ks) | ks < 1 | ks != round(ks))) stop("ks must contain positive integers")
  ks <- unique(ks); al <- .hg_align_context(context, consequence, env); b <- al$b; f <- al$e$context_count
  out <- do.call(rbind, lapply(split(seq_len(nrow(context)), as.character(context$target_storm)), function(i) {
    a <- context$nominal_rank[i]; z <- b$nominal_rank[i]
    do.call(rbind, lapply(ks, function(k) {
      new <- a <= k; old <- z <= k
      data.frame(target_storm = context$target_storm[i][1], k = k, places = sum(new), same = sum(new & old),
                 entered = sum(new & !old), exited = sum(old & !new),
                 with_context_before = sum(old & f[i] > 0), with_context_after = sum(new & f[i] > 0), stringsAsFactors = FALSE)
    }))
  }))
  if (!is.null(out)) rownames(out) <- NULL; out
}

# Per storm and factor: scored facilities with the factor, and how many are in top k before vs. after context.
hg_context_factors <- function(context, consequence, env, k = 50) {
  if (!is.numeric(k) || length(k) != 1L || !is.finite(k) || k < 1 || k != round(k)) stop("k must be a positive integer")
  fl <- .hg_context_flags; al <- .hg_align_context(context, consequence, env); b <- al$b; e <- al$e
  out <- do.call(rbind, lapply(split(seq_len(nrow(context)), as.character(context$target_storm)), function(i) do.call(rbind, lapply(fl, function(f) {
    has <- as.integer(e[[f]][i]) == 1L
    data.frame(target_storm = context$target_storm[i][1], factor = sub("_flag$", "", f), k = k, facilities = length(i),
               with_factor = sum(has), top_k_before = sum(has & b$nominal_rank[i] <= k),
               top_k_after = sum(has & context$nominal_rank[i] <= k), stringsAsFactors = FALSE)
  }))))
  if (!is.null(out)) rownames(out) <- NULL; out
}

# Does the combining rule matter? Top-k overlap of the rank rule, the share rule and the consequence score.
hg_context_rules <- function(rank, share, consequence, env, ks = c(50, 500)) {
  b <- .hg_align_context(rank, consequence, env)$b; .hg_align_context(share, consequence, env)
  key <- function(d) paste(d$target_storm, d$REGISTRY_ID, sep = "\r"); s <- share[match(key(rank), key(share)), , drop = FALSE]
  out <- do.call(rbind, lapply(split(seq_len(nrow(rank)), as.character(rank$target_storm)), function(i) do.call(rbind, lapply(unique(ks), function(k) {
    r <- rank$nominal_rank[i] <= k; h <- s$nominal_rank[i] <= k; o <- b$nominal_rank[i] <= k
    data.frame(target_storm = rank$target_storm[i][1], k = k, places = sum(r), rank_and_share = sum(r & h),
               rank_and_consequence = sum(r & o), share_and_consequence = sum(h & o), all_three = sum(r & h & o), stringsAsFactors = FALSE)
  }))))
  if (!is.null(out)) rownames(out) <- NULL; out
}
