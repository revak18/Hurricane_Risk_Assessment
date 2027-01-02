# Context-adjusted factors, separate from cached consequence/release targets.
# Step 1: RMP linkage in the SRC17 FRS snapshot; not verified activity or historical status.
# Requires: readr; hg_core.R (%||%, hg_lgl, hg_num); hg_scoring.R (hg_history_bounds, hg_priority);
#   hg_certification.R (hg_assignment_graph, hg_storm_states, hg_certify_storm);
#   hg_turnover.R (hg_turnover); hg_verification.R (hg_replay_turnover); hg_sensitivity.R (hg_monte_carlo, hg_combine)

.hg_chk_ready <- function(ready) {
  if (!is.character(ready) || length(ready) != 1L || is.na(ready) || !nzchar(ready)) stop("ready must name one column")
}

.hg_chk_ids <- function(x, label) {
  ids <- trimws(as.character(x))
  if (anyNA(ids) || any(ids == "") || anyDuplicated(ids)) stop(label, " needs unique, nonmissing REGISTRY_IDs")
  ids
}

# Unique REGISTRY_IDs with an RMP program token. Inspect schemas; never choose an ambiguous member silently.
hg_rmp_ids <- function(zip_path, member = NULL) {
  if (length(zip_path) != 1L || is.na(zip_path) || !file.exists(zip_path)) stop("Expected one existing FRS ZIP")
  csvs <- utils::unzip(zip_path, list = TRUE)$Name
  csvs <- csvs[grepl("\\.csv$", csvs, ignore.case = TRUE)]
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
    if (length(id) != 1L || length(pg) != 1L) return(NULL)
    c(id = h[id], program = h[pg])
  }

  schemas <- lapply(csvs, columns); valid <- which(!vapply(schemas, is.null, logical(1)))
  if (!length(valid)) stop("No CSV has REGISTRY_ID and PGM_SYS_ACRNM(S)")
  if (length(valid) > 1L) stop("Multiple compatible CSVs; specify member: ", paste(csvs[valid], collapse = ", "))

  j <- valid[1L]; cols <- schemas[[j]]
  types <- stats::setNames(rep(list(readr::col_character()), length(cols)), unname(cols))
  con <- unz(zip_path, csvs[j]); on.exit(try(close(con), silent = TRUE), add = TRUE)
  x <- readr::read_csv(con, col_types = do.call(readr::cols_only, types), show_col_types = FALSE, progress = FALSE)
  probs <- readr::problems(x)
  if (nrow(probs)) stop("FRS CSV reported ", nrow(probs), " parsing problem(s) in ", csvs[j])

  ids <- trimws(x[[cols[["id"]]]]); pgm <- toupper(trimws(x[[cols[["program"]]]]))
  rmp <- !is.na(pgm) & grepl("(^|[,;[:space:]])RMP($|[,;[:space:]])", pgm)
  if (any(rmp & (is.na(ids) | ids == ""))) stop("RMP-linked rows have missing REGISTRY_IDs")
  sort(unique(ids[rmp]), method = "radix")
}

# One row per registry facility; zero means no RMP token found in the selected snapshot member.
hg_frs_context <- function(frs, rmp_zip, member = NULL) {
  if (!"REGISTRY_ID" %in% names(frs)) stop("frs lacks REGISTRY_ID")
  ids <- .hg_chk_ids(frs$REGISTRY_ID, "frs")
  rmp <- hg_rmp_ids(rmp_zip, member); flag <- as.integer(ids %in% rmp)
  list(
    data = data.frame(REGISTRY_ID = ids, rmp_flag = flag, context_count = as.numeric(flag), stringsAsFactors = FALSE),
    summary = data.frame(n_facilities = length(ids), n_rmp_in_file = length(rmp), n_rmp_matched = sum(flag),
                         pct_rmp = if (length(ids)) round(100 * mean(flag), 2) else NA_real_)
  )
}

# Attach flags and rank within ready facilities of each storm; singletons stored as 0/1.
hg_attach_context <- function(facility_env, frs_context, ready = "rain_complete", unmatched = c("error", "zero")) {
  unmatched <- match.arg(unmatched); .hg_chk_ready(ready)
  if (!all(c("REGISTRY_ID", "storm_id", ready) %in% names(facility_env))) stop("facility_env lacks REGISTRY_ID, storm_id or ", ready)
  ctx <- frs_context$data
  if (!all(c("REGISTRY_ID", "rmp_flag", "context_count") %in% names(ctx))) stop("Context table lacks required columns")
  ids <- .hg_chk_ids(ctx$REGISTRY_ID, "Context table")
  if (!(is.numeric(ctx$rmp_flag) || is.logical(ctx$rmp_flag)) || anyNA(ctx$rmp_flag) || !all(ctx$rmp_flag %in% 0:1))
    stop("rmp_flag must be numeric/logical binary (0/1) with no NAs")
  if (!is.numeric(ctx$context_count) || any(!is.finite(ctx$context_count) | ctx$context_count < 0))
    stop("context_count must be finite, non-negative numeric")

  idx <- match(trimws(as.character(facility_env$REGISTRY_ID)), ids); missing <- is.na(idx)
  if (any(missing) && unmatched == "error") stop(sum(missing), " facility_env rows have no context match")

  out <- facility_env
  out$context_matched <- !missing
  out$rmp_flag <- as.integer(ctx$rmp_flag[idx]); out$rmp_flag[missing] <- 0L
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

# Five equal components: wind, rain, population, TRI and context.
# Attached context ranks are verified against the scoring cohort; singletons are skipped.
hg_context_score <- function(env, ready = "rain_complete") {
  .hg_chk_ready(ready)
  req <- c("storm_id", "REGISTRY_ID", ready, "vmax_sust", "total_rain_mm", "population_1km",
           "tri_reporter_matched", "min_km", "context_count", "context_num", "context_den")
  miss <- setdiff(req, names(env))
  if (length(miss)) stop("env lacks: ", paste(miss, collapse = ", "))

  d <- env[hg_lgl(env[[ready]]) %in% TRUE, , drop = FALSE]
  storm <- as.character(d$storm_id); ids <- trimws(as.character(d$REGISTRY_ID))
  if (anyNA(storm) || any(trimws(storm) == "") || anyNA(ids) || any(ids == ""))
    stop("Ready rows need nonmissing storm_id and REGISTRY_ID")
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
    if (!is.numeric(ctx) || !is.numeric(cd)) stop("Context numerator/denominator must be numeric in storm ", label)
    if (any(!is.finite(ctx) | ctx < 0 | ctx > n - 1 | ctx != round(ctx)) || any(!is.finite(cd) | cd != n - 1))
      stop("Invalid context numerator/denominator in storm ", label)
    if (any(ctx != rank_num(v))) stop("Stale context ranks in storm ", label, "; rerun hg_attach_context")

    w <- rank_num(a[[1]]); r <- rank_num(a[[2]]); p <- rank_num(a[[3]])
    den <- n - 1; num <- w + r + p + cc * den + ctx
    data.frame(target_storm = s$storm_id, REGISTRY_ID = s$REGISTRY_ID, formulation = "context",
               W = w / den, R = r / den, C = cc, P = p / den, context_rank = ctx / den, context_num = ctx, context_den = cd,
               w_num = w, r_num = r, p_num = p, rank_den = den, E_num = num, E_den = 5 * den, E = num / (5 * den),
               min_km = hg_num(s$min_km), stringsAsFactors = FALSE)
  }))
  if (is.null(out)) { message("No scoreable facilities for the requested storm(s)"); return(NULL) }
  rownames(out) <- NULL; out
}

# Exact certification and turnover of the context-adjusted score, primary history weighting only (fail-fast).
hg_context_study <- function(env, contributions, cfg, log = message) {
  E <- hg_context_score(env, cfg[["ready"]]); if (is.null(E)) return(list())
  w <- cfg[["primary"]]; beta <- cfg[["beta"]] %||% 1; ks <- unlist(cfg[["ks"]]); k <- cfg[["turnover_k"]]
  B <- hg_history_bounds(contributions, w); graph <- hg_assignment_graph(contributions)
  hg_combine(lapply(split(E, E$target_storm), function(e) {
    s <- e$target_storm[1]
    G <- if (any(graph$target_storm == s)) hg_storm_states(graph, s, cfg[["max_component_rows"]] %||% 2e7) else list()
    r <- hg_certify_storm(hg_priority(e, B, beta, w), G, w, ks)
    tu <- hg_turnover(r, k); mc <- hg_monte_carlo(r, G, k, cfg[["mc_scenarios"]], cfg[["seed"]])$summary
    replay <- hg_replay_turnover(tu, G)$agree
    turnover <- cbind(tu$result, replay_agree = replay,
                      mc[c("scenarios", "pairs", "median_sampled", "p95_sampled", "maximum_sampled", "apparent_stable")],
                      exact_minus_sampled = tu$result$exact_maximum - mc$maximum_sampled)
    log(sprintf("Context score finished %s (replay_agree = %s)", s, replay))
    list(certification = r$audit, facility = r$cert[setdiff(names(r$cert), "pos")], turnover = turnover)
  }))
}

# Nominal top-k membership changes after adding context, at fixed history settings.
hg_context_compare <- function(context, consequence, env, ks = c(50, 500)) {
  if (!is.numeric(ks) || !length(ks) || any(!is.finite(ks) | ks < 1 | ks != round(ks))) stop("ks must contain positive integers")
  ks <- unique(ks)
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
  if (!"context_count" %in% names(env)) stop("env lacks context_count")
  m <- match(kc, key(env, "storm_id")); if (anyNA(m)) stop("Context facilities are missing from env")
  f <- env$context_count[m]; if (!is.numeric(f) || any(!is.finite(f) | f < 0)) stop("Invalid context_count in env")

  out <- do.call(rbind, lapply(split(seq_len(nrow(context)), as.character(context$target_storm)), function(i) {
    n <- length(i); a <- context$nominal_rank[i]; z <- b$nominal_rank[i]
    if (!all(sort(a) == seq_len(n)) || !all(sort(z) == seq_len(n))) stop("Nominal ranks must be permutations of 1:n within each storm")
    do.call(rbind, lapply(ks, function(k) {
      new <- a <= k; old <- z <= k
      data.frame(target_storm = context$target_storm[i][1], k = k, places = sum(new), same = sum(new & old),
                 entered = sum(new & !old), exited = sum(old & !new),
                 with_context_before = sum(old & f[i] > 0), with_context_after = sum(new & f[i] > 0), stringsAsFactors = FALSE)
    }))
  }))
  if (!is.null(out)) rownames(out) <- NULL; out
}
