# Context-adjusted factors, separate from cached consequence/release targets.
# Step 1: RMP linkage in the SRC17 FRS snapshot; not verified activity or historical status.
# Requires: readr

# Unique REGISTRY_IDs with an RMP program token. Inspect schemas; never choose an ambiguous member silently.
hg_rmp_ids <- function(zip_path, member = NULL) {
  if (length(zip_path) != 1L || is.na(zip_path) || !file.exists(zip_path))
    stop("Expected one existing FRS ZIP")

  csvs <- utils::unzip(zip_path, list = TRUE)$Name
  csvs <- csvs[grepl("\\.csv$", csvs, ignore.case = TRUE)]
  if (!length(csvs)) stop("No CSV found inside ", basename(zip_path))
  if (!is.null(member)) {
    if (length(member) != 1L || is.na(member) || !member %in% csvs)
      stop("member must name one CSV inside the ZIP")
    csvs <- member
  }

  columns <- function(m) {
    con <- unz(zip_path, m); on.exit(try(close(con), silent = TRUE), add = TRUE)
    h <- names(readr::read_csv(
      con, n_max = 0, show_col_types = FALSE, progress = FALSE
    ))
    u <- toupper(trimws(sub("^\ufeff", "", h)))
    id <- which(u == "REGISTRY_ID")
    pg <- which(u %in% c("PGM_SYS_ACRNM", "PGM_SYS_ACRNMS"))
    if (length(id) != 1L || length(pg) != 1L) return(NULL)
    c(id = h[id], program = h[pg])
  }

  schemas <- lapply(csvs, columns)
  valid <- which(!vapply(schemas, is.null, logical(1)))
  if (!length(valid)) stop("No CSV has REGISTRY_ID and PGM_SYS_ACRNM(S)")
  if (length(valid) > 1L)
    stop("Multiple compatible CSVs; specify member: ",
         paste(csvs[valid], collapse = ", "))

  j <- valid[1L]; cols <- schemas[[j]]
  types <- stats::setNames(
    rep(list(readr::col_character()), length(cols)), unname(cols)
  )
  con <- unz(zip_path, csvs[j]); on.exit(try(close(con), silent = TRUE), add = TRUE)
  x <- readr::read_csv(
    con, col_types = do.call(readr::cols_only, types),
    show_col_types = FALSE, progress = FALSE
  )
  probs <- readr::problems(x)
  if (nrow(probs))
    stop("FRS CSV reported ", nrow(probs),
         " parsing problem(s) in ", csvs[j])

  ids <- trimws(x[[cols[["id"]]]])
  pgm <- toupper(trimws(x[[cols[["program"]]]]))
  rmp <- !is.na(pgm) & grepl("(^|[,;[:space:]])RMP($|[,;[:space:]])", pgm)
  if (any(rmp & (is.na(ids) | ids == "")))
    stop("RMP-linked rows have missing REGISTRY_IDs")

  sort(unique(ids[rmp]), method = "radix")
}

# One row per registry facility; zero means no RMP token found in the selected snapshot member.
hg_frs_context <- function(frs, rmp_zip, member = NULL) {
  if (!"REGISTRY_ID" %in% names(frs)) stop("frs lacks REGISTRY_ID")
  ids <- trimws(as.character(frs$REGISTRY_ID))
  if (anyNA(ids) || any(ids == "") || anyDuplicated(ids))
    stop("frs needs unique, nonmissing REGISTRY_IDs")

  rmp <- hg_rmp_ids(rmp_zip, member)
  flag <- as.integer(ids %in% rmp)
  out <- data.frame(
    REGISTRY_ID = ids, rmp_flag = flag, context_count = as.numeric(flag),
    stringsAsFactors = FALSE
  )
  list(
    data = out,
    summary = data.frame(
      n_facilities = length(ids),
      n_rmp_in_file = length(rmp),
      n_rmp_matched = sum(flag),
      pct_rmp = if (length(ids)) round(100 * mean(flag), 2) else NA_real_
    )
  )
}

# Attach flags and rank within score-ready facilities of each storm.
# Unmatched IDs stop by default; unmatched = "zero" explicitly permits zero-filling.
# Rank: min-rank percentile in [0, 1], with zero counts and singleton storms assigned zero.
# Exact numerator/denominator (context_num, context_den) are retained for certification.
hg_attach_context <- function(facility_env, frs_context,
                              unmatched = c("error", "zero")) {
  unmatched <- match.arg(unmatched)
  if (!all(c("REGISTRY_ID", "storm_id", "score_ready") %in% names(facility_env)))
    stop("facility_env lacks REGISTRY_ID, storm_id or score_ready")
  if (!is.logical(facility_env$score_ready))
    stop("score_ready must be logical")

  ctx <- frs_context$data
  if (!all(c("REGISTRY_ID", "rmp_flag", "context_count") %in% names(ctx)))
    stop("Context table lacks required columns")
  ids <- trimws(as.character(ctx$REGISTRY_ID))
  if (anyNA(ids) || any(ids == "") || anyDuplicated(ids))
    stop("Context table needs unique, nonmissing REGISTRY_IDs")
  if (anyNA(ctx$rmp_flag) || !all(ctx$rmp_flag %in% 0:1))
    stop("rmp_flag must be binary (0/1) with no NAs")
  if (!is.numeric(ctx$context_count) ||
      any(!is.finite(ctx$context_count) | ctx$context_count < 0))
    stop("context_count must be finite, non-negative numeric")

  idx <- match(trimws(as.character(facility_env$REGISTRY_ID)), ids)
  missing <- is.na(idx)
  if (any(missing) && unmatched == "error")
    stop(sum(missing), " facility_env rows have no context match")

  out <- facility_env
  out$context_matched <- !missing
  out$rmp_flag <- as.integer(ctx$rmp_flag[idx])
  out$rmp_flag[missing] <- 0L
  out$context_count <- as.numeric(ctx$context_count[idx])
  out$context_count[missing] <- 0
  out$context_rank <- rep(NA_real_, nrow(out))
  out$context_num  <- out$context_den <- rep(NA_real_, nrow(out))

  ready <- out$score_ready %in% TRUE
  storm <- as.character(out$storm_id)
  if (any(ready & (is.na(storm) | trimws(storm) == "")))
    stop("Score-ready rows have missing storm_id")

  for (k in split(which(ready), storm[ready])) {
    v   <- out$context_count[k]
    num <- rank(v, ties.method = "min") - 1
    den <- length(k) - 1
    r   <- if (den > 0) num / den else 0
    r[v == 0] <- 0
    out$context_rank[k] <- r
    out$context_num[k]  <- num
    out$context_den[k]  <- den
  }
  out
}