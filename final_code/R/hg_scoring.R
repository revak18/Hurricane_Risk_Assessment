# hg_scoring.R: environmental scores, historical bounds, combined priority and baseline rankings

hg_exact_max <- 2^53

# Exact fraction: numerator and denominator reduced by their greatest common divisor
hg_frac <- function(num, den) {
  if (any(den <= 0, na.rm = TRUE)) stop("Denominator must be positive")
  if (any(abs(num) >= hg_exact_max | abs(den) >= hg_exact_max, na.rm = TRUE)) stop("Exact fraction exceeds 2^53")
  a <- abs(num); b <- abs(den)
  while (any(k <- !is.na(b) & b > 0)) { t <- b[k]; b[k] <- a[k] %% t; a[k] <- t }
  g <- ifelse(is.na(a) | a == 0, 1, a)
  list(num = num / g, den = den / g)
}
hg_frac_text <- function(f) ifelse(is.na(f$num) | is.na(f$den), NA_character_, paste0(format(f$num, scientific = FALSE, trim = TRUE), "/", format(f$den, scientific = FALSE, trim = TRUE)))

# Within-storm percent rank as an exact numerator over n - 1: (minimum rank - 1) / (n - 1)
hg_rank_num <- function(x) {
  if (anyNA(x)) stop("Percent ranks need complete values")
  rank(x, ties.method = "min") - 1
}

# Environmental score per target storm; E is kept exactly as E_num / E_den; storms with fewer than two scoreable facilities are skipped, and NULL is returned when none can be scored
hg_environment_score <- function(env, formulation = c("consequence", "release"), ready = "rain_complete") {
  f <- match.arg(formulation); d <- env[hg_lgl(env[[ready]]) %in% TRUE, , drop = FALSE]
  out <- do.call(rbind, lapply(split(d, d$storm_id), function(s) {
    n <- nrow(s)
    if (n < 2) { message("Skipping ", s$storm_id[1], ": percent ranks need at least two scoreable facilities"); return(NULL) }
    w <- hg_rank_num(as.numeric(s$vmax_sust)); r <- hg_rank_num(as.numeric(s$total_rain_mm)); p <- hg_rank_num(as.numeric(s$population_1km))
    cc <- as.numeric(hg_lgl(s$tri_reporter_matched) %in% TRUE)
    num <- if (f == "consequence") w + r + p + cc * (n - 1) else w + r + cc * (n - 1); den <- (if (f == "consequence") 4 else 3) * (n - 1)
    data.frame(target_storm = s$storm_id, REGISTRY_ID = s$REGISTRY_ID, formulation = f, W = w / (n - 1), R = r / (n - 1), C = cc, P = p / (n - 1), w_num = w, r_num = r, p_num = p, rank_den = n - 1,
               E_num = num, E_den = rep(den, n), E = num / den, min_km = as.numeric(s$min_km), stringsAsFactors = FALSE)
  }))
  if (is.null(out)) { message("No scoreable facilities for the requested storm(s)"); return(NULL) }
  rownames(out) <- NULL; out
}

# Attainable historical bounds: with D fixed per facility and target, L = w(D) * q, where q counts incidents whose every option is at the facility (minimum),
# incidents with any option there (maximum) and the share of each incident's options there (nominal)
hg_history_bounds <- function(contributions, weighting = "original") {
  x <- contributions[contributions$contributes, , drop = FALSE]
  if (!nrow(x)) return(data.frame(target_storm = character(), REGISTRY_ID = character(), D = integer(), q_min = character(), q_nom = character(), q_max = character(), weighting = character(),
                                  L_min = numeric(), L_nom = numeric(), L_max = numeric(), L_min_exact = character(), L_nom_exact = character(), L_max_exact = character(), L_exact = logical()))
  if (any(tapply(x$D, paste(x$target_storm, x$REGISTRY_ID), function(v) length(unique(v))) > 1)) stop("D varies within a facility and target")
  i <- stats::aggregate(list(c = rep(1, nrow(x))), x[c("target_storm", "REGISTRY_ID", "incident_id", "options_k", "D")], sum)
  g <- split(seq_len(nrow(i)), paste(i$target_storm, i$REGISTRY_ID, sep = "|"))
  nom <- vapply(g, function(k) { f <- list(num = 0, den = 1); for (j in k) f <- hg_frac(f$num * i$options_k[j] + i$c[j] * f$den, f$den * i$options_k[j]); c(f$num, f$den) }, numeric(2))
  b <- data.frame(target_storm = i$target_storm[vapply(g, `[`, 1L, 1)], REGISTRY_ID = i$REGISTRY_ID[vapply(g, `[`, 1L, 1)], D = i$D[vapply(g, `[`, 1L, 1)],
                  n_min = vapply(g, function(k) sum(i$c[k] == i$options_k[k]), 0), n_max = lengths(g), nom_num = nom[1, ], nom_den = nom[2, ], stringsAsFactors = FALSE, row.names = NULL)
  w <- hg_weight(b$D, weighting); one <- rep(1, nrow(b))
  q <- list(min = list(num = b$n_min, den = one), nom = list(num = b$nom_num, den = b$nom_den), max = list(num = b$n_max, den = one))
  out <- data.frame(target_storm = b$target_storm, REGISTRY_ID = b$REGISTRY_ID, D = b$D, q_min = hg_frac_text(q$min), q_nom = hg_frac_text(q$nom), q_max = hg_frac_text(q$max), weighting = weighting, stringsAsFactors = FALSE)
  for (v in names(q)) {
    out[[paste0("L_", v)]] <- q[[v]]$num / q[[v]]$den * w$value
    out[[paste0("L_", v, "_exact")]] <- if (w$exact) hg_frac_text(hg_frac(q[[v]]$num * w$num, q[[v]]$den * w$den)) else NA_character_
  }
  out$L_exact <- w$exact; out
}

# Priority S = E + beta * L for one formulation and weighting; facilities without historical evidence get L = 0
hg_priority <- function(scores, bounds, beta = 1, weighting = NULL) {
  n <- nrow(scores); k <- match(paste(scores$target_storm, scores$REGISTRY_ID), paste(bounds$target_storm, bounds$REGISTRY_ID))
  p <- scores; p$weighting <- rep(weighting %||% (if (nrow(bounds)) bounds$weighting[1] else NA_character_), n); p$beta <- rep(beta, n); p$D_history <- bounds$D[k]
  exact <- !nrow(bounds) || isTRUE(bounds$L_exact[1])
  for (v in c("min", "nom", "max")) {
    p[[paste0("L_", v)]] <- ifelse(is.na(k), 0, bounds[[paste0("L_", v)]][k])
    p[[paste0("L_", v, "_exact")]] <- if (exact) ifelse(is.na(k), "0/1", bounds[[paste0("L_", v, "_exact")]][k]) else rep(NA_character_, n)
  }
  p$uncertainty <- p$L_max - p$L_min; p$S_nom <- p$E + beta * p$L_nom; p$L_exact <- rep(exact, n)
  p
}

# Exact sign of a/b + c/d - (e/f + g/h) for integer-valued doubles; stops when the sum of absolute terms could exceed 2^53
hg_exact_cmp <- function(a, b, c, d, e, f, g, h) {
  chk <- function(s) if (any(s >= hg_exact_max, na.rm = TRUE)) stop("Exact comparison exceeds 2^53; use the certification module")
  if (all(b == f)) {
    t1 <- (a - e) * d * h; t2 <- (c * h - g * d) * b
    chk(abs(t1) + abs(c * h * b) + abs(g * d * b)); return(sign(t1 + t2))
  }
  t1 <- a * d * f * h; t2 <- c * b * f * h; t3 <- e * b * d * h; t4 <- g * b * d * f
  chk(abs(t1) + abs(t2) + abs(t3) + abs(t4))
  sign(t1 + t2 - t3 - t4)
}

# Descending ranks with ties broken by identifier in radix order; with exact fractions the double ordering is checked pair by pair and repaired by adjacent swaps
hg_rank_exact <- function(id, e_num, e_den, l_num = 0, l_den = 1, max_passes = 1e4, details = FALSE) {
  n <- length(id); e_den <- rep_len(e_den, n); l_num <- rep_len(l_num, n); l_den <- rep_len(l_den, n)
  if (any(c(e_num, e_den, l_num, l_den) != round(c(e_num, e_den, l_num, l_den)), na.rm = TRUE)) stop("Exact ranking needs integer-valued numerators and denominators")
  rid <- order(order(id, method = "radix")); o <- order(-(e_num / e_den + l_num / l_den), rid, method = "radix"); passes <- 0L
  repeat {
    if (n < 2) break
    a <- o[-n]; b <- o[-1]; s <- hg_exact_cmp(e_num[a], e_den[a], l_num[a], l_den[a], e_num[b], e_den[b], l_num[b], l_den[b])
    bad <- which(s < 0 | (s == 0 & rid[a] > rid[b])); if (!length(bad)) break
    bad <- bad[c(TRUE, diff(bad) > 1)]; t <- o[bad]; o[bad] <- o[bad + 1]; o[bad + 1] <- t
    passes <- passes + 1L; if (passes > max_passes) stop("Exact ranking did not settle")
  }
  r <- integer(n); r[o] <- seq_len(n); if (details) list(rank = r, repairs = passes) else r
}

# Exact numerator and denominator from a "num/den" text column
hg_frac_parse <- function(x) { p <- strsplit(x, "/", fixed = TRUE); list(num = vapply(p, function(v) as.numeric(v[1]), 0), den = vapply(p, function(v) as.numeric(v[2]), 0)) }

# Ranking methods for one target storm: the combined scores and the comparators of the original study; exact where the scores are rational and beta is an integer
hg_baselines <- function(p, release = NULL, beta = 1) {
  if (length(unique(p$target_storm)) != 1) stop("Baselines are computed per target storm")
  id <- p$REGISTRY_ID; exact <- isTRUE(p$L_exact[1]) && beta == round(beta)
  lnom <- if (exact) hg_frac_parse(p$L_nom_exact) else NULL; lmin <- if (exact) hg_frac_parse(p$L_min_exact) else NULL
  comb <- function(e_num, e_den, l, ld) if (is.null(l)) hg_rank(e_num / e_den + beta * ld, id) else hg_rank_exact(id, e_num, e_den, beta * l$num, l$den)
  rel <- if (is.null(release)) NULL else release[match(id, release$REGISTRY_ID), ]
  if (!is.null(rel) && anyNA(rel$REGISTRY_ID)) stop("Release scores missing facilities")
  r <- data.frame(target_storm = p$target_storm, REGISTRY_ID = id,
    hazardgraph = comb(p$E_num, p$E_den, lnom, p$L_nom), environmental = hg_rank(p$E_num, id), conservative = comb(p$E_num, p$E_den, lmin, p$L_min),
    industrial = order(order(-p$C, p$min_km, id, method = "radix")), physical = hg_rank(p$w_num + p$r_num, id), distance = hg_rank(-p$min_km, id),
    wind = hg_rank(p$w_num, id), rainfall = hg_rank(p$r_num, id), stringsAsFactors = FALSE)
  if (!is.null(rel)) { r$release_environmental <- hg_rank(rel$E_num, id); r$release_hazardgraph <- comb(rel$E_num, rel$E_den, lnom, p$L_nom) }
  r$exact_combined <- exact; r
}

# Overlap of the top k between ranking methods and a reference method, per target storm
hg_rank_overlap <- function(ranks, reference = "environmental", k = c(50, 500), methods = NULL) {
  methods <- if (is.null(methods)) setdiff(names(ranks)[vapply(ranks, is.numeric, TRUE)], reference) else methods
  do.call(rbind, lapply(split(ranks, ranks$target_storm), function(x) do.call(rbind, lapply(methods, function(m) do.call(rbind, lapply(k, function(kk)
    data.frame(target_storm = x$target_storm[1], method = m, reference = reference, k = kk, overlap = sum(x[[m]] <= kk & x[[reference]] <= kk), facilities = nrow(x))))))))
}

# Per-target score audit
hg_priority_audit <- function(p) do.call(rbind, lapply(split(p, p$target_storm), function(x) data.frame(target_storm = x$target_storm[1], facilities = nrow(x),
  historical_signal = sum(x$L_max > 0), uncertain_facilities = sum(x$uncertainty > 1e-10), max_historical_score = max(x$L_max), max_uncertainty = max(x$uncertainty))))

# Scores, bounds, priorities and rankings for every weighting; contributions are recomputed under each weighting from the same options, exposures and denominators; NULL when no storm can be scored
hg_score_cohort <- function(env, history, weightings, beta = 1, ready = "rain_complete") {
  s <- hg_environment_score(env, "consequence", ready)
  if (is.null(s)) return(NULL)
  r <- hg_environment_score(env, "release", ready)
  stats::setNames(lapply(weightings, function(w) {
    b <- hg_history_bounds(hg_contributions(history$options, history$exposure, history$denominators, w), w); p <- hg_priority(s, b, beta, w)
    rk <- do.call(rbind, lapply(split(p, p$target_storm), function(x) hg_baselines(x, r[r$target_storm == x$target_storm[1], ], beta)))
    rownames(rk) <- NULL; list(priority = p, ranks = rk, audit = hg_priority_audit(p))
  }), weightings)
}

# Agreement of two rankings of one method across targets: shared facilities and top-k overlap by identifier
hg_rank_agreement <- function(a, b, method = "hazardgraph", k = c(50, 500), labels = c("a", "b")) {
  do.call(rbind, lapply(intersect(unique(a$target_storm), unique(b$target_storm)), function(t) { x <- a[a$target_storm == t, ]; y <- b[b$target_storm == t, ]
    do.call(rbind, lapply(k, function(kk) { ta <- x$REGISTRY_ID[x[[method]] <= kk]; tb <- y$REGISTRY_ID[y[[method]] <= kk]
      stats::setNames(data.frame(t, method, kk, nrow(x), nrow(y), length(intersect(x$REGISTRY_ID, y$REGISTRY_ID)), length(intersect(ta, tb))),
                      c("target_storm", "method", "k", paste0("facilities_", labels), "shared_facilities", "top_k_overlap")) })) }))
}

# Paper tables: per-storm summary, comparator overlap with the environmental baseline and weighting sensitivity of the combined ranking
hg_score_tables <- function(scored, env_summary, history_audit, primary = "original", k = c(50, 500)) {
  p <- scored[[primary]]
  storm <- merge(merge(env_summary, history_audit, by = "target_storm", all.x = TRUE), p$audit, by = "target_storm", all.x = TRUE, suffixes = c("", "_scored"))
  methods <- hg_rank_overlap(p$ranks, "environmental", k)
  wt <- do.call(rbind, lapply(names(scored), function(w) { a <- hg_rank_agreement(p$ranks, scored[[w]]$ranks, "hazardgraph", k, c(primary, "weighting")); if (is.null(a)) return(NULL); a$weighting <- w
    a$max_historical_score <- scored[[w]]$audit$max_historical_score[match(a$target_storm, scored[[w]]$audit$target_storm)]; a }))
  list(storms = storm, comparators = methods, weighting = wt)
}

# Audit of exact ranks against ranks of reference double scores (radix ID tie-break): for each facility whose reference rank differs, the facilities whose
# order relative to it changes, classified as an exact tie or two distinct values that the doubles tie or misorder; the counted changes must explain the rank difference
hg_rank_discrepancy <- function(p, s_ref, rank_ref, rows, tol = 1e-12) {
  if (length(rows) != length(rank_ref)) stop("rows and rank_ref must have the same length")
  if (!isTRUE(p$L_exact[1])) stop("The exact audit needs a rational weighting")
  beta <- p$beta[1] %||% 1
  l <- hg_frac_parse(ifelse(is.na(p$L_nom_exact), "0/1", p$L_nom_exact)); l$den[is.na(l$den)] <- 1; l$num <- beta * l$num
  ex <- hg_rank_exact(p$REGISTRY_ID, p$E_num, p$E_den, l$num, l$den); db <- hg_rank(s_ref, p$REGISTRY_ID); d <- rows[ex[rows] != rank_ref]
  pairs <- do.call(rbind, c(list(data.frame(facility = integer(), other = integer(), class = character())), lapply(d, function(i) {
    j <- setdiff(which(abs(s_ref - s_ref[i]) <= tol * max(1, abs(s_ref[i]))), i); ch <- j[(ex[j] < ex[i]) != (db[j] < db[i])]; if (!length(ch)) return(NULL)
    cmp <- vapply(ch, function(x) hg_exact_cmp(p$E_num[x], p$E_den[x], l$num[x], l$den[x], p$E_num[i], p$E_den[i], l$num[i], l$den[i]), 0)
    data.frame(facility = i, other = ch, class = ifelse(cmp == 0, "exact tie ordered by double rounding", ifelse(s_ref[ch] == s_ref[i], "distinct values with equal doubles", "distinct values misordered by doubles"))) })))
  gain <- vapply(d, function(i) { j <- pairs$other[pairs$facility == i]; sum(ex[j] < ex[i]) - sum(db[j] < db[i]) }, 0)
  list(summary = data.frame(target_storm = p$target_storm[1], formulation = p$formulation[1], reference_rows = length(rows), reference_reproduced = sum(db[rows] == rank_ref),
         discrepant = length(d), explained = sum(ex[d] - db[d] == gain), exact_ties = sum(pairs$class == "exact tie ordered by double rounding"),
         equal_doubles = sum(pairs$class == "distinct values with equal doubles"), misordered_doubles = sum(pairs$class == "distinct values misordered by doubles"),
         max_double_gap = if (nrow(pairs)) max(abs(s_ref[pairs$facility] - s_ref[pairs$other])) else 0, max_rank_shift = if (length(d)) max(abs(ex[d] - db[d])) else 0),
       pairs = pairs, facilities = d)
}
