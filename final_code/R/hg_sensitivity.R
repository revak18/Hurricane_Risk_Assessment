# hg_sensitivity.R: Monte Carlo against exact optimization, weighting, beta, ablation, missing candidates and leave-one-out
# Requires: hg_core.R (%||%), hg_historical.R (hg_weight), hg_matching.R (hg_wilson), hg_scoring.R (hg_environment_score, hg_history_bounds, hg_priority, hg_frac_parse, hg_rank_exact, hg_rank_discrepancy),
#   hg_certification.R (hg_assignment_graph, hg_storm_states, hg_certify_storm, hg_ahead, hg_nominal_attainability), hg_turnover.R (hg_turnover_problem, hg_turnover),
#   hg_verification.R (hg_states_agree, hg_replay_bounds, hg_replay_turnover, hg_ilp_bounds, hg_exhaustive_ranks, hg_lemma_audit),
#   hg_validation.R (hg_policy_summary, hg_outcome_evidence, hg_leave_one_storm_out, hg_recurrence, hg_cluster_bootstrap, hg_leakage_audit, hg_recall, hg_paired_tests);
#   packages: parallel (only when cfg$cores > 1) and lpSolve (optional)

# Uniform random assignments: top-k membership frequency of the assignment-dependent facilities and turnover of independent pairs (the caller's RNG state is restored)
hg_monte_carlo <- function(ce, G, k = 50, n = 5000, seed = 2027) {
  if (n < 2) stop("n must be at least 2")
  old <- if (exists(".Random.seed", envir = globalenv(), inherits = FALSE)) get(".Random.seed", envir = globalenv()) else NULL
  on.exit(if (is.null(old)) { if (exists(".Random.seed", envir = globalenv(), inherits = FALSE)) rm(".Random.seed", envir = globalenv()) } else assign(".Random.seed", old, envir = globalenv()))
  set.seed(seed); pr <- hg_turnover_problem(ce, k)
  if (!length(pr$U) || pr$Kp == 0) return(list(summary = data.frame(target_storm = ce$cert$target_storm[1], formulation = ce$cert$formulation[1], k = k, scenarios = n, pairs = n %/% 2,
    median_sampled = 0, p95_sampled = 0, maximum_sampled = 0, apparent_stable = 0L), frequency = NULL))
  U <- pr$U; cnt <- matrix(0L, n, length(U))   # only assignment-dependent facilities can change places
  for (g in G) { a <- g$rows; f <- match(a$REGISTRY_ID, ce$p$REGISTRY_ID[U])
    for (r in split(seq_len(nrow(a)), a$incident_id)) { s <- f[r[sample.int(length(r), n, TRUE)]]; h <- which(!is.na(s)); cnt[cbind(h, s[h])] <- cnt[cbind(h, s[h])] + 1L } }
  key <- matrix(ce$keys$key(rep(U, each = n), as.vector(cnt)), n)
  top <- t(apply(key, 1, function(v) { o <- order(-v, ce$pos[U], method = "radix"); x <- logical(length(v)); x[o[seq_len(pr$Kp)]] <- TRUE; x }))
  if (length(U) == 1) top <- t(top)
  m <- n %/% 2; tv <- pr$Kp - rowSums(top[2 * seq_len(m) - 1, , drop = FALSE] & top[2 * seq_len(m), , drop = FALSE]); fr <- colMeans(top)
  list(summary = data.frame(target_storm = ce$cert$target_storm[1], formulation = ce$cert$formulation[1], k = k, scenarios = n, pairs = m, median_sampled = stats::median(tv),
                            p95_sampled = unname(stats::quantile(tv, 0.95, type = 1)), maximum_sampled = max(tv), apparent_stable = sum(fr %in% c(0, 1))),
       frequency = data.frame(REGISTRY_ID = ce$p$REGISTRY_ID[U], frequency = fr))
}

# Certification counts under alternative settings of one storm (weightings or beta); each setting supplies its own priority table
hg_cert_counts <- function(ce_list) do.call(rbind, lapply(ce_list, `[[`, "audit"))

# Ablation: nominal top-k overlap when one environmental component is removed from the consequence score (exact; integer beta)
hg_ablation <- function(p, k = c(50, 500)) {
  if (p$formulation[1] != "consequence") stop("Ablation removes a component of the consequence score")
  if (!isTRUE(p$L_exact[1])) stop("Ablation needs exact historical scores")
  beta <- p$beta[1] %||% 1; if (beta != round(beta)) stop("Exact ablation needs an integer beta")
  l <- hg_frac_parse(p$L_nom_exact); l$num <- beta * l$num; n1 <- p$rank_den[1]; full <- hg_rank_exact(p$REGISTRY_ID, p$E_num, p$E_den, l$num, l$den)
  parts <- list(wind = p$w_num, rainfall = p$r_num, population = p$p_num, tri = p$C * n1)
  do.call(rbind, lapply(names(parts), function(nm) { r <- hg_rank_exact(p$REGISTRY_ID, p$E_num - parts[[nm]], 3 * n1, l$num, l$den)
    data.frame(target_storm = p$target_storm[1], removed = nm, k = k, overlap = vapply(k, function(kk) sum(full <= kk & r <= kk), 0), facilities = nrow(p)) }))
}

# Missing candidates: certification when every incident may also match no listed facility
hg_missing_candidates <- function(p, contributions, storm, weighting = "original", ks = c(50, 500), max_rows = 2e7) {
  co <- contributions[contributions$target_storm == storm, ]; has <- any(co$contributes)   # a storm without historical incidents has nothing to miss
  g <- if (has) hg_assignment_graph(co, null_option = TRUE) else NULL
  ce <- hg_certify_storm(p, if (has && nrow(g)) hg_storm_states(g, storm, max_rows) else list(), weighting, ks)
  ce$audit$scenario <- if (has) "null option for every incident" else "no historical incidents"; ce$audit
}

# Leave one incident out: change of the nominal top-k when each contributing incident is removed (exact fractions; integer beta)
hg_leave_one_out <- function(p, contributions, k = 50, weighting = "original") {
  co <- contributions[contributions$target_storm == p$target_storm[1], ]; inc <- unique(co$incident_id[co$contributes]); if (!length(inc)) return(NULL)
  if (!isTRUE(p$L_exact[1])) stop("Leave-one-out needs exact historical scores")
  beta <- p$beta[1] %||% 1; if (beta != round(beta)) stop("Exact leave-one-out needs an integer beta")
  l <- hg_frac_parse(p$L_nom_exact); base <- hg_rank_exact(p$REGISTRY_ID, p$E_num, p$E_den, beta * l$num, l$den); top <- p$REGISTRY_ID[base <= k]
  keep <- setdiff(names(p), grep("^L_|uncertainty|S_nom|D_history|weighting|beta", names(p), value = TRUE))
  do.call(rbind, lapply(inc, function(x) {
    aff <- unique(co$REGISTRY_ID[co$incident_id == x & co$contributes]); cand <- which(base <= k + length(aff) | p$REGISTRY_ID %in% aff)   # only affected facilities lose score
    q <- hg_priority(p[cand, keep], hg_history_bounds(co[co$incident_id != x, ], weighting), beta, weighting)
    lq <- hg_frac_parse(q$L_nom_exact); r <- hg_rank_exact(q$REGISTRY_ID, q$E_num, q$E_den, beta * lq$num, lq$den)
    data.frame(target_storm = p$target_storm[1], incident_id = x, top_k_changes = length(setdiff(top, q$REGISTRY_ID[r <= k])))
  }))
}

# Certification study of one cohort: exact certification for every formulation, weighting and beta; for the primary weighting rank intervals, environmental-only
# against history-adjusted top-k, exact turnover against Monte Carlo, inspection budgets, missing candidates, ablation, leave-one-out and solver checks.
# Guarantees are conditional on the scoring model and the candidate options; outcome recall is descriptive while outcome labels stay quarantined.
hg_certification_study <- function(env, contributions, cfg, periods = NULL, positives = NULL, log = message) {
  co <- contributions; ks <- unlist(cfg$ks); pw <- cfg$primary; g_all <- hg_assignment_graph(co); cap <- cfg$max_component_rows %||% 2e7
  sc <- list(consequence = hg_environment_score(env, "consequence", cfg$ready), release = hg_environment_score(env, "release", cfg$ready))
  if (is.null(sc$consequence)) return(list())
  B <- lapply(stats::setNames(unlist(cfg$weightings), unlist(cfg$weightings)), function(w) hg_history_bounds(co, w))
  one <- function(s) { out <- list(); fac <- list(); t0 <- Sys.time()
    add <- function(n, x) if (!is.null(x) && nrow(x)) out[[n]] <<- rbind(out[[n]], x[setdiff(names(x), "pos")])
    lim <- function(s, f, w, b, e) add("limitations", data.frame(target_storm = s, formulation = f, weighting = w, beta = b, message = conditionMessage(e)))
    G <- if (any(g_all$target_storm == s)) tryCatch(hg_storm_states(g_all, s, cap), error = function(e) e) else list()
    if (inherits(G, "error")) { for (f in names(sc)) for (w in names(B)) lim(s, f, w, 1, G); log("Not certified ", s, ": ", conditionMessage(G)); return(out) }   # recorded, not certified
    ok <- vapply(G, function(x) hg_states_agree(x, x$rows), NA)
    add("solver_states", data.frame(target_storm = s, components = length(G), brute_checked = sum(!is.na(ok)), brute_failed = sum(ok %in% FALSE)))
    for (f in names(sc)) { E <- sc[[f]][sc[[f]]$target_storm == s, ]
      for (w in names(B)) { p <- hg_priority(E, B[[w]], 1, w); r <- tryCatch(hg_certify_storm(p, G, w, ks), error = function(e) e)
        if (inherits(r, "error")) { lim(s, f, w, 1, r); next }; add("certification", r$audit); if (w != pw) next
        ct <- r$cert; fac[[paste(s, f)]] <- ct; wd <- ct$upper_rank - ct$lower_rank
        add("rank_intervals", data.frame(target_storm = s, formulation = f, facilities = nrow(ct), with_interval = sum(wd > 0), median_width = if (any(wd > 0)) stats::median(wd[wd > 0]) else 0,
          p90_width = if (any(wd > 0)) unname(stats::quantile(wd[wd > 0], 0.9, type = 1)) else 0, max_width = max(wd), nominal_top50_with_interval = sum(wd > 0 & ct$nominal_rank <= 50),
          nominal_top50_max_upper = max(ct$upper_rank[ct$nominal_rank <= 50]), nominal_top500_with_interval = sum(wd > 0 & ct$nominal_rank <= 500), nominal_top500_max_upper = max(ct$upper_rank[ct$nominal_rank <= 500])))
        add("environment_vs_history", do.call(rbind, lapply(ks, function(k) data.frame(target_storm = s, formulation = f, k = k, environmental_nominal_overlap = sum(ct$environmental_rank <= k & ct$nominal_rank <= k),
          entered_with_history = sum(ct$nominal_rank <= k & ct$environmental_rank > k), guaranteed = sum(ct$upper_rank <= k), guaranteed_environmental_topk = sum(ct$upper_rank <= k & ct$environmental_rank <= k)))))
        tk <- cfg$turnover_k
        tr <- tryCatch({ tu <- hg_turnover(r, tk); mc <- hg_monte_carlo(r, G, tk, cfg$mc_scenarios, cfg$seed)$summary
          cbind(tu$result, replay_agree = hg_replay_turnover(tu, G)$agree, mc[c("scenarios", "pairs", "median_sampled", "p95_sampled", "maximum_sampled", "apparent_stable")], exact_minus_sampled = tu$result$exact_maximum - mc$maximum_sampled) }, error = function(e) e)
        if (inherits(tr, "error")) lim(s, f, w, 1, tr) else add("turnover", tr)
        ex <- which(ct$method == "exact"); ex <- ex[unique(round(seq(1, length(ex), length.out = min(length(ex), cfg$replay_facilities))))]
        if (length(ex)) { rb <- hg_replay_bounds(r, G, ex); add("solver_replay", data.frame(target_storm = s, formulation = f, replayed = nrow(rb), agree = sum(rb$agree))) }
        if (f != "consequence") next
        il <- ex[seq_len(min(length(ex), cfg$ilp_facilities))]
        if (length(il) && requireNamespace("lpSolve", quietly = TRUE)) add("solver_ilp", data.frame(target_storm = s, checked = length(il),
          agree = sum(vapply(il, function(i) isTRUE(hg_ilp_bounds(r, G, i) == ct$lower_rank[i] && hg_ilp_bounds(r, G, i, TRUE) == ct$upper_rank[i]), NA))))
        add("policies", hg_policy_summary(ct, unlist(cfg$inspection_budgets)))
        for (b in cfg$betas) { rb <- tryCatch(hg_certify_storm(p, G, w, ks, b[1], b[2]), error = function(e) e); if (inherits(rb, "error")) lim(s, f, w, b[1] / b[2], rb) else add("certification", rb$audit) }
        add("missing_candidates", tryCatch(hg_missing_candidates(p, co, s, w, ks, cap), error = function(e) { lim(s, f, "null option", 1, e); NULL }))
        add("ablation", hg_ablation(p, ks))
        if (isTRUE(cfg$leave_one_out) && nrow(lo <- hg_leave_one_out(p, co, tk, w) %||% data.frame())) add("leave_one_out", data.frame(target_storm = s, incidents = nrow(lo),
          incidents_changing_topk = sum(lo$top_k_changes > 0), max_changes = max(lo$top_k_changes), mean_changes = mean(lo$top_k_changes)))
      } }
    log("Certified ", s, " in ", round(as.numeric(difftime(Sys.time(), t0, units = "secs"))), " s"); out$facility <- do.call(rbind, fac); out }
  storms <- sort(unique(sc$consequence$target_storm)); cores <- min(cfg$cores %||% 1L, length(storms))
  res <- if (cores > 1) parallel::mclapply(storms, one, mc.cores = cores, mc.preschedule = FALSE) else lapply(storms, one)
  bad <- vapply(res, inherits, NA, "try-error"); if (any(bad)) stop("Certification failed for ", paste(storms[bad], collapse = ", "), ": ", as.character(res[[which(bad)[1]]]))
  o <- hg_combine(res); if (is.null(o$certification)) return(o); hg_study_outcomes(o, cfg, co, env, periods, positives)
}

# Missing-candidate budgets (research cell 308): conservative bounds when up to m true incidents are absent from the candidate sets, each able to add one weighted
# count to any facility with prior exposure; computed in double precision as in the research; near_ties counts compared values that differ by less than the tolerance
hg_miss_budget <- function(p, D, weighting = "original", budgets = c(0, 1, 2, 5), ks = c(50, 500), incidents = 0, tol = 1e-9) {
  pos <- order(order(p$REGISTRY_ID, method = "radix")); n <- nrow(p); z <- function(v) ifelse(is.na(v), 0, v); E <- p$E_num / p$E_den
  has <- z(D) > 0; w <- numeric(n); if (any(has)) w[has] <- hg_weight(z(D)[has], weighting)$value; q <- ifelse(has, w, 0)
  lo0 <- E + z(p$L_min); hi0 <- E + z(p$L_max); e <- tol * max(abs(hi0), 1)
  do.call(rbind, lapply(budgets, function(m) { k <- min(m, incidents); lo <- E + pmax(0, z(p$L_min) - k * q); hi <- hi0 + k * q
    best <- pmax(1, 1 + hg_ahead(lo0, hi, pos) - k); worst <- pmin(n, 1 + hg_ahead(hi0, lo, pos) - (hi0 > lo) + k)
    nt <- function(ref, v) { r <- sort(unique(ref)); i <- findInterval(v, r); d1 <- v - r[pmax(i, 1)]; d2 <- r[pmin(i + 1, length(r))] - v; sum((d1 > 0 & d1 <= e) | (d2 > 0 & d2 <= e)) }
    x <- data.frame(target_storm = p$target_storm[1], formulation = p$formulation[1], weighting = weighting, omission_budget = m, effective_budget = k, near_ties = nt(lo0, hi) + nt(hi0, lo))
    for (kk in ks) { x[[paste0("guaranteed", kk)]] <- sum(worst <= kk); x[[paste0("not_excluded", kk)]] <- sum(best <= kk) }
    x }))
}

# Supplementary certification analyses for one cohort (primary weighting): nominal attainability with exact and exhaustive checks of every nominal rank outside its
# bounds, decomposed against monolithic integer programs, missing-candidate budgets, rank discrepancies against reference doubles, outcome evidence by certification
# class, leave-one-storm-out, recurrence and facility-cluster bootstrap. Outcome figures stay quarantined; guarantees are conditional on the model and candidate sets.
hg_certification_supplement <- function(env, contributions, cfg, D, outcomes = NULL, reference = NULL, log = message) {
  co <- contributions; ks <- unlist(cfg$ks); w <- cfg$primary; g_all <- hg_assignment_graph(co); B <- hg_history_bounds(co, w)
  sc <- list(consequence = hg_environment_score(env, "consequence", cfg$ready), release = hg_environment_score(env, "release", cfg$ready))
  if (is.null(sc$consequence)) return(list())
  one <- function(s) { out <- list(); fac <- list(); t0 <- Sys.time()
    add <- function(n, x) if (!is.null(x) && nrow(x)) out[[n]] <<- rbind(out[[n]], x)
    G <- if (any(g_all$target_storm == s)) tryCatch(hg_storm_states(g_all, s, cfg$max_component_rows %||% 2e7), error = function(e) e) else list()
    if (inherits(G, "error")) { add("limitations", data.frame(target_storm = s, formulation = names(sc), weighting = w, beta = 1, message = conditionMessage(G))); return(out) }
    ninc <- length(unique(co$incident_id[co$target_storm == s & co$contributes]))
    for (f in names(sc)) { p <- hg_priority(sc[[f]][sc[[f]]$target_storm == s, ], B, 1, w); r <- tryCatch(hg_certify_storm(p, G, w, ks), error = function(e) e)
      if (inherits(r, "error")) { add("limitations", data.frame(target_storm = s, formulation = f, weighting = w, beta = 1, message = conditionMessage(r))); next }; ct <- r$cert; fac[[f]] <- ct
      na <- tryCatch(hg_nominal_attainability(r, G), error = function(e) e)
      if (inherits(na, "error")) { add("limitations", data.frame(target_storm = s, formulation = f, weighting = w, beta = 1, message = conditionMessage(na))); na <- NULL } else add("nominal_attainability", na)
      outside <- function(ct) which(ct$nominal_rank < ct$lower_rank | ct$nominal_rank > ct$upper_rank)
      o <- outside(ct); if (length(o) && any(ct$method[o] != "exact")) { r <- hg_certify_storm(p, G, w, ks, extra = o); ct <- r$cert; fac[[f]] <- ct; o <- outside(ct) }   # exact bounds for these
      if (length(o)) { ex <- hg_exhaustive_ranks(r, G, o, cfg$exhaustive_joint_states %||% 1e4); il <- requireNamespace("lpSolve", quietly = TRUE)
        add("nominal_outside", data.frame(target_storm = s, formulation = f, facility_position = o, nominal_rank = ct$nominal_rank[o], lower_rank = ct$lower_rank[o], upper_rank = ct$upper_rank[o],
          ilp_agree = if (il) vapply(o, function(i) isTRUE(hg_ilp_bounds(r, G, i) == ct$lower_rank[i] && hg_ilp_bounds(r, G, i, TRUE) == ct$upper_rank[i]), NA) else NA,
          replay_agree = hg_replay_bounds(r, G, o)$agree, joint_states = if (is.null(ex)) NA else ex$joint_states, exhaustive_min = if (is.null(ex)) NA else ex$min_rank,
          exhaustive_max = if (is.null(ex)) NA else ex$max_rank, attainable = if (is.null(na)) NA else na$nominal_attainable)) }
      ex <- which(ct$method == "exact"); ex <- ex[unique(round(seq(1, length(ex), length.out = min(length(ex), cfg$ilp_facilities))))]
      if (length(ex) && requireNamespace("lpSolve", quietly = TRUE)) for (i in ex) for (wst in c(FALSE, TRUE)) {
        t1 <- Sys.time(); a <- hg_ilp_bounds(r, G, i, wst); t2 <- Sys.time(); b <- hg_ilp_bounds(r, G, i, wst, decompose = FALSE); t3 <- Sys.time()
        add("solver_benchmark", data.frame(target_storm = s, formulation = f, bound = if (wst) "worst" else "best", components = length(G), certified = if (wst) ct$upper_rank[i] else ct$lower_rank[i],
          decomposed = a, monolithic = b, decomposed_seconds = as.numeric(t2 - t1, units = "secs"), monolithic_seconds = as.numeric(t3 - t2, units = "secs"))) }
      add("miss_budgets", hg_miss_budget(p, D$D[match(paste(p$target_storm, p$REGISTRY_ID), paste(D$target_storm, D$REGISTRY_ID))], w, unlist(cfg$miss_budgets), ks, ninc))
      if (!is.null(reference) && any(reference$target_storm == s & reference$formulation == f)) { x <- reference[reference$target_storm == s & reference$formulation == f, ]
        m <- match(x$REGISTRY_ID, p$REGISTRY_ID); s_ref <- x$score[match(p$REGISTRY_ID, x$REGISTRY_ID)]; use <- !is.na(x$rank_ref) & !is.na(m)
        if (!anyNA(s_ref) && any(use)) { a <- hg_rank_discrepancy(p, s_ref, x$rank_ref[use], m[use]); add("rank_discrepancy", a$summary)
          if (nrow(a$pairs)) add("rank_discrepancy_pairs", data.frame(target_storm = s, formulation = f, a$pairs)) } } }
    log("Supplement ", s, " in ", round(as.numeric(difftime(Sys.time(), t0, units = "secs"))), " s"); out$facility <- do.call(rbind, fac); out }
  storms <- sort(unique(sc$consequence$target_storm)); cores <- min(cfg$cores %||% 1L, length(storms))
  res <- if (cores > 1) parallel::mclapply(storms, one, mc.cores = cores, mc.preschedule = FALSE) else lapply(storms, one)
  bad <- vapply(res, inherits, NA, "try-error"); if (any(bad)) stop("Supplement failed for ", paste(storms[bad], collapse = ", "), ": ", as.character(res[[which(bad)[1]]]))
  hg_supplement_outcomes(hg_combine(res), cfg, outcomes)
}

# Headline findings of one cohort recomputed from its study tables, each with numerator, denominator, unit and aggregation so that a reader can check it
hg_study_headlines <- function(t, cohort, k = 50) {
  h <- NULL; row <- function(id, finding, f, num, den, unit, agg, src) h <<- rbind(h, data.frame(cohort = cohort, headline = id, finding = finding, formulation = f, numerator = num,
    denominator = den, value = if (is.na(den) || den == 0) num else num / den, unit = unit, aggregation = agg, source = src, stringsAsFactors = FALSE))
  ce <- t$certification; b <- ce[ce$weighting == "original" & ce$beta == 1, ]
  for (f in c("consequence", "release")) { x <- b[b$formulation == f, ]; tu <- t$turnover[t$turnover$formulation == f, ]; ri <- t$rank_intervals[t$rank_intervals$formulation == f, ]
    ev <- t$environment_vs_history[t$environment_vs_history$formulation == f & t$environment_vs_history$k == k, ]; pl <- sum(pmin(k, x$facilities)); pl5 <- sum(pmin(500, x$facilities))
    row("H01", "top-k places", f, pl, NA, "storm-specific rank positions", "sum over storms of min(k, facilities)", "certification")
    row("H02", "guaranteed in top k", f, sum(x[[paste0("guaranteed", k)]]), pl, "facility-storm pairs / places", "sum over storms", "certification")
    row("H03", "assignment-dependent for top k", f, sum(x[[paste0("dependent", k)]]), NA, "facility-storm pairs", "sum over storms", "certification")
    row("H04", "storms with any assignment-dependent facility", f, sum(x[[paste0("dependent", k)]] > 0), nrow(x), "storms", "count", "certification")
    row("H05", "guaranteed in top 500", f, sum(x$guaranteed500), pl5, "facility-storm pairs / places", "sum over storms", "certification")
    row("H06", "assignment-dependent for top 500", f, sum(x$dependent500), NA, "facility-storm pairs", "sum over storms", "certification")
    row("H07", "storms whose top k can change", f, sum(tu$exact_maximum > 0), nrow(tu), "storms", "count", "turnover")
    row("H08", "median exact maximum turnover where positive", f, stats::median(tu$exact_maximum[tu$exact_maximum > 0]), NA, "places of k", "median over storms", "turnover")
    row("H09", "largest exact maximum turnover", f, max(tu$exact_maximum), k, "places of k", "maximum over storms", "turnover")
    row("H10", "storms where sampling found less than the exact maximum", f, sum(tu$maximum_sampled < tu$exact_maximum), sum(tu$exact_maximum > 0), "storms", "count among storms with positive maximum", "turnover")
    row("H11", "storms where sampling found at most half the exact maximum", f, sum(2 * tu$maximum_sampled <= tu$exact_maximum & tu$exact_maximum > 0), sum(tu$exact_maximum > 0), "storms", "count among storms with positive maximum", "turnover")
    row("H12", "median ratio of sampled to exact maximum", f, stats::median((tu$maximum_sampled / tu$exact_maximum)[tu$exact_maximum > 0]), NA, "ratio", "median over storms with positive maximum", "turnover")
    row("H13", "assignment-dependent facilities that looked stable in every sample", f, sum(tu$apparent_stable), sum(tu$dependent), "facility-storm pairs", "sum over storms", "turnover")
    row("H14", "certified turnover bound attained", f, sum(tu$bound_attained), nrow(tu), "storms", "count", "turnover")
    row("H15", "nominal top-k facilities with a rank interval", f, sum(ri[[paste0("nominal_top", k, "_with_interval")]]), pl, "facility-storm pairs / places", "sum over storms", "rank_intervals")
    row("H16", "facilities entering the top k through history", f, sum(ev$entered_with_history), pl, "facility-storm pairs / places", "sum over storms", "environment_vs_history")
    for (w in unique(ce$weighting)) { y <- ce[ce$weighting == w & ce$formulation == f, ]; for (bt in unique(y$beta)) { z <- y[y$beta == bt, ]
      row("H17", paste0("guaranteed in top k, weighting ", w, ", beta ", bt), f, sum(z[[paste0("guaranteed", k)]]), pl, "facility-storm pairs / places", "sum over storms", "certification") } } }
  if (!is.null(t$recall)) for (i in seq_len(nrow(t$recall))) row("H18", paste0("recall, ", t$recall$method[i], ", k = ", t$recall$k[i], " (quarantined)"), "consequence", t$recall$hits[i], t$recall$positives_in_population[i], "facility-storm positive pairs", "pooled over storms", "recall")
  if (!is.null(t$leakage) && "clean" %in% names(t$leakage)) row("H19", "leakage violations or undated options", "both", sum(t$leakage$incident_on_or_after_cutoff + t$leakage$storm_end_on_or_after_cutoff + t$leakage$target_storm_option + (t$leakage$undated %||% 0)), sum(t$leakage$options), "contributing options", "sum over storms", "leakage")
  row("H20", "1/sqrt(D) near-tied pairs compared exactly", "both", sum(ce$near_ties_checked, na.rm = TRUE), NA, "adjacent pairs", "sum over storms and formulations", "certification")
  if (!is.null(t$solver_ilp)) row("H21", "integer program agrees with certified bounds", "consequence", sum(t$solver_ilp$agree), sum(t$solver_ilp$checked), "facilities", "sum over storms", "solver_ilp")
  if (!is.null(t$solver_replay)) row("H22", "bound witnesses replay", "both", sum(t$solver_replay$agree), sum(t$solver_replay$replayed), "facilities", "sum over storms", "solver_replay")
  if (!is.null(t$solver_states)) row("H23", "components enumerated without disagreement", "both", sum(t$solver_states$brute_checked) - sum(t$solver_states$brute_failed), sum(t$solver_states$components), "components", "sum over storms", "solver_states")
  cap <- t$limitations[grepl("state expansion", t$limitations$message), ]
  if (!is.null(cap) && nrow(cap)) row("H25", "storms not certified: component state expansion exceeds the enumeration cap", "both", length(unique(cap$target_storm)),
                                      length(unique(c(ce$target_storm, cap$target_storm))), "storms", "count", "limitations")
  if (!is.null(t$leave_one_out)) row("H24", "single-incident removals that change the nominal top k", "consequence", sum(t$leave_one_out$incidents_changing_topk), sum(t$leave_one_out$incidents), "incident removals", "sum over storms", "leave_one_out")
  h
}

# Tables of several storm results bound by name (one storm per element), as returned by the study drivers or by pipeline branches
hg_combine <- function(res) lapply(stats::setNames(nm = unique(unlist(lapply(res, names)))), function(n) { x <- Filter(Negate(is.null), lapply(res, `[[`, n))
  v <- unique(unlist(lapply(x, names))); do.call(rbind, lapply(x, function(d) { for (m in setdiff(v, names(d))) d[[m]] <- rep(NA, nrow(d)); d[v] })) })   # tables missing a column in some storms (e.g. no turnover) get NA

# Cohort-level parts of the certification study: guarantee lemmas, temporal leakage and quarantined outcome statistics
hg_study_outcomes <- function(out, cfg, contributions = NULL, env = NULL, periods = NULL, positives = NULL) {
  ks <- unlist(cfg$ks); pw <- cfg$primary; co <- contributions
  out$lemmas <- hg_lemma_audit(out$certification[out$certification$weighting == pw & out$certification$beta == 1, ], out$turnover, ks)
  if (!is.null(periods)) out$leakage <- tryCatch(hg_leakage_audit(co[co$contributes, ], periods, env), error = function(e) data.frame(target_storm = NA, message = conditionMessage(e)))
  if (!is.null(positives)) { ct <- out$facility[out$facility$formulation == "consequence", ]; m <- c("nominal_rank", "environmental_rank", "lower_rank", "upper_rank")
    pos <- positives[positives$target_storm %in% ct$target_storm, ]; out$recall <- hg_recall(ct, pos, m, ks)
    hit <- ct[paste(ct$target_storm, ct$REGISTRY_ID) %in% paste(pos$target_storm, pos$REGISTRY_ID), ]
    if (nrow(hit)) { out$paired <- do.call(rbind, lapply(ks, function(k) cbind(k = k, comparison = "nominal_vs_environmental", hg_paired_tests(hit$nominal_rank <= k, hit$environmental_rank <= k), metric_state = "quarantined")))
      out$bootstrap <- do.call(rbind, lapply(ks, function(k) cbind(k = k, method = "nominal_rank", hg_cluster_bootstrap(hit, hit$target_storm, function(d) mean(d$nominal_rank <= k), cfg$bootstrap, cfg$seed), metric_state = "quarantined"))) } }
  out
}

# Cohort-level parts of the supplement: outcome evidence by certification class, leave-one-storm-out, recurrence and facility-cluster bootstrap (quarantined)
hg_supplement_outcomes <- function(out, cfg, outcomes = NULL) {
  ks <- unlist(cfg$ks); focus <- cfg$focus_storm %||% "AL092017"; if (is.null(out$facility)) return(out)
  if (!is.null(outcomes)) { pos <- unique(outcomes$facility_linked[c("target_storm", "REGISTRY_ID", "overlap_state")]); ct <- out$facility
    out$outcome_evidence <- hg_outcome_evidence(ct, pos, ks, focus = focus); hit <- ct[paste(ct$target_storm, ct$REGISTRY_ID) %in% paste(pos$target_storm, pos$REGISTRY_ID), ]
    out$leave_one_storm_out <- do.call(rbind, lapply(split(hit, hit$formulation), function(h) cbind(formulation = h$formulation[1], hg_leave_one_storm_out(h, ks))))
    sc1 <- ct[ct$formulation == "consequence", ]; nh <- function(x) x[x$target_storm != focus, ]
    out$recurrence <- rbind(hg_recurrence(sc1, "all screened facility-storm rows"), do.call(rbind, lapply(names(outcomes), function(n) { y <- unique(outcomes[[n]][c("target_storm", "REGISTRY_ID")])
      rbind(hg_recurrence(y, paste(n, "positives")), hg_recurrence(nh(y), paste(n, "positives outside", focus))) })))
    z <- table(table(unique(pos[c("target_storm", "REGISTRY_ID")])$REGISTRY_ID)); out$recurrence_frequency <- data.frame(storms = as.integer(names(z)), facilities = as.integer(z))
    h1 <- hit[hit$formulation == "consequence", ]
    if (nrow(h1)) out$bootstrap_facility <- do.call(rbind, lapply(ks, function(k) cbind(k = k, method = c("nominal_rank", "environmental_rank"), cluster = "facility", rbind(
      hg_cluster_bootstrap(h1, h1$REGISTRY_ID, function(d) mean(d$nominal_rank <= k), cfg$bootstrap, cfg$seed), hg_cluster_bootstrap(h1, h1$REGISTRY_ID, function(d) mean(d$environmental_rank <= k), cfg$bootstrap, cfg$seed)), metric_state = "quarantined"))) }
  out$facility <- NULL; out
}
