# hg_validation.R: leakage audits, inspection policies, baseline comparisons and statistics on outcome sets (descriptive while outcomes are quarantined)
# Requires: hg_wilson() and the certification table from hg_certification.R

# Temporal leakage audit of the scored history: no option may use evidence dated on or after the target's first fix, and no facility may be registered after it;
# rows with a missing date or cutoff are counted as undated and are not clean
hg_leakage_audit <- function(contributions, periods, env = NULL) {
  co <- contributions
  if (!nrow(co)) return(data.frame(target_storm = character(), options = integer(), clean = logical(), stringsAsFactors = FALSE))
  cutoff <- periods$storm_start[match(co$target_storm, periods$storm_id)]
  a <- do.call(rbind, lapply(split(seq_len(nrow(co)), co$target_storm), function(k) data.frame(target_storm = co$target_storm[k[1]], options = length(k),
    incident_on_or_after_cutoff = sum(co$incident_date[k] >= cutoff[k], na.rm = TRUE), storm_end_on_or_after_cutoff = sum(co$storm_end[k] >= cutoff[k], na.rm = TRUE),
    target_storm_option = sum(co$storm_id[k] == co$target_storm[k], na.rm = TRUE),
    undated = sum(is.na(cutoff[k]) | is.na(co$incident_date[k]) | is.na(co$storm_end[k])))))
  rownames(a) <- NULL
  if (!is.null(env$registry_date)) { s <- periods$storm_start[match(env$storm_id, periods$storm_id)]; r <- tapply(!is.na(env$registry_date) & !is.na(s) & env$registry_date > s, env$storm_id, sum)
    a$registered_after_start <- as.integer(r[a$target_storm]); a$registered_after_start[is.na(a$registered_after_start)] <- 0L }
  a$clean <- rowSums(a[setdiff(names(a), c("target_storm", "options"))]) == 0; a
}

# Inspection policies for a budget b: nominal ranking, environmental ranking, or guaranteed facilities first (upper rank <= b), then nominal order; ties by identifier
hg_policy <- function(cert, budget, policy = c("nominal", "environmental", "certified_first")) {
  policy <- match.arg(policy); id <- cert$REGISTRY_ID
  o <- switch(policy, nominal = order(cert$nominal_rank, id, method = "radix"), environmental = order(cert$environmental_rank, id, method = "radix"),
              certified_first = order(cert$upper_rank > budget, cert$nominal_rank, id, method = "radix"))
  id[o[seq_len(min(budget, nrow(cert)))]]
}

# Budget table: guaranteed facilities, assignment-dependent places and agreement of the policies for each storm, formulation, weighting, beta and budget
hg_policy_summary <- function(cert, budgets = c(10, 25, 50, 100, 250, 500)) {
  key <- intersect(c("target_storm", "formulation", "weighting", "beta"), names(cert))
  out <- do.call(rbind, lapply(split(cert, cert[key], drop = TRUE), function(x) do.call(rbind, lapply(budgets[budgets <= nrow(x)], function(b) {
    nm <- hg_policy(x, b, "nominal"); en <- hg_policy(x, b, "environmental"); cf <- hg_policy(x, b, "certified_first")
    data.frame(x[1, key, drop = FALSE], budget = b, guaranteed = sum(x$upper_rank <= b), assignment_dependent = sum(x$lower_rank <= b & x$upper_rank > b),
               nominal_environmental_overlap = length(intersect(nm, en)), certified_first_nominal_overlap = length(intersect(cf, nm)))
  }))))
  if (!is.null(out)) rownames(out) <- NULL; out
}

# Recall at k of outcome positives (facility-storm pairs) under several rankings, with Wilson intervals
hg_recall <- function(ranks, positives, methods, k = c(50, 500), conf = 0.95, state = "quarantined") {
  stopifnot(all(methods %in% names(ranks)))
  pk <- unique(paste(positives$target_storm, positives$REGISTRY_ID, sep = "\t"))
  r <- ranks[paste(ranks$target_storm, ranks$REGISTRY_ID, sep = "\t") %in% pk, ]
  do.call(rbind, lapply(methods, function(m) do.call(rbind, lapply(k, function(kk) { h <- sum(r[[m]] <= kk)
    w <- if (nrow(r)) unlist(hg_wilson(h, nrow(r), conf)[c("lower", "upper")]) else c(NA_real_, NA_real_)
    data.frame(method = m, k = kk, positives_in_population = nrow(r), positives_listed = length(pk), hits = h, recall = if (nrow(r)) h / nrow(r) else NA_real_, lower = unname(w[1]), upper = unname(w[2]), metric_state = state, row.names = NULL) }))))
}

# Exact McNemar test of two rankings on the same positives (discordant pairs, two-sided binomial)
hg_paired_tests <- function(a, b) {
  stopifnot(length(a) == length(b), !anyNA(a), !anyNA(b))
  x <- sum(a & !b); y <- sum(!a & b); data.frame(a_only = x, b_only = y, p_value = if (x + y) stats::binom.test(x, x + y)$p.value else 1)
}

# Cluster bootstrap of a statistic over storms (clusters are indexed once; draws match sample(unique(cluster), ..., TRUE) for the same seed; the caller's RNG state is restored)
hg_cluster_bootstrap <- function(x, cluster, stat, B = 2000, seed = 2027, conf = 0.95) {
  old <- if (exists(".Random.seed", envir = globalenv(), inherits = FALSE)) get(".Random.seed", envir = globalenv()) else NULL
  on.exit(if (is.null(old)) { if (exists(".Random.seed", envir = globalenv(), inherits = FALSE)) rm(".Random.seed", envir = globalenv()) } else assign(".Random.seed", old, envir = globalenv()))
  set.seed(seed); u <- unique(cluster); idx <- split(seq_along(cluster), match(cluster, u))
  v <- vapply(seq_len(B), function(i) stat(x[unlist(idx[sample.int(length(u), length(u), TRUE)], use.names = FALSE), , drop = FALSE]), 0)
  data.frame(estimate = stat(x), lower = unname(stats::quantile(v, (1 - conf) / 2, na.rm = TRUE)), upper = unname(stats::quantile(v, 1 - (1 - conf) / 2, na.rm = TRUE)),
             clusters = length(u), B = B, B_valid = sum(!is.na(v)))
}

# Leave-one-storm-out (research cell 343): history-adjusted against environmental top-k hits of outcome positives with each storm excluded in turn
hg_leave_one_storm_out <- function(hit, ks = c(50, 500), a = "nominal_rank", b = "environmental_rank", state = "quarantined") {
  do.call(rbind, lapply(c("none", sort(unique(hit$target_storm))), function(s) { x <- hit[hit$target_storm != s, ]
    do.call(rbind, lapply(ks, function(k) data.frame(excluded_storm = s, k = k, positives = nrow(x), a_hits = sum(x[[a]] <= k), b_hits = sum(x[[b]] <= k),
      gained = sum(x[[a]] <= k & x[[b]] > k), lost = sum(x[[a]] > k & x[[b]] <= k), net_gain = sum(x[[a]] <= k) - sum(x[[b]] <= k), metric_state = state))) }))
}

# Recurrence of facilities across target storms (research cell 352); distinct storms per facility when target_storm is present
hg_recurrence <- function(x, label) {
  u <- if ("target_storm" %in% names(x)) unique(x[c("target_storm", "REGISTRY_ID")]) else x; z <- table(u$REGISTRY_ID); if (!length(z)) return(NULL)
  data.frame(scope = label, observations = nrow(u), unique_facilities = length(z), recurring_facilities = sum(z > 1), observations_from_recurring = sum(z[z > 1]),
             maximum_storms = max(z), recurring_pct = 100 * mean(z > 1))
}

# Outcome evidence against certification classes (research cell 337), aggregate counts only: positives by storm, formulation, k and overlap state;
# cert needs one row per storm, facility and formulation; focus is the storm reported on its own; NULL when there are no outcomes or none match cert
hg_outcome_evidence <- function(cert, outcomes, ks = c(50, 500), state = "quarantined", focus = "AL092017") {
  if (anyDuplicated(cert[c("target_storm", "REGISTRY_ID", "formulation")])) stop("cert needs one row per storm, facility and formulation; filter to one weighting and beta first")
  o <- unique(outcomes[c("target_storm", "REGISTRY_ID", "overlap_state")]); if (!nrow(o)) return(NULL)
  o <- rbind(o, transform(unique(o[c("target_storm", "REGISTRY_ID")]), overlap_state = "all"))
  x <- merge(cert, o, by = c("target_storm", "REGISTRY_ID")); if (!nrow(x)) return(NULL)
  x$group <- ifelse(x$target_storm == focus, focus, "other storms")
  x <- rbind(x, transform(x, group = "all storms")); out <- NULL
  for (g in split(x, list(x$group, x$formulation, x$overlap_state), drop = TRUE)) for (k in ks) { cls <- g[[paste0("top", k)]]
    ent <- cert$formulation == g$formulation[1] & (g$group[1] == "all storms" | (cert$target_storm == focus) == (g$group[1] == focus)) & cert$nominal_rank <= k & cert$environmental_rank > k
    out <- rbind(out, data.frame(group = g$group[1], formulation = g$formulation[1], overlap_state = g$overlap_state[1], k = k, positives = nrow(g), nominal_hits = sum(g$nominal_rank <= k),
      environmental_hits = sum(g$environmental_rank <= k), entered_with_history = sum(ent), positives_entered = sum(g$nominal_rank <= k & g$environmental_rank > k),
      positives_left = sum(g$nominal_rank > k & g$environmental_rank <= k), guaranteed = sum(cls == "guaranteed"), assignment_dependent = sum(cls == "assignment_dependent"),
      guaranteed_outside = sum(cls == "guaranteed_outside"), metric_state = state)) }
  out
}
