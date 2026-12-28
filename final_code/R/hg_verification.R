# hg_verification.R: independent enumeration, integer programming, witness replay and guarantee checks
# Requires: hg_certification.R (hg_exact_bounds), hg_turnover.R (hg_assignment) and the lpSolve package for hg_ilp_bounds

# Component states by exhaustive enumeration of every assignment (independent of the incremental expansion)
hg_bruteforce_states <- function(a, max_assignments = 1e4) {
  g <- split(seq_len(nrow(a)), a$incident_id); if (prod(lengths(g)) > max_assignments) return(NULL)
  ids <- unique(a$REGISTRY_ID[!is.na(a$REGISTRY_ID)]); ids <- ids[order(ids, method = "radix")]
  F <- matrix(match(a$REGISTRY_ID, ids)[as.matrix(expand.grid(g, KEEP.OUT.ATTRS = FALSE))], ncol = length(g))
  S <- matrix(vapply(seq_along(ids), function(j) rowSums(F == j, na.rm = TRUE), numeric(nrow(F))), nrow = nrow(F))   # one row per assignment even when there is a single assignment
  unique(S, MARGIN = 1)
}
hg_states_agree <- function(st, a, max_assignments = 1e4) { b <- hg_bruteforce_states(a, max_assignments); if (is.null(b)) return(NA); setequal(apply(st$S, 1, paste, collapse = ","), apply(b, 1, paste, collapse = ",")) }

# Rank of every facility under one assignment, recomputed from the option rows alone
hg_replay_ranks <- function(ce, assignment) {
  cnt <- tabulate(match(assignment$REGISTRY_ID, ce$p$REGISTRY_ID), nbins = nrow(ce$p)); key <- ce$keys$key(seq_len(nrow(ce$p)), cnt)
  r <- integer(length(key)); r[order(-key, ce$pos, method = "radix")] <- seq_along(key); r
}

# Replay the exact bounds of selected facilities: the witness states must give the bound rank, by direct ranking
hg_replay_bounds <- function(ce, G, facilities) do.call(rbind, lapply(facilities, function(i) {
  w <- hg_exact_bounds(i, ce$keys$base, ce$owner, ce$KM, ce$pos, which(ce$owner == 0), witness = TRUE)
  lo <- hg_replay_ranks(ce, hg_assignment(G, w$lower_states))[i]; hi <- hg_replay_ranks(ce, hg_assignment(G, w$upper_states))[i]
  data.frame(REGISTRY_ID = ce$p$REGISTRY_ID[i], lower_rank = w$bounds[1], replay_lower = lo, upper_rank = w$bounds[2], replay_upper = hi, agree = lo == w$bounds[1] && hi == w$bounds[2])
}))

# Replay a turnover witness: both assignments ranked directly, the top-k sets compared
hg_replay_turnover <- function(tu, G) {
  if (is.null(tu$witness)) return(data.frame(target_storm = tu$result$target_storm, formulation = tu$result$formulation, replayed = 0L, agree = tu$result$exact_maximum == 0))
  ce <- tu$problem$ce; k <- tu$result$k; tops <- lapply(1:2, function(s) which(hg_replay_ranks(ce, hg_assignment(G, tu$witness$states[s, ])) <= k))
  d <- length(setdiff(tops[[1]], tops[[2]])); data.frame(target_storm = tu$result$target_storm, formulation = tu$result$formulation, replayed = d, agree = d == tu$result$exact_maximum && length(setdiff(tops[[2]], tops[[1]])) == d)
}

# Exact rank extrema by integer programming (lpSolve), an independent solver: one binary per option row and per counted facility;
# NA when any program for an attainable score is infeasible
hg_ilp_bounds <- function(ce, G, i, worst = FALSE, decompose = TRUE) {   # decompose = FALSE solves one program over all components
  if (!requireNamespace("lpSolve", quietly = TRUE)) stop("hg_ilp_bounds needs the lpSolve package")
  own <- ce$owner[i]; key <- ce$keys$key; pos <- ce$pos; base <- ce$keys$base; fixed <- which(ce$owner == 0)
  z <- if (own == 0) base[i] else unique(ce$KM[[own]]$K[, match(i, ce$KM[[own]]$f)])
  oj <- own; if (!decompose && length(G)) { G <- list(list(rows = do.call(rbind, lapply(G, `[[`, "rows")))); oj <- as.integer(own > 0) }
  vals <- vapply(z, function(v) {
    r <- 1 + sum(base[fixed] > v | (base[fixed] == v & pos[fixed] < pos[i]))
    for (j in seq_along(G)) {
      a <- G[[j]]$rows; f <- match(a$REGISTRY_ID, ce$p$REGISTRY_ID); fs <- setdiff(unique(f[!is.na(f)]), i)
      inc <- unique(a$incident_id); n <- nrow(a); m <- length(fs); if (!m && oj != j) next
      nmax <- function(x) sum(f == x, na.rm = TRUE)
      thr <- vapply(fs, function(x) { cs <- 0:nmax(x); kx <- key(rep(x, length(cs)), cs); min(cs[kx > v | (kx == v & pos[x] < pos[i])], Inf) }, 0)   # fewest options that put x ahead of i
      X <- outer(inc, a$incident_id, "==") * 1; Nm <- if (m) outer(fs, f, "==") * 1 else matrix(0, 0, n); Nm[is.na(Nm)] <- 0
      big <- vapply(fs, function(x) nmax(x) + 1, 0); cap <- pmin(thr, big)
      A <- rbind(cbind(X, matrix(0, length(inc), m)), cbind(Nm, -diag(cap, m)), cbind(Nm, -diag(big, m)))
      dir <- c(rep("=", length(inc)), rep(">=", m), rep("<=", m)); rhs <- c(rep(1, length(inc)), rep(0, m), cap - 1)
      if (oj == j) { ci <- as.numeric(f %in% i); cs <- 0:nmax(i); at <- cs[key(rep(i, length(cs)), cs) == v]   # every count at which i holds the score v
        A <- rbind(A, c(ci, numeric(m)), c(ci, numeric(m))); dir <- c(dir, ">=", "<="); rhs <- c(rhs, min(at), max(at)) }
      fit <- lpSolve::lp(if (worst) "max" else "min", c(numeric(n), rep(1, m)), A, dir, rhs, all.bin = TRUE)
      if (fit$status != 0) return(NA_real_); r <- r + round(fit$objval)
    }
    r
  }, 0)
  if (anyNA(vals)) NA_real_ else if (worst) max(vals) else min(vals)
}

# Guarantee checks that must hold for every certified storm; every turnover row (each k) of a storm, formulation and weighting must be within its bound
hg_lemma_audit <- function(audit, turnover = NULL, ks = c(50, 500)) {
  if (!all(c(paste0("guaranteed", ks), paste0("dependent", ks), "facilities") %in% names(audit))) stop("audit lacks the guaranteed, dependent and facilities columns for ks")
  x <- audit[c("target_storm", "formulation", "weighting")]
  for (k in ks) { g <- audit[[paste0("guaranteed", k)]]; d <- audit[[paste0("dependent", k)]]
    x[[paste0("guaranteed_within_", k)]] <- g <= k; x[[paste0("places_covered_", k)]] <- g + d >= k | audit$facilities < k }
  if (!is.null(turnover)) { ok <- tapply(turnover$exact_maximum <= turnover$certified_upper_bound, paste(turnover$target_storm, turnover$formulation, turnover$weighting), all)
    m <- as.vector(ok[paste(x$target_storm, x$formulation, x$weighting)]); x$turnover_within_bound <- is.na(m) | as.logical(m) }
  cols <- setdiff(names(x), c("target_storm", "formulation", "weighting")); x$all_hold <- rowSums(as.matrix(x[cols])) == length(cols); x
}

# Ranks of chosen facilities over every joint state of the components (exhaustive replay), when the number of joint states is small enough
hg_exhaustive_ranks <- function(ce, G, facilities, max_joint = 1e4) {
  if (!length(facilities)) return(data.frame(facility = integer(), REGISTRY_ID = character(), joint_states = integer(), min_rank = numeric(), max_rank = numeric(), stringsAsFactors = FALSE))
  ns <- vapply(G, function(g) nrow(g$S), 0); if (prod(ns) > max_joint) return(NULL)
  grid <- if (length(G)) as.matrix(expand.grid(lapply(ns, seq_len))) else matrix(integer(0), 1, 0)
  R <- matrix(vapply(seq_len(nrow(grid)), function(r) hg_replay_ranks(ce, hg_assignment(G, grid[r, ]))[facilities], numeric(length(facilities))), nrow = length(facilities))
  data.frame(facility = facilities, REGISTRY_ID = ce$p$REGISTRY_ID[facilities], joint_states = nrow(grid), min_rank = apply(R, 1, min), max_rank = apply(R, 1, max))
}
