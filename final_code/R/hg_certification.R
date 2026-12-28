# hg_certification.R: assignment graphs, attainable component states, exact integer keys, rank bounds and guaranteed top-k membership
# Requires: hg_core.R, hg_historical.R and hg_scoring.R (hg_weight, hg_rank, hg_rank_exact, hg_frac_parse and the score and priority tables)

# Assignment graph: the distinct choices of each incident with at least one contributing option; non-contributing options carry no facility;
# incidents are joined into a component when they share a contributing facility
hg_assignment_graph <- function(contributions, null_option = FALSE) {
  x <- contributions
  if (!nrow(x)) return(data.frame(target_storm = character(), incident_id = character(), REGISTRY_ID = character(), D = numeric(), component = integer(), stringsAsFactors = FALSE))
  g <- data.frame(target_storm = x$target_storm, incident_id = x$incident_id, REGISTRY_ID = ifelse(x$contributes, x$REGISTRY_ID, NA_character_), D = ifelse(x$contributes, x$D, NA), stringsAsFactors = FALSE)
  g <- g[stats::ave(as.integer(x$contributes), paste(x$target_storm, x$incident_id, sep = "\t"), FUN = max) > 0, ]   # incidents with at least one contributing option, per target storm
  if (null_option && nrow(g)) g <- rbind(g, unique(transform(g[c("target_storm", "incident_id")], REGISTRY_ID = NA_character_, D = NA)))   # missing-candidate scenario: an incident may match no listed facility
  g <- g[!duplicated(g[c("target_storm", "incident_id", "REGISTRY_ID")]), ]   # options to the same facility, or to no facility, are one choice
  g$component <- rep(NA_integer_, nrow(g))
  for (s in unique(g$target_storm)) {
    k <- which(g$target_storm == s); inc <- g$incident_id[k]; f <- g$REGISTRY_ID[k]
    par <- seq_along(unique(inc)); names(par) <- unique(inc); root <- function(v) { while (par[v] != v) v <- par[v]; v }
    for (r in split(match(inc, names(par)), f)) for (v in r[-1]) { a <- root(r[1]); b <- root(v); if (a != b) par[max(a, b)] <- min(a, b) }
    rt <- vapply(seq_along(par), root, 0L); g$component[k] <- match(rt, unique(rt))[match(inc, names(par))]
  }
  g[order(g$target_storm, g$component, g$incident_id), ]
}

# Attainable states of one component: distinct facility count vectors over all assignments (one option per incident), with one witness assignment per state
# rows with equal count vectors are found through an exact integer key (counts in base incidents + 1) when it stays below 2^53; the caps bound memory
hg_component_states <- function(a, max_rows = 2e7, max_cells = 2e8) {
  ids <- unique(a$REGISTRY_ID[!is.na(a$REGISTRY_ID)]); ids <- ids[order(ids, method = "radix")]
  g <- split(seq_len(nrow(a)), a$incident_id); f <- match(a$REGISTRY_ID, ids)
  base <- length(g) + 1; wts <- base^(seq_along(ids) - 1); use_key <- length(ids) > 0 && base^length(ids) < 2^53
  S <- matrix(0L, 1, length(ids)); W <- matrix(0L, 1, 0)
  for (j in g) {
    n <- nrow(S); m <- n * length(j); width <- length(ids) + ncol(W) + 1
    if (m > max_rows || m * width > max_cells)
      stop(sprintf("Component state expansion exceeds %s rows (component of %d incidents, %d facilities, %d options; up to 10^%.1f assignments)",
                   format(min(max_rows, max_cells %/% width), scientific = FALSE), length(g), length(ids), nrow(a), sum(log10(lengths(g)))))
    B <- S[rep(seq_len(n), times = length(j)), , drop = FALSE]; V <- cbind(W[rep(seq_len(n), times = length(j)), , drop = FALSE], rep(j, each = n))
    k <- rep(f[j], each = n); h <- which(!is.na(k)); B[cbind(h, k[h])] <- B[cbind(h, k[h])] + 1L
    keep <- if (use_key) !duplicated(as.vector(B %*% wts)) else !duplicated(B)
    S <- B[keep, , drop = FALSE]; W <- V[keep, , drop = FALSE]
  }
  colnames(S) <- ids; colnames(W) <- names(g)
  list(ids = ids, S = S, W = W, rows = a)
}

# Exact sign of x1*sqrt(s1) + x2*sqrt(s2) + x3*sqrt(s3) for integers |x| < 2^53 and positive integers s; squares are compared in base-2^20 limbs
hg_limbs <- function(x) { x <- abs(x); c(x %% 2^20, (x %/% 2^20) %% 2^20, x %/% 2^40) }
hg_limb_norm <- function(v) { for (i in seq_len(length(v) - 1)) { cr <- v[i] %/% 2^20; v[i] <- v[i] - cr * 2^20; v[i + 1] <- v[i + 1] + cr }; v }
hg_limb_mul <- function(a, b) { r <- numeric(length(a) + length(b)); for (i in seq_along(a)) r[i:(i + length(b) - 1)] <- r[i:(i + length(b) - 1)] + a[i] * b; hg_limb_norm(r) }
hg_big_cmp <- function(a, b) { n <- max(length(a), length(b)); a <- c(a, numeric(n - length(a))); b <- c(b, numeric(n - length(b))); d <- which(a != b); if (!length(d)) 0 else sign(a[max(d)] - b[max(d)]) }
hg_sign2 <- function(x2, s2, x3, s3) { a <- sign(x2); b <- sign(x3); if (a == 0 || b == 0 || a == b) return(if (a != 0) a else b)
  l <- x2^2 * s2; r <- x3^2 * s3; if (max(l, r) >= 2^53) stop("Exact comparison exceeds 2^53"); if (l == r) 0 else if (l > r) a else b }
hg_sign3 <- function(x1, s1, x2, s2, x3, s3) {
  u <- hg_sign2(x2, s2, x3, s3); a <- sign(x1); if (a == 0 || u == 0 || a == u) return(if (a != 0) a else u)
  d <- x1^2 * s1 - x2^2 * s2 - x3^2 * s3; e <- -2 * x2 * x3; k <- s2 * s3
  if (max(abs(c(x1^2 * s1, x2^2 * s2, x3^2 * s3, d, e, k))) >= 2^53) stop("Exact comparison exceeds 2^53")
  sg <- if (d == 0 || e == 0 || sign(d) == sign(e)) sign(if (d != 0) d else e) else {   # sign(d + e*sqrt(k))
    c0 <- hg_big_cmp(hg_limb_mul(hg_limbs(d), hg_limbs(d)), hg_limb_mul(hg_limb_mul(hg_limbs(e), hg_limbs(e)), hg_limbs(k))); if (c0 == 0) 0 else if (c0 > 0) sign(d) else sign(e) }
  if (a > 0) sg else -sg
}

# Exact integer keys for every attainable score of a storm: E scaled to integers, plus count * weight; rational weightings use a common
# integer scale, 1/sqrt(D) uses verified dense ranks of the algebraic values; beta = beta_num / beta_den multiplies L
hg_cert_keys <- function(p, G, weighting = "original", beta_num = 1, beta_den = 1, tol = 1e-9) {
  if (beta_den <= 0 || beta_num < 0) stop("beta_den must be positive and beta_num non-negative")
  n <- nrow(p); den <- p$E_den[1]; D <- p$D_history; act <- unique(unlist(lapply(G, function(g) match(g$ids, p$REGISTRY_ID))))
  if (anyNA(act) || anyNA(D[act]) || any(D[act] < 1)) stop("Component facilities need a prior-exposure denominator")
  mx <- integer(n); for (g in G) { f <- match(g$ids, p$REGISTRY_ID); mx[f] <- pmax(mx[f], apply(g$S, 2, max)) }
  if (weighting != "inverse_square_root") {
    w <- hg_weight(D[act], weighting); gl <- function(a, b) { while (b != 0) { t <- b; b <- a %% b; a <- t }; a }
    scale <- Reduce(function(a, b) a / gl(a, b) * b, unique(c(den, w$den)), 1)   # every weight has numerator 1
    if (scale * beta_den >= 2^53) stop("Integer scale exceeds 2^53")
    e <- p$E_num * (scale / den) * beta_den; lw <- numeric(n); lw[act] <- w$num * scale / w$den * beta_num
    if (any(lw[act] != round(lw[act])) || max(e + lw * mx) >= 2^53) stop("Integer keys exceed 2^53 or are not integral")
    return(list(base = e, key = function(f, cnt) e[f] + lw[f] * cnt, scale = scale * beta_den, exact = TRUE))
  }
  v <- data.frame(f = rep(seq_len(n), mx + 1L), c = sequence(mx + 1L) - 1L)
  v$x <- p$E_num[v$f] / den + beta_num / beta_den * v$c / sqrt(ifelse(is.na(D[v$f]), 1, D[v$f]))
  v <- v[order(v$x, method = "radix"), ]; x <- v$x; Dv <- ifelse(is.na(D[v$f]), 1, D[v$f])
  cmp <- function(i, j) hg_sign3((p$E_num[v$f[i]] - p$E_num[v$f[j]]) * beta_den, Dv[i] * Dv[j], den * beta_num * v$c[i], Dv[j], -den * beta_num * v$c[j], Dv[i])   # sign of value(i) - value(j), scaled by den * beta_den * sqrt(Di * Dj)
  near <- c(FALSE, abs(diff(x)) <= tol * pmax(1, abs(x[-1]))); s <- rep(1, length(x))
  for (i in which(near)) s[i] <- cmp(i, i - 1)
  if (any(s < 0)) stop("Floating-point order of algebraic scores is wrong; exact repair needed")
  r <- cumsum(s > 0); rk <- r[order(v$f, v$c, method = "radix")]; off <- c(0, cumsum(mx + 1L))[seq_len(n)]   # rank of (facility f, count c) is rk[off[f] + c + 1]
  list(base = as.numeric(rk[off + 1L]), key = function(f, cnt) as.numeric(rk[off[f] + cnt + 1L]), scale = NA, exact = TRUE, near_ties_checked = sum(near))
}

# Number of facilities ranked ahead of each q among the reference scores (ties by identifier position; a facility is never ahead of itself at equal score)
hg_ahead <- function(ref, q, pos) { n <- length(pos); o <- order(-c(ref, q), rep(pos, 2), rep(c(1L, 0L), each = n), method = "radix"); a <- integer(2 * n); a[o] <- cumsum(o <= n); a[n + seq_len(n)] }

# Exact rank extrema of one facility over all assignments; components are independent, the facility's own component is conditioned on its score
hg_exact_bounds <- function(i, base, owner, KM, pos, fixed, witness = FALSE) {
  own <- owner[i]; z <- if (own == 0) base[i] else unique(KM[[own]]$K[, match(i, KM[[own]]$f)])
  best <- c(Inf, NA); worst <- c(-Inf, NA); wb <- ww <- NULL
  for (v in z) {
    lo <- hi <- 1 + sum(base[fixed] > v | (base[fixed] == v & pos[fixed] < pos[i])); sl <- sh <- integer(length(KM))
    for (j in seq_along(KM)) {
      m <- KM[[j]]$K; rows <- seq_len(nrow(m)); if (j == own) rows <- which(m[, match(i, KM[[j]]$f)] == v)
      mm <- m[rows, , drop = FALSE]; h <- rowSums(mm > v | (mm == v & rep(pos[KM[[j]]$f] < pos[i], each = nrow(mm))))
      lo <- lo + min(h); hi <- hi + max(h); sl[j] <- rows[which.min(h)]; sh[j] <- rows[which.max(h)]
    }
    if (lo < best[1]) { best <- c(lo, v); wb <- sl }; if (hi > worst[1]) { worst <- c(hi, v); ww <- sh }
  }
  if (witness) list(bounds = c(best[1], worst[1]), lower_states = wb, upper_states = ww) else c(best[1], worst[1])
}

hg_certify <- function(lower, upper, k) ifelse(upper <= k, "guaranteed", ifelse(lower > k, "guaranteed_outside", "assignment_dependent"))

# Certification of one target storm: conservative bounds for all facilities, exact bounds where they straddle a budget, classes per budget
hg_certify_storm <- function(p, G, weighting = "original", ks = c(50, 500), beta_num = 1, beta_den = 1, extra = integer(0)) {
  p <- p[order(p$REGISTRY_ID, method = "radix"), ]; n <- nrow(p); pos <- seq_len(n); t0 <- Sys.time()
  ky <- hg_cert_keys(p, G, weighting, beta_num, beta_den); base <- ky$base; owner <- integer(n); KM <- list(); lo <- hi <- base
  for (j in seq_along(G)) {
    f <- match(G[[j]]$ids, p$REGISTRY_ID); if (any(owner[f] != 0)) stop("A facility belongs to two components"); owner[f] <- j
    K <- matrix(ky$key(rep(f, each = nrow(G[[j]]$S)), as.vector(G[[j]]$S)), nrow(G[[j]]$S)); KM[[j]] <- list(f = f, K = K)
    lo[f] <- apply(K, 2, min); hi[f] <- apply(K, 2, max)
  }
  best <- 1 + hg_ahead(lo, hi, pos); worst <- 1 + hg_ahead(hi, lo, pos) - (hi > lo); fixed <- which(owner == 0)
  j <- sort(unique(c(unlist(lapply(ks, function(k) which(best <= k & worst > k))), extra)))
  if (length(j)) { b <- vapply(j, hg_exact_bounds, numeric(2), base = base, owner = owner, KM = KM, pos = pos, fixed = fixed)
    if (any(b[1, ] < best[j]) || any(b[2, ] > worst[j])) stop("Exact bounds fall outside the conservative bounds"); best[j] <- b[1, ]; worst[j] <- b[2, ] }
  nom <- if (weighting == "inverse_square_root") hg_rank(p$E + beta_num / beta_den * p$L_nom, p$REGISTRY_ID) else {
    if (!isTRUE(p$L_exact[1])) stop("Nominal ranks need exact historical scores")
    l <- hg_frac_parse(p$L_nom_exact); hg_rank_exact(p$REGISTRY_ID, p$E_num * beta_den, p$E_den, l$num * beta_num, l$den) }
  out <- data.frame(target_storm = p$target_storm, REGISTRY_ID = p$REGISTRY_ID, formulation = p$formulation[1], weighting = weighting, beta = beta_num / beta_den,
                    environmental_rank = hg_rank(p$E_num, p$REGISTRY_ID), nominal_rank = nom, lower_rank = best, upper_rank = worst,
                    method = ifelse(pos %in% j, "exact", "conservative"), stringsAsFactors = FALSE)
  for (k in ks) out[[paste0("top", k)]] <- hg_certify(best, worst, k)
  audit <- data.frame(target_storm = p$target_storm[1], formulation = p$formulation[1], weighting = weighting, beta = beta_num / beta_den, facilities = n, integer_scale = ky$scale,
                      components = length(G), states = sum(vapply(G, function(g) nrow(g$S), 0L)), exact_targets = length(j), near_ties_checked = if (is.null(ky$near_ties_checked)) NA else ky$near_ties_checked,
                      seconds = as.numeric(difftime(Sys.time(), t0, units = "secs")))
  for (k in ks) { audit[[paste0("guaranteed", k)]] <- sum(out[[paste0("top", k)]] == "guaranteed"); audit[[paste0("dependent", k)]] <- sum(out[[paste0("top", k)]] == "assignment_dependent") }
  list(cert = out, audit = audit, keys = ky, KM = KM, owner = owner, pos = pos, p = p)
}

# States of every component of one target storm
hg_storm_states <- function(graph, storm, ...) { s <- graph[graph$target_storm == storm, ]; lapply(split(s, s$component), hg_component_states, ...) }

# Nominal attainability (exact): the nominal shares are an admissible assignment only when every component's nominal count vector is one of its states;
# otherwise the nominal score is a fractional average of assignments and its rank need not lie within the certified bounds
hg_nominal_attainability <- function(ce, G) {
  l <- hg_frac_parse(ifelse(is.na(ce$p$L_nom_exact), "0/1", ce$p$L_nom_exact))
  w <- hg_weight(ifelse(is.na(ce$p$D_history), 1, ce$p$D_history), ce$cert$weighting[1]); if (!isTRUE(w$exact)) stop("Nominal attainability needs a rational weighting")
  q <- list(num = l$num * w$den, den = l$den * w$num); int <- q$num %% q$den == 0; target <- q$num / q$den   # nominal expected counts q_nom = L_nom / w(D)
  comp <- vapply(seq_along(G), function(j) { f <- ce$KM[[j]]$f; all(int[f]) && any(rowSums(sweep(G[[j]]$S, 2, target[f], "!=")) == 0) }, NA)
  ct <- ce$cert; below <- ct$nominal_rank < ct$lower_rank; above <- ct$nominal_rank > ct$upper_rank
  data.frame(target_storm = ct$target_storm[1], formulation = ct$formulation[1], weighting = ct$weighting[1], facilities = nrow(ct), historical_facilities = sum(q$num > 0),
             fractional_facilities = sum(!int), components = length(G), attainable_components = sum(comp), nominal_attainable = all(comp),
             nominal_above_upper = sum(above), nominal_below_lower = sum(below), stringsAsFactors = FALSE)
}
