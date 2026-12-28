# hg_reporting.R: research tables, figures, bibliography, claims register and QA reports. Tables and figures are written under the reports directory
# (HG_REPORTS) and every file is listed with its checksum in the report manifest. Facility-level data never reach these outputs.
# Requires: hg_core.R (%||%) and the checksum helper hg_sha256()

hg_report_dir <- function(...) { d <- file.path(Sys.getenv("HG_REPORTS", "reports"), ...); dir.create(d, recursive = TRUE, showWarnings = FALSE); d }

# Write one table (CSV, LF line endings, no row names); returns the path
hg_table <- function(name, x, dir = hg_report_dir("tables")) {
  stopifnot(is.data.frame(x))
  if (any(c("REGISTRY_ID", "incident_id", "facility", "facility_position") %in% names(x))) stop("Facility- or incident-level columns do not belong in report tables: ", name)
  p <- file.path(dir, paste0(name, ".csv")); utils::write.csv(x, p, row.names = FALSE, na = "", fileEncoding = "UTF-8"); p
}

# Draw one figure from a specification (a function that plots with base graphics); returns the path
hg_figure <- function(name, spec, dir = hg_report_dir("figures"), width = 10, height = 6) {
  p <- file.path(dir, paste0(name, ".png")); grDevices::png(p, width = width, height = height, units = "in", res = 200); on.exit(grDevices::dev.off()); spec(); p
}

# Manifest of report files: relative path, size and checksum; stops when a listed file is missing
hg_report_manifest <- function(files, root = Sys.getenv("HG_REPORTS", "reports")) {
  files <- sort(unique(unlist(files)))
  if (!length(files)) return(data.frame(path = character(), bytes = numeric(), sha256 = character(), stringsAsFactors = FALSE))
  if (!all(file.exists(files))) stop("Manifest files missing: ", paste(files[!file.exists(files)], collapse = ", "))
  r <- normalizePath(root, mustWork = FALSE); p <- normalizePath(files); inside <- startsWith(p, paste0(r, .Platform$file.sep))
  data.frame(path = ifelse(inside, substring(p, nchar(r) + 2), p), bytes = file.size(files), sha256 = hg_sha256(files), stringsAsFactors = FALSE)
}

# Study cohort: storms, dates, inputs and environment quality control (every cohort storm is kept; missing inputs show as NA)
hg_tab_cohort <- function(cohort, inputs, env_qc) {
  x <- merge(cohort[c("storm_id", "name", "start_date", "end_date", "min_distance_km", "fixes", "days")], inputs[c("storm_id", "tri_reporting_year", "population_vintage", "rainfall_dates")], by = "storm_id", all.x = TRUE)
  q <- env_qc[c("target_storm", "facilities", "score_ready", "tri_matched")]; names(q)[1] <- "storm_id"; merge(x, q, by = "storm_id", all.x = TRUE)
}

# Data sources: frozen snapshots with checksums, and the pipeline's observed checksums of the files it read
hg_tab_sources <- function(root, observed = NULL) {
  s <- utils::read.csv(file.path(root, "manifests", "source_snapshots.csv"), colClasses = "character")
  s <- s[c("source_id", "snapshot_id", "file_name", "bytes", "sha256", "status")]
  if (!is.null(observed)) {
    if (anyDuplicated(basename(observed$path))) warning("Observed files with the same name share one row")
    m <- match(basename(observed$path), s$file_name); s$pipeline_sha256 <- ""; s$pipeline_sha256[stats::na.omit(m)] <- observed$sha256[!is.na(m)]
    s$pipeline_check <- ifelse(s$pipeline_sha256 == "", "not read by the pipeline", ifelse(tolower(s$pipeline_sha256) == tolower(s$sha256), "sha256_match", ifelse(s$sha256 == "", "recorded_first_observation", "sha256_mismatch"))) }
  s
}

# Risk-score and mathematical methodology, with parameter values read from the study profile
hg_tab_methods <- function(cfg) {
  sc <- cfg$profile$scoring; ce <- sc$certification
  data.frame(component = c("Environmental consequence score E", "Environmental release score E", "Historical evidence L", "Prior exposure D", "Weightings w(D)", "Beta",
                           "Priority score", "Assignment", "Exact rank bounds", "Guaranteed top-k", "Exact maximum turnover", "Monte Carlo comparison", "Nominal score", "Missing-candidate budgets", "Outcome evidence"),
    definition = c("mean of the within-storm min-rank percentiles of wind, rainfall and population and the TRI-reporter indicator (integer numerators over 4(n - 1))",
                   "mean of the within-storm min-rank percentiles of wind and rainfall and the TRI-reporter indicator (over 3(n - 1))",
                   "w(D) times the count of prior incidents assigned to the facility; bounds L_min (incidents with every option at the facility) and L_max (any option)",
                   paste0("exposures within ", sc$exposure_radius_km, " km to storms that ended before the target start"),
                   paste(unlist(ce$weightings), collapse = ", "), paste0("1 (primary); ", paste(vapply(ce$betas, function(b) paste0(b[1], "/", b[2]), ""), collapse = ", "), " (sensitivity)"),
                   "E + beta L, ranked with deterministic REGISTRY_ID tie-breaks",
                   "one candidate facility per historical incident; components of incidents sharing facilities; states are distinct facility count vectors",
                   "best and worst rank over every admissible assignment, on integer keys (exact algebraic comparison under 1/sqrt(D))",
                   paste0("worst rank at most k; k = ", paste(unlist(ce$ks), collapse = ", ")),
                   paste0("largest number of top-", ce$turnover_k, " facilities that two admissible assignments can exchange; dynamic programming over attained cut-offs, witnesses replayed"),
                   paste0(ce$mc_scenarios, " scenarios with one uniformly drawn distinct candidate choice per incident (options to the same facility count once; seed ", ce$seed, ")"),
                   "expected counts under uniform options; a point summary that is an assignment only when every expected count is integral and each component vector is a state",
                   paste0("research conservative bounds with ", paste(unlist(ce$miss_budgets), collapse = ", "), " missing incidents per storm (double precision; provisional, SB44)"),
                   paste0("TCEQ ", ce$outcome_set, " outcome set; descriptive and quarantined")),
    guarantee = c(rep("definition", 7), "model input", rep("mathematical, conditional on the model and the candidate sets", 3), "sampling estimate", "none", "conservative, provisional", "none (quarantined)"),
    stringsAsFactors = FALSE)
}

# Solver verification and guarantee checks summed over storms; missing inputs give NA
hg_tab_solver <- function(st) {
  f <- function(x, n, d) if (is.null(x)) c(NA, NA) else c(sum(x[[n]]), sum(x[[d]]))
  g <- function(x, ok) if (is.null(x)) c(NA, NA) else c(sum(ok(x)), nrow(x))
  r <- rbind(lemmas = g(st$lemmas, function(x) x$all_hold %in% TRUE), integer_program = f(st$solver_ilp, "agree", "checked"), witness_replay = f(st$solver_replay, "agree", "replayed"),
             enumeration = if (is.null(st$solver_states)) c(NA, NA) else c(sum(st$solver_states$brute_checked) - sum(st$solver_states$brute_failed), sum(st$solver_states$components)),
             turnover_witnesses = g(st$turnover, function(x) x$replay_agree %in% TRUE), monte_carlo_below_exact = g(st$turnover, function(x) x$maximum_sampled <= x$exact_maximum))
  data.frame(check = rownames(r), passed = r[, 1], total = r[, 2], row.names = NULL)
}

# Figures: certification classes per storm, exact turnover against Monte Carlo, guaranteed places under each weighting and beta
hg_fig_certification <- function(cert, k = 50) function() {
  b <- cert[cert$weighting == "original" & cert$beta == 1, ]; graphics::par(mfrow = c(2, 1), mar = c(6, 4, 2, 1))
  for (f in c("consequence", "release")) { x <- b[b$formulation == f, ]; if (!nrow(x)) next; x <- x[order(x$target_storm), ]; g <- x[[paste0("guaranteed", k)]]; o <- pmax(0, pmin(k, x$facilities) - g)
    graphics::barplot(rbind(g, o), names.arg = x$target_storm, las = 2, cex.names = 0.6, col = c("#2b6a6c", "#c9d9d8"), border = NA, ylab = paste0("top-", k, " places"),
                      main = paste0(f, ": guaranteed places (dark) and places decided by the assignment (light); conditional on the model"), cex.main = 0.8) }
}
hg_fig_turnover <- function(tu) function() {
  x <- tu[tu$exact_maximum > 0, ]; x <- x[order(x$exact_maximum), ]; n <- nrow(x)
  if (!n) { graphics::plot.new(); graphics::title(main = "No storms with positive top-k turnover", cex.main = 0.8); return(invisible(NULL)) }
  graphics::par(mar = c(4, 9, 2, 1))
  graphics::plot(x$exact_maximum, seq_len(n), xlim = c(0, max(x$certified_upper_bound, 1)), yaxt = "n", pch = 19, col = "#2b6a6c", xlab = paste0("top-", tu$k[1], " facilities exchanged"), ylab = "",
                 main = "Exact maximum turnover (filled), certified bound (open) and Monte Carlo maximum (cross)", cex.main = 0.8)
  graphics::points(x$certified_upper_bound, seq_len(n), pch = 1); graphics::points(x$maximum_sampled, seq_len(n), pch = 4, col = "#b5523b")
  graphics::axis(2, seq_len(n), paste(x$target_storm, substr(x$formulation, 1, 3)), las = 1, cex.axis = 0.55)
}
hg_fig_sensitivity <- function(cert, k = 50) function() {
  x <- cert[cert$formulation == "consequence", ]; x$variant <- paste(x$weighting, "beta", x$beta)
  full <- names(which(table(x$target_storm) == length(unique(x$variant)))); x <- x[x$target_storm %in% full, ]   # only storms certified under every variant
  if (!nrow(x)) { graphics::plot.new(); graphics::title(main = "No storm is certified under every weighting and beta", cex.main = 0.8); return(invisible(NULL)) }
  a <- stats::aggregate(x[[paste0("guaranteed", k)]], list(variant = x$variant), sum)
  graphics::par(mar = c(4, 14, 2, 1)); graphics::barplot(a$x, names.arg = a$variant, horiz = TRUE, las = 1, cex.names = 0.7, col = "#2b6a6c", border = NA,
    xlab = paste0("guaranteed top-", k, " places, ", length(full), " storms certified under every variant"), main = "Guaranteed places under each weighting and beta (consequence)", cex.main = 0.8)
}

# Claims-to-evidence register: every headline with its generating function, file, parameters and output artifact
hg_claims_register <- function(headlines, cfg, artifact = "tables/headline_findings.csv") {
  ce <- cfg$profile$scoring$certification
  fn <- c(H01 = "hg_certify_storm", H02 = "hg_certify_storm", H03 = "hg_certify_storm", H04 = "hg_certify_storm", H05 = "hg_certify_storm", H06 = "hg_certify_storm",
          H07 = "hg_turnover", H08 = "hg_turnover", H09 = "hg_turnover", H10 = "hg_turnover; hg_monte_carlo", H11 = "hg_turnover; hg_monte_carlo", H12 = "hg_turnover; hg_monte_carlo",
          H13 = "hg_monte_carlo", H14 = "hg_turnover", H15 = "hg_certify_storm", H16 = "hg_certification_study", H17 = "hg_certify_storm", H18 = "hg_recall", H19 = "hg_leakage_audit",
          H20 = "hg_cert_keys", H21 = "hg_ilp_bounds", H22 = "hg_replay_bounds", H23 = "hg_states_agree", H24 = "hg_leave_one_out", H25 = "hg_component_states")
  if (!all(headlines$headline %in% names(fn))) stop("Headlines without a generating function: ", paste(setdiff(headlines$headline, names(fn)), collapse = ", "))
  md <- c(hg_certify_storm = "hg_certification.R", hg_turnover = "hg_turnover.R", hg_monte_carlo = "hg_sensitivity.R", hg_certification_study = "hg_sensitivity.R", hg_recall = "hg_validation.R",
          hg_leakage_audit = "hg_validation.R", hg_cert_keys = "hg_certification.R", hg_ilp_bounds = "hg_verification.R", hg_replay_bounds = "hg_verification.R", hg_states_agree = "hg_verification.R",
          hg_leave_one_out = "hg_sensitivity.R", hg_component_states = "hg_certification.R")
  pr <- paste0("ks = ", paste(unlist(ce$ks), collapse = "/"), "; primary weighting = ", ce$primary, "; turnover k = ", ce$turnover_k, "; Monte Carlo = ", ce$mc_scenarios, " scenarios, seed ", ce$seed)
  f <- unname(fn[headlines$headline]); state <- ifelse(headlines$headline == "H18", "quarantined outcome evidence", ifelse(headlines$headline %in% c("H19", "H20", "H21", "H22", "H23"), "verification check", ifelse(headlines$headline == "H25", "computational limitation",
    ifelse(headlines$headline %in% c("H10", "H11", "H12", "H13"), "comparison of an exact result with sampling", "mathematical result conditional on the model and admissible candidate assignments"))))
  data.frame(claim = paste(headlines$cohort, headlines$headline, headlines$formulation, sep = ":"), finding = headlines$finding, numerator = headlines$numerator, denominator = headlines$denominator,
             value = headlines$value, unit = headlines$unit, aggregation = headlines$aggregation, generating_function = f,
             file = vapply(strsplit(f, "; "), function(v) paste(unique(md[v]), collapse = "; "), ""), parameters = pr, source_table = headlines$source, artifact = artifact, evidence_state = state, stringsAsFactors = FALSE)
}

# Bibliography: data sources and methods from the source manifests, plus software actually loaded in the run (citation() of each package)
hg_bibliography_report <- function(root, packages, dir = hg_report_dir()) {
  b <- utils::read.csv(file.path(root, "manifests", "bibliography.csv"), colClasses = "character"); bib <- readLines(file.path(root, "manifests", "bibliography.bib"), warn = FALSE)
  key <- function(z, k) { z <- as.character(z); z[1] <- sub("^(@[A-Za-z]+)\\{.*$", paste0("\\1{", k, ","), z[1]); z }
  sw <- lapply(packages, function(p) tryCatch(key(utils::toBibtex(utils::citation(p)[1]), paste0("R-", p)),
                                         error = function(e) c(paste0("@Manual{R-", p, ","), paste0("  title = {", p, ": R package},"), paste0("  note = {version ", tryCatch(as.character(utils::packageVersion(p)), error = function(e) "not installed"), "},"), "}")))
  r <- key(utils::toBibtex(utils::citation()[1]), "R-base")
  writeLines(c(bib, "", r, "", unlist(lapply(sw, function(z) c(z, "")))), file.path(dir, "bibliography.bib"))
  v <- unname(vapply(packages, function(p) tryCatch(as.character(utils::packageVersion(p)), error = function(e) NA_character_), ""))
  x <- rbind(data.frame(key = b$key, kind = ifelse(b$source_id != "", "data source", "method or documentation"), title = b$title, version = "", source_id = b$source_id, stringsAsFactors = FALSE),
             data.frame(key = c("R-base", paste0("R-", packages)), kind = "software", title = c("R", packages), version = c(as.character(getRversion()), v), source_id = "", stringsAsFactors = FALSE))
  utils::write.csv(x, file.path(dir, "bibliography.csv"), row.names = FALSE, na = ""); x
}

# Scientific limitations: every blocker that is not PASS and every claim that is not supportable, stated as unresolved
hg_limitations_report <- function(root, path = file.path(hg_report_dir(), "limitations.md")) {
  sb <- utils::read.csv(file.path(root, "manifests", "scientific_blocker_status.csv"), colClasses = "character"); cl <- utils::read.csv(file.path(root, "manifests", "supportable_claims.csv"), colClasses = "character")
  open <- sb[!(sb$status %in% "PASS"), ]; ns <- cl[!(cl$state %in% "SUPPORTABLE"), ]; cell <- function(x) gsub("[|]", "/", gsub("[\r\n]+", " ", as.character(x)))
  txt <- c("# Scientific limitations", "", "Generated from `manifests/scientific_blocker_status.csv` and `manifests/supportable_claims.csv`.", "",
           "Every certified bound, guaranteed top-k membership and exact turnover value is a mathematical statement conditional on the scoring model, the profile parameters, the B8 = 0.92 registry links and the candidate incident sets. None is evidence of environmental risk, hurricane causation or predictive accuracy. Outcome evidence (TCEQ links) is an algorithmic candidate set and stays quarantined; no result here establishes empirical superiority of any ranking. The 12 original storms are a regression set only.", "",
           paste0("## Unresolved blockers (", nrow(open), ")"), "", "| Blocker | Status | Finding | Remaining gate |", "| --- | --- | --- | --- |",
           sprintf("| %s %s | %s | %s | %s |", cell(open$blocker_id), cell(open$blocker), cell(open$status), cell(open$finding), cell(open$remaining_gate)), "",
           paste0("## Claims that are not supportable or pending (", nrow(ns), ")"), "", "| Claim | State | Limited by |", "| --- | --- | --- |",
           sprintf("| %s %s | %s | %s |", cell(ns$claim_id), cell(ns$claim), cell(ns$state), cell(ns$limited_by)))
  writeLines(txt, path); path
}

# QA report: verification manifests by outcome, blockers, claims, pipeline progress, input checks, tests and regressions
hg_qa_report <- function(manifests, path = file.path(hg_report_dir(), "qa_report.md")) {
  v <- manifests$verification; cell <- function(x) gsub("[|]", "/", gsub("[\r\n]+", " ", as.character(x)))
  tb <- function(x) if (!length(x)) "none" else paste(names(x), x, collapse = "; ")
  oc <- function(x) { col <- intersect(c("outcome", "result"), names(x)); if (length(col)) tb(table(x[[col[1]]])) else "no outcome column" }
  sec <- function(x, col) if (is.null(x) || is.null(x[[col]])) "not available" else tb(table(x[[col]]))
  txt <- c("# HazardGraph QA report", "", paste0("Run: ", manifests$run %||% "", "; profile: ", manifests$profile %||% "", "; commit: ", manifests$commit %||% ""), "",
           "## Verification manifests", "", "| Manifest | Checks | Outcomes |", "| --- | --- | --- |", unname(vapply(names(v), function(n) sprintf("| %s | %d | %s |", cell(n), nrow(v[[n]]), cell(oc(v[[n]]))), "")), "",
           "## Scientific blockers", "", sec(manifests$blockers, "status"), "", "## Supportable claims", "", sec(manifests$claims, "state"), "")
  if (!is.null(manifests$progress)) txt <- c(txt, "## Pipeline targets", "", sec(manifests$progress, "progress"), "")
  if (!is.null(manifests$inputs)) txt <- c(txt, "## Input checks", "", sec(manifests$inputs, "check"), "")
  if (!is.null(manifests$regression)) txt <- c(txt, "## Regressions", "", "| Check | Observed | Expected | Result |", "| --- | --- | --- | --- |",
                                                sprintf("| %s | %s | %s | %s |", cell(manifests$regression$check), cell(manifests$regression$observed), cell(manifests$regression$expected), cell(manifests$regression$result)), "")
  if (!is.null(manifests$tests)) txt <- c(txt, "## Tests", "", sprintf("%d test blocks, %d failed", nrow(manifests$tests), sum(!(manifests$tests$failed %in% 0 & !(manifests$tests$error %in% TRUE)))), "")
  writeLines(txt, path); path
}
