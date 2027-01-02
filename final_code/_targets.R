# HazardGraph pipeline: TX, LA, NC (2004-2024). Needs HG_ROOT, HG_DATA, HG_REPORTS, HG_PROFILE; HG_STORMS optional.
library(targets)

root <- Sys.getenv("HG_ROOT"); dat <- Sys.getenv("HG_DATA")
rep_dir <- Sys.getenv("HG_REPORTS"); profile <- Sys.getenv("HG_PROFILE")
if (!nzchar(root) || !dir.exists(root)) stop("Set HG_ROOT to an existing repo folder")
if (!nzchar(dat)  || !dir.exists(dat))  stop("Set HG_DATA to an existing input folder")
if (!nzchar(rep_dir)) stop("Set HG_REPORTS to an output folder")
dir.create(rep_dir, recursive = TRUE, showWarnings = FALSE)
if (!grepl("^(tx|la|nc)_independent_2004_2024$", profile)) stop("Set HG_PROFILE to tx, la or nc, e.g. tx_independent_2004_2024")

storms <- trimws(strsplit(Sys.getenv("HG_STORMS"), ",")[[1]]); storms <- storms[nzchar(storms)]
tag    <- paste0(substr(profile, 1, 2), "_", if (length(storms)) paste(storms, collapse = "_") else "cohort")
nrc_years <- 2004:2025; mc_draws <- 5000

tar_option_set(packages = c("sf", "terra", "stormwindmodel"), memory = "transient", garbage_collection = TRUE)
for (f in list.files(file.path(root, "final_code", "R"), "\\.R$", full.names = TRUE)) source(f)
hg_proj_network(FALSE)

source_params <- function(sources, id) {
  j <- which(sources$source_id == id)
  if (length(j) != 1L) stop("Expected one source entry for ", id)
  sources$params[[j]]
}

require_table <- function(x, cols, label, nonempty = TRUE) {
  if (!is.data.frame(x) || !all(cols %in% names(x)) || (nonempty && !nrow(x)))
    stop(label, ": missing or empty verification evidence")
  x
}

scoreable_storms <- function(env, ready) {
  s <- env$storm_id[hg_lgl(env[[ready]]) %in% TRUE]
  names(which(table(s) >= 2L))
}

fetch <- function(sources, id, dest, values) {
  link <- source_params(sources, id)$url; dest <- file.path(dat, dest)
  if (is.null(link)) stop(id, " has no download link in sources.csv")
  invisible(lapply(unique(dirname(dest)), dir.create, recursive = TRUE, showWarnings = FALSE))
  readable <- function(f) {
    z <- tryCatch(suppressWarnings(utils::unzip(f, list = TRUE)), error = function(e) NULL)
    is.data.frame(z) && nrow(z) > 0L
  }
  for (i in which(!file.exists(dest))) {
    u <- link; for (k in names(values)) u <- gsub(paste0("{", k, "}"), values[[k]][i], u, fixed = TRUE)
    part <- paste0(dest[i], ".part"); hg_fetch_http(u, part)
    if (!readable(part)) { unlink(part); stop("Not a readable non-empty zip (site may be busy, run again): ", u) }
    if (!file.rename(part, dest[i])) { unlink(part); stop("Could not save ", dest[i]) }
    message("Downloaded ", basename(dest[i])); Sys.sleep(1)
  }
  dest
}

fetch_layer <- function(sources, id, dest, state) {
  dest <- file.path(dat, dest); p <- source_params(sources, id)
  if (is.null(p$url)) stop(id, " has no download link in sources.csv")
  dir.create(dirname(dest), recursive = TRUE, showWarnings = FALSE)
  if (!file.exists(dest)) {
    part <- sub("\\.geojson$", "_part.geojson", dest); hg_fetch_arcgis(p$url, part, where = gsub("{state}", state, p$where, fixed = TRUE), batch = 100)   # more IDs make the link too long
    if (!file.rename(part, dest)) { unlink(part); stop("Could not save ", dest) }
    message("Downloaded ", basename(dest))
  }
  dest
}

kept <- new.env()
blocks_for <- function(vintage, settings) {
  if (!identical(kept$vintage, vintage)) {
    kept$blocks <- NULL; gc(); cs <- settings$census; v <- as.character(vintage)
    kept$blocks <- hg_census_blocks(file.path(dat, cs$files[[v]]), vintage, cs$state_totals[[v]], cs$sf1_positions,
                                    point_crs = settings$datum$census_2000_point_epsg)
    kept$vintage <- vintage
  }
  kept$blocks
}

one_storm <- function(id, cohort, inputs, hurdat, frs, tri, settings, wind_set) {
  s <- cohort[cohort$storm_id == id, ]; i <- inputs[inputs$storm_id == id, ]
  rain <- hg_prism_snapshot(seq(s$start_date, s$end_date, by = "day"), file.path(dat, "prism"))
  hg_storm_environment(s, hg_storm_track(hurdat, id), frs, rain, blocks_for(i$population_vintage, settings),
                       tri$REGISTRY_ID[tri$tri_year == i$tri_reporting_year], i$tri_reporting_year, i$population_vintage, wind_set,
                       settings$scoring$max_track_distance_km, point_crs = settings$datum$facility_point_epsg)
}

list(
  # Config & input files
  tar_target(config_file,  file.path(root, "config", "study.yml"), format = "file"),
  tar_target(settings,     { config_file; hg_config(profile, root)$profile }),
  tar_target(wind_set,     { config_file; hg_config(profile, root)$universal$runtime$wind_model$settings }),
  tar_target(nrc_settings, { config_file; hg_config("nrc_national_2004_2025", root)$profile }),
  tar_target(hurdat_file,  file.path(dat, "hurdat2_atlantic.txt"), format = "file"),
  tar_target(states_file,  file.path(dat, "cb_2022_us_state_500k.zip"), format = "file"),
  tar_target(frs_file,     file.path(dat, "SRC16_national_single.zip"), format = "file"),
  tar_target(nrc_files,    file.path(dat, sprintf("CY%02d.xlsx", nrc_years %% 100)), format = "file"),
  tar_target(sources_file, file.path(root, "config", "sources.csv"), format = "file"),
  tar_target(sources,      { sources_file; hg_sources(root) }),
  tar_target(census_files, { f <- unlist(settings$census$files)
    place <- list(state_name = gsub(" ", "_", state.name[match(settings$state_abbr, state.abb)]), state_lower = tolower(settings$state_abbr), state_fips = settings$state_fips)
    unlist(Map(function(id, year) fetch(sources, id, f[[year]], place), c("SRC26", "SRC27", "SRC28"), c("2000", "2010", "2020")), use.names = FALSE) }, format = "file"),
  tar_target(tri_years,    sort(unique(inputs$tri_reporting_year))),
  tar_target(tri_files,    fetch(sources, "SRC02", sprintf("US_%d.zip", tri_years), list(year = tri_years)), format = "file"),
  tar_target(rain_dates,   { s <- cohort[cohort$storm_id %in% inputs$storm_id, ]
                             sort(unique(unlist(Map(function(a, b) format(seq(a, b, by = "day"), "%Y%m%d"), s$start_date, s$end_date)))) }),
  tar_target(rain_files,   fetch(sources, "SRC24", file.path("prism", sprintf("prism_%s.zip", rain_dates)), list(date = rain_dates)), format = "file"),
  tar_target(input_list,   { f <- c(hurdat_file, states_file, frs_file, nrc_files, census_files, tri_files, rain_files)
                             data.frame(file = substring(f, nchar(dat) + 2), bytes = file.size(f), md5 = unname(tools::md5sum(f))) }),

  # Step 1: storms & facilities
  tar_target(hurdat,  hg_hurdat2(hurdat_file)),
  tar_target(states,  sf::st_read(paste0("/vsizip/", states_file), quiet = TRUE)),
  tar_target(cohort,  hg_independent_cohort(hurdat, states, settings$cohort, settings$cohort$borderline_km)),
  tar_target(inputs,  { x <- hg_cohort_inputs(cohort, unlist(settings$historical$census_vintages), settings$historical$tri_cutover)
                        if (length(bad <- setdiff(storms, x$storm_id))) stop("Not in this state's storm list: ", paste(bad, collapse = ", "))
                        if (length(storms)) x[x$storm_id %in% storms, ] else x }),
  tar_target(catalog, hg_storm_catalog(hurdat, states, unlist(settings$scoring$catalog_years))),
  tar_target(periods, hg_storm_periods(catalog$recent)),
  tar_target(frs,     hg_frs_inventory(frs_file, settings$state_abbr)$data),
  tar_target(tri,     hg_tri_history(do.call(rbind, Map(function(f, y) hg_tri_history_records(f, y, settings$state_abbr), tri_files, tri_years)), tri_years)$data),

  # Step 2: per-storm environment
  tar_target(storm_ids,     inputs$storm_id[order(inputs$population_vintage, inputs$storm_id)]),
  tar_target(environment,   { census_files; rain_files; one_storm(storm_ids, cohort, inputs, hurdat, frs, tri, settings, wind_set) },
             pattern = map(storm_ids), iteration = "list"),
  tar_target(facility_env,  { x <- do.call(rbind, lapply(unname(environment), `[[`, "data")); rownames(x) <- NULL; x }),
  tar_target(storm_summary, do.call(rbind, Map(function(e, s) cbind(target_storm = s, e$summary), unname(environment), storm_ids))),

  # Step 3: past incidents
  tar_target(incidents, { x <- hg_nrc_national(Map(function(f, y) hg_nrc_year(f, y, nrc_settings$nrc), nrc_files, nrc_years))$incidents
                          x[x$LOCATION_STATE %in% settings$state_abbr & !x$national_duplicate, ] }),
  tar_target(near,       hg_state_exposure(catalog$recent[catalog$recent$storm_id %in% catalog$study$storm_id, ], states, nrc_settings$attribution$state_proximity_km)),
  tar_target(candidates, hg_history_candidates(incidents, frs, nrc_settings$matching, settings$scoring$b8_threshold, catalog$study, catalog$recent, near,
                                               nrc_settings$attribution, unlist(settings$scoring$attribution_period), settings$scoring$b8_floor)),
  tar_target(past, { ready <- facility_env[facility_env$score_ready, ]
    grid <- unique(data.frame(REGISTRY_ID = facility_env$REGISTRY_ID, lat = facility_env$glat, lon = facility_env$glon, registry_date = facility_env$registry_date))
    grid$registry_year <- as.integer(format(grid$registry_date, "%Y"))
    hg_history(candidates$options, periods, cohort$storm_id, data.frame(REGISTRY_ID = ready$REGISTRY_ID, target_storm = ready$storm_id), grid, catalog$recent,
               cohort$storm_id, settings$scoring$exposure_radius_km, settings$scoring$primary_weighting, settings$scoring$exposure_rule) }),

  # Step 4: score, rank & TX-only TCEQ outcomes
  tar_target(scored, hg_score_cohort(facility_env, past, unlist(settings$scoring$weightings), settings$scoring$beta, settings$scoring$ready)),
  if (startsWith(profile, "tx")) list(
    tar_target(tceq_files, file.path(dat, c("tceq_adjudicated_consensus_127.csv", "tceq_nrc_overlap_enriched.csv")), format = "file"),
    tar_target(tceq, { rd <- function(f) as.data.frame(readr::read_csv(f, col_types = readr::cols(.default = "c"), progress = FALSE))
      u <- settings$tceq_review_2026_12$outcome_rules
      x <- hg_tceq_outcomes(rd(tceq_files[1]), rd(tceq_files[2]), u$harvey, u$max_site_km, u$address_similarity, u$max_days_apart)
      lapply(x$datasets, function(d) data.frame(target_storm = d$storm_id, REGISTRY_ID = d$registry_id, overlap_state = d$overlap_state)) })
  ) else tar_target(tceq, NULL),
  tar_target(tceq_pairs, if (!is.null(tceq)) unique(tceq$facility_linked[c("target_storm", "REGISTRY_ID")])),

  # Step 5: certification, turnover & verified outputs
  tar_target(cert_settings, { z <- c(settings$scoring$certification, ready = settings$scoring$ready, cores = 1L); z$mc_scenarios <- mc_draws; z }),
  tar_target(study,      hg_certification_study(environment$data, past$contributions[past$contributions$target_storm == storm_ids, ], cert_settings),
             pattern = map(storm_ids, environment), iteration = "list"),
  tar_target(final,      { if (!length(scoreable_storms(facility_env, settings$scoring$ready))) stop("No scoreable storms (need at least two ready facilities)")
                           hg_study_outcomes(hg_combine(unname(study)), cert_settings, past$contributions, facility_env, periods, tceq_pairs) }),
  tar_target(extra,      hg_certification_supplement(environment$data, past$contributions[past$contributions$target_storm == storm_ids, ], cert_settings, past$denominators),
             pattern = map(storm_ids, environment), iteration = "list"),
  tar_target(supplement, { x <- hg_combine(unname(extra)); x$facility <- final$facility; x <- hg_supplement_outcomes(x, cert_settings, tceq)
                           x$nominal_outside$facility_position <- NULL; x }),
  tar_target(headlines,  hg_study_headlines(final, tag)),
  tar_target(passed, {
    exp_wt <- unlist(settings$scoring$weightings); exp_st <- scoreable_storms(facility_env, settings$scoring$ready)
    if (!is.list(scored) || !setequal(names(scored), exp_wt)) stop("Scored cohort missing expected weightings")
    cert <- require_table(final$certification, "target_storm", "Certification")
    turn <- require_table(final$turnover, "replay_agree", "Turnover")
    ilp  <- require_table(final$solver_ilp, c("agree", "checked"), "ILP verification")
    rep  <- require_table(final$solver_replay, c("agree", "replayed"), "Bound replay")
    leak <- require_table(final$leakage, "clean", "Leakage")
    stopifnot(setequal(cert$target_storm, exp_st), !NROW(final$limitations), !NROW(supplement$limitations),
              all(turn$replay_agree %in% TRUE), !anyNA(ilp[c("agree", "checked")]), all(ilp$agree == ilp$checked),
              !anyNA(rep[c("agree", "replayed")]), all(rep$agree == rep$replayed), all(leak$clean %in% TRUE))
    TRUE
  }),
  tar_target(reports, { passed; c(hg_table(paste0(tag, "_headlines"), headlines), hg_table(paste0(tag, "_storms"), storm_summary), hg_table(paste0(tag, "_input_files"), input_list),
                                  hg_table(paste0(tag, "_certification"), final$certification), hg_table(paste0(tag, "_turnover"), final$turnover),
                                  hg_table(paste0(tag, "_environment_vs_history"), final$environment_vs_history),
                                  if (is.data.frame(final$limitations)) hg_table(paste0(tag, "_limitations"), final$limitations),
                                  unlist(lapply(intersect(c("recall", "paired", "bootstrap"), names(final)), function(n) hg_table(paste0(tag, "_", n), final[[n]]))),
                                  unlist(lapply(names(Filter(is.data.frame, supplement)), function(n) hg_table(paste0(tag, "_", n), supplement[[n]]))),
                                  hg_figure(paste0(tag, "_certification"), hg_fig_certification(final$certification)),
                                  hg_figure(paste0(tag, "_turnover"), hg_fig_turnover(final$turnover))) }, format = "file"),

  # Step 6: context-adjusted third score (does not modify the existing scoring targets; reports gated by `passed`)
  tar_target(program_file,     file.path(dat, sprintf("state_combined_%s.zip", tolower(settings$state_abbr))), format = "file"),
  tar_target(mines_file,       file.path(dat, "mrds-csv.zip"), format = "file"),
  # TODO(boundary): switch SRC14 to a national or border-buffered layer to avoid state-boundary truncation
  tar_target(hospitals_file,   fetch_layer(sources, "SRC14", sprintf("hospitals_%s.geojson", tolower(settings$state_abbr)), settings$state_abbr), format = "file"),
  tar_target(context_input_list, { f <- c(program_file, mines_file, hospitals_file)
                                   data.frame(file = substring(f, nchar(dat) + 2), bytes = file.size(f), md5 = unname(tools::md5sum(f))) }),
  tar_target(context_layers,   list(hospitals = hg_geojson_points(hospitals_file, list("STATUS", "OPEN")),
                                    mines = hg_mine_points(mines_file))),
  # TODO(boundary): pass national/border-buffered FRS as program_frs once hg_frs_inventory() interface is confirmed
  tar_target(context,          hg_frs_context(frs[frs$valid_coordinates %in% TRUE, ], program_file,
                                              paste0(toupper(settings$state_abbr), "_ENVIRONMENTAL_INTEREST_FILE.CSV"),
                                              context_layers, point_crs = settings$datum$facility_point_epsg, program_frs = frs)),
  tar_target(context_env,      hg_attach_context(environment$data, context, settings$scoring$ready), pattern = map(environment), iteration = "list"),
  tar_target(context_branch,   hg_context_study(context_env, past$contributions[past$contributions$target_storm == storm_ids, ], cert_settings),
             pattern = map(storm_ids, context_env), iteration = "list"),
  tar_target(context_final,    { if (!length(scoreable_storms(facility_env, settings$scoring$ready))) stop("No scoreable storms for context study")
                                 hg_combine(unname(context_branch)) }),
  tar_target(context_changes,  hg_context_compare(context_final$facility, final$facility[final$facility$formulation == "consequence", ],
                                                  do.call(rbind, unname(context_env)), unlist(cert_settings$ks))),
  tar_target(context_factors,  hg_context_factors(context_final$facility, final$facility[final$facility$formulation == "consequence", ],
                                                  do.call(rbind, unname(context_env)), cert_settings$turnover_k)),
  # Sensitivity check: the same score with context as the plain share of factors present
  tar_target(share_branch,     hg_context_study(context_env, past$contributions[past$contributions$target_storm == storm_ids, ], cert_settings, rule = "share"),
             pattern = map(storm_ids, context_env), iteration = "list"),
  tar_target(share_final,      hg_combine(unname(share_branch))),
  tar_target(share_factors,    hg_context_factors(share_final$facility, final$facility[final$facility$formulation == "consequence", ],
                                                  do.call(rbind, unname(context_env)), cert_settings$turnover_k)),
  tar_target(context_rules,    hg_context_rules(context_final$facility, share_final$facility, final$facility[final$facility$formulation == "consequence", ],
                                                do.call(rbind, unname(context_env)), unlist(cert_settings$ks))),
  tar_target(context_reports,  { passed
    turn <- require_table(context_final$turnover, "replay_agree", "Context turnover")
    cert <- require_table(context_final$certification, "target_storm", "Context certification")
    stopifnot(all(turn$replay_agree %in% TRUE), setequal(cert$target_storm, final$certification$target_storm),
              all(share_final$turnover$replay_agree %in% TRUE), setequal(share_final$certification$target_storm, final$certification$target_storm))
    c(hg_table(paste0(tag, "_context_input_files"), context_input_list), hg_table(paste0(tag, "_context_coverage"), context$summary),
      hg_table(paste0(tag, "_context_certification"), context_final$certification), hg_table(paste0(tag, "_context_turnover"), context_final$turnover),
      hg_table(paste0(tag, "_context_changes"), context_changes), hg_table(paste0(tag, "_context_factors"), context_factors),
      hg_table(paste0(tag, "_context_share_turnover"), share_final$turnover), hg_table(paste0(tag, "_context_share_factors"), share_factors),
      hg_table(paste0(tag, "_context_rules"), context_rules)) }, format = "file"),

  # Final checksum manifest covering both main and context reports (excludes manifest itself)
  tar_target(report_manifest, {
    f <- sort(unique(c(reports, context_reports)))
    hg_table(paste0(tag, "_report_manifest"), data.frame(file = basename(f), bytes = file.size(f), md5 = unname(tools::md5sum(f))))
  }, format = "file")
)
