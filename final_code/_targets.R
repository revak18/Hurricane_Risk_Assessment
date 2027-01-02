# HazardGraph pipeline: one script for Texas, Louisiana and North Carolina, storms of 2004-2024.
# HG_PROFILE picks the state: tx_independent_2004_2024, la_independent_2004_2024 or nc_independent_2004_2024.
# HG_STORMS is optional and limits the run to some storms, e.g. AL092017 for Harvey alone (separate several with commas).
# Needs HG_ROOT (repo folder), HG_DATA (input files) and HG_REPORTS (output folder), all set in the runner notebook.
# Use a separate targets store for each state, and for each limited run.
library(targets)

root <- Sys.getenv("HG_ROOT"); dat <- Sys.getenv("HG_DATA")
profile   <- Sys.getenv("HG_PROFILE")
if (!grepl("^(tx|la|nc)_independent_2004_2024$", profile)) stop("Set HG_PROFILE to the tx, la or nc profile, e.g. tx_independent_2004_2024")
storms    <- trimws(strsplit(Sys.getenv("HG_STORMS"), ",")[[1]])                                  # empty = all storms
tag       <- paste0(substr(profile, 1, 2), "_", if (length(storms)) paste(storms, collapse = "_") else "cohort")   # name used in the output tables
nrc_years <- 2004:2025
mc_draws  <- 5000

tar_option_set(packages = c("sf", "terra", "stormwindmodel"), memory = "transient", garbage_collection = TRUE)
for (f in list.files(file.path(root, "final_code", "R"), "\\.R$", full.names = TRUE)) source(f)
hg_proj_network(FALSE)

# Downloads the files that are not already in the data folder, using the link for that source in config/sources.csv.
# `dest` holds the file names; each entry of `values` fills the {..} parts of the link, one value per file.
fetch <- function(sources, id, dest, values) {
  link <- sources$params[[match(id, sources$source_id)]]$url; dest <- file.path(dat, dest)
  if (is.null(link)) stop(id, " has no download link in sources.csv")
  readable <- function(f) !inherits(tryCatch(suppressWarnings(utils::unzip(f, list = TRUE)), error = identity), "error")
  for (i in which(!file.exists(dest))) {
    u <- link; for (k in names(values)) u <- gsub(paste0("{", k, "}"), values[[k]][i], u, fixed = TRUE)
    part <- paste0(dest[i], ".part"); hg_fetch_http(u, part)
    if (!readable(part)) { unlink(part); stop("Not a zip file (the site may be busy, run again): ", u) }
    file.rename(part, dest[i]); message("Downloaded ", basename(dest[i])); Sys.sleep(1)
  }
  dest
}

# Census blocks stay in memory while consecutive storms use the same census (storms run in census order)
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

# Wind, rain, population and TRI flag at every facility, for one storm
one_storm <- function(id, cohort, inputs, hurdat, frs, tri, settings, wind_set) {
  s <- cohort[cohort$storm_id == id, ]; i <- inputs[inputs$storm_id == id, ]
  rain <- hg_prism_snapshot(seq(s$start_date, s$end_date, by = "day"), file.path(dat, "prism"))
  hg_storm_environment(s, hg_storm_track(hurdat, id), frs, rain, blocks_for(i$population_vintage, settings),
                       tri$REGISTRY_ID[tri$tri_year == i$tri_reporting_year], i$tri_reporting_year, i$population_vintage, wind_set,
                       settings$scoring$max_track_distance_km, point_crs = settings$datum$facility_point_epsg)
}

list(
  # Settings and input files (a changed file reruns only the steps that use it)
  tar_target(config_file, file.path(root, "config", "study.yml"), format = "file"),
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

  # Step 1: storms and facilities
  tar_target(hurdat,  hg_hurdat2(hurdat_file)),
  tar_target(states,  sf::st_read(paste0("/vsizip/", states_file), quiet = TRUE)),
  tar_target(cohort,  hg_independent_cohort(hurdat, states, settings$cohort, settings$cohort$borderline_km)),
  # The storms to score. A limited run still uses the whole cohort as history, so its results equal the full run's.
  tar_target(inputs,  { x <- hg_cohort_inputs(cohort, unlist(settings$historical$census_vintages), settings$historical$tri_cutover)
                        if (length(bad <- setdiff(storms, x$storm_id))) stop("Not in this state's storm list: ", paste(bad, collapse = ", "))
                        if (length(storms)) x[x$storm_id %in% storms, ] else x }),
  tar_target(catalog, hg_storm_catalog(hurdat, states, unlist(settings$scoring$catalog_years))),
  tar_target(periods, hg_storm_periods(catalog$recent)),
  tar_target(frs,     hg_frs_inventory(frs_file, settings$state_abbr)$data),
  tar_target(tri,     hg_tri_history(do.call(rbind, Map(function(f, y) hg_tri_history_records(f, y, settings$state_abbr), tri_files, tri_years)), tri_years)$data),

  # Step 2: what each facility faced (ONE BRANCH PER STORM)
  tar_target(storm_ids,   inputs$storm_id[order(inputs$population_vintage, inputs$storm_id)]),
  tar_target(environment, { census_files; rain_files; one_storm(storm_ids, cohort, inputs, hurdat, frs, tri, settings, wind_set) },
             pattern = map(storm_ids), iteration = "list"),
  tar_target(facility_env, { x <- do.call(rbind, lapply(unname(environment), `[[`, "data")); rownames(x) <- NULL; x }),
  tar_target(storm_summary, do.call(rbind, Map(function(e, s) cbind(target_storm = s, e$summary), unname(environment), storm_ids))),

  # Step 3: past incidents
  tar_target(incidents, { x <- hg_nrc_national(Map(function(f, y) hg_nrc_year(f, y, nrc_settings$nrc), nrc_files, nrc_years))$incidents
                          x[x$LOCATION_STATE %in% settings$state_abbr & !x$national_duplicate, ] }),
  tar_target(near, hg_state_exposure(catalog$recent[catalog$recent$storm_id %in% catalog$study$storm_id, ], states, nrc_settings$attribution$state_proximity_km)),
  tar_target(candidates, hg_history_candidates(incidents, frs, nrc_settings$matching, settings$scoring$b8_threshold, catalog$study, catalog$recent, near,
                                               nrc_settings$attribution, unlist(settings$scoring$attribution_period), settings$scoring$b8_floor)),
  tar_target(past, { ready <- facility_env[facility_env$score_ready, ]
    grid <- unique(data.frame(REGISTRY_ID = facility_env$REGISTRY_ID, lat = facility_env$glat, lon = facility_env$glon, registry_date = facility_env$registry_date))
    grid$registry_year <- as.integer(format(grid$registry_date, "%Y"))
    hg_history(candidates$options, periods, cohort$storm_id, data.frame(REGISTRY_ID = ready$REGISTRY_ID, target_storm = ready$storm_id), grid, catalog$recent,
               cohort$storm_id, settings$scoring$exposure_radius_km, settings$scoring$primary_weighting, settings$scoring$exposure_rule) }),

  # Step 4: score and rank
  tar_target(scored, hg_score_cohort(facility_env, past, unlist(settings$scoring$weightings), settings$scoring$beta, settings$scoring$ready)),

  # TCEQ spill records (Texas only; empty for the other states). Used only to describe results at the end; they never enter the score.
  # The two files are private review records: they come from Drive, and must stay out of the public repository.
  if (startsWith(profile, "tx")) list(
    tar_target(tceq_files, file.path(dat, c("tceq_adjudicated_consensus_127.csv", "tceq_nrc_overlap_enriched.csv")), format = "file"),
    tar_target(tceq, { rd <- function(f) as.data.frame(readr::read_csv(f, col_types = readr::cols(.default = "c"), progress = FALSE))
      u <- settings$tceq_review_2026_12$outcome_rules
      x <- hg_tceq_outcomes(rd(tceq_files[1]), rd(tceq_files[2]), u$harvey, u$max_site_km, u$address_similarity, u$max_days_apart)
      lapply(x$datasets, function(d) data.frame(target_storm = d$storm_id, REGISTRY_ID = d$registry_id, overlap_state = d$overlap_state)) })
  ) else tar_target(tceq, NULL),
  tar_target(tceq_pairs, if (!is.null(tceq)) unique(tceq$facility_linked[c("target_storm", "REGISTRY_ID")])),

  # Step 5: certification and turnover (ONE BRANCH PER STORM), then outputs
  tar_target(cert_settings, { z <- c(settings$scoring$certification, ready = settings$scoring$ready, cores = 1L); z$mc_scenarios <- mc_draws; z }),
  tar_target(study, hg_certification_study(environment$data, past$contributions[past$contributions$target_storm == storm_ids, ], cert_settings),
             pattern = map(storm_ids, environment), iteration = "list"),
  tar_target(final, hg_study_outcomes(hg_combine(unname(study)), cert_settings, past$contributions, facility_env, periods, tceq_pairs)),
  tar_target(extra, hg_certification_supplement(environment$data, past$contributions[past$contributions$target_storm == storm_ids, ], cert_settings, past$denominators),
             pattern = map(storm_ids, environment), iteration = "list"),
  tar_target(supplement, { x <- hg_combine(unname(extra)); x$facility <- final$facility; x <- hg_supplement_outcomes(x, cert_settings, tceq)
                           x$nominal_outside$facility_position <- NULL; x }),
  tar_target(headlines, hg_study_headlines(final, tag)),
  # Storms whose exact turnover is too large to compute are listed in the limitations table, not treated as an error
  # A storm with no facility within reach has nothing to rank, so it is expected to be absent from the certification
  # Step 6: third score, adding context factors (RMP so far). Nothing above depends on it. (ONE BRANCH PER STORM where marked)
  # The EPA state file comes from Drive, so that its contents stay fixed.
  tar_target(program_file, file.path(dat, sprintf("state_combined_%s.zip", tolower(settings$state_abbr))), format = "file"),
  tar_target(context, hg_frs_context(frs, program_file, paste0(settings$state_abbr, "_ENVIRONMENTAL_INTEREST_FILE.CSV"))),
  tar_target(context_env, hg_attach_context(environment$data, context, settings$scoring$ready), pattern = map(environment), iteration = "list"),
  tar_target(context_branch, hg_context_study(context_env, past$contributions[past$contributions$target_storm == storm_ids, ], cert_settings),
             pattern = map(storm_ids, context_env), iteration = "list"),
  tar_target(context_final, hg_combine(unname(context_branch))),
  tar_target(context_changes, hg_context_compare(context_final$facility, final$facility[final$facility$formulation == "consequence", ],
                                                 do.call(rbind, unname(context_env)), unlist(cert_settings$ks))),
  tar_target(context_reports, { stopifnot(all(context_final$turnover$replay_agree), setequal(context_final$certification$target_storm, final$certification$target_storm))
    c(hg_table(paste0(tag, "_context_coverage"), context$summary), hg_table(paste0(tag, "_context_certification"), context_final$certification),
      hg_table(paste0(tag, "_context_turnover"), context_final$turnover), hg_table(paste0(tag, "_context_changes"), context_changes)) }, format = "file"),

  tar_target(passed, { stopifnot(length(scored) == 4, setequal(final$certification$target_storm, facility_env$storm_id[facility_env$score_ready]), is.null(supplement$limitations),
                                 all(final$turnover$replay_agree), all(final$solver_ilp$agree == final$solver_ilp$checked),
                                 all(final$solver_replay$agree == final$solver_replay$replayed), all(final$leakage$clean)); TRUE }),
  tar_target(reports, { passed; c(hg_table(paste0(tag, "_headlines"), headlines), hg_table(paste0(tag, "_storms"), storm_summary), hg_table(paste0(tag, "_input_files"), input_list),
                                  hg_table(paste0(tag, "_certification"), final$certification), hg_table(paste0(tag, "_turnover"), final$turnover),
                                  hg_table(paste0(tag, "_environment_vs_history"), final$environment_vs_history),
                                  if (is.data.frame(final$limitations)) hg_table(paste0(tag, "_limitations"), final$limitations),
                                  unlist(lapply(intersect(c("recall", "paired", "bootstrap"), names(final)), function(n) hg_table(paste0(tag, "_", n), final[[n]]))),
                                  unlist(lapply(names(Filter(is.data.frame, supplement)), function(n) hg_table(paste0(tag, "_", n), supplement[[n]]))),
                                  hg_figure(paste0(tag, "_certification"), hg_fig_certification(final$certification)),
                                  hg_figure(paste0(tag, "_turnover"), hg_fig_turnover(final$turnover))) }, format = "file")
)
