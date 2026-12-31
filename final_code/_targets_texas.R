# HazardGraph pipeline: all 32 Texas storms, 2004-2024. Same steps as the Harvey run, repeated once per storm where marked.
# Needs HG_ROOT (repo folder), HG_DATA (input files) and HG_REPORTS (output folder), all set in the runner notebook.
library(targets)

root <- Sys.getenv("HG_ROOT"); dat <- Sys.getenv("HG_DATA")
profile   <- "tx_independent_2004_2024"
nrc_years <- 2004:2025
mc_draws  <- 5000

tar_option_set(packages = c("sf", "terra", "stormwindmodel"), memory = "transient", garbage_collection = TRUE)
for (f in list.files(file.path(root, "final_code", "R"), "\\.R$", full.names = TRUE)) source(f)
hg_proj_network(FALSE)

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
  tar_target(census_files, file.path(dat, unlist(settings$census$files)), format = "file"),
  tar_target(tri_years,    sort(unique(inputs$tri_reporting_year))),
  tar_target(tri_files,    file.path(dat, sprintf("US_%d.zip", tri_years)), format = "file"),
  tar_target(rain_files,   file.path(dat, "prism", sprintf("prism_%s.zip", sort(unique(unlist(Map(function(a, b)
                             format(seq(a, b, by = "day"), "%Y%m%d"), cohort$start_date, cohort$end_date)))))), format = "file"),
  tar_target(tceq_files,   file.path(dat, c("tceq_adjudicated_consensus_127.csv", "tceq_nrc_overlap_enriched.csv")), format = "file"),

  # Step 1: storms and facilities
  tar_target(hurdat,  hg_hurdat2(hurdat_file)),
  tar_target(states,  sf::st_read(paste0("/vsizip/", states_file), quiet = TRUE)),
  tar_target(cohort,  hg_independent_cohort(hurdat, states, settings$cohort, settings$cohort$borderline_km)),
  tar_target(inputs,  hg_cohort_inputs(cohort, unlist(settings$historical$census_vintages), settings$historical$tri_cutover)),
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

  # TCEQ spill records matched to facilities. Used only to describe results at the end; they never enter the score.
  tar_target(tceq, { rd <- function(f) as.data.frame(readr::read_csv(f, col_types = readr::cols(.default = "c"), progress = FALSE))
    u <- settings$tceq_review_2026_12$outcome_rules
    x <- hg_tceq_outcomes(rd(tceq_files[1]), rd(tceq_files[2]), u$harvey, u$max_site_km, u$address_similarity, u$max_days_apart)
    lapply(x$datasets, function(d) data.frame(target_storm = d$storm_id, REGISTRY_ID = d$registry_id, overlap_state = d$overlap_state)) }),
  tar_target(tceq_pairs, unique(tceq$facility_linked[c("target_storm", "REGISTRY_ID")])),

  # Step 5: certification and turnover (ONE BRANCH PER STORM), then outputs
  tar_target(cert_settings, { z <- c(settings$scoring$certification, ready = settings$scoring$ready, cores = 1L); z$mc_scenarios <- mc_draws; z }),
  tar_target(study, hg_certification_study(environment$data, past$contributions[past$contributions$target_storm == storm_ids, ], cert_settings),
             pattern = map(storm_ids, environment), iteration = "list"),
  tar_target(final, hg_study_outcomes(hg_combine(unname(study)), cert_settings, past$contributions, facility_env, periods, tceq_pairs)),
  tar_target(extra, hg_certification_supplement(environment$data, past$contributions[past$contributions$target_storm == storm_ids, ], cert_settings, past$denominators),
             pattern = map(storm_ids, environment), iteration = "list"),
  tar_target(supplement, { x <- hg_combine(unname(extra)); x$facility <- final$facility; x <- hg_supplement_outcomes(x, cert_settings, tceq)
                           x$nominal_outside$facility_position <- NULL; x }),
  tar_target(headlines, hg_study_headlines(final, "cohort32")),
  tar_target(passed, { stopifnot(length(scored) == 4, setequal(final$turnover$target_storm, cohort$storm_id), is.null(final$limitations), is.null(supplement$limitations),
                                 all(final$turnover$replay_agree), all(final$solver_ilp$agree == final$solver_ilp$checked),
                                 all(final$solver_replay$agree == final$solver_replay$replayed), all(final$leakage$clean)); TRUE }),
  tar_target(reports, { passed; c(hg_table("texas_headlines", headlines), hg_table("texas_storms", storm_summary),
                                  hg_table("texas_certification", final$certification), hg_table("texas_turnover", final$turnover),
                                  hg_table("texas_environment_vs_history", final$environment_vs_history),
                                  unlist(lapply(intersect(c("recall", "paired", "bootstrap"), names(final)), function(n) hg_table(paste0("texas_", n), final[[n]]))),
                                  unlist(lapply(names(Filter(is.data.frame, supplement)), function(n) hg_table(paste0("texas_", n), supplement[[n]]))),
                                  hg_figure("texas_certification", hg_fig_certification(final$certification)),
                                  hg_figure("texas_turnover", hg_fig_turnover(final$turnover))) }, format = "file")
)
