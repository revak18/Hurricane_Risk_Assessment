# HazardGraph pipeline: Harvey (Texas) test, one target per step.
# Needs HG_ROOT (repo folder), HG_DATA (input files) and HG_REPORTS (output folder), all set in the runner notebook.
library(targets)

root <- Sys.getenv("HG_ROOT"); dat <- Sys.getenv("HG_DATA")
profile   <- "tx_independent_2004_2024"
storm_id  <- "AL092017"           # Harvey
#nrc_years <- c(2005L, 2008L)      # Rita and Ike; use 2004:2025 for the full run
nrc_years <- c(2004:2025)          # all NRC years
#mc_draws  <- 500                  # random samples; 5000 for the full run
mc_draws  <- 5000                  # full run


tar_option_set(packages = c("sf", "terra", "stormwindmodel"), memory = "transient", garbage_collection = TRUE)
for (f in list.files(file.path(root, "final_code", "R"), "\\.R$", full.names = TRUE)) source(f)
hg_proj_network(FALSE)

list(
  # Settings and input files (a changed file reruns only the steps that use it)
  tar_target(config_file, file.path(root, "config", "study.yml"), format = "file"),
  tar_target(hurdat_file, file.path(dat, "hurdat2_atlantic.txt"), format = "file"),
  tar_target(states_file, file.path(dat, "cb_2022_us_state_500k.zip"), format = "file"),
  #tar_target(frs_file,    file.path(dat, "national_single.zip"), format = "file"),
  tar_target(frs_file,    file.path(dat, "SRC16_national_single.zip"), format = "file"),
  
  tar_target(tri_file,    file.path(dat, "US_2016.zip"), format = "file"),
  tar_target(census_file, file.path(dat, "SRC27_tabblock2010_48_pophu.zip"), format = "file"),
  tar_target(nrc_files,   file.path(dat, sprintf("CY%02d.xlsx", nrc_years %% 100)), format = "file"),
  tar_target(settings,     { config_file; hg_config(profile, root)$profile }),
  tar_target(wind_set,     { config_file; hg_config(profile, root)$universal$runtime$wind_model$settings }),
  tar_target(nrc_settings, { config_file; hg_config("nrc_national_2004_2025", root)$profile }),

  # Step 1: storms and facilities
  tar_target(hurdat,  hg_hurdat2(hurdat_file)),
  tar_target(states,  sf::st_read(paste0("/vsizip/", states_file), quiet = TRUE)),
  tar_target(cohort,  hg_independent_cohort(hurdat, states, settings$cohort, settings$cohort$borderline_km)),
  tar_target(inputs,  hg_cohort_inputs(cohort, unlist(settings$historical$census_vintages), settings$historical$tri_cutover)),
  tar_target(catalog, hg_storm_catalog(hurdat, states, unlist(settings$scoring$catalog_years))),
  tar_target(periods, hg_storm_periods(catalog$recent)),
  tar_target(frs,     hg_frs_inventory(frs_file, settings$state_abbr)$data),

  # Step 2: what each facility faced
  tar_target(storm,     cohort[cohort$storm_id == storm_id, ]),
  tar_target(storm_in,  inputs[inputs$storm_id == storm_id, ]),
  tar_target(tri,       hg_tri_history(hg_tri_history_records(tri_file, storm_in$tri_reporting_year, settings$state_abbr), storm_in$tri_reporting_year)$data),
  tar_target(blocks,    hg_census_blocks(census_file, storm_in$population_vintage, settings$census$state_totals[[as.character(storm_in$population_vintage)]])),
  tar_target(rain_zips, file.path(dat, "prism", sprintf("prism_%s.zip", format(seq(storm$start_date, storm$end_date, by = "day"), "%Y%m%d"))), format = "file"),
  tar_target(rain_days, { rain_zips; hg_prism_snapshot(seq(storm$start_date, storm$end_date, by = "day"), file.path(dat, "prism")) }),
  tar_target(environment_result, hg_storm_environment(storm, hg_storm_track(hurdat, storm_id), frs, rain_days, blocks, tri$REGISTRY_ID,
                                                      storm_in$tri_reporting_year, storm_in$population_vintage, wind_set,
                                                      settings$scoring$max_track_distance_km, point_crs = settings$datum$facility_point_epsg)),
  tar_target(facility_env, environment_result$data),

  # Step 3: past incidents
  tar_target(incidents, { x <- hg_nrc_national(Map(function(f, y) hg_nrc_year(f, y, nrc_settings$nrc), nrc_files, nrc_years))$incidents
                          x[x$LOCATION_STATE %in% settings$state_abbr & !x$national_duplicate, ] }),
  tar_target(near, hg_state_exposure(catalog$recent[catalog$recent$storm_id %in% catalog$study$storm_id, ], states, nrc_settings$attribution$state_proximity_km)),
  tar_target(candidates, hg_history_candidates(incidents, frs, nrc_settings$matching, settings$scoring$b8_threshold, catalog$study, catalog$recent, near,
                                               nrc_settings$attribution, unlist(settings$scoring$attribution_period), settings$scoring$b8_floor)),
  tar_target(past, { ready <- facility_env[facility_env$score_ready, ]
    grid <- data.frame(REGISTRY_ID = facility_env$REGISTRY_ID, lat = facility_env$glat, lon = facility_env$glon, registry_date = facility_env$registry_date)
    grid$registry_year <- as.integer(format(grid$registry_date, "%Y"))
    hg_history(candidates$options, periods, storm_id, data.frame(REGISTRY_ID = ready$REGISTRY_ID, target_storm = ready$storm_id), grid, catalog$recent,
               cohort$storm_id, settings$scoring$exposure_radius_km, settings$scoring$primary_weighting, settings$scoring$exposure_rule) }),

  # Step 4: score and rank
  tar_target(scored, hg_score_cohort(facility_env, past, unlist(settings$scoring$weightings), settings$scoring$beta, settings$scoring$ready)),

  # Step 5: certification, turnover and outputs
  tar_target(cert_settings, { z <- c(settings$scoring$certification, ready = settings$scoring$ready, cores = 1L); z$mc_scenarios <- mc_draws; z }),
  tar_target(study, hg_certification_study(facility_env, past$contributions, cert_settings)),
  tar_target(final, hg_study_outcomes(study, cert_settings, past$contributions, facility_env, periods)),
  tar_target(headlines, hg_study_headlines(final, "harvey_test")),
  tar_target(passed, { stopifnot(length(scored) == 4, is.null(final$limitations), all(final$turnover$replay_agree), all(final$solver_ilp$agree == final$solver_ilp$checked),
                                 all(final$solver_replay$agree == final$solver_replay$replayed), all(final$leakage$clean)); TRUE }),
  tar_target(reports, { passed; c(hg_table("harvey_headlines", headlines), hg_table("harvey_certification", final$certification),
                                  hg_figure("harvey_certification", hg_fig_certification(final$certification))) }, format = "file")
)
