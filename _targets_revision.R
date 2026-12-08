# Revision targets (Ecology Letters resubmission, Dec 2026). Sourced by _targets.R and appended to its list.
# Functions are in R/revision_*.R. See REVISION.md for the migration notes.

revision_targets <- list(
  # ---------------------------------------------------------------------------
  # Life history
  # ---------------------------------------------------------------------------

  # Archived life-history scores used in the revision (AusTraits dataset Wenk_2026_2, extracted with traits.use from
  # an AusTraits build of the austraits.build flora-extractions branch; see the dataset's build_info$note).
  tar_target(wenk_2026_2_rds, "data/Wenk_2026_2.rds", format = "file"),

  # Wenk_2023, kept for the submitted coding (lh_original) and the "submitted" grid.
  tar_target(rev_lh_wenk2023, life_history_wenk2023(austraits_rds)),
  tar_target(rev_lh_2026, life_history_2026(wenk_2026_2_rds, rev_lh_wenk2023)),
  tar_target(rev_growth_form, growth_form_wenk2022(austraits_rds)),
  tar_target(rev_lh, life_history_codings(rev_lh_2026, rev_growth_form)),

  # All 19 WorldClim bioclim layers (the main pipeline's worldclim_tifs tracks the five it uses). Same download;
  # geodata fetches all 19, so this only adds the other paths. Depend cue off, as for the acquisition targets.
  tar_target(worldclim_tifs_all, download_worldclim(vars = 1:19), format = "file",
    cue = tar_cue(depend = FALSE)
  ),

  # ---------------------------------------------------------------------------
  # State-level status and grid climate
  # ---------------------------------------------------------------------------
  tar_target(rev_state_origin, state_origin_matrix()),
  tar_target(rev_individuals, make_individuals_status(individuals_filtered, rev_lh, rev_state_origin),
    format = "parquet"
  ),
  tar_target(rev_grid_climate_land, make_grid_climate_land(data_grid_climate, worldclim_tifs_all)),
  tar_target(rev_grid_climate_centroid, make_grid_climate_centroid(data_grid_climate, worldclim_tifs_all)),

  # ---------------------------------------------------------------------------
  # Grid tables: main analysis and the SI codings (rev_grid_specs in R/revision_data.R)
  # ---------------------------------------------------------------------------
  tar_target(rev_grids, make_rev_grids(rev_individuals, rev_grid_climate_land, rev_grid_climate_centroid)),
  tar_target(rev_model_frames, purrr::map(rev_grids, rev_model_frame)),

  # ---------------------------------------------------------------------------
  # Main models and the life-history / status sensitivities (was revision/02_models.R). Per coding: interaction fits
  # (richness gaussian on log10 counts, fraction beta-binomial), coefficients, R2 / RSE, partial-residual figure.
  # ---------------------------------------------------------------------------
  tar_map(
    values = tibble::tribble(
      ~coding,          ~grid,                ~tag,
      "main",           "main",               "main",
      "strict",         "strict",             "strict_facultative_as_perennial",
      "submitted",      "submitted",          "submitted_coding",
      "excl_domestic",  "main_excl_domestic", "excl_domestic_naturalised",
      "obligate",       "obligate",           "obligate_facultative_omitted",
      "herbaceous",     "herbaceous",         "herbaceous_only"
    ),
    names = "coding",
    tar_target(rev_set, rev_run_set(rev_model_frames[[grid]])),
    tar_target(rev_coefs_csv, write_revision_csv(rev_set$coefs, paste0("coefficients_", tag, ".csv")), format = "file"),
    tar_target(rev_fit_csv, write_revision_csv(rev_set$fit_tab, paste0("fit_r2_rse_", tag, ".csv")), format = "file"),
    tar_target(rev_partial_png,
      write_revision_plot(rev_partial_plot(rev_partial_data(rev_set$dm)), paste0("fig3_partial_residuals_", tag, ".png"),
        width = 10, height = 9.5, dpi = 250),
      format = "file"
    )
  ),

  # SI comparisons of codings
  tar_target(rev_compare_domestic, rev_compare_sets(list(
    `split by state (main)` = rev_set_main, `naturalised observations excluded` = rev_set_excl_domestic))),
  tar_target(rev_compare_life_history, rev_compare_sets(list(
    `main (facultative = annual)` = rev_set_main, `facultative = perennial` = rev_set_strict,
    `facultative omitted` = rev_set_obligate, `herbaceous only` = rev_set_herbaceous))),
  tar_target(rev_compare_csv, c(
    write_revision_csv(rev_compare_domestic$coefficients, "sensitivity_domestic_invaders_coefficients.csv"),
    write_revision_csv(rev_compare_domestic$fit, "sensitivity_domestic_invaders_fit.csv"),
    write_revision_csv(rev_compare_life_history$coefficients, "sensitivity_life_history_coefficients.csv"),
    write_revision_csv(rev_compare_life_history$fit, "sensitivity_life_history_fit.csv")
  ), format = "file"),

  # Group slopes (main), overdispersion of the fraction model, Moran's I, spatial-smooth sensitivity
  tar_target(rev_slopes_main, rev_slopes_table(rev_set_main$fits)),
  tar_target(rev_overdispersion_main, rev_overdispersion(rev_set_main$dm)),
  tar_target(rev_morans_resid, rev_morans_main(rev_set_main, rev_overdispersion_main)),
  tar_target(rev_spatial_sensitivity, rev_spatial_refit(rev_set_main$dm)),
  tar_target(rev_models_csv, c(
    write_revision_csv(rev_slopes_main, "slopes_by_group_main.csv"),
    write_revision_csv(rev_overdispersion_main$summary, "overdispersion_fraction_model.csv"),
    write_revision_csv(rev_morans_resid, "morans_I_residuals.csv"),
    write_revision_csv(rev_spatial_sensitivity, "spatial_sensitivity_coefficients.csv")
  ), format = "file"),

  # ---------------------------------------------------------------------------
  # Robustness checks, Appendix S2 (R/revision_sensitivity.R)
  # ---------------------------------------------------------------------------

  # Table S8: the 19 WorldClim variables (was step 4)
  tar_target(rev_worldclim, rev_worldclim_table(rev_set_main$dm, worldclim_tifs_all)),
  tar_target(rev_worldclim_csv, c(
    write_revision_csv(rev_worldclim$table, "tableS_worldclim_collinearity_and_added_value.csv"),
    write_revision_csv(rev_worldclim$added_value, "worldclim_added_value_long.csv"),
    write_revision_csv(rev_worldclim$axes, "tableS_worldclim_axes.csv")
  ), format = "file"),

  # Figs S14-S16, Tables S15-S17: record cut-offs (was step 13 b)
  tar_target(rev_cutoffs, rev_cutoff_sensitivity(rev_grids$main)),
  tar_target(rev_cutoffs_csv, write_revision_csv(rev_cutoffs, "cutoff_sensitivity.csv"), format = "file"),
  tar_map(
    values = list(cutoff = c(100, 250, 1000)),
    tar_target(rev_cutoff_png,
      write_revision_plot(rev_partial_plot(rev_partial_data(rev_model_frame(rev_grids$main, cutoff = cutoff))),
        paste0("fig3_partial_residuals_cutoff_", cutoff, ".png"), width = 10, height = 9.5, dpi = 250),
      format = "file"
    )
  ),

  # Table S22: climate over land (was step 9)
  tar_target(rev_grid_climate_land_any, make_grid_climate_land(data_grid_climate, worldclim_tifs_all, min_land = 0)),
  tar_target(rev_land_climate, rev_land_climate_sensitivity(rev_individuals, rev_grids$main, rev_grids$main_centroid,
                                                            rev_grid_climate_land_any)),
  tar_target(rev_land_climate_csv, c(
    write_revision_csv(rev_land_climate$land_fraction, "grid_land_fraction_climate.csv"),
    write_revision_csv(rev_land_climate$climate_agreement, "land_climate_vs_centroid.csv"),
    write_revision_csv(rev_land_climate$slopes, "sensitivity_land_climate_coefficients.csv"),
    write_revision_csv(rev_land_climate$fit, "sensitivity_land_climate_fit.csv")
  ), format = "file"),

  # Fig. S17, Tables S18-S19: rarefaction to 500 records (was step 14). The accumulation is the slow step.
  tar_target(rev_rarefaction_rec, rev_rarefaction_records(rev_individuals, rev_grids$main)),
  tar_target(rev_accumulation, run_accumulation(rev_rarefaction_rec, workers = 10)),
  tar_target(rev_dm_rarefied, rev_rarefied_frame(rev_accumulation, rev_grids$main)),
  tar_target(rev_rarefied, rev_rarefaction(rev_dm_rarefied, rev_set_main)),
  tar_target(rev_rarefied_csv, c(
    write_revision_csv(rev_rarefied$slopes, "rarefaction_slopes.csv"),
    write_revision_csv(rev_rarefied$coefs, "coefficients_rarefied.csv"),
    write_revision_csv(rev_rarefied$fit, "rarefaction_fit.csv")
  ), format = "file"),
  tar_target(rev_rarefied_png,
    write_revision_plot(rev_partial_plot(rev_partial_data(rev_dm_rarefied)), "fig3_partial_residuals_rarefied.png",
      width = 10, height = 9.5, dpi = 250),
    format = "file"
  ),

  # Figs S19-S22, Tables S23-S25: within families (was step 10)
  tar_target(rev_individuals_family, rev_add_family(rev_individuals)),
  tar_target(rev_family_counts, rev_family_species_counts(rev_individuals_family, rev_grids$main)),
  tar_map(
    values = list(family = rev_families_list),
    tar_target(rev_family, rev_family_model(rev_individuals_family, family, rev_grids$main, rev_grid_climate_land)),
    tar_target(rev_family_png,
      write_revision_plot(rev_family_partial_plot(rev_family), paste0("fig3_partial_residuals_family_", family, ".png"),
        width = 10, height = 9.8, dpi = 250),
      format = "file"
    )
  ),
  tar_target(rev_families_slopes_tab, rev_families_slopes(
    list(rev_family_Asteraceae, rev_family_Fabaceae, rev_family_Poaceae), rev_slopes_main, rev_grids$main)),
  tar_target(rev_families_csv, c(
    write_revision_csv(rev_families_slopes_tab, "families_slopes.csv"),
    write_revision_csv(purrr::map_dfr(list(rev_family_Asteraceae, rev_family_Fabaceae, rev_family_Poaceae), "fit"), "families_fit.csv"),
    write_revision_csv(rev_family_counts, "families_species_counts.csv")
  ), format = "file"),
  tar_target(rev_families_png, write_revision_plot(rev_families_plot(rev_families_slopes_tab), "fig_families_slopes.png",
    width = 10, height = 7.5, dpi = 250), format = "file"),

  # Fig. S18, Tables S20-S21: spatial autocorrelation (was steps 11 and 28). The beta-binomial spatial fit takes
  # ~10 min.
  tar_target(rev_dm_spatial, rev_spatial_frame(rev_set_main$dm)),
  tar_target(rev_spatial_fit_annual, rev_spatial_fit(rev_dm_spatial, "n_annual")),
  tar_target(rev_spatial_fit_perennial, rev_spatial_fit(rev_dm_spatial, "n_perennial")),
  tar_target(rev_spatial_fit_frac, rev_spatial_fit(rev_dm_spatial, "frac")),
  tar_target(rev_spatial_fits, list(n_annual = rev_spatial_fit_annual, n_perennial = rev_spatial_fit_perennial,
                                    frac = rev_spatial_fit_frac)),
  tar_target(rev_spatial_correlogram, rev_spatial_correlograms(rev_spatial_fits, rev_dm_spatial)),
  tar_target(rev_spatial_smooth, rev_spatial_smooth_check(rev_set_main$dm, rev_morans_resid)),
  tar_target(rev_spatial_csv, c(
    write_revision_csv(rev_spatial_slopes(rev_spatial_fits), "spatial_glmmTMB_slopes.csv"),
    write_revision_csv(rev_spatial_aic(rev_spatial_fits), "spatial_glmmTMB_aic.csv"),
    write_revision_csv(rev_spatial_correlogram, "spatial_correlograms.csv"),
    write_revision_csv(rev_spatial_smooth, "spatial_smooth_check.csv")
  ), format = "file"),
  tar_target(rev_correlogram_png, write_revision_plot(rev_correlogram_plot(rev_spatial_correlogram),
    "fig_spatial_correlograms.png", width = 10, height = 3.8, dpi = 250), format = "file"),

  # ---------------------------------------------------------------------------
  # Introduced species: native ranges, Fig. 6, residence time, domestic invaders (R/revision_introduced.R)
  # ---------------------------------------------------------------------------
  tar_target(rev_wcvp_origin_tab, rev_wcvp_origin(data_analysis_individuals)),
  tar_target(rev_origin_info_tab, rev_origin_info(rev_wcvp_origin_tab, worldclim_tifs_all)),
  tar_target(rev_tdwg_climate, rev_tdwg_region_climate(worldclim_tifs_all)),
  tar_target(rev_origin_aw, rev_origin_area_weighted(rev_wcvp_origin_tab, rev_tdwg_climate)),
  tar_target(rev_first_records_tab, rev_first_records(gbif_raw, data_analysis_individuals)),
  tar_target(rev_intro_au_climate, rev_introduced_au_climate(rev_individuals, rev_grid_climate_land, rev_origin_info_tab,
                                                             rev_origin_aw, rev_lh)),

  # Fig. 6, Table S5 (was step 5)
  tar_target(rev_origin_stats_tab, rev_origin_stats(rev_intro_au_climate)),
  tar_target(rev_origin_png, write_revision_plot(rev_origin_figure(rev_intro_au_climate, rev_origin_stats_tab, worldclim_tifs_all),
    "fig_origin_vs_australia_3vars.png", width = 13, height = 5.6, dpi = 250), format = "file"),

  # Table S6, Fig. S7: residence time (was step 15)
  tar_target(rev_residence_pd, rev_residence_data(rev_intro_au_climate, rev_first_records_tab)),
  tar_target(rev_residence, rev_residence_time(rev_intro_au_climate, rev_residence_pd)),
  tar_target(rev_residence_png, write_revision_plot(rev_residence_figure(rev_residence_pd, rev_residence$slopes),
    "si/figS_residence_time.png", width = 11, height = 12, dpi = 250), format = "file"),

  # Table S14: domestic invaders (was steps 7 and 27)
  tar_target(rev_domestic, rev_domestic_invaders(rev_individuals, rev_state_origin, rev_growth_form, rev_grid_climate_land,
                                                 rev_lh, rev_origin_info_tab, worldclim_tifs_all)),
  tar_target(rev_tableS14_tabs, rev_tableS14(rev_individuals, rev_domestic)),

  tar_target(rev_introduced_csv, c(
    write_revision_csv(rev_tdwg_climate |> dplyr::transmute(area_code_l3, land_area_km2 = bio12_area,
      bio12_mean = bio12_sum / bio12_area, bio15_mean = bio15_sum / bio15_area, bio8_mean = bio8_sum / bio8_area),
      "tdwg3_region_climate_area.csv"),
    write_revision_csv(rev_origin_aw, "origin_climate_area_weighted.csv"),
    write_revision_csv(rev_first_records_tab, "introduced_first_records.csv"),
    write_revision_csv(rev_intro_au_climate, "introduced_au_climate.csv"),
    write_revision_csv(rev_origin_stats_tab |> dplyr::mutate(dplyr::across(c(slope, slope_low, slope_high, r2, rse), ~ signif(.x, 3))),
      "origin_vs_australia_stats.csv"),
    write_revision_csv(rev_residence$summary, "residence_time_summary.csv"),
    write_revision_csv(rev_residence$slopes_csv, "residence_time_slopes.csv"),
    write_revision_csv(rev_residence$interaction, "residence_time_interaction.csv"),
    write_revision_csv(rev_residence$composition, "residence_time_composition.csv"),
    write_revision_csv(rev_residence$humid_populated, "residence_time_humid_populated.csv"),
    write_revision_csv(rev_residence$humid_trend, "residence_time_humid_trend.csv"),
    write_revision_csv(rev_domestic$parts, "domestic_invaders_species_parts.csv"),
    write_revision_csv(rev_domestic$accessibility, "domestic_vs_exotic_accessibility.csv"),
    write_revision_csv(rev_domestic$states, "domestic_invaders_states.csv"),
    write_revision_csv(rev_domestic$climate_shift, "domestic_vs_exotic_climate_shift.csv"),
    write_revision_csv(rev_domestic$origin_fit, "domestic_vs_exotic_origin_fit.csv"),
    write_revision_csv(rev_tableS14_tabs$composition, "tableS14_composition.csv"),
    write_revision_csv(rev_tableS14_tabs$naturalised, "tableS14_naturalised.csv")
  ), format = "file"),

  # ---------------------------------------------------------------------------
  # Main-text figures and Table 1 (was step 12; R/revision_figures.R). Files in outputs/revision/main/.
  # ---------------------------------------------------------------------------
  tar_target(rev_fig1_png, write_revision_plot(rev_fig1(rev_grid_climate_land, data_ozmaps, data_sea), "main/fig1.png",
    width = 9.5, height = 8), format = "file"),
  tar_target(rev_fig2_png, write_revision_plot(rev_fig2(rev_grids$main, data_ozmaps, data_sea), "main/fig2.png",
    width = 10, height = 11.5), format = "file"),
  tar_target(rev_fig3_png, write_revision_plot(rev_partial_plot(rev_partial_data(rev_set_main$dm)), "main/fig3.png",
    width = 10, height = 9.5, dpi = 250), format = "file"),
  tar_target(rev_fig4_png, write_revision_plot(rev_make_fig4_variant()(rev_grids$main, data_ozmaps, data_sea), "main/fig4.png",
    width = 8.5, height = 11), format = "file"),
  tar_target(rev_fig5_png, write_revision_plot(rev_fig_richness_accessibility(rev_grids$main), "main/fig5.png",
    width = 11.5, height = 11), format = "file"),
  tar_target(rev_fig6_png, write_revision_plot(rev_origin_figure(rev_intro_au_climate, rev_origin_stats_tab, worldclim_tifs_all),
    "main/fig6.png", width = 13, height = 5.6, dpi = 250), format = "file"),
  tar_target(rev_fig5_submitted_png, write_revision_plot(make_fig5(make_prop_annual_collapsed(rev_grids$main), data_ozmaps, data_sea),
    "main/fig5_submitted.png", width = 10, height = 3.5), format = "file"),
  tar_target(rev_table1, rev_table1(rev_individuals)),
  tar_target(rev_table1_csv, write_revision_csv(rev_table1, "main/table1_species_counts.csv"), format = "file"),

  # ---------------------------------------------------------------------------
  # Appendix S1: Table S2, flora totals, SI figures (R/revision_figures.R). Files in outputs/revision/si/.
  # ---------------------------------------------------------------------------
  tar_target(rev_intro_share_fit, rev_intro_share(rev_grids$main)),
  tar_target(rev_flora_totals_tab, rev_flora_totals(rev_lh_wenk2023, rev_lh_2026)),
  tar_target(rev_global_075, rev_global_climate_075(worldclim_tifs_all)),
  tar_target(rev_facultative, rev_facultative_cells(rev_individuals, rev_grids$main, rev_grid_climate_land)),
  tar_target(rev_facultative_tabs, rev_facultative_tables(rev_facultative, rev_individuals, rev_grids$main, rev_grid_climate_land)),
  tar_target(rev_appendix_s1_csv, c(
    write_revision_csv(rev_intro_share_fit$coefficients, "intro_share_annuals_coefficients.csv"),
    write_revision_csv(rev_intro_share_fit$coefficients_centred, "intro_share_annuals_coefficients_centred.csv"),
    write_revision_csv(rev_intro_share_fit$overdispersion, "intro_share_annuals_overdispersion.csv"),
    write_revision_csv(rev_flora_totals_tab, "flora_totals.csv"),
    write_revision_csv(rev_facultative_tabs$by_cell, "facultative_annuals_by_cell.csv"),
    write_revision_csv(rev_facultative_tabs$fit, "facultative_share_climate_fit.csv"),
    write_revision_csv(rev_facultative_tabs$betabinomial, "facultative_share_climate_betabinomial.csv"),
    write_revision_csv(rev_facultative_tabs$native_genera, "facultative_annuals_native_genera.csv")
  ), format = "file"),
  tar_target(rev_si_figures_png, c(
    write_revision_plot(rev_figS_climate_space(rev_global_075, rev_grid_climate_land), "si/figS_climate_space_global.png",
      width = 6.5, height = 4.5),                                                                                  # Fig. S2
    write_revision_plot(make_figS5(rev_grids$main, data_ozmaps, data_sea), "si/figS_sampling_effort_map.png",
      width = 8, height = 3),                                                                                      # Fig. S4
    write_revision_plot(make_figS6(rev_grids$main, fit_effort(rev_grids$main)), "si/figS_sampling_effort_gradients.png",
      width = 10, height = 3.2),                                                                                   # Fig. S5
    write_revision_plot(rev_make_fig4_variant(climate_space_only = TRUE)(rev_grids$main, data_ozmaps, data_sea),
      "si/figS_climate_space_hex.png", width = 8.5, height = 8.6),                                                  # Fig. S6
    write_revision_plot(rev_facultative_map(rev_facultative, data_ozmaps, data_sea), "fig_facultative_annuals_map.png",
      width = 14, height = 8, dpi = 250),                                                                          # Fig. S8
    write_revision_plot(rev_fig2(rev_grids$main, data_ozmaps, data_sea, log = TRUE), "si/figS_richness_log10.png",
      width = 10, height = 8),                                                                                     # Fig. S9
    write_revision_plot(rev_facultative_share_plot(rev_facultative), "fig_facultative_share_vs_climate.png",
      width = 10, height = 3.8, dpi = 250),                                                                        # Fig. S23
    write_revision_plot(rev_facultative_niche_plot(rev_individuals, rev_grids$main, rev_grid_climate_land),
      "si/figS_facultative_niche.png", width = 10, height = 6.5, dpi = 250)                                        # Fig. S24
  ), format = "file")
)
