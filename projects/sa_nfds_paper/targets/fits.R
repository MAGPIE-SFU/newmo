fits_dir <- file.path(results_dir, "computed_data", "fits")

targets_fits <- list(
  # x(t) used for fitting: frac_sd floored, so rare groups don't dominate the weights
  tar_target(
    xt_fit,
    dplyr::mutate(xt_grouped_uncertainty, frac_sd = pmax(frac_sd, FIT_SD_FLOOR))
  ),

  tar_target(fit_seed, FIT_SEEDS),
  tar_target(
    seq_fit,
    run_sequential_fits(
      samodel,
      xt_fit,
      seed = fit_seed,
      default_pars = DEFAULT_PARS,
      tswitch = T_SWITCH,
      nyears = NYEARS,
      use_switch = FIT_USE_SWITCH,
      use_log = FIT_USE_LOG,
      chain_methods = FIT_CHAIN_METHODS,
      n_rounds = FIT_N_ROUNDS,
      start_from = FIT_START_FROM,
      n_screen = FIT_N_SCREEN,
      maxfeval = FIT_MAXFEVAL,
      rel_tol = FIT_REL_TOL,
      parallel = FIT_PARALLEL,
      n_workers = FIT_N_WORKERS
    ),
    pattern = map(fit_seed),
    iteration = "list"
  ),
  tar_target(
    seq_fit_files,
    write_seed_fit_outputs(seq_fit, fits_dir, FIT_USE_SWITCH),
    pattern = map(seq_fit),
    format = "file"
  ),
  tar_target(
    fit_selection,
    select_best_fits(
      seq_fit,
      samodel,
      xt_fit,
      tswitch = T_SWITCH,
      nyears = NYEARS,
      use_switch = FIT_USE_SWITCH
    )
  ),
  tar_target(
    all_fits_rds,
    write_rds_output(
      fit_selection$all_parameters,
      file.path(fits_dir, "all_fitted_parameters.rds")
    ),
    format = "file"
  ),
  tar_target(
    all_best_fits_rds,
    write_rds_output(
      fit_selection$all_best,
      file.path(fits_dir, "all_best_fitted_parameters.rds")
    ),
    format = "file"
  ),
  tar_target(
    overall_best_fit_rds,
    write_rds_output(
      fit_selection$overall_best,
      file.path(fits_dir, "overall_best_fitted_parameters.rds")
    ),
    format = "file"
  ),
  tar_target(
    fig_overall_best_serotypes_pdf,
    save_plot_output(
      top_sero_plot(
        FIG_SETTINGS$vax_start,
        FIG_SETTINGS$prevax_years,
        FIG_SETTINGS$n_serotypes,
        samodel,
        xt_grouped_uncertainty,
        setNames(sim_overall_best, "Overall best"),
        drop_vt = FALSE,
        vaccine = FIG_SETTINGS$vaccine
      ) +
        ggplot2::labs(title = NULL, subtitle = NULL, caption = NULL),
      file.path(
        results_dir,
        "paper_plots",
        "supplement",
        "overall_best_fit_serotypes.pdf"
      ),
      width = 14,
      height = 10
    ),
    format = "file"
  ),
  tar_target(
    fig_overall_best_gpscs_pdf,
    save_plot_output(
      top_gpsc_plot(
        FIG_SETTINGS$vax_start,
        FIG_SETTINGS$prevax_years,
        FIG_SETTINGS$n_gpsc,
        samodel,
        xt_grouped_uncertainty,
        setNames(sim_overall_best, "Overall best"),
        drop_vt = FALSE,
        vaccine = FIG_SETTINGS$vaccine
      ) +
        ggplot2::labs(title = NULL, subtitle = NULL, caption = NULL),
      file.path(
        results_dir,
        "paper_plots",
        "supplement",
        "overall_best_fit_gpscs.pdf"
      ),
      width = 14,
      height = 10
    ),
    format = "file"
  )
)
