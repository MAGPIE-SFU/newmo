vd_eval_data_dir <- file.path(
  results_dir,
  "computed_data",
  "vaccine_proj_ipd"
)

targets_vax_proj_ipd <- list(
  # Select vaccine compositions -----------------------------------------

  tar_target(
    selected_vaccines,
    select_best_vaccines(
      readRDS(designed_vaccines_rds),
      target_size = VD_TARGET_SIZE,
      licensed_vaccines = nfdsmodelling::VACCINE_TYPES["PCV13"]
    ),
    iteration = "list"
  ),

  # Evaluate each vaccine ------------------------------------------------

  tar_target(
    selected_vaccine_results,
    evaluate_vaccine_ipd(
      vaccine = selected_vaccines,
      modelpars = vd_modelpars,
      samodel = samodel,
      invasiveness_lookup = invasiveness_lookup,
      group_lookup = group_lookup,
      meta_clean = meta_clean,
      non_typeable = NON_TYPEABLE,
      n_reps = IPD_N_REPS,
      n_carriage = IPD_N_CARRIAGE,
      seed = IPD_CARRIAGE_SEED
    ),
    pattern = map(selected_vaccines),
    iteration = "list"
  ),

  # Combine cumulative IPD results --------------------------------------

  tar_target(
    vaccine_ipd_composition,
    dplyr::bind_rows(
      setNames(
        purrr::map(
          selected_vaccine_results,
          "cumulative"
        ),
        names(selected_vaccines)
      ),
      .id = "vaccine"
    )
  ),

  # Combine annual IPD results ------------------------------------------

  tar_target(
    vaccine_ipd_yearly,
    dplyr::bind_rows(
      setNames(
        purrr::map(
          selected_vaccine_results,
          "yearly"
        ),
        names(selected_vaccines)
      ),
      .id = "vaccine"
    )
  ),

  # Combine cumulative carriage results ---------------------------------

  tar_target(
    vaccine_carriage_composition,
    dplyr::bind_rows(
      setNames(
        purrr::map(
          selected_vaccine_results,
          "carriage_cumulative"
        ),
        names(selected_vaccines)
      ),
      .id = "vaccine"
    )
  ),

  # Combine annual carriage results ------------------------------------

  tar_target(
    vaccine_carriage_yearly,
    dplyr::bind_rows(
      setNames(
        purrr::map(
          selected_vaccine_results,
          "carriage_yearly"
        ),
        names(selected_vaccines)
      ),
      .id = "vaccine"
    )
  ),

  # Save cumulative IPD results -----------------------------------------

  tar_target(
    vaccine_ipd_composition_rds,
    write_rds_output(
      vaccine_ipd_composition,
      file.path(
        vd_eval_data_dir,
        "best_vax_proj_ipd.rds"
      )
    ),
    format = "file"
  ),

  # Save annual IPD results ---------------------------------------------

  tar_target(
    vaccine_ipd_yearly_rds,
    write_rds_output(
      vaccine_ipd_yearly,
      file.path(
        vd_eval_data_dir,
        "best_vax_proj_ipd_yearly.rds"
      )
    ),
    format = "file"
  ),

  # Save cumulative carriage results ------------------------------------

  tar_target(
    vaccine_carriage_composition_rds,
    write_rds_output(
      vaccine_carriage_composition,
      file.path(
        vd_eval_data_dir,
        "best_vax_proj_carriage.rds"
      )
    ),
    format = "file"
  ),

  # Save annual carriage results ----------------------------------------

  tar_target(
    vaccine_carriage_yearly_rds,
    write_rds_output(
      vaccine_carriage_yearly,
      file.path(
        vd_eval_data_dir,
        "best_vax_proj_carriage_yearly.rds"
      )
    ),
    format = "file"
  ),

  # Combined carriage and IPD composition plot --------------------------

  tar_target(
    vaccine_carriage_ipd_dotplot,
    plot_vaccine_carriage_ipd(
      carriage_data = vaccine_carriage_yearly %>%
        dplyr::filter(year == VAX_COMPOSITION_YEAR),

      ipd_data = vaccine_ipd_yearly %>%
        dplyr::filter(year == VAX_COMPOSITION_YEAR),

      invasiveness_lookup = invasiveness_lookup,
      vaccine_colours = VAX_STRATEGY_COLOURS,
      top_n = VAX_COMPOSITION_TOP_N
    ) +
      ggplot2::labs(
        x = "Projected composition in year 5 post-vaccination (%)"
      )
  ),

  # Save combined plot as Figure 4 --------------------------------------

  tar_target(
    vaccine_carriage_ipd_dotplot_pdf,
    save_plot_output(
      vaccine_carriage_ipd_dotplot,
      file.path(
        results_dir,
        "paper_plots",
        "figure-4.pdf"
      ),
      width = 11,
      height = max(
        10,
        2 +
          0.40 *
            dplyr::n_distinct(
              vaccine_carriage_ipd_dotplot$data$serotype
            )
      )
    ),
    format = "file"
  ),

  # Plot annual total IPD and serotype contributions --------------------

  tar_target(
    vaccine_total_ipd_plot,
    plot_vaccine_total_ipd(
      vaccine_ipd_yearly,
      invasiveness_lookup,
      top_n = IPD_DOT_TOP_N
    )
  ),

  # Save stacked-area IPD plot ------------------------------------------

  tar_target(
    vaccine_total_ipd_pdf,
    save_plot_output(
      vaccine_total_ipd_plot,
      file.path(
        results_dir,
        "plots",
        "vax_proj_ipd",
        "vaccine_total_ipd.pdf"
      ),
      width = 13,
      height = 6
    ),
    format = "file"
  )
)
