vd_data_dir <- file.path(results_dir, "computed_data", "vaccine_design")

targets_vaccine_design <- list(
  # ---- Parameter sets: the best fit of every seed (includes the overall best) ----
  tar_target(
    vd_fits,
    fit_selection$all_best |>
      dplyr::group_by(seed) |>
      dplyr::slice_min(score, n = 1, with_ties = FALSE) |>
      dplyr::ungroup()
  ),
  tar_target(
    vd_modelpars_all,
    setNames(
      lapply(seq_len(nrow(vd_fits)), function(i) {
        fit_modelpars(vd_fits[i, ], tswitch = 0)
      }),
      vd_fits$key
    )
  ),
  # the overall best fit's parameters (used for the main figures)
  tar_target(
    vd_modelpars,
    vd_modelpars_all[[fit_selection$overall_best$key]]
  ),

  # ---- One exhaustive search, every vaccine scored under every parameter set ----
  tar_target(
    designed_vaccines_all,
    design_vaccines(
      vd_modelpars_all,
      samodel,
      xt_grouped_uncertainty,
      invasiveness_lookup,
      group_lookup,
      base_vaccine = VACCINE_TYPES[["PCV7"]],
      candidate_vaccines = VACCINE_TYPES[VD_CANDIDATE_VACCINES],
      prevax_years = PREVAX_YEARS,
      direct_size = VD_DIRECT_SIZE,
      target_size = VD_TARGET_SIZE,
      n_extra = VD_N_EXTRA,
      exclude_serotypes = VD_EXCLUDE_SEROTYPES,
      years = VD_SCORE_YEARS,
      n_cores = VD_N_CORES
    )
  ),
  tar_target(
    designed_vaccines_all_rds,
    write_rds_output(
      designed_vaccines_all,
      file.path(
        vd_data_dir,
        paste0("vaccines-", VD_TARGET_SIZE, "valent_all_fits.rds")
      )
    ),
    format = "file"
  ),

  # the overall best fit's design (main heatmap, rank plot, tables)
  tar_target(
    designed_vaccines,
    designed_vaccines_all |>
      dplyr::filter(fit == fit_selection$overall_best$key) |>
      dplyr::select(-fit)
  ),
  tar_target(
    designed_vaccines_rds,
    write_rds_output(
      designed_vaccines,
      file.path(vd_data_dir, paste0("vaccines-", VD_TARGET_SIZE, "valent.rds"))
    ),
    format = "file"
  ),

  # ---- Supplementary figure: invasiveness and IPD contribution by vaccine -------
  tar_target(
    vaccine_candidates_pdf,
    save_plot_output(
      plot_vaccine_candidates(
        vaccine_candidate_data(
          xt_grouped_uncertainty,
          invasiveness_lookup,
          VACCINE_TYPES[VD_CANDIDATE_VACCINES],
          PREVAX_YEARS
        )
      ),
      file.path(
        results_dir,
        "plots",
        "vaccine_design",
        "vaccine_candidates.pdf"
      ),
      width = 11,
      height = 12
    ),
    format = "file"
  ),

  # ---- Main figures: overall best fit ----------------------------------------
  # Score the licensed vaccines the same way as the invented ones
  tar_target(
    licensed_vaccine_ipd,
    sapply(HEATMAP_VACCINES, function(v) {
      score_vaccine(
        vd_modelpars,
        VACCINE_TYPES[[v]],
        samodel,
        invasiveness_lookup,
        group_lookup,
        years = VD_SCORE_YEARS
      )
    })
  ),
  tar_target(
    vaccine_heatmap,
    plot_vaccine_heatmap(
      VACCINE_TYPES[HEATMAP_VACCINES],
      licensed_vaccine_ipd,
      designed_vaccines,
      setdiff(samodel$st, VD_EXCLUDE_SEROTYPES), # remove the excluded serotypes from the heatmap
      n_exhaustive = HEATMAP_N_EXHAUSTIVE,
      method_labels = HEATMAP_METHOD_LABELS
    )
  ),
  tar_target(
    vaccine_heatmap_pdf,
    save_plot_output(
      vaccine_heatmap$plot,
      file.path(results_dir, "paper_plots", "figure-3b.pdf"),
      width = vaccine_heatmap$width,
      height = vaccine_heatmap$height
    ),
    format = "file"
  ),
  tar_target(
    vaccine_ranks_pdf,
    save_plot_output(
      plot_vaccine_ranks(
        designed_vaccines,
        # This removes the PCV15 because of overlapping labels
        # licensed_vaccine_ipd[names(licensed_vaccine_ipd) != "PCV15"],
        licensed_vaccine_ipd,
        n_top = VD_RANK_N_TOP,
        n_sample = VD_RANK_N_SAMPLE,
        method_labels = HEATMAP_METHOD_LABELS
      ),
      file.path(results_dir, "paper_plots", "figure-3a.pdf"),
      width = 10,
      height = 6
    ),
    format = "file"
  ),

  # ---- Supplement: a heatmap for the best fit of every other seed --------------
  tar_target(
    vd_other_keys,
    setdiff(vd_fits$key, fit_selection$overall_best$key)
  ),
  tar_target(
    licensed_vaccine_ipd_fit,
    sapply(HEATMAP_VACCINES, function(v) {
      score_vaccine(
        vd_modelpars_all[[vd_other_keys]],
        VACCINE_TYPES[[v]],
        samodel,
        invasiveness_lookup,
        group_lookup,
        years = VD_SCORE_YEARS
      )
    }),
    pattern = map(vd_other_keys),
    iteration = "list"
  ),
  tar_target(
    vaccine_heatmap_fit,
    {
      h <- plot_vaccine_heatmap(
        VACCINE_TYPES[HEATMAP_VACCINES],
        licensed_vaccine_ipd_fit,
        designed_vaccines_all |>
          dplyr::filter(fit == vd_other_keys) |>
          dplyr::select(-fit),
        samodel$st,
        n_exhaustive = HEATMAP_N_EXHAUSTIVE,
        method_labels = HEATMAP_METHOD_LABELS
      )
      h$plot <- h$plot +
        patchwork::plot_annotation(title = paste("Fit", vd_other_keys))
      h
    },
    pattern = map(vd_other_keys, licensed_vaccine_ipd_fit),
    iteration = "list"
  ),
  tar_target(
    vaccine_heatmaps_per_fit_pdf,
    save_plots_pdf(
      lapply(vaccine_heatmap_fit, `[[`, "plot"),
      file.path(
        results_dir,
        "paper_plots",
        "supplement",
        "figure-3b_per_seed.pdf"
      ),
      width = max(sapply(vaccine_heatmap_fit, `[[`, "width")),
      height = max(sapply(vaccine_heatmap_fit, `[[`, "height"))
    ),
    format = "file"
  ),
  # Supplement: the best exhaustive vaccines and the licensed PCVs only
  # Licensed PCVs scored under the best fit of every seed (overall best included)
  tar_target(
    licensed_vaccine_ipd_all,
    sapply(HEATMAP_VACCINES, function(v) {
      score_vaccine(
        vd_modelpars_all[[vd_fits$key]],
        VACCINE_TYPES[[v]],
        samodel,
        invasiveness_lookup,
        group_lookup,
        years = VD_SCORE_YEARS
      )
    }),
    pattern = map(vd_fits),
    iteration = "list"
  ),

  # Supplement: best exhaustive vaccines + licensed PCVs, one page per seed
  tar_target(
    vaccine_heatmap_exhaustive_fit,
    {
      h <- plot_vaccine_heatmap(
        VACCINE_TYPES[HEATMAP_VACCINES],
        licensed_vaccine_ipd_all,
        designed_vaccines_all |>
          dplyr::filter(fit == vd_fits$key, method == "exhaustive") |>
          dplyr::select(-fit),
        setdiff(samodel$st, VD_EXCLUDE_SEROTYPES),
        n_exhaustive = SUPP_HEATMAP_N_EXHAUSTIVE,
        method_labels = HEATMAP_METHOD_LABELS
      )
      is_best <- vd_fits$key == fit_selection$overall_best$key
      h$plot <- h$plot +
        patchwork::plot_annotation(
          title = paste0(
            "Seed ",
            vd_fits$seed,
            ": fit ",
            vd_fits$key,
            if (is_best) " (overall best)" else ""
          )
        )
      h
    },
    pattern = map(vd_fits, licensed_vaccine_ipd_all),
    iteration = "list"
  ),
  tar_target(
    vaccine_heatmap_exhaustive_per_fit_pdf,
    save_plots_pdf(
      lapply(vaccine_heatmap_exhaustive_fit, `[[`, "plot"),
      file.path(
        results_dir,
        "paper_plots",
        "supplement",
        "figure-3b_exhaustive_top_per_seed.pdf"
      ),
      width = max(sapply(vaccine_heatmap_exhaustive_fit, `[[`, "width")),
      height = max(sapply(vaccine_heatmap_exhaustive_fit, `[[`, "height"))
    ),
    format = "file"
  )
)
