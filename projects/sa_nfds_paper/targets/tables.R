tables_dir <- file.path(results_dir, "tables")
tables_misc_dir <- file.path(results_dir, "plots", "tables_misc")

targets_tex_tables <- list(
  # ---- Fitting ----------------------------------------------------------------

  tar_target(
    table_fit_bounds_tex,
    write_fit_bounds_table(file.path(tables_dir, "fit_bounds.tex")),
    format = "file"
  ),

  tar_target(
    table_best_per_loss_tex,
    write_latex_table(
      table_best_per_loss(
        fit_selection$all_best,
        fit_selection$overall_best$key
      ),
      file.path(tables_dir, "best_fit_per_loss.tex"),
      caption = paste(
        "Best fit for each loss function across all seeds.",
        "The overall best fit, used for all further results,",
        "is marked with $^{\\ast}$."
      ),
      label = "best-fit-per-loss",
      col_names = FIT_TABLE_COLS,
      align = FIT_TABLE_ALIGN
    ),
    format = "file"
  ),

  tar_target(
    table_fits_across_seeds_tex,
    write_latex_table(
      table_fits_across_seeds(
        fit_selection$all_best,
        fit_selection$overall_best$key
      ),
      file.path(tables_dir, "fits_across_seeds.tex"),
      caption = paste0(
        "Best fit for each loss function and each of the ",
        length(FIT_SEEDS),
        " seeds. ",
        "The overall best fit is marked with $^{\\ast}$."
      ),
      label = "fits-across-seeds",
      col_names = FIT_TABLE_COLS,
      align = FIT_TABLE_ALIGN
    ),
    format = "file"
  ),

  tar_target(
    table_no_nfds_tex,
    write_latex_table(
      table_no_nfds(no_nfds_comparison),
      file.path(tables_dir, "no_nfds.tex"),
      caption = paste(
        "Best fits with and without NFDS ($\\sigma = 0$) for each",
        "loss function. Ratio: loss without NFDS divided by loss",
        "with NFDS."
      ),
      label = "no-nfds",
      col_names = c(
        "Loss function",
        "$v_1$ (no NFDS)",
        "Loss with NFDS",
        "Loss without NFDS",
        "Ratio"
      ),
      align = "lrrrr"
    ),
    format = "file"
  ),

  # ---- Data and methods ---------------------------------------------------------

  tar_target(
    table_data_overview_tex,
    write_latex_table(
      table_data_overview(meta_clean),
      file.path(tables_misc_dir, "data_overview.tex"),
      caption = "Isolates by sample type and age group (children: younger than 6 years).",
      label = "data-overview",
      col_names = c(
        "Sample type",
        "Children",
        "Adults",
        "Unknown age",
        "Total"
      ),
      align = "lrrrr"
    ),
    format = "file"
  ),

  tar_target(
    table_groups_tex,
    write_latex_table(
      table_groups(group_lookup),
      file.path(tables_misc_dir, "groups.tex"),
      caption = paste0(
        "Model groups (ST-SC) by vaccine type. NVT serotypes rare before ",
        "vaccination are pooled into one group, rare\\_NVT (",
        dplyr::n_distinct(group_lookup$serotype[
          group_lookup$group == "rare_NVT"
        ]),
        " serotypes)."
      ),
      label = "groups",
      col_names = c(
        "Vaccine type",
        "Groups",
        "of which \\texttt{\\_other}",
        "Serotypes"
      ),
      align = "lrrr"
    ),
    format = "file"
  ),

  tar_target(
    table_invasiveness_sources_tex,
    write_latex_table(
      table_invasiveness_sources(invasiveness_lookup),
      file.path(tables_misc_dir, "invasiveness_sources.tex"),
      caption = paste(
        "Source of the invasiveness estimate for each serotype in the data,",
        "for children and adults."
      ),
      label = "invasiveness-sources",
      col_names = c("Source", "Children", "Adults"),
      align = "lrr"
    ),
    format = "file"
  ),

  # ---- Results -------------------------------------------------------------------

  tar_target(
    table_vaccine_design_tex,
    write_latex_table(
      table_vaccine_design(
        designed_vaccines,
        licensed_vaccine_ipd,
        base_vaccine = VACCINE_TYPES[["PCV7"]],
        n_top = TABLE_VD_N_TOP,
        method_labels = HEATMAP_METHOD_LABELS
      ),
      file.path(tables_misc_dir, "vaccine_design.tex"),
      caption = paste0(
        "Licensed and invented vaccines, ordered by predicted IPD ",
        "(per 100,000 carriage events). Rank: position among all ",
        "exhaustive-search vaccines. Added: serotypes beyond PCV7."
      ),
      label = "vaccine-design",
      col_names = c("Vaccine", "Rank", "IPD", "Added to PCV7"),
      align = "lrrl"
    ),
    format = "file"
  ),

  tar_target(
    table_projected_ipd_tex,
    write_latex_table(
      table_projected_ipd(vaccine_ipd_yearly),
      file.path(tables_misc_dir, "projected_ipd.tex"),
      caption = paste(
        "Projected IPD per 100,000 carriage events for each vaccine,",
        "with 95\\% intervals from the uncertainty in invasiveness."
      ),
      label = "projected-ipd",
      col_names = c("Vaccine", "Year", "Expected IPD", "95\\% interval"),
      align = "llrr"
    ),
    format = "file"
  )
)
