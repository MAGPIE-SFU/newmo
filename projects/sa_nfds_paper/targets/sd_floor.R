# Supplementary: sensitivity of the weighted SSE fit to the lower bound on the SDs

SD_FLOOR_QUANTILES <- c(0.25, 0.75) # quantiles of the SDs to compare (besides none and the one used)
SD_FLOOR_SEED <- FIT_SEEDS[1] # one seed is enough to show the effect

targets_sd_floor <- list(
  tar_target(
    sd_floors,
    sd_floor_values(
      xt_grouped_uncertainty,
      NYEARS,
      SD_FLOOR_QUANTILES,
      FIT_SD_FLOOR
    )
  ),

  # one weighted SSE fit per lower bound, with the full fitting procedure
  tar_target(
    sd_floor_results,
    fit_sd_floor(
      sd_floors,
      xt_grouped_uncertainty,
      samodel,
      seed = SD_FLOOR_SEED,
      n_screen = FIT_N_SCREEN,
      n_rounds = 3,  # hard coding this to only 3 iterations, the qualitiy of the fit does not have to be perfect
      parallel = FIT_PARALLEL,
      n_workers = FIT_N_WORKERS
    ),
    pattern = map(sd_floors)
  ),

  tar_target(
    sd_floor_results_csv,
    write_csv_output(
      sd_floor_results,
      file.path(
        results_dir,
        "computed_data",
        "fits",
        "sd_floor_sensitivity.csv"
      )
    ),
    format = "file"
  ),

  tar_target(
    table_sd_floor_tex,
    write_latex_table(
      table_sd_floor(sd_floor_results),
      file.path(results_dir, "tables", "sd_floor_sensitivity.tex"),
      caption = paste0(
        "Best fit to the weighted SSE for different lower bounds $\\sigma_{\\min}$ on the ",
        "standard deviations used as weights (seed ",
        SD_FLOOR_SEED,
        "). ",
        "$n_{1/2}$: number of the ",
        nrow(samodel$G),
        " groups carrying half of the total weight; $n_{\\mathrm{eff}}$: effective number ",
        "of groups, $1/\\sum_i s_i^2$ with $s_i$ the share of group $i$ in the total weight. ",
        "At bound: estimate at the upper bound of $v_1$ or $\\sigma$. ",
        "The lower bound used for all fits is marked with $^{\\ast}$."
      ),
      label = "sd-floor",
      col_names = c(
        "Lower bound",
        "$\\sigma_{\\min}$",
        "$n_{1/2}$",
        "$n_{\\mathrm{eff}}$",
        "$v_1$",
        "$\\sigma$",
        "$p$",
        "At bound"
      ),
      align = "lrrrrrrl"
    ),
    format = "file"
  )
)
