# CC_MAGIC baseline parameters from DEFAULT_PARS (config.R).
# Same as parameter_generator(how_numerical = "CC_MAGIC"): wlow = whigh * wfrac,
# v2 = v1, plus tswitch and the vaccines (PCV7 -> PCV13).
cc_magic_modelpars <- function(default_pars, tswitch, use_switch = TRUE) {
  modelpars <- default_pars
  modelpars$wlow <- modelpars$whigh * modelpars$wfrac
  modelpars$wfrac <- NULL
  modelpars$v2 <- modelpars$v1
  modelpars$tswitch <- if (use_switch) tswitch else 0
  modelpars$vaccine1 <- VACCINE_TYPES[["PCV7"]]
  modelpars$vaccine2 <- VACCINE_TYPES[["PCV13"]]
  modelpars
}

# The three plots for one set of simulations
fit_figure_set <- function(sims, samodel, xt, title, s) {
  list(
    top_group_plot(
      s$vax_start,
      s$prevax_years,
      s$n_groups,
      samodel,
      xt,
      sims,
      drop_vt = FALSE,
      vaccine = s$vaccine
    ) +
      ggplot2::labs(subtitle = title),
    top_sero_plot(
      s$vax_start,
      s$prevax_years,
      s$n_serotypes,
      samodel,
      xt,
      sims,
      drop_vt = FALSE,
      vaccine = s$vaccine
    ) +
      ggplot2::labs(subtitle = title),
    vt_nvt_plot(
      s$vax_start,
      s$prevax_years,
      samodel,
      xt,
      sims,
      vaccine = s$vaccine
    ) +
      ggplot2::labs(subtitle = title)
  )
}

# Best fit per seed x loss: one set of pages per loss, one line per seed
all_fits_figure_set <- function(sims, all_best, samodel, xt, s) {
  unlist(
    lapply(unique(all_best$loss), function(l) {
      rows <- all_best[all_best$loss == l, ]
      fit_figure_set(
        setNames(sims[rows$key], paste("seed", rows$seed)),
        samodel,
        xt,
        paste("Best fit per seed:", l),
        s
      )
    }),
    recursive = FALSE
  )
}

# Simulate a table of fits (one row per fit, with PAR_NAMES and key)
simulate_fits <- function(fits, samodel, nyears, tswitch, use_switch) {
  setNames(
    lapply(seq_len(nrow(fits)), function(i) {
      run_model(
        as.list(unlist(fits[i, PAR_NAMES])),
        use_switch,
        samodel,
        nyears,
        tswitch
      )
    }),
    fits$key
  )
}

# Several plots into one multi-page PDF
save_plots_pdf <- function(plots, out_file, width, height) {
  dir.create(dirname(out_file), recursive = TRUE, showWarnings = FALSE)
  plots <- lapply(plots, apply_theme_paper)
  grDevices::pdf(out_file, width = width, height = height)
  on.exit(grDevices::dev.off())
  for (p in plots) {
    print(p)
  }
  out_file
}

# Figure 2 style: groups of the best fit with the sensitivity band, no titles
best_fit_groups_plot <- function(
  samodel,
  xt,
  sim,
  sensitivity,
  key,
  settings,
  qtile,
  n_groups = settings$n_groups,
  skip = 0
) {
  p <- top_group_plot(
    settings$vax_start,
    settings$prevax_years,
    n_groups,
    samodel,
    xt,
    sim,
    drop_vt = FALSE,
    vaccine = settings$vaccine,
    skip = skip
  )
  add_sensitivity_ribbon(
    p,
    sensitivity,
    key,
    vax_start = settings$vax_start,
    qtile = qtile
  ) +
    ggplot2::labs(title = NULL, subtitle = NULL, caption = NULL)
}

# Locus frequency in each year against a reference year (default 2000).
# The top_frac most stable loci (lowest logitdiff) are coloured by logitdiff,
# all others are drawn in light grey.
plot_locus_stability <- function(
  locus_by_year,
  ref_year = 2000,
  in_model_only = FALSE,
  top_frac = 0.1
) {
  d <- locus_by_year
  if (in_model_only) {
    d <- dplyr::filter(d, in_model)
  }
  ref_col <- paste0("t", ref_year)

  thr <- stats::quantile(d$logitdiff, top_frac, na.rm = TRUE)
  d <- d |> dplyr::mutate(highlight = !is.na(logitdiff) & logitdiff <= thr)

  long <- d |>
    dplyr::select(locus, highlight, dplyr::matches("^t[0-9]{4}$")) |>
    dplyr::mutate(ref = .data[[ref_col]]) |>
    tidyr::pivot_longer(
      dplyr::matches("^t[0-9]{4}$"),
      names_to = "year",
      names_prefix = "t",
      values_to = "freq"
    ) |>
    dplyr::filter(year != as.character(ref_year))

  ggplot2::ggplot(long, ggplot2::aes(ref, freq)) +
    ggplot2::geom_point(
      data = ~ dplyr::filter(.x, !highlight),
      colour = "grey50",
      alpha = 0.5,
      size = 0.6
    ) +
    ggplot2::geom_point(
      data = ~ dplyr::filter(.x, highlight),
      colour = "blue",
      alpha = 0.8,
      size = 0.9
    ) +
    ggplot2::geom_abline(slope = 1, intercept = 0, linetype = 2) +
    ggplot2::facet_wrap(~year) +
    ggplot2::theme_bw() +
    ggplot2::labs(
      x = paste("Locus frequency in", ref_year),
      y = "Locus frequency in year T",
      subtitle = paste0(
        "Coloured: the ",
        top_frac * 100,
        "% most stable loci (lowest logitdiff)"
      )
    )
}
