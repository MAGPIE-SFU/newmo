# ============================================================
#  sensitivity of the weighted SSE fit to the lower
#  bound on the observation SDs (FIT_SD_FLOOR)
#  Investigation of how to make wSSE not run into param bounds
# ============================================================

# How concentrated the inverse-variance weights are across groups
sd_weight_stats <- function(sd) {
  share <- sort(rowSums(1 / sd^2) / sum(1 / sd^2), decreasing = TRUE)
  c(
    n_half = unname(which(cumsum(share) >= 0.5)[1]), # groups carrying half the weight
    n_eff = 1 / sum(share^2)
  ) # effective number of groups
}

# The lower bounds to compare: none, some quantiles of the SDs, and the one used
sd_floor_values <- function(xt, nyears, quantiles, used_floor) {
  sd <- load_fit_data(xt, nyears)$sd
  q <- stats::quantile(sd, quantiles)
  tibble::tibble(
    floor = c("none", paste(names(q), "quantile"), "used"),
    value = c(0, unname(q), used_floor),
    used = c(FALSE, rep(FALSE, length(q)), TRUE)
  ) |>
    dplyr::arrange(value)
}

# Weighted SSE fit for one lower bound (one row of sd_floor_values())
fit_sd_floor <- function(
  floor_row,
  xt,
  samodel,
  seed,
  n_screen,
  n_rounds,
  parallel,
  n_workers
) {
  f <- floor_row$value
  sd_raw <- load_fit_data(xt, NYEARS)$sd
  ws <- sd_weight_stats(pmax(sd_raw, f))

  fit <- run_sequential_fits(
    samodel,
    dplyr::mutate(xt, frac_sd = pmax(frac_sd, f)),
    seed = seed,
    default_pars = DEFAULT_PARS,
    tswitch = T_SWITCH,
    nyears = NYEARS,
    use_switch = FIT_USE_SWITCH,
    use_log = FIT_USE_LOG,
    losses = "weighted_SSE",
    chain_methods = FIT_CHAIN_METHODS,
    n_rounds = n_rounds,
    n_screen = n_screen,
    maxfeval = FIT_MAXFEVAL,
    parallel = parallel,
    n_workers = n_workers
  )

  # best round (excluding the start)
  best <- fit$parameters |>
    dplyr::filter(method != "start") |>
    dplyr::left_join(
      fit$summary |> dplyr::select(fit_id, fitted),
      by = "fit_id"
    ) |>
    dplyr::slice_min(fitted, n = 1, with_ties = FALSE)

  tibble::tibble(
    floor = floor_row$floor,
    used = floor_row$used,
    floor_value = f,
    n_half = ws[["n_half"]],
    n_eff = ws[["n_eff"]],
    v1 = best$v1,
    sigma = best$sigma,
    portion = best$portion,
    at_bound = best$sigma > 0.99 * PAR_UPPER[["sigma"]] |
      best$v1 > 0.999 * PAR_UPPER[["v1"]],
    failed_rounds = sum(is.na(fit$summary$fitted[
      fit$summary$method != "start"
    ]))
  )
}

# Rows of the supplementary table
table_sd_floor <- function(sd_floor_results) {
  sd_floor_results |>
    dplyr::arrange(floor_value) |>
    dplyr::transmute(
      floor = I(paste0(tex_escape(floor), best_marker(used))),
      floor_value,
      n_half,
      n_eff,
      v1,
      sigma,
      portion,
      at_bound = ifelse(at_bound, "yes", "no")
    )
}
