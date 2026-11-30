Sys.setenv(TAR_PROJECT = "sa_nfds_paper")
pkgload::load_all("nfdsmodelling")
source("projects/sa_nfds_paper/config.R")
library(dplyr)

xt <- targets::tar_read(xt_grouped_uncertainty)
samodel <- targets::tar_read(samodel)

sd_raw <- load_fit_data(xt, NYEARS)$sd
quantile(sd_raw, c(0, 0.01, 0.05, 0.1, 0.25, 0.5, 0.75))

# Floors to compare: none, and some quantiles of the SDs
floors <- c(none = 0, quantile(sd_raw, c(0.25, 0.5, 0.75)))

# How concentrated the weights are for a given set of SDs
weight_stats <- function(sd) {
  share <- sort(rowSums(1 / sd^2) / sum(1 / sd^2), decreasing = TRUE)
  c(
    n_half = unname(which(cumsum(share) >= 0.5)[1]), # groups carrying half the weight
    n_eff = 1 / sum(share^2)
  ) # effective number of groups (max = nrow(sd))
}

results <- bind_rows(lapply(names(floors), function(nm) {
  f <- floors[[nm]]
  xt_f <- xt |> mutate(frac_sd = pmax(frac_sd, f))
  ws <- weight_stats(pmax(sd_raw, f))

  fit <- run_sequential_fits(
    samodel,
    xt_f,
    seed = 42,
    default_pars = DEFAULT_PARS,
    tswitch = T_SWITCH,
    nyears = NYEARS,
    losses = "weighted_SSE",
    n_screen = 2000,
    n_rounds = 3,
    parallel = FALSE # forking doesn't work in Positron
  )

  # best round (excluding the start)
  best <- fit$parameters |>
    filter(method != "start") |>
    left_join(fit$summary |> select(fit_id, fitted), by = "fit_id") |>
    slice_min(fitted, n = 1, with_ties = FALSE)

  tibble(
    floor = nm,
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
}))

results
