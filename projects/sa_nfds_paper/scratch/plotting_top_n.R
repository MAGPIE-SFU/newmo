# Scratch: how many groups do the fit plots need to show?
# Coverage of the population by the top k groups, ranked as in top_group_plot()
# (mean frequency over all years of x(t)).

library(dplyr)
library(tidyr)
library(ggplot2)

Sys.setenv(TAR_PROJECT = "sa_nfds_paper")
pkgload::load_all("nfdsmodelling", quiet = TRUE)
source("projects/sa_nfds_paper/config.R")

xt <- targets::tar_read(xt_grouped_uncertainty)

targets_k <- c(0.8, 0.9) # coverage levels of interest
current_k <- FIG_SETTINGS$n_groups # what the plots use now
pre_years <- PREVAX_YEARS # 2000-2009
post_years <- setdiff(unique(xt$year), pre_years)

# ---- Ranking, as in top_group_plot() -------------------------------------------
ranking <- xt |>
  group_by(group) |>
  summarise(mean_frac = mean(frac), .groups = "drop") |>
  arrange(desc(mean_frac)) |>
  mutate(rank = row_number(), cum_mean = cumsum(mean_frac)) # coverage of the mean composition

# ---- Coverage per year for each k ---------------------------------------------
coverage <- xt |>
  left_join(ranking |> select(group, rank), by = "group") |>
  crossing(k = seq_len(nrow(ranking))) |>
  group_by(k, year) |>
  summarise(covered = sum(frac[rank <= k]), .groups = "drop")

coverage_summary <- coverage |>
  group_by(k) |>
  summarise(
    mean_all = mean(covered),
    min_year = min(covered),
    mean_pre = mean(covered[year %in% pre_years]),
    mean_post = mean(covered[year %in% post_years]),
    .groups = "drop"
  )

# ---- Smallest k that reaches each coverage level --------------------------------
k_needed <- tibble(target = targets_k) |>
  rowwise() |>
  mutate(
    k_mean = min(coverage_summary$k[coverage_summary$mean_all >= target]),
    k_every_yr = min(coverage_summary$k[coverage_summary$min_year >= target]),
    k_post = min(coverage_summary$k[coverage_summary$mean_post >= target])
  ) |>
  ungroup()
k_needed

# What the current choice covers
coverage_summary |> filter(k == current_k)
coverage |> filter(k == current_k) |> arrange(year)

# ---- Plot: coverage against k -----------------------------------------------
cov_long <- coverage_summary |>
  pivot_longer(
    c(mean_all, min_year, mean_pre, mean_post),
    names_to = "measure",
    values_to = "covered"
  ) |>
  mutate(
    measure = recode(
      measure,
      mean_all = "Mean over all years",
      min_year = "Worst year",
      mean_pre = "Mean, pre-vaccine",
      mean_post = "Mean, post-vaccine"
    )
  )

ggplot(cov_long, aes(k, covered, colour = measure)) +
  geom_line(linewidth = 0.8) +
  geom_hline(yintercept = targets_k, linetype = "dashed", colour = "grey50") +
  geom_vline(xintercept = current_k, linetype = "dotted") +
  scale_y_continuous(labels = scales::percent, limits = c(0, 1)) +
  labs(
    x = "Number of top groups shown (k)",
    y = "Share of the population covered",
    colour = NULL,
    title = "Coverage of the carriage population by the top k groups",
    subtitle = paste0(
      "Groups ranked by mean frequency over all years; dotted: current k = ",
      current_k
    )
  ) +
  theme_bw() +
  theme(legend.position = "bottom")

# ---- Coverage over time for the current k ------------------------------------
ggplot(coverage |> filter(k == current_k), aes(year, covered)) +
  geom_line() +
  geom_point() +
  geom_vline(xintercept = FIRST_MODEL_YEAR - 0.5, linetype = "dotted") +
  geom_hline(yintercept = targets_k, linetype = "dashed", colour = "grey50") +
  scale_y_continuous(labels = scales::percent, limits = c(0, 1)) +
  labs(
    x = "Year",
    y = "Share covered",
    title = paste("Coverage by the top", current_k, "groups, per year")
  ) +
  theme_bw()
