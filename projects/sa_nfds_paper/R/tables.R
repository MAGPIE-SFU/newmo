# ---- Formatting helpers --------------------------------------------------------

# Escape LaTeX special characters in plain text
tex_escape <- function(x) gsub("([_%&#$])", "\\\\\\1", x)

# Numbers for table cells: whole numbers with thousands separators,
# everything else with `digits` significant digits (no scientific notation)
fmt_num <- function(x, digits = 3) {
  if (all(is.na(x) | x == round(x))) {
    return(formatC(x, format = "d", big.mark = ","))
  }
  formatC(signif(x, digits), format = "fg", digits = digits, big.mark = ",")
}

# Numbers inside LaTeX math: exact powers of ten from 10^3 / 10^-3 as 10^{k}
tex_num <- function(x) {
  if (x == 0) {
    return("0")
  }
  k <- round(log10(abs(x)))
  if (abs(log10(abs(x)) - k) < 1e-9 && abs(k) >= 3) {
    return(sprintf("10^{%d}", k))
  }
  format(x, scientific = FALSE, drop0trailing = TRUE)
}

OPTIMIZER_LABELS <- c(
  nmkb = "Nelder-Mead",
  lbfgsb = "L-BFGS-B",
  hjkb = "Hooke-Jeeves"
)
opt_label <- function(m) dplyr::coalesce(unname(OPTIMIZER_LABELS[m]), m)
round_of <- function(start_id) {
  as.character(as.integer(sub("^round_", "", start_id)))
}
best_marker <- function(is_best) ifelse(is_best, "$^{\\ast}$", "")

# Write a data frame as a booktabs LaTeX table.
# Numeric columns are formatted with fmt_num(), text columns are escaped.
# Wrap a column in I() to pass it through unchanged (e.g. when it contains LaTeX).
write_latex_table <- function(
  df,
  out_file,
  caption,
  label,
  col_names = names(df),
  align = NULL
) {
  df <- as.data.frame(
    lapply(df, function(x) {
      if (inherits(x, "AsIs")) {
        return(unname(as.character(unclass(x))))
      }
      if (is.numeric(x)) {
        return(unname(fmt_num(x)))
      }
      unname(tex_escape(as.character(x)))
    }),
    check.names = FALSE
  )

  tex <- knitr::kable(
    df,
    format = "latex",
    booktabs = TRUE,
    escape = FALSE,
    col.names = col_names,
    row.names = FALSE,
    align = align,
    caption = caption,
    label = label,
    linesep = ""
  )
  tex <- sub("\\begin{table}", "\\begin{table}[htbp]", tex, fixed = TRUE)

  dir.create(dirname(out_file), recursive = TRUE, showWarnings = FALSE)
  writeLines(tex, out_file)
  out_file
}

# ---- Fitting bounds (written directly, in the paper's own table style) -------

# Reads the bounds, start ranges, sampling scales and fixed values from the
# package, so the table always matches what the fits actually used.
write_fit_bounds_table <- function(out_file) {
  par_tex <- c(v1 = "$v$", sigma = "$\\eta$", portion = "$\\rho$")
  rng <- function(lo, hi) sprintf("$[%s,\\, %s]$", tex_num(lo), tex_num(hi))

  rows <- vapply(
    PAR_NAMES,
    function(p) {
      sprintf(
        "\t\t%s & %s & %s & %s \\\\",
        par_tex[[p]],
        rng(PAR_LOWER[[p]], PAR_UPPER[[p]]),
        rng(START_LOWER[[p]], START_UPPER[[p]]),
        if (START_LOG[[p]]) "log" else "linear"
      )
    },
    character(1)
  )

  tex <- c(
    "\\begin{table}[htbp]",
    "\t\\centering",
    "\t\\caption{Fitting bounds used by the optimizers and ranges used for",
    "\t\tsampling starting points. Parameters are",
    "\t\tdefined in Table~\\ref{tab:parameters}. All other parameters are",
    sprintf(
      "\t\tfixed: $v_2 = v_1$, $w_{\\text{high}} = %s$, $w_{\\text{low}} = %s$,",
      tex_num(FIXED_WHIGH),
      tex_num(FIXED_WLOW)
    ),
    sprintf("\t\t$m = %s$.}", tex_num(FIXED_MIGR)),
    "\t\\label{tab:fit-params}",
    "\t\\begin{tabular}{lccc}",
    "\t\t\\toprule",
    "\t\tParameter & Fitting bounds & Start range & Sampling scale \\\\",
    "\t\t\\midrule",
    rows,
    "\t\t\\bottomrule",
    "\t\\end{tabular}",
    "\\end{table}"
  )

  dir.create(dirname(out_file), recursive = TRUE, showWarnings = FALSE)
  writeLines(tex, out_file)
  out_file
}

# ---- Fits ------------------------------------------------------------------------

fit_rows <- function(fits, overall_key) {
  fits |>
    dplyr::transmute(
      loss_name = I(paste0(
        tex_escape(loss_labeller(loss)),
        best_marker(key == overall_key)
      )),
      seed = as.character(seed),
      optimizer = opt_label(method),
      round = round_of(start_id),
      v1,
      sigma,
      portion,
      fitted,
      score
    )
}

# Best fit per loss function (across seeds)
table_best_per_loss <- function(all_best, overall_key) {
  all_best |>
    dplyr::group_by(loss) |>
    dplyr::slice_min(fitted, n = 1, with_ties = FALSE) |>
    dplyr::ungroup() |>
    dplyr::arrange(match(loss, names(loss_functions))) |>
    fit_rows(overall_key)
}

# Best fit per seed x loss
table_fits_across_seeds <- function(all_best, overall_key) {
  all_best |>
    dplyr::arrange(match(loss, names(loss_functions)), seed) |>
    fit_rows(overall_key)
}

# With vs without NFDS, per loss function
table_no_nfds <- function(no_nfds_comparison) {
  no_nfds_comparison |>
    dplyr::arrange(match(loss, names(loss_functions))) |>
    dplyr::transmute(
      loss = loss_labeller(loss),
      v1_no_nfds,
      fitted_nfds,
      fitted_no_nfds,
      loss_ratio
    )
}

# ---- Data and methods -----------------------------------------------------------

# Isolates by sample type and age group
table_data_overview <- function(meta_clean) {
  tab <- meta_clean |>
    dplyr::mutate(
      collection_type = dplyr::recode(collection_type, carriage = "Carriage")
    ) |>
    dplyr::count(collection_type, age_group) |>
    tidyr::pivot_wider(
      names_from = age_group,
      values_from = n,
      values_fill = 0
    ) |>
    dplyr::select(
      collection_type,
      dplyr::any_of(c("child", "adult", "unknown"))
    )
  tab$total <- rowSums(tab[-1])

  total_row <- tab |>
    dplyr::summarise(dplyr::across(-collection_type, sum)) |>
    dplyr::mutate(collection_type = "Total", .before = 1)
  dplyr::bind_rows(tab, total_row)
}

# Model groups by vaccine type
table_groups <- function(group_lookup) {
  tab <- group_lookup |>
    dplyr::group_by(vaccine_type) |>
    dplyr::summarise(
      groups = dplyr::n_distinct(group),
      other = dplyr::n_distinct(group[grepl("_other$", group)]),
      serotypes = dplyr::n_distinct(serotype),
      .groups = "drop"
    ) |>
    dplyr::arrange(match(vaccine_type, c("PCV7", "PCV13", "NVT"))) |>
    dplyr::mutate(
      vaccine_type = dplyr::recode(vaccine_type, PCV13 = "PCV13 (additional)")
    )

  total_row <- tab |>
    dplyr::summarise(dplyr::across(-vaccine_type, sum)) |>
    dplyr::mutate(vaccine_type = "Total", .before = 1)
  dplyr::bind_rows(tab, total_row)
}

# Where each serotype's invasiveness comes from, children and adults
inv_source_category <- function(s) {
  dplyr::case_when(
    s == "exact" ~ "Exact match",
    s == "other age table" ~ "Exact match, other age group",
    grepl("^substituted", s) ~ "Substitution",
    grepl(
      "^other age table, serogroup mean",
      s
    ) ~ "Serogroup mean, other age group",
    grepl("^other age table, serogroup", s) ~ "Serogroup, other age group",
    grepl("^serogroup mean", s) ~ "Serogroup mean",
    grepl("^serogroup", s) ~ "Serogroup",
    s == "overall mean" ~ "Overall mean",
    s == "non-typeable" ~ "Non-typeable (none)",
    TRUE ~ s
  )
}

table_invasiveness_sources <- function(inv) {
  cat_order <- c(
    "Exact match",
    "Exact match, other age group",
    "Substitution",
    "Serogroup",
    "Serogroup mean",
    "Serogroup, other age group",
    "Serogroup mean, other age group",
    "Overall mean",
    "Non-typeable (none)"
  )
  child <- dplyr::count(
    inv,
    category = inv_source_category(v_child_source),
    name = "child"
  )
  adult <- dplyr::count(
    inv,
    category = inv_source_category(v_adult_source),
    name = "adult"
  )
  dplyr::full_join(child, adult, by = "category") |>
    dplyr::mutate(dplyr::across(c(child, adult), ~ dplyr::coalesce(.x, 0L))) |>
    dplyr::arrange(match(category, cat_order))
}

# ---- Results ----------------------------------------------------------------------

# Best invented vaccines next to the licensed ones
table_vaccine_design <- function(
  designed,
  licensed_ipd,
  base_vaccine,
  n_top = 10,
  method_labels = character(0),
  ipd_scale = 1e5
) {
  exh <- designed |>
    dplyr::filter(method == "exhaustive") |>
    dplyr::arrange(ipd)
  n_exh <- nrow(exh)

  added_to_base <- function(sets) {
    vapply(
      sets,
      function(s) {
        paste(setdiff(s, base_vaccine), collapse = ", ")
      },
      character(1)
    )
  }

  top <- exh |>
    dplyr::slice_head(n = n_top) |>
    dplyr::mutate(rank = dplyr::row_number())
  others <- dplyr::bind_rows(
    designed |> dplyr::filter(method == "greedy") |> dplyr::slice_tail(n = 1), # final greedy step
    designed |> dplyr::filter(method %in% c("ipdfrac", "mostinvasive"))
  ) |>
    dplyr::mutate(rank = findInterval(ipd, exh$ipd) + 1)

  invented <- dplyr::bind_rows(top, others) |>
    dplyr::mutate(
      name = dplyr::coalesce(unname(method_labels[method]), method),
      added = added_to_base(strsplit(as.character(vaccine), "[-,]"))
    )

  licensed <- tibble::tibble(
    name = names(licensed_ipd),
    ipd = unname(licensed_ipd)
  ) |>
    dplyr::mutate(
      added = added_to_base(VACCINE_TYPES[name]),
      rank = findInterval(ipd, exh$ipd) + 1
    )

  dplyr::bind_rows(licensed, invented) |>
    dplyr::arrange(ipd) |>
    dplyr::transmute(
      name,
      rank = I(ifelse(
        rank > n_exh,
        paste0("$>$", formatC(n_exh, format = "d", big.mark = ",")),
        formatC(rank, format = "d", big.mark = ",")
      )),
      ipd = ipd * ipd_scale,
      added = ifelse(added == "", "--", added)
    )
}

# Projected IPD per vaccine and year
table_projected_ipd <- function(ipd_yearly) {
  ipd_yearly |>
    dplyr::transmute(
      vaccine,
      year = as.character(year),
      mean = ipd_mean,
      interval = I(paste0(fmt_num(ipd_lower), "--", fmt_num(ipd_upper)))
    )
}
