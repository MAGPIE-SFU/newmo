# ============================================================
# Predicted South African IPD:
# total IPD with serotype contributions, and uncertainty dot plot
# ============================================================

#' Predicted serotype contribution to IPD, with uncertainty intervals
#' Compares projected serotype-specific IPD composition across vaccines.
#' Serotypes are selected by total expected IPD and ordered by child
#' invasiveness.
#'
#' @param dat Data frame containing cumulative IPD projections by vaccine
#'   and serotype.
#' @param invasiveness_lookup Data frame containing serotype-specific
#'   child invasiveness estimates (`v_child`).
#' @param top_n Number of serotypes to display, selected by total
#'   expected IPD. If NULL, all serotypes are displayed.
#'
#' @return A ggplot object.
#' @export
plot_vaccine_ipd_dotplot <- function(
  dat,
  invasiveness_lookup,
  vaccine_colours,
  top_n = 20L
) {
  # Select serotypes by total expected IPD
  serotype_ranks <- dat %>%
    dplyr::group_by(serotype) %>%
    dplyr::summarise(
      total_ipd = sum(ipd_mean),
      .groups = "drop"
    ) %>%
    dplyr::arrange(dplyr::desc(total_ipd))

  top_seros <- serotype_ranks$serotype

  if (!is.null(top_n)) {
    top_seros <- head(top_seros, top_n)
  }

  # Order selected serotypes by child invasiveness
  serotype_order <- invasiveness_lookup %>%
    dplyr::filter(serotype %in% top_seros) %>%
    dplyr::arrange(v_child) %>%
    dplyr::pull(serotype)

  # Set vaccine ordering
  vaccine_order <- c(
    "PCV13",
    "Greedy",
    "Exhaustive"
  )

  # Prepare plotting data
  dot_data <- dat %>%
    dplyr::filter(serotype %in% top_seros) %>%
    dplyr::mutate(
      serotype = factor(
        serotype,
        levels = serotype_order
      ),
      vaccine = dplyr::recode(
        vaccine,
        "best_greedy" = "Greedy",
        "best_exhaustive" = "Exhaustive"
      ),
      vaccine = factor(
        vaccine,
        levels = vaccine_order
      )
    )

  dodge <- ggplot2::position_dodge(width = 0.7)

  ggplot2::ggplot(
    dot_data,
    ggplot2::aes(
      x = 100 * frac,
      y = serotype,
      colour = vaccine,
      group = vaccine
    )
  ) +
    ggplot2::geom_errorbar(
      ggplot2::aes(
        xmin = 100 * frac_lower,
        xmax = 100 * frac_upper
      ),
      orientation = "y",
      position = dodge,
      width = 0.4,
      linewidth = 0.6,
      alpha = 0.35
    ) +
    ggplot2::geom_point(
      position = dodge,
      size = 2.2,
      alpha = 0.9
    ) +
    ggplot2::scale_colour_manual(
      values = vaccine_colours,
      breaks = vaccine_order
    ) +
    ggplot2::scale_x_continuous(
      labels = scales::label_number(suffix = "%"),
      limits = c(0, NA)
    ) +
    ggplot2::labs(
      x = "Proportion of total predicted IPD (%)",
      y = "Serotype",
      colour = "Vaccine"
    ) +
    theme_paper2(legend_position = "bottom") +
    ggplot2::guides(
      colour = ggplot2::guide_legend(
        nrow = 1,
        byrow = TRUE
      )
    )
}

#' Plot projected total IPD across vaccine formulations
#'
#' Produces stacked-area plots of annual expected IPD, with
#' serotype-specific contributions and a line indicating total IPD.
#' Each vaccine is displayed in a separate panel with common axis scales.
#'
#' @param dat Data frame containing annual IPD projections by vaccine,
#'   year and serotype, including `ipd_mean`.
#' @param invasiveness_lookup Data frame containing serotype-specific
#'   child invasiveness estimates (`v_child`).
#' @param top_n Number of serotypes displayed individually, ranked by
#'   total expected IPD across vaccines and years. Remaining serotypes
#'   are combined into an "Other" category.
#'
#' @return A ggplot object.
#' @export
plot_vaccine_total_ipd <- function(
  dat,
  invasiveness_lookup,
  top_n = 20L
) {
  # 1. Select the top serotypes ------------------------------------------

  top_seros <- dat %>%
    dplyr::group_by(serotype) %>%
    dplyr::summarise(
      total_ipd = sum(ipd_mean),
      .groups = "drop"
    ) %>%
    dplyr::arrange(dplyr::desc(total_ipd)) %>%
    dplyr::slice_head(n = top_n) %>%
    dplyr::pull(serotype)

  # 2. Order serotypes by invasiveness -----------------------------------

  serotype_order <- invasiveness_lookup %>%
    dplyr::filter(serotype %in% top_seros) %>%
    dplyr::arrange(dplyr::desc(v_child)) %>%
    dplyr::pull(serotype)

  serotype_order <- unique(c(
    serotype_order,
    setdiff(top_seros, serotype_order),
    "Other"
  ))

  # 3. Vaccine labels and panel ordering ---------------------------------

  dat <- dat %>%
    dplyr::mutate(
      vaccine = dplyr::recode(
        vaccine,
        "best_greedy" = "Greedy",
        "best_exhaustive" = "Exhaustive"
      ),
      vaccine = factor(
        vaccine,
        levels = c("PCV13", "Greedy", "Exhaustive")
      )
    )

  # 4. Stacked serotype-specific IPD -------------------------------------

  ipd_stacked <- dat %>%
    dplyr::mutate(
      serotype_plot = dplyr::if_else(
        serotype %in% top_seros,
        as.character(serotype),
        "Other"
      ),
      serotype_plot = factor(
        serotype_plot,
        levels = serotype_order
      )
    ) %>%
    dplyr::group_by(vaccine, year, serotype_plot) %>%
    dplyr::summarise(
      ipd_mean = sum(ipd_mean),
      .groups = "drop"
    )

  # 5. Total expected IPD ------------------------------------------------

  total_ipd <- dat %>%
    dplyr::group_by(vaccine, year) %>%
    dplyr::summarise(
      total = sum(ipd_mean),
      .groups = "drop"
    )

  # 6. Plot -------------------------------------------------------------

  # Discrete blue palette
  blue_palette <- grDevices::colorRampPalette(
    c("#D6EAF8", "#85B9DF", "#3182BD", "#08519C", "#08306B")
  )(length(serotype_order))

  # Alternate light and dark shades
  n <- length(blue_palette)

  blue_palette <- blue_palette[
    c(rbind(seq_len(ceiling(n / 2)), rev(seq_len(n))[seq_len(ceiling(n / 2))]))
  ]

  blue_palette <- unique(blue_palette)

  serotype_colours <- setNames(
    blue_palette,
    serotype_order
  )

  serotype_colours["Other"] <- "grey85"

  ggplot2::ggplot() +
    ggplot2::geom_area(
      data = ipd_stacked,
      ggplot2::aes(
        x = year,
        y = ipd_mean,
        fill = serotype_plot
      ),
      position = "stack",
      alpha = 0.85
    ) +
    ggplot2::geom_line(
      data = total_ipd,
      ggplot2::aes(
        x = year,
        y = total
      ),
      colour = "black",
      linewidth = 1.1
    ) +
    ggplot2::geom_point(
      data = total_ipd,
      ggplot2::aes(
        x = year,
        y = total
      ),
      colour = "black",
      size = 2
    ) +
    ggplot2::facet_wrap(
      ~vaccine,
      nrow = 1,
      scales = "fixed"
    ) +
    ggplot2::scale_fill_manual(
      values = serotype_colours,
      drop = FALSE
    ) +
    ggplot2::guides(
      fill = ggplot2::guide_legend(
        nrow = 2,
        byrow = TRUE
      )
    ) +
    ggplot2::scale_x_continuous(
      breaks = sort(unique(ipd_stacked$year))
    ) +
    ggplot2::scale_y_continuous(
      expand = ggplot2::expansion(
        mult = c(0, 0.05)
      )
    ) +
    ggplot2::labs(
      x = "Simulation year",
      y = "Expected IPD cases per 100,000 carriage events",
      fill = "Serotype",
    ) +
    theme_paper2() +
    ggplot2::guides(
      fill = ggplot2::guide_legend(
        nrow = 2,
        byrow = TRUE
      )
    )
}


plot_vaccine_carriage_dotplot <- function(
    vaccine_carriage_composition,
    invasiveness_lookup,
    vaccine_colours,
    top_n = 20
) {

  plot_data <- vaccine_carriage_composition %>%
    dplyr::mutate(
      ipd_mean = carriage_mean,
      frac_sd = 0,
      frac_lower = frac,
      frac_upper = frac
    )

  plot_vaccine_ipd_dotplot(
    plot_data,
    invasiveness_lookup,
    vaccine_colours = vaccine_colours,
    top_n = top_n
  ) +
    ggplot2::labs(
      x = "Projected carriage composition (%)",
      y = "Serotype",
      title = NULL,
      subtitle = NULL
    )
}

plot_vaccine_carriage_ipd <- function(
    carriage_data,
    ipd_data,
    invasiveness_lookup,
    vaccine_colours = VAX_STRATEGY_COLOURS,
    top_n = 20L,
    bar_alpha = 0.32,
    bar_width = 0.24,
    dodge_width = 0.27
) {

  # 1. Vaccine strategy ordering ----------------------------------------

  vaccine_levels <- c(
    "PCV13",
    "Greedy",
    "Exhaustive"
  )

  stopifnot(
    all(vaccine_levels %in% names(vaccine_colours))
  )

standardize_vaccine <- function(x) {

  x <- tolower(as.character(x))

  x <- dplyr::recode(
    x,
    "pcv13"           = "PCV13",
    "greedy"          = "Greedy",
    "best_greedy"     = "Greedy",
    "exhaustive"      = "Exhaustive",
    "best_exhaustive" = "Exhaustive",
    .default = NA_character_
  )

  factor(
    x,
    levels = c("PCV13", "Greedy", "Exhaustive")
  )
}

  # 2. Prepare carriage and IPD data ------------------------------------

  carriage <- carriage_data %>%
    dplyr::transmute(
      vaccine = standardize_vaccine(vaccine),
      serotype = as.character(serotype),
      carriage_frac = frac
    )

  ipd <- ipd_data %>%
    dplyr::transmute(
      vaccine = standardize_vaccine(vaccine),
      serotype = as.character(serotype),
      ipd_frac = frac,
      ipd_lower = frac_lower,
      ipd_upper = frac_upper
    )

  # 3. Join carriage and IPD compositions -------------------------------

  plot_data <- carriage %>%
    dplyr::full_join(
      ipd,
      by = c("vaccine", "serotype"),
      relationship = "one-to-one"
    )

  stopifnot(
    all(is.finite(plot_data$carriage_frac)),
    all(is.finite(plot_data$ipd_frac)),
    all(is.finite(plot_data$ipd_lower)),
    all(is.finite(plot_data$ipd_upper))
  )

  # 4. Select the most abundant carriage serotypes ----------------------

  top_carriage <- plot_data %>%
    dplyr::group_by(serotype) %>%
    dplyr::summarise(
      abundance = mean(carriage_frac),
      .groups = "drop"
    ) %>%
    dplyr::arrange(
      dplyr::desc(abundance),
      serotype
    ) %>%
    dplyr::slice_head(n = top_n) %>%
    dplyr::pull(serotype)

  # 5. Select the most abundant IPD serotypes ---------------------------

  top_ipd <- plot_data %>%
    dplyr::group_by(serotype) %>%
    dplyr::summarise(
      abundance = mean(ipd_frac),
      .groups = "drop"
    ) %>%
    dplyr::arrange(
      dplyr::desc(abundance),
      serotype
    ) %>%
    dplyr::slice_head(n = top_n) %>%
    dplyr::pull(serotype)

  # Union of the two sets
  selected_serotypes <- union(
    top_carriage,
    top_ipd
  )

  plot_data <- plot_data %>%
    dplyr::filter(
      serotype %in% selected_serotypes
    )

  # 6. Order serotypes by child invasiveness ----------------------------

  invasiveness <- invasiveness_lookup %>%
    dplyr::transmute(
      serotype = as.character(serotype),
      invasiveness = v_child
    ) %>%
    dplyr::distinct()

  plot_data <- plot_data %>%
    dplyr::left_join(
      invasiveness,
      by = "serotype",
      relationship = "many-to-one"
    )

  serotype_order <- plot_data %>%
    dplyr::distinct(serotype, invasiveness) %>%
    dplyr::arrange(
      dplyr::desc(invasiveness),
      serotype
    ) %>%
    dplyr::pull(serotype)

  # Reverse because ggplot's y-axis starts at the bottom
  serotype_levels <- rev(serotype_order)

  # 7. Calculate exact plotting positions -------------------------------

  vaccine_offsets <- c(
    "PCV13"      =  dodge_width,
    "Greedy"     =  0,
    "Exhaustive" = -dodge_width
  )

  plot_data <- plot_data %>%
    dplyr::mutate(
      serotype = factor(
        serotype,
        levels = serotype_levels
      ),

      y_base = as.numeric(serotype),

      y_position = y_base +
        unname(vaccine_offsets[as.character(vaccine)]),

      ymin = y_position - bar_width / 2,
      ymax = y_position + bar_width / 2
    )

  # 8. Construct combined plot ------------------------------------------

  p <- ggplot2::ggplot(plot_data) +

    # Carriage bars
    ggplot2::geom_rect(
      ggplot2::aes(
        xmin = 0,
        xmax = carriage_frac,
        ymin = ymin,
        ymax = ymax,
        fill = vaccine,
        alpha = "Carriage"
      ),
      colour = NA,
      show.legend = c(fill = FALSE)
    ) +

    # IPD uncertainty intervals
    ggplot2::geom_errorbar(
      ggplot2::aes(
        y = y_position,
        xmin = ipd_lower,
        xmax = ipd_upper,
        colour = vaccine,
        alpha = "IPD (95% interval)"
      ),
      orientation = "y",
      width = 0.12,
      linewidth = 0.65,
      show.legend = c(colour = FALSE)
    ) +

    # IPD point estimates
    ggplot2::geom_point(
      ggplot2::aes(
        x = ipd_frac,
        y = y_position,
        colour = vaccine,
        alpha = "IPD (95% interval)"
      ),
      size = 2.4
    ) +

    # Vaccine strategy colours
    ggplot2::scale_fill_manual(
      values = vaccine_colours,
      breaks = vaccine_levels,
      guide = "none"
    ) +

    ggplot2::scale_colour_manual(
      values = vaccine_colours,
      breaks = vaccine_levels,
      name = "Vaccine strategy"
    ) +

    # Encoding legend
    ggplot2::scale_alpha_manual(
      name = "Composition",
      values = c(
        "Carriage" = bar_alpha,
        "IPD (95% interval)" = 1
      ),
      breaks = c(
        "Carriage",
        "IPD (95% interval)"
      )
    ) +

    # Percentage x-axis
    ggplot2::scale_x_continuous(
      labels = scales::label_percent(accuracy = 1),
      limits = c(0, NA),
      expand = ggplot2::expansion(
        mult = c(0, 0.05)
      )
    ) +

    # Serotype y-axis
    ggplot2::scale_y_continuous(
      breaks = seq_along(serotype_levels),
      labels = serotype_levels,
      limits = c(
        0.5,
        length(serotype_levels) + 0.5
      ),
      expand = ggplot2::expansion(mult = 0)
    ) +

    ggplot2::labs(
      x = "Projected composition (%)",
      y = "Serotype",
      title = NULL,
      subtitle = NULL
    ) +

    ggplot2::guides(
      colour = ggplot2::guide_legend(
        order = 1,
        override.aes = list(
          alpha = 1,
          size = 3
        )
      ),

      alpha = ggplot2::guide_legend(
        order = 2,
        override.aes = list(
          colour = "grey25",
          fill = "grey50"
        )
      )
    ) +

    # Publication theme
    ggplot2::theme_bw(base_size = 12) +

    ggplot2::theme(
      panel.grid.major.y = ggplot2::element_blank(),
      panel.grid.minor = ggplot2::element_blank(),

      panel.grid.major.x = ggplot2::element_line(
        colour = "grey90",
        linewidth = 0.4
      ),

      panel.border = ggplot2::element_rect(
        colour = "black",
        fill = NA,
        linewidth = 0.7
      ),

      axis.text.y = ggplot2::element_text(
        colour = "black",
        size = 11
      ),

      axis.text.x = ggplot2::element_text(
        colour = "black",
        size = 11
      ),

      axis.title = ggplot2::element_text(
        size = 12
      ),

      legend.position = "bottom",
      legend.box = "horizontal",
      legend.direction = "vertical",

      legend.title = ggplot2::element_text(
        face = "bold",
        size = 11
      ),

      legend.text = ggplot2::element_text(
        size = 10
      ),

      legend.spacing.x = grid::unit(0.5, "cm"),
      legend.box.spacing = grid::unit(0.4, "cm"),

      plot.margin = ggplot2::margin(
        10, 15, 10, 10
      )
    )

  return(p)
}