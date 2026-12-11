# ==============================================================================
# Deterministic one-way sensitivity analysis (DSA/OWSA)
#
# Figure-panel convention:
#   PLOS-style uppercase panel labels in parentheses: (A), (B), (C), ...
#   Labels continue as (AA), (AB), ... when more than 26 panels are present.
#
# Main comparison:
#   First-tier POC SNP microarray versus first-tier GW-NIPT
#
# Outcomes:
#   1) Incremental total costs
#   2) Incremental identified etiologies
#   3) Incremental cost per additional identified etiology
#
# Required objects/functions before running:
#   - cea_input
#   - owsa_det()
#   - generate_decision_model_input_det()
#   - decision_model()
#
# Required packages:
#   - ggplot2
#   - reshape2 (used inside owsa_det)
# ==============================================================================

library(ggplot2)

# ------------------------------------------------------------------------------
# Run mode
# ------------------------------------------------------------------------------

# Start with the short three-parameter test.
run_three_parameter_test <- FALSE

# Set this to TRUE only after the short test works.
run_full_dsa <- TRUE

# Number of sampled values per parameter.
# Five is usually sufficient for line plots and endpoint-based tornado plots.
n_samples_test <- 2
n_samples_full <- 5

# Comparator and target strategy must match the internal model names.
comparator_strategy <- "NIPT as first tier"
target_strategy <- "POC as first tier"

# Protect the incremental ratio from division by zero or negligible differences.
incremental_effect_tolerance <- 1e-8


# ------------------------------------------------------------------------------
# Parameter specifications
# ------------------------------------------------------------------------------

# Each row defines:
#   parameter, lower, upper, range_type, parameter_group,
#   base-case value, and publication-facing label.

dsa_specification <- data.frame(
  parameter = c(
    # Population
    "n_singleton_over22GA",
    "p_pl",
    "p_rpl",
    "p_rpl_underGA6",
    "p_rpl_GA6_10",
    "p_pl_unb_chrom",
    "p_pl_sex_chrom",
    "p_pl_chrom",
    "p_pl_non_chrom",
    
    # Test characteristics
    "p_sens_stand_wu_non_chrom",
    "p_karyo_sens",
    "p_karyo_struct_aber",
    "p_nipt_success_underGA6",
    "p_nipt_success_GA6_10",
    "p_nipt_success_overGA10",
    "p_nipt_sens_underGA6",
    "p_nipt_sens_GA6_10",
    "p_nipt_sens_overGA10",
    "p_poc_success",
    "p_poc_sens",
    
    # Uptake
    "p_upt_nipt_screen",
    "p_upt_stand_wu",
    "p_upt_par_karyo_stand_wu",
    "p_upt_nipt_rpl_under6",
    "p_upt_nipt_rpl_over6",
    "p_upt_poc",
    
    # Costs
    "c_wu",
    "c_nipt",
    "c_karyo",
    "c_poc",
    "c_couns_clin_gen_complex"
  ),
  
  lower = c(
    # Population
    155381,
    0.125,
    0.023,
    -0.20,
    -0.20,
    -0.20,
    -0.20,
    0.652 * 0.80, # p_pl_chrom: lower bound, 52.16%
    0.20, # p_pl_non_chrom: lower bound, 20.0%
    
    # Test characteristics
    0.90,
    0.90,
    0.00,
    -0.20,
    -0.20,
    -0.20,
    0.56,
    0.56,
    0.56,
    -0.20,
    0.90,
    
    # Uptake
    0.10,
    0.10,
    0.10,
    0.10,
    0.10,
    0.10,
    
    # Costs
    -0.50,
    50,
    -0.50,
    -0.50,
    -0.50
  ),
  
  upper = c(
    # Population
    168624,
    0.187,
    0.029,
    0.20,
    0.20,
    0.20,
    0.20,
    1 - 0.236,  # p_pl_chrom: upper bound with non-chromosomal prevalence fixed at 23.6%
    1 - 0.652,  # p_pl_non_chrom: upper bound with chromosomal prevalence fixed at 65.2%
    
    # Test characteristics
    1.00,
    1.00,
    0.50,
    0.20,
    0.20,
    0.20,
    0.84,
    0.84,
    0.84,
    0.20,
    1.00,
    
    # Uptake
    1.00,
    1.00,
    0.30,
    1.00,
    1.00,
    1.00,
    
    # Costs
    0.50,
    1000,
    0.50,
    0.50,
    0.50
  ),
  
  range_type = c(
    # Population
    "lim","lim", "lim", "prob", "prob", "prob", "prob", "lim", "lim",
    
    # Test characteristics
    "lim", "lim", "lim", "prob", "prob", "prob",
    "lim", "lim", "lim", "prob", "lim",
    
    # Uptake
    "lim", "lim", "lim", "lim", "lim", "lim",
    
    # Costs
    "prob", "lim", "prob", "prob", "prob"
  ),
  
  parameter_group = c(
    # Population
    rep("pop", 9),
    
    # Test characteristics
    rep("prob_all_param", 11),
    
    # Uptake
    rep("prob_all_param", 6),
    
    # Costs
    rep("cost", 5)
  ),
  
  base_value = c(
    # Population
    168409,
    0.153,
    0.026,
    0.37,
    0.479,
    0.034,
    0.167,
    0.652,
    0.236,
    
    # Test characteristics
    1.00,
    1.00,
    0.10,
    0.50,
    0.90,
    0.90,
    0.72,
    0.72,
    0.72,
    0.67,
    1.00,
    
    # Uptake
    0.678,
    1.00,
    0.20,
    1.00,
    1.00,
    1.00,
    
    # Costs
    755,
    350 + 77.46,
    19.54 + 771.70 + 19.54 + 771.70,
    19.54 + 769.24 + 769.24,
    1513.34
  ),
  
  label = c(
    # Population
    "Singleton pregnancies at 22 weeks' GA",
    "Miscarriage risk",
    "RPL risk",
    "RPL ≤6 weeks",
    "RPL 6–10 weeks",
    "Structural chromosomal abnormalities",
    "Sex-chromosomal abnormalities",
    "Chromosomal cause of RPL",
    "Non-chromosomal cause of RPL",
    
    # Test characteristics
    "Diagnostic sensitivity standard work-up",
    "Diagnostic sensitivity parental karyotyping",
    "Inherited fetal structural abnormality",
    "GW-NIPT success ≤6+6 weeks",
    "GW-NIPT success 7+0–9+6 weeks",
    "GW-NIPT success ≥10+0 weeks",
    "GW-NIPT sensitivity ≤6+6 weeks",
    "GW-NIPT sensitivity 7+0–9+6 weeks",
    "GW-NIPT sensitivity ≥10 weeks",
    "POC testing success",
    "Diagnostic sensitivity POC microarray",
    
    # Uptake
    "GW-NIPT uptake in screening programme",
    "Uptake standard RPL work-up",
    "Parental karyotyping uptake",
    "First-tier GW-NIPT uptake ≤6+6 weeks",
    "First-tier GW-NIPT uptake ≥7+0 weeks",
    "POC testing uptake",
    
    # Costs
    "Cost standard RPL work-up",
    "Cost GW-NIPT",
    "Cost parental karyotyping",
    "Cost POC SNP microarray",
    "Cost complex genetic counselling"
  ),
  
  stringsAsFactors = FALSE
)

# Figure grouping used only for subsetting and plotting.
# This is separate from `parameter_group`, which is passed to owsa_det().
dsa_specification$dsa_group <- c(
  rep("Population parameters", 9),
  rep("Test performance characteristics", 11),
  rep("Uptake parameters", 6),
  rep("Cost parameters", 5)
)

stopifnot(
  nrow(dsa_specification) == length(dsa_specification$dsa_group),
  !anyNA(dsa_specification$dsa_group)
)


# Three parameters selected to test different parameter types:
#   - probability with proportional range
#   - probability with absolute range
#   - cost with absolute range
test_parameters <- c(
  "p_poc_success",
  "p_nipt_sens_underGA6",
  "c_nipt"
)

# Prespecified high-impact parameters for the main-paper figure.
# This order determines panel labels (A)–(F).
main_paper_parameters <- c(
  "p_poc_success",
  "p_upt_stand_wu",
  "p_upt_nipt_rpl_over6",
  "c_wu",
  "c_nipt",
  "c_poc"
)


# ------------------------------------------------------------------------------
# Helper: convert specification rows to owsa_det() arguments
# ------------------------------------------------------------------------------

build_owsa_arguments <- function(specification) {
  
  ranges <- lapply(
    seq_len(nrow(specification)),
    function(i) {
      c(
        specification$lower[i],
        specification$upper[i],
        specification$range_type[i],
        specification$parameter_group[i]
      )
    }
  )
  
  names(ranges) <- specification$parameter
  
  list(
    parms = specification$parameter,
    ranges = ranges
  )
}


# ------------------------------------------------------------------------------
# Helper: run OWSA from a specification table
# ------------------------------------------------------------------------------

run_owsa_from_specification <- function(
    specification,
    nsamps,
    params_basecase
) {
  
  owsa_arguments <- build_owsa_arguments(
    specification
  )
  
  owsa_det(
    parms = owsa_arguments$parms,
    ranges = owsa_arguments$ranges,
    nsamps = nsamps,
    params_basecase = params_basecase
  )
}


# ------------------------------------------------------------------------------
# Helper: subset a completed OWSA result without rerunning the model
# ------------------------------------------------------------------------------

subset_owsa_result <- function(owsa_result, parameters) {
  
  output_names <- c(
    "df_owsa_effects",
    "df_owsa_costs",
    "df_owsa_cost_per_diagnosis"
  )
  
  missing_outputs <- setdiff(output_names, names(owsa_result))
  
  if (length(missing_outputs) > 0L) {
    stop(
      "OWSA result is missing: ",
      paste(missing_outputs, collapse = ", ")
    )
  }
  
  lapply(
    owsa_result[output_names],
    function(data) {
      data <- as.data.frame(data)
      data[data$parameter %in% parameters, , drop = FALSE]
    }
  )
}


# ------------------------------------------------------------------------------
# Helper: calculate incremental outcomes at every OWSA point
# ------------------------------------------------------------------------------

calculate_incremental_owsa <- function(
    owsa_result,
    comparator,
    target,
    effect_tolerance = 1e-8
) {
  
  required_objects <- c(
    "df_owsa_effects",
    "df_owsa_costs"
  )
  
  missing_objects <- setdiff(
    required_objects,
    names(owsa_result)
  )
  
  if (length(missing_objects) > 0L) {
    stop(
      "OWSA result is missing: ",
      paste(missing_objects, collapse = ", ")
    )
  }
  
  effects <- as.data.frame(
    owsa_result$df_owsa_effects
  )
  
  costs <- as.data.frame(
    owsa_result$df_owsa_costs
  )
  
  key_columns <- c(
    "parameter",
    "param_val",
    "strategy"
  )
  
  effects_subset <- effects[
    effects$strategy %in% c(comparator, target),
    c(key_columns, "outcome_val")
  ]
  
  names(effects_subset)[
    names(effects_subset) == "outcome_val"
  ] <- "effect"
  
  costs_subset <- costs[
    costs$strategy %in% c(comparator, target),
    c(key_columns, "outcome_val")
  ]
  
  names(costs_subset)[
    names(costs_subset) == "outcome_val"
  ] <- "cost"
  
  combined <- merge(
    effects_subset,
    costs_subset,
    by = key_columns,
    all = TRUE
  )
  
  comparator_data <- combined[
    combined$strategy == comparator,
    c("parameter", "param_val", "effect", "cost")
  ]
  
  target_data <- combined[
    combined$strategy == target,
    c("parameter", "param_val", "effect", "cost")
  ]
  
  names(comparator_data)[3:4] <- c(
    "effect_comparator",
    "cost_comparator"
  )
  
  names(target_data)[3:4] <- c(
    "effect_target",
    "cost_target"
  )
  
  incremental <- merge(
    comparator_data,
    target_data,
    by = c("parameter", "param_val"),
    all = TRUE
  )
  
  incremental$incremental_cost <-
    incremental$cost_target -
    incremental$cost_comparator
  
  incremental$incremental_effect <-
    incremental$effect_target -
    incremental$effect_comparator
  
  incremental$incremental_cost_per_diagnosis <-
    ifelse(
      is.finite(incremental$incremental_effect) &
        abs(incremental$incremental_effect) >
        effect_tolerance,
      incremental$incremental_cost /
        incremental$incremental_effect,
      NA_real_
    )
  
  incremental
}


# ------------------------------------------------------------------------------
# Helper: identify low, base, and high outcomes for the tornado
# ------------------------------------------------------------------------------

create_incremental_tornado_data <- function(
    incremental_data,
    specification,
    outcome_column
) {
  
  if (!outcome_column %in% names(incremental_data)) {
    stop(
      "Outcome column `",
      outcome_column,
      "` was not found."
    )
  }
  
  split_data <- split(
    incremental_data,
    incremental_data$parameter
  )
  
  tornado_rows <- lapply(
    split_data,
    function(parameter_data) {
      
      parameter_name <- parameter_data$parameter[1]
      
      spec_row <- specification[
        specification$parameter ==
          parameter_name,
        ,
        drop = FALSE
      ]
      
      if (nrow(spec_row) != 1L) {
        stop(
          "Exactly one specification row is required for `",
          parameter_name,
          "`."
        )
      }
      
      base_index <- which.min(
        abs(
          parameter_data$param_val -
            spec_row$base_value
        )
      )
      
      low_index <- which.min(
        parameter_data$param_val
      )
      
      high_index <- which.max(
        parameter_data$param_val
      )
      
      data.frame(
        parameter = parameter_name,
        label = spec_row$label,
        base_parameter_value =
          spec_row$base_value,
        low_parameter_value =
          parameter_data$param_val[low_index],
        high_parameter_value =
          parameter_data$param_val[high_index],
        base_outcome =
          parameter_data[[outcome_column]][base_index],
        low_outcome =
          parameter_data[[outcome_column]][low_index],
        high_outcome =
          parameter_data[[outcome_column]][high_index],
        stringsAsFactors = FALSE
      )
    }
  )
  
  tornado_data <- do.call(
    rbind,
    tornado_rows
  )
  
  tornado_data$maximum_absolute_change <- pmax(
    abs(
      tornado_data$low_outcome -
        tornado_data$base_outcome
    ),
    abs(
      tornado_data$high_outcome -
        tornado_data$base_outcome
    ),
    na.rm = TRUE
  )
  
  # pmax(..., na.rm = TRUE) returns -Inf if both endpoints are NA.
  tornado_data$maximum_absolute_change[
    !is.finite(
      tornado_data$maximum_absolute_change
    )
  ] <- NA_real_
  
  tornado_data
}


# ------------------------------------------------------------------------------
# Helper: format parameter thresholds for plot annotations
# ------------------------------------------------------------------------------

format_parameter_value <- function(parameter, value) {
  if (!is.finite(value)) return("NA")
  if (grepl("^c_", parameter)) {
    return(paste0("€", format(round(value, 0), big.mark = ",", scientific = FALSE, trim = TRUE)))
  }
  if (grepl("^p_", parameter)) {
    return(paste0(formatC(100 * value, format = "f", digits = 1), "%"))
  }
  format(round(value, 3), scientific = FALSE, trim = TRUE)
}


# ------------------------------------------------------------------------------
# Helper: plot one classical incremental tornado
# ------------------------------------------------------------------------------

plot_incremental_tornado <- function(
    tornado_data,
    x_label,
    title
) {
  plot_data <- tornado_data[
    is.finite(tornado_data$low_outcome) &
      is.finite(tornado_data$high_outcome),
    , drop = FALSE
  ]
  if (nrow(plot_data) == 0L) stop("No finite low/high outcomes are available for this tornado.")
  
  ordered_labels <- plot_data$label[
    order(plot_data$maximum_absolute_change, decreasing = FALSE, na.last = TRUE)
  ]
  plot_data$label <- factor(plot_data$label, levels = unique(ordered_labels))
  
  plot_data$low_threshold_label <- paste0(
    "Low: ",
    mapply(format_parameter_value, plot_data$parameter, plot_data$low_parameter_value)
  )
  plot_data$high_threshold_label <- paste0(
    "High: ",
    mapply(format_parameter_value, plot_data$parameter, plot_data$high_parameter_value)
  )
  plot_data$low_hjust <- ifelse(plot_data$low_outcome <= plot_data$high_outcome, 1.05, -0.05)
  plot_data$high_hjust <- ifelse(plot_data$high_outcome >= plot_data$low_outcome, -0.05, 1.05)
  
  ggplot(plot_data, aes(y = label)) +
    geom_segment(
      aes(x = low_outcome, xend = high_outcome, yend = label),
      linewidth = 7,
      lineend = "butt"
    ) +
    geom_point(
      aes(x = base_outcome),
      shape = 21,
      fill = "white",
      size = 2.8,
      stroke = 0.8
    ) +
    geom_text(
      aes(x = low_outcome, label = low_threshold_label, hjust = low_hjust),
      size = 3,
      check_overlap = TRUE
    ) +
    geom_text(
      aes(x = high_outcome, label = high_threshold_label, hjust = high_hjust),
      size = 3,
      check_overlap = TRUE
    ) +
    scale_x_continuous(
      labels = scales::comma,
      expand = expansion(mult = c(0.16, 0.16))
    ) +
    labs(
      title = title,
      subtitle = paste0(
        "First-tier POC versus first-tier GW-NIPT; ",
        "white points indicate the nearest sampled base-case outcome"
      ),
      x = x_label,
      y = NULL,
      caption = "Low and high labels show the parameter values used at each OWSA endpoint."
    ) +
    theme_minimal() +
    theme(
      plot.title = element_text(hjust = 0.5, face = "bold"),
      plot.subtitle = element_text(hjust = 0.5),
      plot.caption = element_text(hjust = 0),
      panel.grid.major.y = element_blank()
    )
}


# ------------------------------------------------------------------------------
# Helper: create all three incremental tornado plots
# ------------------------------------------------------------------------------

create_all_incremental_tornadoes <- function(
    owsa_result,
    specification
) {
  
  incremental_data <- calculate_incremental_owsa(
    owsa_result = owsa_result,
    comparator = comparator_strategy,
    target = target_strategy,
    effect_tolerance =
      incremental_effect_tolerance
  )
  
  tornado_cost_data <-
    create_incremental_tornado_data(
      incremental_data,
      specification,
      "incremental_cost"
    )
  
  tornado_effect_data <-
    create_incremental_tornado_data(
      incremental_data,
      specification,
      "incremental_effect"
    )
  
  tornado_ratio_data <-
    create_incremental_tornado_data(
      incremental_data,
      specification,
      "incremental_cost_per_diagnosis"
    )
  
  list(
    incremental_data = incremental_data,
    
    tornado_cost_data = tornado_cost_data,
    tornado_effect_data = tornado_effect_data,
    tornado_ratio_data = tornado_ratio_data,
    
    tornado_incremental_cost =
      plot_incremental_tornado(
        tornado_cost_data,
        x_label = "Incremental total cost (€)",
        title = "One-way sensitivity analysis: incremental costs"
      ),
    
    tornado_incremental_effect =
      plot_incremental_tornado(
        tornado_effect_data,
        x_label =
          "Incremental RPL cases with an identified etiology",
        title =
          "One-way sensitivity analysis: incremental diagnostic yield"
      ),
    
    tornado_incremental_ratio =
      plot_incremental_tornado(
        tornado_ratio_data,
        x_label =
          "Incremental cost per additional identified etiology (€)",
        title =
          "One-way sensitivity analysis: incremental cost per diagnosis"
      )
  )
}



# ------------------------------------------------------------------------------
# Helper: create PLOS-style panel labels
# ------------------------------------------------------------------------------

make_panel_labels <- function(n) {
  
  if (!is.numeric(n) || length(n) != 1L || n < 1) {
    stop("`n` must be a positive integer.")
  }
  
  n <- as.integer(n)
  
  convert_one <- function(index) {
    
    label <- ""
    
    while (index > 0L) {
      remainder <- (index - 1L) %% 26L
      label <- paste0(LETTERS[remainder + 1L], label)
      index <- (index - 1L) %/% 26L
    }
    
    label
  }
  
  vapply(
    seq_len(n),
    convert_one,
    character(1)
  )
}


# ------------------------------------------------------------------------------
# Four-strategy line plots
# ------------------------------------------------------------------------------

strategy_labels <- c(
  "standard care" = "Standard RPL work-up",
  "standard care and NIPT" =
    "Standard RPL work-up and routine GW-NIPT",
  "NIPT as first tier" = "First-tier GW-NIPT",
  "POC as first tier" = "First-tier POC SNP microarray"
)

strategy_palette <- c(
  "Standard RPL work-up" = "#E69F00",
  "Standard RPL work-up and routine GW-NIPT" = "#56B4E9",
  "First-tier GW-NIPT" = "#F0E442",
  "First-tier POC SNP microarray" = "#CC79A7"
)

plot_four_strategy_owsa <- function(
    owsa_data,
    specification,
    y_label,
    title
) {
  
  plot_data <- as.data.frame(owsa_data)
  
  required_columns <- c(
    "parameter",
    "param_val",
    "strategy",
    "outcome_val"
  )
  
  missing_columns <- setdiff(
    required_columns,
    names(plot_data)
  )
  
  if (length(missing_columns) > 0L) {
    stop(
      "OWSA data are missing column(s): ",
      paste(missing_columns, collapse = ", ")
    )
  }
  
  plot_data$Strategy <- unname(
    strategy_labels[
      as.character(plot_data$strategy)
    ]
  )
  
  missing_strategy_labels <-
    is.na(plot_data$Strategy)
  
  plot_data$Strategy[
    missing_strategy_labels
  ] <- as.character(
    plot_data$strategy[
      missing_strategy_labels
    ]
  )
  

  evaluated_ranges <- split(plot_data$param_val, plot_data$parameter)
  
  specification$threshold_label <- vapply(
    seq_len(nrow(specification)),
    function(i) {
      parameter <- specification$parameter[i]
      values <- evaluated_ranges[[parameter]]
      stopifnot(length(values) > 0L, all(is.finite(values)))
      
      paste0(
        "Range ", format_parameter_value(parameter, min(values)),
        "–", format_parameter_value(parameter, max(values)),
        "; base ", format_parameter_value(parameter, specification$base_value[i])
      )
    },
    character(1)
  )
  
  specification$panel_label <- make_panel_labels(
    nrow(specification)
  )
  
  facet_label_lookup <- setNames(
    paste0(
      "(",
      specification$panel_label,
      ") ",
      specification$label,
      "\n",
      specification$threshold_label
    ),
    specification$parameter
  )
  plot_data$Parameter_label <- unname(
    facet_label_lookup[plot_data$parameter]
  )
  
  plot_data$Parameter_label <- factor(
    plot_data$Parameter_label,
    levels = unname(
      facet_label_lookup[specification$parameter]
    )
  )
  
  base_value_lookup <- setNames(
    specification$base_value,
    specification$parameter
  )
  
  base_lines <- unique(
    plot_data[
      c(
        "parameter",
        "Parameter_label"
      )
    ]
  )
  
  base_lines$base_value <- unname(
    base_value_lookup[
      base_lines$parameter
    ]
  )
  
  ggplot(
    plot_data,
    aes(
      x = param_val,
      y = outcome_val,
      color = Strategy
    )
  ) +
    geom_line(linewidth = 0.7) +
    geom_point(size = 1.4) +
    geom_vline(
      data = base_lines,
      aes(xintercept = base_value),
      inherit.aes = FALSE,
      linetype = "dashed",
      linewidth = 0.6
    ) +
    facet_wrap(
      ~ Parameter_label,
      scales = "free_x",
      ncol = 2
    ) +
    scale_color_manual(
      values = strategy_palette
    ) +
    scale_y_continuous(
      labels = scales::comma
    ) +
    labs(
      title = title,
      x = "Parameter value",
      y = y_label,
      color = "Strategy",
      caption = "Facet headings show the tested range and base-case value; dashed lines indicate the base case."
    ) +
    theme_minimal() +
    theme(
      plot.title = element_text(
        hjust = 0.5,
        face = "bold"
      ),
      strip.text = element_text(face = "bold", size = 9),
      plot.caption = element_text(hjust = 0),
      legend.position = "right"
    )
}


create_all_four_strategy_line_plots <- function(
    owsa_result,
    specification
) {
  
  list(
    line_identified_etiologies =
      plot_four_strategy_owsa(
        owsa_data =
          owsa_result$df_owsa_effects,
        specification = specification,
        y_label =
          "RPL cases with an identified etiology",
        title =
          "One-way sensitivity analysis: diagnostic yield"
      ),
    
    line_total_costs =
      plot_four_strategy_owsa(
        owsa_data =
          owsa_result$df_owsa_costs,
        specification = specification,
        y_label =
          "Total cost of RPL care (€)",
        title =
          "One-way sensitivity analysis: total costs"
      ),
    
    line_cost_per_diagnosis =
      plot_four_strategy_owsa(
        owsa_data =
          owsa_result$
          df_owsa_cost_per_diagnosis,
        specification = specification,
        y_label =
          "Average cost per identified etiology (€)",
        title =
          "One-way sensitivity analysis: average cost per diagnosis"
      )
  )
}


# ==============================================================================
# Three-parameter technical test
# ==============================================================================

if (run_three_parameter_test) {
  
  test_specification <- dsa_specification[
    dsa_specification$parameter %in%
      test_parameters,
    ,
    drop = FALSE
  ]
  
  # Preserve requested test order.
  test_specification <- test_specification[
    match(
      test_parameters,
      test_specification$parameter
    ),
    ,
    drop = FALSE
  ]
  
  stopifnot(
    nrow(test_specification) == 3L,
    !anyNA(test_specification$parameter)
  )
  
  dsa_test_3_parameters <-
    run_owsa_from_specification(
      specification =
        test_specification,
      nsamps = n_samples_test,
      params_basecase = cea_input
    )
  
  test_line_results <-
    create_all_four_strategy_line_plots(
      owsa_result =
        dsa_test_3_parameters,
      specification =
        test_specification
    )
  
  print(
    test_line_results$
      line_identified_etiologies
  )
  
  print(
    test_line_results$
      line_total_costs
  )
  
  print(
    test_line_results$
      line_cost_per_diagnosis
  )
  
  test_incremental_results <-
    create_all_incremental_tornadoes(
      owsa_result =
        dsa_test_3_parameters,
      specification =
        test_specification
    )
  
  stopifnot(
    nrow(
      dsa_test_3_parameters$
        df_owsa_effects
    ) ==
      3L * n_samples_test * 4L,
    
    nrow(
      test_incremental_results$
        incremental_data
    ) ==
      3L * n_samples_test,
    
    nrow(
      test_incremental_results$
        tornado_cost_data
    ) == 3L,
    
    nrow(
      test_incremental_results$
        tornado_effect_data
    ) == 3L
  )
  
  print(
    test_incremental_results$
      tornado_incremental_cost
  )
  
  print(
    test_incremental_results$
      tornado_incremental_effect
  )
  
  # This plot is generated only when all three parameters have finite
  # incremental ratios at their low and high values.
  if (
    any(
      is.finite(
        test_incremental_results$
        tornado_ratio_data$low_outcome
      ) &
      is.finite(
        test_incremental_results$
        tornado_ratio_data$high_outcome
      )
    )
  ) {
    print(
      test_incremental_results$
        tornado_incremental_ratio
    )
  } else {
    message(
      "The incremental-ratio tornado was not printed because ",
      "the incremental effect was zero or negligible for all test endpoints."
    )
  }
  
  message(
    "Three-parameter incremental tornado test passed."
  )
}


# ==============================================================================
# Full DSA
# ==============================================================================

if (run_full_dsa) {
  
  # Run all parameters once. Group-specific figures are created by subsetting
  # this completed result, which avoids unnecessary repeated model runs.
  dsa_full <- run_owsa_from_specification(
    specification = dsa_specification,
    nsamps = n_samples_full,
    params_basecase = cea_input
  )
 
  # Complete analysis
  full_line_results <- create_all_four_strategy_line_plots(
    owsa_result = dsa_full,
    specification = dsa_specification
  )
  
  full_incremental_results <- create_all_incremental_tornadoes(
    owsa_result = dsa_full,
    specification = dsa_specification
  )
  
  # ---------------------------------------------------------------------------
  # Group-specific supplementary figures
  # ---------------------------------------------------------------------------
  
  dsa_group_order <- c(
    "Population parameters",
    "Test performance characteristics",
    "Uptake parameters",
    "Cost parameters"
  )
  
  dsa_group_results <- setNames(
    vector("list", length(dsa_group_order)),
    dsa_group_order
  )
  
  for (group_name in dsa_group_order) {
    
    group_specification <- dsa_specification[
      dsa_specification$dsa_group == group_name,
      ,
      drop = FALSE
    ]
    
    if (nrow(group_specification) == 0L) {
      stop("No parameters found for DSA group: ", group_name)
    }
    
    group_owsa <- subset_owsa_result(
      owsa_result = dsa_full,
      parameters = group_specification$parameter
    )
    
    dsa_group_results[[group_name]] <- list(
      specification = group_specification,
      owsa_result = group_owsa,
      line_plots = create_all_four_strategy_line_plots(
        owsa_result = group_owsa,
        specification = group_specification
      ),
      incremental_results = create_all_incremental_tornadoes(
        owsa_result = group_owsa,
        specification = group_specification
      )
    )
  }
  
  # Example: print all line plots for each parameter group.
  for (group_name in dsa_group_order) {
    message("DSA group: ", group_name)
    print(dsa_group_results[[group_name]]$line_plots$line_identified_etiologies)
    print(dsa_group_results[[group_name]]$line_plots$line_total_costs)
    print(dsa_group_results[[group_name]]$line_plots$line_cost_per_diagnosis)
  }
  
  # ---------------------------------------------------------------------------
  # Main-paper figure: six manually selected high-impact parameters
  # ---------------------------------------------------------------------------
  
  main_paper_specification <- dsa_specification[
    match(main_paper_parameters, dsa_specification$parameter),
    ,
    drop = FALSE
  ]
  
  stopifnot(
    nrow(main_paper_specification) == length(main_paper_parameters),
    !anyNA(main_paper_specification$parameter)
  )
  
  main_paper_owsa <- subset_owsa_result(
    owsa_result = dsa_full,
    parameters = main_paper_parameters
  )
  
  main_paper_line_results <- create_all_four_strategy_line_plots(
    owsa_result = main_paper_owsa,
    specification = main_paper_specification
  )
  
  # Recommended single main-paper figure:
  # six panels showing average cost per identified etiology.
  main_paper_dsa_figure <-
    main_paper_line_results$line_cost_per_diagnosis
  
  print(main_paper_dsa_figure)
  
  # Alternative selected-parameter figures for supplementary material.
  print(main_paper_line_results$line_identified_etiologies)
  print(main_paper_line_results$line_total_costs)
  
  # ---------------------------------------------------------------------------
  # Optional exports
  # ---------------------------------------------------------------------------
  
  # dir.create("figs", showWarnings = FALSE, recursive = TRUE)
  
  # ggsave(
  #   filename = "figs/05b_dsa_main_selected_cost_per_diagnosis.png",
  #   plot = main_paper_dsa_figure,
  #   width = 11,
  #   height = 9,
  #   units = "in",
  #   dpi = 600
  # )
  
  group_file_stems <- c(
    "Population parameters" = "population",
    "Test performance characteristics" = "test_performance",
    "Uptake parameters" = "uptake",
    "Cost parameters" = "costs"
  )
  
  # for (group_name in dsa_group_order) {
  #
  #   stem <- unname(group_file_stems[group_name])
  #   plots <- dsa_group_results[[group_name]]$line_plots
  #
  #   ggsave(
  #     paste0("figs/05b_dsa_", stem, "_diagnostic_yield.png"),
  #     plots$line_identified_etiologies,
  #     width = 11, height = 10, units = "in", dpi = 600
  #   )
  #
  #   ggsave(
  #     paste0("figs/05b_dsa_", stem, "_total_costs.png"),
  #     plots$line_total_costs,
  #     width = 11, height = 10, units = "in", dpi = 600
  #   )
  #
  #   ggsave(
  #     paste0("figs/05b_dsa_", stem, "_cost_per_diagnosis.png"),
  #     plots$line_cost_per_diagnosis,
  #     width = 11, height = 10, units = "in", dpi = 600
  #   )
  # }
  
   save(
     dsa_full,
     full_line_results,
     full_incremental_results,
     dsa_group_results,
     main_paper_line_results,
     main_paper_dsa_figure,
     file = "data/05b_dsa_grouped_results_20261210.RData"
   )
  
  message(
    "Full DSA, grouped figures, and main-paper figure completed."
  )
}

# Load the results only if they are not already in the current R session.
if (!exists("dsa_full")) {
  load("data/05b_dsa_grouped_results_20261210.RData")
}

tornado_parameters <- c(
  "p_poc_success", "p_upt_stand_wu", "p_upt_nipt_rpl_over6",
  "c_wu", "c_nipt", "c_poc"
)

specification <- do.call(rbind, lapply(dsa_group_results, function(group) {
  group$specification
}))
tornado_rows <- match(tornado_parameters, specification$parameter)
stopifnot(!anyNA(tornado_rows))

tornado_spec <- specification[tornado_rows, , drop = FALSE]
tornado_owsa <- subset_owsa_result(dsa_full, tornado_parameters)

make_ratio_tornado <- function(comparator, target, comparison_label) {
  incremental <- calculate_incremental_owsa(
    owsa_result = tornado_owsa,
    comparator = comparator,
    target = target,
    effect_tolerance = 1e-8
  )
  
  tornado_data <- create_incremental_tornado_data(
    incremental_data = incremental,
    specification = tornado_spec,
    outcome_column = "incremental_cost_per_diagnosis"
  )
  
  plot_incremental_tornado(
    tornado_data = tornado_data,
    x_label = "Incremental cost per additional identified etiology (€)",
    title = "One-way sensitivity analysis: incremental cost per additional identified etiology"
  ) +
    ggplot2::labs(
      subtitle = paste0(
        comparison_label,
        "; white points indicate the nearest evaluated value to the base case"
      )
    )
}

fig_s7 <- make_ratio_tornado(
  "standard care",
  "NIPT as first tier",
  "First-tier GW-NIPT versus standard RPL work-up"
)

fig_s8 <- make_ratio_tornado(
  "NIPT as first tier",
  "POC as first tier",
  "First-tier POC SNP microarray versus first-tier GW-NIPT"
)

print(fig_s7)
print(fig_s8)
