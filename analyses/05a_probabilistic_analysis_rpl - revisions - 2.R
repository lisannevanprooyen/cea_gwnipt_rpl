################################################################################
# Probabilistic sensitivity analysis (PSA) script
#
# Purpose
#   Conduct a probabilistic sensitivity analysis (PSA) for the cost-effectiveness
#   analysis by repeatedly sampling uncertain input parameters, running the
#   decision model, and storing simulated costs and effects. The script then
#   summarizes PSA results (means/medians/95% uncertainty intervals), computes ICER distributions
#   for key comparisons, and creates a cost-effectiveness plane plot.
#
# Context / origin
#   This script is adapted from DARTH “Sick-Sicker” PSA examples, but applied
#   here to the RPL diagnostic strategy decision model.
#
# Authors
#   - Fernando Alarid-Escudero, PhD (<fernando.alarid@cide.edu>)
#   - Eline Krijkamp, MS
#   - Petros Pechlivanoglou, PhD
#   - Hawre Jalal, MD, PhD
#   - Eva A. Enns, PhD
#
# Code framework
#   Structure follows the DARTH framework:
#   https://github.com/DARTH-git/Decision-Modeling-Framework
################################################################################

#rm(list = ls()) # Clean workspace to avoid conflicts from previously defined objects

#### 05a.1 Load packages and inputs ####

#### 05a.1.1 Load packages ####
# PSA post-processing + visualization helpers
library(dampack)  # Decision-analytic modeling helpers
library(ggplot2)  # Plotting

#### 05a.1.2 Load inputs ####
# Inputs are loaded later via generate_psa_params() and load_all_params_psa()

#### 05a.1.3 Load functions ####
# No additional custom functions are loaded here.

#### 05a.2 Define strategies for the CEA/PSA ####
# Strategy names (must match internal model output labels)
v_names_str = c(
  'standard care',
  'standard care and NIPT',
  'NIPT as first tier',
  'POC as first tier')

# Number of strategies
n_str <- length(v_names_str)

#### 05a.3 Set up PSA sampling ####

n_sim <- 2
psa_seed <- 20260104

checkpoint_every <- 25
checkpoint_file <- sprintf("data/05a_psa_checkpoint_%d_corrected.rds", n_sim)
final_results_file <- sprintf("data/05a_psa_results_%d_corrected.rds", n_sim)
resume_from_checkpoint <- FALSE

dir.create(
  dirname(checkpoint_file),
  recursive = TRUE,
  showWarnings = FALSE
)

custom_order <- c(
  "standard care",
  "standard care and NIPT",
  "NIPT as first tier",
  "POC as first tier"
)

if (
  resume_from_checkpoint &&
  file.exists(checkpoint_file)
) {
  
  checkpoint <- readRDS(checkpoint_file)
  
  stopifnot(
    checkpoint$n_sim == n_sim,
    checkpoint$psa_seed == psa_seed,
    identical(checkpoint$v_names_str, v_names_str)
  )
  
  df_psa_inputs <- checkpoint$df_psa_inputs
  df_psa_input <- checkpoint$df_psa_input
  df_c <- checkpoint$df_c
  df_c_tt <- checkpoint$df_c_tt
  df_e <- checkpoint$df_e
  completed <- checkpoint$completed
  
  message(
    "Resuming PSA: ",
    sum(completed),
    " of ",
    n_sim,
    " simulations already completed."
  )
  
} else {
  
  df_psa_inputs <- generate_psa_params(
    file.dm_psa = "raw-data/05a_psa input_rpl - revisions.xlsx",
    n_sim = n_sim,
    seed = psa_seed
  )
  
  # Check and redraw invalid combinations before running the model.
  df_psa_inputs <- redraw_invalid_ga_probabilities(df_psa_inputs)
  df_psa_inputs <- redraw_invalid_etiology_probabilities(df_psa_inputs)
  
  print(attr(df_psa_inputs, "etiology_redraw_audit"))
  
  df_c <- as.data.frame(
    matrix(
      NA_real_,
      nrow = n_sim,
      ncol = n_str,
      dimnames = list(NULL, v_names_str)
    ),
    check.names = FALSE
  )
  
  df_c_tt <- as.data.frame(
    matrix(
      NA_real_,
      nrow = n_sim,
      ncol = n_str,
      dimnames = list(NULL, v_names_str)
    ),
    check.names = FALSE
  )
  
  df_e <- as.data.frame(
    matrix(
      NA_real_,
      nrow = n_sim,
      ncol = n_str,
      dimnames = list(NULL, v_names_str)
    ),
    check.names = FALSE
  )
  
  completed <- rep(FALSE, n_sim)
}

df_psa_input <- t(
  df_psa_inputs[
    ,
    grep("^draw_", names(df_psa_inputs)),
    drop = FALSE
  ]
)

save_psa_checkpoint <- function() {
  checkpoint_object <- list(
    n_sim = n_sim,
    psa_seed = psa_seed,
    v_names_str = v_names_str,
    df_psa_inputs = df_psa_inputs,
    df_psa_input = df_psa_input,
    df_c = df_c,
    df_c_tt = df_c_tt,
    df_e = df_e,
    completed = completed,
    saved_at = Sys.time()
  )
  
  temporary_checkpoint_file <- paste0(
    checkpoint_file,
    ".tmp"
  )
  
  saveRDS(
    checkpoint_object,
    temporary_checkpoint_file
  )
  
  if (file.exists(checkpoint_file)) {
    file.remove(checkpoint_file)
  }
  
  if (!file.rename(temporary_checkpoint_file, checkpoint_file)) {
    stop("Could not replace the PSA checkpoint file.")
  }
  
  invisible(TRUE)
}

# Save the repaired input draws immediately. This ensures that a resumed run
# uses the corrected draws even if R closes before the first new batch finishes.
save_psa_checkpoint()


#### 05a.4 Run or resume PSA simulations ####

remaining_simulations <- which(!completed)

if (length(remaining_simulations) == 0L) {
  message("All PSA simulations were already completed.")
}

for (i in remaining_simulations) {
  simulation_completed <- FALSE
  
  while (!simulation_completed) {
    tryCatch(
      {
        temp_name <- paste0("draw_", i)
        
        psa_input <- df_psa_inputs[
          ,
          c("Variable", temp_name)
        ]
        
        all_param_psa <- load_all_params_psa(
          df_psa_params = psa_input
        )
        
        validate_loaded_psa_params(
          all_param_psa
        )
        
        # PSA-specific names prevent overwriting deterministic base-case objects.
        cea_input_psa <- generate_decision_model_input(
          all_param_psa
        )
        
        l_out_dm_psa <- decision_model(
          cea_input = cea_input_psa,
          file.init_tree = "raw-data/parameter setup.csv"
        )
        
        order_indices <- match(
          custom_order,
          l_out_dm_psa$df_cea_icer$Strategy
        )
        
        if (anyNA(order_indices)) {
          stop("Not all four expected strategies were returned.")
        }
        
        sorted_df <- l_out_dm_psa$df_cea_icer[
          order_indices,
          ,
          drop = FALSE
        ]
        
        effects_i <- as.numeric(sorted_df$Effect)
        costs_i <- as.numeric(sorted_df$Cost)
        
        if (
          any(!is.finite(effects_i)) ||
          any(!is.finite(costs_i)) ||
          any(effects_i <= 0) ||
          any(costs_i < 0)
        ) {
          stop("Invalid costs or effects.")
        }
        
        df_e[i, ] <- effects_i
        df_c_tt[i, ] <- costs_i
        df_c[i, ] <- costs_i / effects_i
        completed[i] <- TRUE
        simulation_completed <- TRUE
        
        if (
          sum(completed) %% checkpoint_every == 0L ||
          all(completed)
        ) {
          save_psa_checkpoint()
          message(
            "PSA checkpoint saved: ",
            sum(completed),
            "/",
            n_sim
          )
        }
      },
      error = function(e) {
        error_message <- conditionMessage(e)
        
        if (identical(
          error_message,
          "Invalid gestational-age probability draw."
        )) {
          message(
            "Invalid gestational-age draw in simulation ",
            i,
            ". Redrawing this draw and retrying."
          )
          
          df_psa_inputs <<- redraw_invalid_ga_probabilities(
            df_psa_inputs,
            draw_columns = paste0("draw_", i)
          )
          
          df_psa_input <<- t(
            df_psa_inputs[
              ,
              grep("^draw_", names(df_psa_inputs)),
              drop = FALSE
            ]
          )
          
          save_psa_checkpoint()
        } else {
          save_psa_checkpoint()
          stop(
            "PSA stopped at simulation ",
            i,
            ". Progress was saved to ",
            checkpoint_file,
            ". Original error: ",
            error_message,
            call. = FALSE
          )
        }
      }
    )
  }
}


stopifnot(
  all(completed),
  all(is.finite(as.matrix(df_c_tt))),
  all(is.finite(as.matrix(df_e))),
  all(is.finite(as.matrix(df_c)))
)

saveRDS(
  list(
    n_sim = n_sim,
    psa_seed = psa_seed,
    v_names_str = v_names_str,
    df_psa_inputs = df_psa_inputs,
    df_psa_input = df_psa_input,
    df_c = df_c,
    df_c_tt = df_c_tt,
    df_e = df_e,
    completed = completed,
    completed_at = Sys.time()
  ),
  final_results_file
)

message(
  "PSA completed. Final results saved to: ",
  final_results_file
)


# ------------------------------------------------------------------------------
# R object from data folder (after saving results)
# ------------------------------------------------------------------------------

psa_results <- readRDS("data/05a_psa_results_1000_corrected.rds")
stopifnot(psa_results$n_sim == 1000, all(psa_results$completed))

n_sim <- psa_results$n_sim
psa_seed <- psa_results$psa_seed
v_names_str <- psa_results$v_names_str
df_psa_inputs <- psa_results$df_psa_inputs
df_c <- psa_results$df_c
df_c_tt <- psa_results$df_c_tt
df_e <- psa_results$df_e

# ------------------------------------------------------------------------------
# Summary statistics (central estimates + 95% uncertainty intervals)
# ------------------------------------------------------------------------------

# Percentile-based 95% uncertainty interval (UI)
ui_95 <- function(x) {
  stats::quantile(
    x,
    probs = c(0.025, 0.975),
    na.rm = TRUE,
    names = FALSE
  )
}

# Ensure all stored simulation outputs are numeric.
df_c_tt <- as.data.frame(lapply(df_c_tt, as.numeric))
df_c    <- as.data.frame(lapply(df_c, as.numeric))
df_e    <- as.data.frame(lapply(df_e, as.numeric))

# Means and medians of total costs and identified etiologies.
mean_costs    <- colMeans(df_c_tt, na.rm = TRUE)
mean_effects  <- colMeans(df_e, na.rm = TRUE)
median_costs  <- apply(df_c_tt, 2, median, na.rm = TRUE)
median_effects <- apply(df_e, 2, median, na.rm = TRUE)

# Central PSA estimate of average cost per diagnosis:
# ratio of mean total cost to mean identified etiologies.
mean_cost_per_diagnosis <- mean_costs / mean_effects

# Median and 95% UI are based on the draw-specific ratio distribution.
median_cost_per_diagnosis <- apply(df_c, 2, median, na.rm = TRUE)

cost_ui <- apply(df_c_tt, 2, ui_95)
effect_ui <- apply(df_e, 2, ui_95)
cost_per_diagnosis_ui <- apply(df_c, 2, ui_95)

# Publication-ready PSA summary.
psa_summary <- data.frame(
  Strategy = v_names_str,
  
  Mean_Costs = as.numeric(mean_costs),
  Median_Costs = as.numeric(median_costs),
  Cost_Lower_95_UI = as.numeric(cost_ui[1, ]),
  Cost_Upper_95_UI = as.numeric(cost_ui[2, ]),
  
  Mean_Effects = as.numeric(mean_effects),
  Median_Effects = as.numeric(median_effects),
  Effect_Lower_95_UI = as.numeric(effect_ui[1, ]),
  Effect_Upper_95_UI = as.numeric(effect_ui[2, ]),
  
  Mean_Cost_per_Diagnosis = as.numeric(mean_cost_per_diagnosis),
  Median_Cost_per_Diagnosis = as.numeric(median_cost_per_diagnosis),
  Cost_per_Diagnosis_Lower_95_UI =
    as.numeric(cost_per_diagnosis_ui[1, ]),
  Cost_per_Diagnosis_Upper_95_UI =
    as.numeric(cost_per_diagnosis_ui[2, ]),
  
  row.names = NULL
)

# Quick console output.
psa_summary

# ------------------------------------------------------------------------------
# Prepare PSA results for plotting and reporting
# ------------------------------------------------------------------------------

# Combined long-format dataset for cost-effectiveness plane plotting
df_combined <- data.frame(
  Costs = as.vector(as.matrix(df_c_tt)),
  Effects = as.vector(as.matrix(df_e)),
  Strategy = rep(
    c('standard care', 'standard care and NIPT', 'NIPT as first tier', 'POC as first tier'),
    each = nrow(df_c)
  )
)

# Summary values used for plotting.
# Mean cost per diagnosis is the ratio of mean costs to mean effects.
mean_values <- data.frame(
  Strategy = v_names_str,
  Mean_Costs = as.numeric(mean_costs),
  Mean_Effects = as.numeric(mean_effects),
  Mean_CE = as.numeric(mean_cost_per_diagnosis),
  Median_Costs = as.numeric(median_costs),
  Median_Effects = as.numeric(median_effects),
  Median_CE = as.numeric(median_cost_per_diagnosis),
  Cost_Lower = as.numeric(cost_ui[1, ]),
  Cost_Upper = as.numeric(cost_ui[2, ]),
  Effect_Lower = as.numeric(effect_ui[1, ]),
  Effect_Upper = as.numeric(effect_ui[2, ]),
  CE_Lower = as.numeric(cost_per_diagnosis_ui[1, ]),
  CE_Upper = as.numeric(cost_per_diagnosis_ui[2, ]),
  row.names = NULL
)

# ------------------------------------------------------------------------------
# ICER summaries (mean, median, and 95% uncertainty interval)
#   Compute ICER distributions for specific reference comparisons.
# ------------------------------------------------------------------------------

# Ensure numeric columns (prevents “type 'list'” errors after data handling)
df_c_tt <- as.data.frame(lapply(df_c_tt, as.numeric))
df_e    <- as.data.frame(lapply(df_e, as.numeric))

# Improve readability of printed numbers
options(scipen = 999)

# Publication-friendly strategy labels (column order 1..4)
strategy_names <- c(
  "Standard RPL work-up",
  "Standard RPL work-up and routine GW-NIPT",
  "First-tier GW-NIPT",
  "First-tier POC SNP microarray"
)

# ui_95() defined above is reused for ICER uncertainty intervals.


# Helper: compute ICER distributions vs a reference strategy
#   ICER = (Cost_target - Cost_ref) / (Effect_target - Effect_ref)
compute_icers <- function(
    costs_mat,
    effects_mat,
    ref_idx,
    target_idx,
    ref_label,
    denominator_tolerance = 1e-10
) {
  
  target_idx <- as.integer(target_idx)
  
  result_rows <- vector("list", length(target_idx))
  diagnostic_rows <- vector("list", length(target_idx))
  
  for (k in seq_along(target_idx)) {
    
    j <- target_idx[k]
    
    inc_costs <- as.numeric(costs_mat[, j] - costs_mat[, ref_idx])
    inc_effects <- as.numeric(effects_mat[, j] - effects_mat[, ref_idx])
    
    finite_pair <- is.finite(inc_costs) & is.finite(inc_effects)
    nonzero_effect <- abs(inc_effects) > denominator_tolerance
    valid_ratio <- finite_pair & nonzero_effect
    
    draw_icers <- rep(NA_real_, length(inc_costs))
    draw_icers[valid_ratio] <-
      inc_costs[valid_ratio] / inc_effects[valid_ratio]
    
    if (!any(valid_ratio)) {
      median_icer <- NA_real_
      icer_ui <- c(NA_real_, NA_real_)
    } else {
      median_icer <- stats::median(
        draw_icers[valid_ratio],
        na.rm = TRUE
      )
      icer_ui <- ui_95(draw_icers[valid_ratio])
    }
    
    result_rows[[k]] <- data.frame(
      Reference = ref_label,
      Strategy = strategy_names[j],
      Median_ICER = median_icer,
      Lower_95_UI = icer_ui[1],
      Upper_95_UI = icer_ui[2],
      Valid_Draws = sum(valid_ratio),
      Total_Draws = length(draw_icers),
      row.names = NULL
    )
    
    diagnostic_rows[[k]] <- data.frame(
      Reference = ref_label,
      Strategy = strategy_names[j],
      Proportion_Positive_Delta_Effect =
        mean(inc_effects[finite_pair] > 0),
      Proportion_Negative_Delta_Effect =
        mean(inc_effects[finite_pair] < 0),
      Proportion_Zero_or_Near_Zero_Delta_Effect =
        mean(finite_pair & !nonzero_effect),
      Proportion_Northeast =
        mean(finite_pair & inc_costs >= 0 & inc_effects > 0),
      Proportion_Southeast =
        mean(finite_pair & inc_costs < 0 & inc_effects > 0),
      Proportion_Northwest =
        mean(finite_pair & inc_costs >= 0 & inc_effects < 0),
      Proportion_Southwest =
        mean(finite_pair & inc_costs < 0 & inc_effects < 0),
      row.names = NULL
    )
  }
  
  result <- do.call(rbind, result_rows)
  attr(result, "diagnostics") <- do.call(rbind, diagnostic_rows)
  result
}

# Requested comparisons:
#   - vs Strategy 1: compare strategies 2–4
#   - vs Strategy 2: compare strategies 3–4
#   - vs Strategy 3: compare strategy 4
icer_vs_1 <- compute_icers(df_c_tt, df_e, 1, 2:4, "Standard work-up (current practice)")
icer_vs_2 <- compute_icers(df_c_tt, df_e, 2, 3:4, "Standard work-up incl. routine GW-NIPT")
icer_vs_3 <- compute_icers(df_c_tt, df_e, 3, 4,   "First-tier GW-NIPT")

# Combine into a single reporting table.
# Diagnostics are stored separately so that potentially unstable ICER
# distributions can be inspected before publication.
icer_summary <- rbind(
  icer_vs_1,
  icer_vs_2,
  icer_vs_3
)

icer_diagnostics <- rbind(
  attr(icer_vs_1, "diagnostics"),
  attr(icer_vs_2, "diagnostics"),
  attr(icer_vs_3, "diagnostics")
)

# Warn when a comparison includes non-positive or near-zero incremental effects.
problematic_icer_comparisons <- icer_diagnostics[
  icer_diagnostics$Proportion_Positive_Delta_Effect < 1 |
    icer_diagnostics$Proportion_Zero_or_Near_Zero_Delta_Effect > 0,
  ,
  drop = FALSE
]

if (nrow(problematic_icer_comparisons) > 0L) {
  warning(
    paste0(
      "At least one incremental comparison contains non-positive or ",
      "near-zero incremental effects. Interpret median ICERs and their ",
      "percentile intervals cautiously and inspect icer_diagnostics."
    ),
    call. = FALSE
  )
}

# ------------------------------------------------------------------------------
# Cost-effectiveness plane plot (PSA scatter + ellipses + mean points + UI bars)
# ------------------------------------------------------------------------------

# Replace internal strategy codes with publication-friendly labels
df_combined$Strategy[df_combined$Strategy == "standard care"] <- 
  "Standard RPL work-up"

df_combined$Strategy[df_combined$Strategy == "standard care and NIPT"] <- 
  "Standard RPL work-up and GW-NIPT"

df_combined$Strategy[df_combined$Strategy == "NIPT as first tier"] <- 
  "First-tier GW-NIPT"

df_combined$Strategy[df_combined$Strategy == "POC as first tier"] <- 
  "First-tier POC SNP microarray"

mean_values$Strategy[mean_values$Strategy == "standard care"] <-
  "Standard RPL work-up"

mean_values$Strategy[mean_values$Strategy == "standard care and NIPT"] <-
  "Standard RPL work-up and GW-NIPT"

mean_values$Strategy[mean_values$Strategy == "NIPT as first tier"] <-
  "First-tier GW-NIPT"

mean_values$Strategy[mean_values$Strategy == "POC as first tier"] <-
  "First-tier POC SNP microarray"

# Color-blind–friendly palette (Okabe–Ito)
cb_palette <- c(
  "Standard RPL work-up" = "#E69F00",  # orange
  "Standard RPL work-up and GW-NIPT" = "#56B4E9",  # sky blue
  "First-tier GW-NIPT" = "#F0E442",  # yellow
  "First-tier POC SNP microarray" =  "#CC79A7"  # purple
)

# PSA scatter plot + 95% ellipses + mean points and UI crosshairs
psa_absolute_plane <- ggplot(
  df_combined,
  aes(x = Effects, y = Costs, color = Strategy)
) +
  geom_point(alpha = 0.5) +
  stat_ellipse(level = 0.95) +
  
  # Mean points (black outline, filled by strategy color)
  geom_point(data = mean_values,
             aes(x = Mean_Effects, y = Mean_Costs, fill = Strategy),
             size = 4, shape = 21, stroke = 1.5, color = "black"
  ) +
  
  # Marginal 95% uncertainty interval segments around the mean point
  geom_segment(data = mean_values,
               aes(x = Effect_Lower, xend = Effect_Upper, 
                   y = Mean_Costs, yend = Mean_Costs, color = Strategy),
               linetype = "dashed", linewidth = 1, color = "black"
  ) +
  geom_segment(data = mean_values,
               aes(x = Mean_Effects, xend = Mean_Effects, 
                   y = Cost_Lower, yend = Cost_Upper, color = Strategy),
               linetype = "dashed", linewidth = 1, color = "black"
  ) +
  
  # Apply the palette to both color and fill scales
  scale_color_manual(values = cb_palette) +
  scale_fill_manual(values = cb_palette) +
  
  # Axis formatting (starts at 0; expands disabled)
  scale_x_continuous(expand = c(0, 0), limits = c(0, NA)) +
  scale_y_continuous(labels = scales::comma, expand = c(0, 0), limits = c(0, NA)) +
  
  labs(
    title = "Clinical and economic outcomes",
    x = "Total number of RPL cases with an identified etiology",
    y = "Total cost of RPL care (€)",
    color = "Strategy",
    fill  = "Strategy"
  ) +
  theme_minimal() +
  theme(
    legend.position = "right",
    plot.title = element_text(hjust = 0.5)
  )

print(psa_absolute_plane)

# Optional save of the absolute PSA plane
# ggsave(
#   "figs/05a_fig_psa_absolute_plane.png",
#   psa_absolute_plane,
#   width = 10,
#   height = 6
# )

# ------------------------------------------------------------------------------
# Incremental cost-effectiveness plane
#   Comparison: first-tier POC versus first-tier GW-NIPT
# ------------------------------------------------------------------------------

# Strategy order is fixed as:
#   1 = standard care
#   2 = standard care and NIPT
#   3 = NIPT as first tier
#   4 = POC as first tier
incremental_plane_data <- data.frame(
  Delta_Effect = df_e[[4]] - df_e[[3]],
  Delta_Cost   = df_c_tt[[4]] - df_c_tt[[3]]
)

# Basic validity checks before plotting.
stopifnot(
  nrow(incremental_plane_data) == n_sim,
  all(is.finite(incremental_plane_data$Delta_Effect)),
  all(is.finite(incremental_plane_data$Delta_Cost))
)

incremental_plane_summary <- data.frame(
  Comparison = "First-tier POC versus first-tier GW-NIPT",
  Mean_Delta_Effect = mean(
    incremental_plane_data$Delta_Effect,
    na.rm = TRUE
  ),
  Mean_Delta_Cost = mean(
    incremental_plane_data$Delta_Cost,
    na.rm = TRUE
  ),
  Delta_Effect_Lower_95_UI = ui_95(
    incremental_plane_data$Delta_Effect
  )[1],
  Delta_Effect_Upper_95_UI = ui_95(
    incremental_plane_data$Delta_Effect
  )[2],
  Delta_Cost_Lower_95_UI = ui_95(
    incremental_plane_data$Delta_Cost
  )[1],
  Delta_Cost_Upper_95_UI = ui_95(
    incremental_plane_data$Delta_Cost
  )[2],
  row.names = NULL
)

psa_incremental_plane <- ggplot(
  incremental_plane_data,
  aes(
    x = Delta_Effect,
    y = Delta_Cost
  )
) +
  geom_hline(
    yintercept = 0,
    linetype = "dashed",
    linewidth = 0.6
  ) +
  geom_vline(
    xintercept = 0,
    linetype = "dashed",
    linewidth = 0.6
  ) +
  geom_point(alpha = 0.5) +
  stat_ellipse(level = 0.95) +
  geom_point(
    data = incremental_plane_summary,
    aes(
      x = Mean_Delta_Effect,
      y = Mean_Delta_Cost
    ),
    inherit.aes = FALSE,
    shape = 21,
    size = 4,
    stroke = 1.2,
    fill = "white",
    color = "black"
  ) +
  scale_y_continuous(labels = scales::comma) +
  labs(
    title = "Incremental cost-effectiveness plane",
    subtitle = "First-tier POC versus first-tier GW-NIPT",
    x = "Incremental RPL cases with an identified etiology",
    y = "Incremental total cost (€)"
  ) +
  theme_minimal() +
  theme(
    plot.title = element_text(hjust = 0.5),
    plot.subtitle = element_text(hjust = 0.5)
  )

print(psa_incremental_plane)
incremental_plane_summary

# Optional save of the incremental PSA plane
 # ggsave(
 #   "figs/05a_fig_psa_incremental_plane_POC_vs_NIPT.png",
 #   psa_incremental_plane,
 #   width = 8,
 #   height = 6
 # )



# ------------------------------------------------------------------------------
# Incremental cost-effectiveness plane
#   Comparison: first-tier GW-NIPT versus standard RPL work-up
# ------------------------------------------------------------------------------

# Strategy order is fixed as:
#   1 = standard care
#   2 = standard care and NIPT
#   3 = NIPT as first tier
#   4 = POC as first tier
incremental_plane_data_nipt_vs_standard <- data.frame(
  Delta_Effect = df_e[[3]] - df_e[[1]],
  Delta_Cost   = df_c_tt[[3]] - df_c_tt[[1]]
)

# Basic validity checks before plotting.
stopifnot(
  nrow(incremental_plane_data_nipt_vs_standard) == n_sim,
  all(is.finite(incremental_plane_data_nipt_vs_standard$Delta_Effect)),
  all(is.finite(incremental_plane_data_nipt_vs_standard$Delta_Cost))
)

incremental_plane_summary_nipt_vs_standard <- data.frame(
  Comparison = "First-tier GW-NIPT versus standard RPL work-up",
  Mean_Delta_Effect = mean(
    incremental_plane_data_nipt_vs_standard$Delta_Effect,
    na.rm = TRUE
  ),
  Mean_Delta_Cost = mean(
    incremental_plane_data_nipt_vs_standard$Delta_Cost,
    na.rm = TRUE
  ),
  Delta_Effect_Lower_95_UI = ui_95(
    incremental_plane_data_nipt_vs_standard$Delta_Effect
  )[1],
  Delta_Effect_Upper_95_UI = ui_95(
    incremental_plane_data_nipt_vs_standard$Delta_Effect
  )[2],
  Delta_Cost_Lower_95_UI = ui_95(
    incremental_plane_data_nipt_vs_standard$Delta_Cost
  )[1],
  Delta_Cost_Upper_95_UI = ui_95(
    incremental_plane_data_nipt_vs_standard$Delta_Cost
  )[2],
  row.names = NULL
)

psa_incremental_plane_nipt_vs_standard <- ggplot(
  incremental_plane_data_nipt_vs_standard,
  aes(
    x = Delta_Effect,
    y = Delta_Cost
  )
) +
  geom_hline(
    yintercept = 0,
    linetype = "dashed",
    linewidth = 0.6
  ) +
  geom_vline(
    xintercept = 0,
    linetype = "dashed",
    linewidth = 0.6
  ) +
  geom_point(alpha = 0.5) +
  stat_ellipse(level = 0.95) +
  geom_point(
    data = incremental_plane_summary_nipt_vs_standard,
    aes(
      x = Mean_Delta_Effect,
      y = Mean_Delta_Cost
    ),
    inherit.aes = FALSE,
    shape = 21,
    size = 4,
    stroke = 1.2,
    fill = "white",
    color = "black"
  ) +
  scale_y_continuous(labels = scales::comma) +
  labs(
    title = "Incremental cost-effectiveness plane",
    subtitle = "First-tier GW-NIPT versus standard RPL work-up",
    x = "Incremental RPL cases with an identified etiology",
    y = "Incremental total cost (€)"
  ) +
  theme_minimal() +
  theme(
    plot.title = element_text(hjust = 0.5),
    plot.subtitle = element_text(hjust = 0.5)
  )

print(psa_incremental_plane_nipt_vs_standard)
incremental_plane_summary_nipt_vs_standard

# Optional save of the incremental PSA plane
# dir.create("figs", recursive = TRUE, showWarnings = FALSE)
# ggsave(
#   "figs/05a_fig_psa_incremental_plane_NIPT_vs_standard.png",
#   psa_incremental_plane_nipt_vs_standard,
#   width = 8,
#   height = 6,
#   dpi = 300
# )


# ==============================================================================
# Supplementary Table S1: probabilistic sensitivity analysis results
# ==============================================================================

# Table S1 reports:
#   1. Absolute clinical and economic outcomes by strategy
#   2. Incremental costs and incremental identified etiologies
#
# All values are reported as median (95% uncertainty interval).
# ICER distributions are intentionally not included in Table S1.

# ------------------------------------------------------------------------------
# Formatting functions
# ------------------------------------------------------------------------------

format_integer <- function(x) {
  ifelse(
    is.na(x) | !is.finite(x),
    "-",
    format(
      round(x, 0),
      big.mark = ",",
      decimal.mark = ".",
      scientific = FALSE,
      trim = TRUE
    )
  )
}

format_median_ui <- function(
    median_value,
    lower_value,
    upper_value
) {
  values <- c(median_value, lower_value, upper_value)
  
  if (
    any(is.na(values)) ||
    any(!is.finite(values))
  ) {
    return("-")
  }
  
  paste0(
    format_integer(median_value),
    " (95% UI [",
    format_integer(lower_value),
    ", ",
    format_integer(upper_value),
    "])"
  )
}

summarize_median_ui <- function(x) {
  x <- as.numeric(x)
  x <- x[is.finite(x)]
  
  if (length(x) == 0L) {
    return(
      c(
        median = NA_real_,
        lower = NA_real_,
        upper = NA_real_
      )
    )
  }
  
  interval <- stats::quantile(
    x,
    probs = c(0.025, 0.975),
    na.rm = TRUE,
    names = FALSE
  )
  
  c(
    median = stats::median(x, na.rm = TRUE),
    lower = interval[1],
    upper = interval[2]
  )
}

format_vector_median_ui <- function(x) {
  summary_values <- summarize_median_ui(x)
  
  format_median_ui(
    median_value = summary_values["median"],
    lower_value = summary_values["lower"],
    upper_value = summary_values["upper"]
  )
}

# ------------------------------------------------------------------------------
# Validate objects used to build the table
# ------------------------------------------------------------------------------

expected_strategy_order <- c(
  "standard care",
  "standard care and NIPT",
  "NIPT as first tier",
  "POC as first tier"
)

required_psa_columns <- c(
  "Strategy",
  "Median_Costs",
  "Cost_Lower_95_UI",
  "Cost_Upper_95_UI",
  "Median_Effects",
  "Effect_Lower_95_UI",
  "Effect_Upper_95_UI",
  "Median_Cost_per_Diagnosis",
  "Cost_per_Diagnosis_Lower_95_UI",
  "Cost_per_Diagnosis_Upper_95_UI"
)

missing_psa_columns <- setdiff(
  required_psa_columns,
  names(psa_summary)
)

if (length(missing_psa_columns) > 0L) {
  stop(
    "psa_summary is missing required column(s): ",
    paste(missing_psa_columns, collapse = ", ")
  )
}

stopifnot(
  identical(
    as.character(psa_summary$Strategy),
    expected_strategy_order
  ),
  ncol(df_c_tt) == 4L,
  ncol(df_e) == 4L,
  nrow(df_c_tt) == nrow(df_e)
)

# ------------------------------------------------------------------------------
# Absolute clinical and economic outcomes
# ------------------------------------------------------------------------------

clinical_outcomes <- vapply(
  seq_len(nrow(psa_summary)),
  function(j) {
    format_median_ui(
      median_value = psa_summary$Median_Effects[j],
      lower_value = psa_summary$Effect_Lower_95_UI[j],
      upper_value = psa_summary$Effect_Upper_95_UI[j]
    )
  },
  character(1)
)

total_cost_outcomes <- vapply(
  seq_len(nrow(psa_summary)),
  function(j) {
    format_median_ui(
      median_value = psa_summary$Median_Costs[j],
      lower_value = psa_summary$Cost_Lower_95_UI[j],
      upper_value = psa_summary$Cost_Upper_95_UI[j]
    )
  },
  character(1)
)

cost_per_diagnosis_outcomes <- vapply(
  seq_len(nrow(psa_summary)),
  function(j) {
    format_median_ui(
      median_value = psa_summary$Median_Cost_per_Diagnosis[j],
      lower_value =
        psa_summary$Cost_per_Diagnosis_Lower_95_UI[j],
      upper_value =
        psa_summary$Cost_per_Diagnosis_Upper_95_UI[j]
    )
  },
  character(1)
)

# ------------------------------------------------------------------------------
# Incremental outcomes
# ------------------------------------------------------------------------------

# Strategy order:
#   1 = Standard RPL work-up
#   2 = Standard RPL work-up including routine GW-NIPT
#   3 = First-tier GW-NIPT
#   4 = First-tier POC SNP microarray

incremental_costs_vs_1 <- c(
  "-",
  format_vector_median_ui(df_c_tt[[2]] - df_c_tt[[1]]),
  format_vector_median_ui(df_c_tt[[3]] - df_c_tt[[1]]),
  format_vector_median_ui(df_c_tt[[4]] - df_c_tt[[1]])
)

incremental_effects_vs_1 <- c(
  "-",
  format_vector_median_ui(df_e[[2]] - df_e[[1]]),
  format_vector_median_ui(df_e[[3]] - df_e[[1]]),
  format_vector_median_ui(df_e[[4]] - df_e[[1]])
)

incremental_costs_vs_2 <- c(
  "-",
  "-",
  format_vector_median_ui(df_c_tt[[3]] - df_c_tt[[2]]),
  format_vector_median_ui(df_c_tt[[4]] - df_c_tt[[2]])
)

incremental_effects_vs_2 <- c(
  "-",
  "-",
  format_vector_median_ui(df_e[[3]] - df_e[[2]]),
  format_vector_median_ui(df_e[[4]] - df_e[[2]])
)

incremental_costs_vs_3 <- c(
  "-",
  "-",
  "-",
  format_vector_median_ui(df_c_tt[[4]] - df_c_tt[[3]])
)

incremental_effects_vs_3 <- c(
  "-",
  "-",
  "-",
  format_vector_median_ui(df_e[[4]] - df_e[[3]])
)

# Optional dominance probabilities for the key comparison.
# These values are retained as an R object for reporting in text or a figure,
# but are not shown as a separate supplementary table.
delta_cost_poc_vs_nipt <- df_c_tt[[4]] - df_c_tt[[3]]
delta_effect_poc_vs_nipt <- df_e[[4]] - df_e[[3]]

poc_vs_nipt_probabilities <- data.frame(
  Comparison = "First-tier POC SNP microarray versus first-tier GW-NIPT",
  Probability_cost_saving =
    mean(delta_cost_poc_vs_nipt < 0, na.rm = TRUE),
  Probability_more_effective =
    mean(delta_effect_poc_vs_nipt > 0, na.rm = TRUE),
  Probability_dominant =
    mean(
      delta_cost_poc_vs_nipt < 0 &
        delta_effect_poc_vs_nipt > 0,
      na.rm = TRUE
    ),
  row.names = NULL
)

poc_vs_nipt_probabilities_percent <- data.frame(
  Comparison = poc_vs_nipt_probabilities$Comparison,
  `Probability cost-saving` = paste0(
    formatC(
      100 * poc_vs_nipt_probabilities$Probability_cost_saving,
      format = "f",
      digits = 1
    ),
    "%"
  ),
  `Probability more effective` = paste0(
    formatC(
      100 * poc_vs_nipt_probabilities$Probability_more_effective,
      format = "f",
      digits = 1
    ),
    "%"
  ),
  `Probability dominant` = paste0(
    formatC(
      100 * poc_vs_nipt_probabilities$Probability_dominant,
      format = "f",
      digits = 1
    ),
    "%"
  ),
  check.names = FALSE,
  row.names = NULL
)

# ------------------------------------------------------------------------------
# Assemble Table S1
# ------------------------------------------------------------------------------

table_S1 <- data.frame(
  Outcome = c(
    "CLINICAL OUTCOMES",
    "Total RPL cases with an identified etiology",
    "ECONOMIC OUTCOMES",
    "Total costs of RPL care (€)",
    "Cost per identified RPL etiology (€)",
    "INCREMENTAL OUTCOMES VERSUS STANDARD RPL WORK-UP",
    "Incremental costs (€)",
    "Incremental RPL cases with an identified etiology",
    paste0(
      "INCREMENTAL OUTCOMES VERSUS STANDARD RPL WORK-UP ",
      "INCLUDING ROUTINE GW-NIPT"
    ),
    "Incremental costs (€)",
    "Incremental RPL cases with an identified etiology",
    "INCREMENTAL OUTCOMES VERSUS FIRST-TIER GW-NIPT",
    "Incremental costs (€)",
    "Incremental RPL cases with an identified etiology"
  ),
  
  `Standard RPL work-up` = c(
    "",
    clinical_outcomes[1],
    "",
    total_cost_outcomes[1],
    cost_per_diagnosis_outcomes[1],
    "",
    incremental_costs_vs_1[1],
    incremental_effects_vs_1[1],
    "",
    incremental_costs_vs_2[1],
    incremental_effects_vs_2[1],
    "",
    incremental_costs_vs_3[1],
    incremental_effects_vs_3[1]
  ),
  
  `Standard RPL work-up including routine GW-NIPT` = c(
    "",
    clinical_outcomes[2],
    "",
    total_cost_outcomes[2],
    cost_per_diagnosis_outcomes[2],
    "",
    incremental_costs_vs_1[2],
    incremental_effects_vs_1[2],
    "",
    incremental_costs_vs_2[2],
    incremental_effects_vs_2[2],
    "",
    incremental_costs_vs_3[2],
    incremental_effects_vs_3[2]
  ),
  
  `First-tier GW-NIPT` = c(
    "",
    clinical_outcomes[3],
    "",
    total_cost_outcomes[3],
    cost_per_diagnosis_outcomes[3],
    "",
    incremental_costs_vs_1[3],
    incremental_effects_vs_1[3],
    "",
    incremental_costs_vs_2[3],
    incremental_effects_vs_2[3],
    "",
    incremental_costs_vs_3[3],
    incremental_effects_vs_3[3]
  ),
  
  `First-tier POC SNP microarray` = c(
    "",
    clinical_outcomes[4],
    "",
    total_cost_outcomes[4],
    cost_per_diagnosis_outcomes[4],
    "",
    incremental_costs_vs_1[4],
    incremental_effects_vs_1[4],
    "",
    incremental_costs_vs_2[4],
    incremental_effects_vs_2[4],
    "",
    incremental_costs_vs_3[4],
    incremental_effects_vs_3[4]
  ),
  
  check.names = FALSE,
  stringsAsFactors = FALSE
)

attr(table_S1, "title") <- paste0(
  "Table S1. Results of the probabilistic sensitivity analysis (",
  format(n_sim, big.mark = ","),
  " simulations)"
)

attr(table_S1, "notes") <- paste0(
  "Values are medians with percentile-based 95% uncertainty intervals ",
  "(2.5th and 97.5th percentiles). Cost per identified RPL etiology was ",
  "calculated separately within each PSA simulation. Incremental outcomes ",
  "were calculated within each PSA simulation relative to the stated ",
  "reference strategy. For the comparison of first-tier POC SNP microarray ",
  "with first-tier GW-NIPT, the probabilities of being cost-saving, more ",
  "effective, and dominant are stored in the object ",
  "'poc_vs_nipt_probabilities_percent'. GW = genome-wide; ",
  "NIPT = non-invasive prenatal testing; POC = products of conception; ",
  "RPL = recurrent pregnancy loss; SNP = single nucleotide polymorphism; ",
  "UI = uncertainty interval."
)

# ------------------------------------------------------------------------------
# Final validation
# ------------------------------------------------------------------------------

numeric_table_cells <- unlist(
  table_S1[
    ,
    setdiff(names(table_S1), "Outcome"),
    drop = FALSE
  ],
  use.names = FALSE
)

if (
  any(
    grepl(
      "Median:",
      numeric_table_cells,
      fixed = TRUE
    ),
    na.rm = TRUE
  )
) {
  stop(
    "Table S1 still contains an obsolete 'Median:' label."
  )
}

# ------------------------------------------------------------------------------
# Display and save Table S1
# ------------------------------------------------------------------------------

print(attr(table_S1, "title"))

print(
  table_S1,
  row.names = FALSE,
  right = FALSE
)

cat(
  "\n",
  attr(table_S1, "notes"),
  "\n",
  sep = ""
)

cat(
  "\nKey comparison probabilities:\n",
  sep = ""
)

print(
  poc_vs_nipt_probabilities_percent,
  row.names = FALSE,
  right = FALSE
)

dir.create(
  "output",
  recursive = TRUE,
  showWarnings = FALSE
)

dir.create("output", showWarnings = FALSE)
dir.create("figs", showWarnings = FALSE)

#write.csv(
#  table_S1,
#  file = "output/Table_S1_PSA_corrected.csv",
#  row.names = FALSE,
#  na = "",
#  fileEncoding = "UTF-8"
#)

#ggsave(
#  "figs/S5_PSA_corrected.tiff",
#  plot = psa_incremental_plane_nipt_vs_standard,
#  width = 7.5, height = 5.625, units = "in",
#  dpi = 300, compression = "lzw", bg = "white"
#)

#ggsave(
#  "figs/S6_PSA_corrected.tiff",
#  plot = psa_incremental_plane,
#  width = 7.5, height = 5.625, units = "in",
#  dpi = 300, compression = "lzw", bg = "white"
#)
