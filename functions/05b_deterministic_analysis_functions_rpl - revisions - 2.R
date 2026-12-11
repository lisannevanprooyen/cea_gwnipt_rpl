#' One-way sensitivity analysis (OWSA)
#'
#' Purpose
#'   Run a deterministic one-way sensitivity analysis (OWSA) for the RPL decision
#'   model. For each parameter listed in `parms`, the model is re-run multiple
#'   times across a user-defined range while all other inputs remain fixed at
#'   their base-case values.
#'
#' Outcomes
#'   Three outcomes are stored for every parameter value and strategy:
#'     1) identified etiologies (Effect)
#'     2) total costs (Cost)
#'     3) average cost per diagnosis (Cost / Effect)
#'
#' Range specification format
#'   Each element of `ranges` must follow:
#'
#'     c(lower, upper, range_type, parameter_group)
#'
#'   where:
#'     - range_type:
#'         * "lim"  = lower and upper are absolute bounds
#'         * "prob" = lower and upper are proportional changes around base case
#'     - parameter_group:
#'         * "cost"
#'         * "pop"
#'         * "prob_all_param"
#'         * "prob_probs_matrix"
#'
#' Output
#'   Returns a list containing:
#'     - df_owsa_effects:
#'         long-format identified-etiology outcomes
#'     - df_owsa_costs:
#'         long-format total-cost outcomes
#'     - df_owsa_cost_per_diagnosis:
#'         long-format average cost-per-diagnosis outcomes
#'     - df_owsa_lng:
#'         backward-compatible alias of df_owsa_cost_per_diagnosis
#'     - effects:
#'         wide-format identified-etiology outcomes for all parameters
#'     - total_costs:
#'         wide-format total-cost outcomes for all parameters
#'     - cost_per_diagnosis:
#'         wide-format cost-per-diagnosis outcomes for all parameters
#'
#' @param parms
#'   Character vector of parameter names to vary.
#'
#' @param ranges
#'   Named list of range specifications.
#'
#' @param nsamps
#'   Number of values evaluated for each parameter.
#'
#' @param params_basecase
#'   Base-case decision-model input list, such as `cea_input`.
#'
#' @return
#'   A list containing the three OWSA outcomes in long and wide format.
#'
#' @keywords owsa
#' @export
owsa_det <- function(parms, ranges, nsamps, params_basecase) {
  
  # ---------------------------------------------------------------------------
  # Input checks
  # ---------------------------------------------------------------------------
  
  if (length(parms) != length(ranges)) {
    stop("`parms` and `ranges` must have the same length.")
  }
  
  if (!is.numeric(nsamps) || length(nsamps) != 1L || nsamps < 2) {
    stop("`nsamps` must be a single numeric value of at least 2.")
  }
  
  nsamps <- as.integer(nsamps)
  
  l_owsa_input <- params_basecase
  n_str <- l_owsa_input$l_all_params$n_str
  strategies <- l_owsa_input$l_all_params$v_names_str
  
  if (length(strategies) != n_str) {
    stop("The number of strategy names does not match `n_str`.")
  }
  
  # Containers containing results for all varied parameters.
  df_effects_all <- NULL
  df_costs_all <- NULL
  df_cost_per_diagnosis_all <- NULL
  
  # Fixed strategy order for every model evaluation.
  custom_order <- c(
    "standard care",
    "standard care and NIPT",
    "NIPT as first tier",
    "POC as first tier"
  )
  
  # ---------------------------------------------------------------------------
  # Loop over parameters
  # ---------------------------------------------------------------------------
  
  for (i in seq_along(parms)) {
    
    parameter_name <- parms[i]
    range_i <- ranges[[i]]
    
    if (length(range_i) < 4L) {
      stop(
        "Range specification for `",
        parameter_name,
        "` must contain lower, upper, range type, and parameter group."
      )
    }
    
    lower <- as.numeric(range_i[1])
    upper <- as.numeric(range_i[2])
    range_type <- as.character(range_i[3])
    parameter_group <- as.character(range_i[4])
    
    # -------------------------------------------------------------------------
    # Generate parameter values
    # -------------------------------------------------------------------------
    
    if (
      parameter_group %in% c("cost", "pop") &&
      range_type == "lim"
    ) {
      
      v_owsa_input <- seq(
        lower,
        upper,
        length.out = nsamps
      )
      
      v_owsa_input <- pmax(v_owsa_input, 0)
      
    } else if (
      parameter_group %in% c("cost", "pop") &&
      range_type == "prob"
    ) {
      
      value_base_case <- l_owsa_input$l_all_params[[parameter_name]]
      
      if (is.null(value_base_case)) {
        stop(
          "Base-case parameter `",
          parameter_name,
          "` was not found in `l_all_params`."
        )
      }
      
      if (length(value_base_case) != 1L) {
        stop(
          "Parameter `",
          parameter_name,
          "` is not scalar; use a probability-vector parameter group."
        )
      }
      
      proportional_change <- seq(
        lower,
        upper,
        length.out = nsamps
      )
      
      v_owsa_input <-
        as.numeric(value_base_case) * (1 + proportional_change)
      
      v_owsa_input <- pmax(v_owsa_input, 0)
      
    } else if (
      parameter_group == "prob_all_param" &&
      range_type %in% c("lim", "prob")
    ) {
      
      v_base_case <- l_owsa_input$l_all_params[[parameter_name]]
      
      if (is.null(v_base_case)) {
        stop(
          "Base-case parameter `",
          parameter_name,
          "` was not found in `l_all_params`."
        )
      }
      
      v_base_case <- as.numeric(v_base_case)
      
      sampled_values <- seq(
        lower,
        upper,
        length.out = nsamps
      )
      
      v_owsa_input <- vector("list", nsamps)
      
      for (j in seq_len(nsamps)) {
        
        if (range_type == "lim") {
          vector_values <- rep(
            sampled_values[j],
            length(v_base_case)
          )
        } else {
          vector_values <-
            v_base_case * (1 + sampled_values[j])
        }
        
        # These parameters represent probabilities.
        vector_values <- pmin(
          pmax(vector_values, 0),
          1
        )
        
        v_owsa_input[[j]] <- vector_values
      }
      
    } else if (
      parameter_group == "prob_probs_matrix" &&
      range_type %in% c("lim", "prob")
    ) {
      
      v_base_case <-
        l_owsa_input$decision_model_probs[[parameter_name]]
      
      if (is.null(v_base_case)) {
        stop(
          "Probability-matrix parameter `",
          parameter_name,
          "` was not found."
        )
      }
      
      v_base_case <- as.numeric(v_base_case)
      
      sampled_values <- seq(
        lower,
        upper,
        length.out = nsamps
      )
      
      v_owsa_input <- vector("list", nsamps)
      
      for (j in seq_len(nsamps)) {
        
        if (range_type == "lim") {
          vector_values <- rep(
            sampled_values[j],
            length(v_base_case)
          )
        } else {
          vector_values <-
            v_base_case * (1 + sampled_values[j])
        }
        
        vector_values <- pmin(
          pmax(vector_values, 0),
          1
        )
        
        v_owsa_input[[j]] <- vector_values
      }
      
    } else {
      
      stop(
        "Unrecognized range specification for parameter `",
        parameter_name,
        "`: range_type = `",
        range_type,
        "`, parameter_group = `",
        parameter_group,
        "`."
      )
    }
    
    # -------------------------------------------------------------------------
    # Allocate outcome matrices for this parameter
    # -------------------------------------------------------------------------
    
    m_effects <- matrix(
      NA_real_,
      nrow = nsamps,
      ncol = n_str,
      dimnames = list(NULL, strategies)
    )
    
    m_total_costs <- matrix(
      NA_real_,
      nrow = nsamps,
      ncol = n_str,
      dimnames = list(NULL, strategies)
    )
    
    m_cost_per_diagnosis <- matrix(
      NA_real_,
      nrow = nsamps,
      ncol = n_str,
      dimnames = list(NULL, strategies)
    )
    
    # Parameter values displayed on the x-axis.
    parameter_values_for_plot <- numeric(nsamps)
    
    # -------------------------------------------------------------------------
    # Run the model for each sampled value
    # -------------------------------------------------------------------------
    
    for (j in seq_len(nsamps)) {
      
      current_value <- if (is.list(v_owsa_input)) {
        v_owsa_input[[j]]
      } else {
        v_owsa_input[j]
      }
      
      parameter_values_for_plot[j] <- current_value[1]
      
      # Keep vector-valued parameters intact.
      param <- list(
        parameter_name,
        current_value,
        parameter_group
      )
      
      cea_input_det <- generate_decision_model_input_det(
        l_all_params = l_owsa_input$l_all_params,
        param = param
      )
      
      l_out_dm <- decision_model(
        cea_input = cea_input_det,
        file.init_tree = "raw-data/parameter setup.csv"
      )
      
      order_indices <- match(
        custom_order,
        l_out_dm$df_cea_icer$Strategy
      )
      
      if (anyNA(order_indices)) {
        stop(
          "Not all expected strategies were present for parameter `",
          parameter_name,
          "`, sample ",
          j,
          "."
        )
      }
      
      sorted_df <- l_out_dm$df_cea_icer[
        order_indices,
        ,
        drop = FALSE
      ]
      
      effects_j <- as.numeric(sorted_df$Effect)
      costs_j <- as.numeric(sorted_df$Cost)
      
      if (
        any(!is.finite(effects_j)) ||
        any(!is.finite(costs_j)) ||
        any(effects_j < 0) ||
        any(costs_j < 0)
      ) {
        stop(
          "Invalid model output for parameter `",
          parameter_name,
          "`, sample ",
          j,
          "."
        )
      }
      
      cost_per_diagnosis_j <- ifelse(
        effects_j > 0,
        costs_j / effects_j,
        NA_real_
      )
      
      m_effects[j, ] <- effects_j
      m_total_costs[j, ] <- costs_j
      m_cost_per_diagnosis[j, ] <- cost_per_diagnosis_j
    }
    
    # -------------------------------------------------------------------------
    # Assemble wide results for this parameter
    # -------------------------------------------------------------------------
    
    df_effects <- data.frame(
      parameter = parameter_name,
      param_val = parameter_values_for_plot,
      m_effects,
      check.names = FALSE
    )
    
    df_total_costs <- data.frame(
      parameter = parameter_name,
      param_val = parameter_values_for_plot,
      m_total_costs,
      check.names = FALSE
    )
    
    df_cost_per_diagnosis <- data.frame(
      parameter = parameter_name,
      param_val = parameter_values_for_plot,
      m_cost_per_diagnosis,
      check.names = FALSE
    )
    
    df_effects_all <- rbind(
      df_effects_all,
      df_effects
    )
    
    df_costs_all <- rbind(
      df_costs_all,
      df_total_costs
    )
    
    df_cost_per_diagnosis_all <- rbind(
      df_cost_per_diagnosis_all,
      df_cost_per_diagnosis
    )
  }
  
  # ---------------------------------------------------------------------------
  # Convert all three outcomes to long format
  # ---------------------------------------------------------------------------
  
  to_owsa_long <- function(data, outcome_name) {
    
    long_data <- reshape2::melt(
      data,
      id.vars = c("parameter", "param_val"),
      variable.name = "strategy",
      value.name = "outcome_val"
    )
    
    long_data$outcome <- outcome_name
    
    class(long_data) <- c(
      "owsa",
      "data.frame"
    )
    
    long_data
  }
  
  df_owsa_effects <- to_owsa_long(
    df_effects_all,
    "Identified etiologies"
  )
  
  df_owsa_costs <- to_owsa_long(
    df_costs_all,
    "Total costs"
  )
  
  df_owsa_cost_per_diagnosis <- to_owsa_long(
    df_cost_per_diagnosis_all,
    "Average cost per diagnosis"
  )
  
  # ---------------------------------------------------------------------------
  # Return
  # ---------------------------------------------------------------------------
  
  return(
    list(
      df_owsa_effects = df_owsa_effects,
      df_owsa_costs = df_owsa_costs,
      df_owsa_cost_per_diagnosis =
        df_owsa_cost_per_diagnosis,
      
      # Backward-compatible name used by the existing plotting script.
      df_owsa_lng =
        df_owsa_cost_per_diagnosis,
      
      # Wide-format outputs for inspection or export.
      effects = df_effects_all,
      total_costs = df_costs_all,
      cost_per_diagnosis =
        df_cost_per_diagnosis_all
    )
  )
}