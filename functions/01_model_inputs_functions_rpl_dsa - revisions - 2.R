#' Generate one list with all inputs required for the deterministic (one-way) analysis
#'
#' Purpose
#'   Build a complete decision-model input list for a *single* parameter value
#'   (e.g., for deterministic OWSA/DSA runs). This function updates either:
#'     - the master parameter list (for population, cost, and “global” parameters), or
#'     - the probability matrix only (for parameters that live inside the prob matrix),
#'   and then regenerates the population object, probability matrix, and tree name.
#'
#' How it works
#'   - `generate_population()` and `generate_probs_df()` are always called to ensure
#'     all dependent quantities are recalculated consistently after the parameter
#'     update.
#'   - If `param[[3]]` indicates the parameter belongs to one of the “global” groups
#'     ('cost', 'pop', 'prob_all_param'), the value is written into `l_all_params`.
#'   - Otherwise, the value is written into the probability data frame after it is
#'     generated.
#'
#' Inputs
#'   - l_all_params: list of all model parameters (base-case)
#'   - param: a small object (typically a vector/list) describing the parameter update:
#'       * param[[1]]: parameter name (character)
#'       * param[[2]]: parameter value (numeric, or coercible to numeric)
#'       * param[[3]]: parameter group label used to decide where to update the value
#'
#' @param l_all_params
#'   List of all parameters used to run the decision model (base case).
#'
#' @param param
#'   Parameter update definition (name, value, group).
#'
#' @return
#'   A list with all inputs required to run the decision tree for this parameter value:
#'     - l_all_params
#'     - decision_model_pop
#'     - decision_model_probs
#'     - name_tree
#'
#' @examples
#' # Example OWSA call (commented out in the original script):
#' # owsa_uptake_test <- owsa_det(
#' #   parms = c("p_pl"),
#' #   ranges = list("p_pl" = c(0.125, 0.187, "lim", "pop")),
#' #   nsamps = 5,
#' #   params_basecase = cea_input
#' # )

generate_decision_model_input_det <- function(l_all_params,param){ # User defined
  
  # Parameter metadata parsed from the 'param' input
  name_param = param[[1]]
  value_param <- as.numeric(param[[2]])
  
  # Tree identifier (JSON filename without extension)
  name_tree <- "cea_tree_rpl_screening_4"

  # ---------------------------------------------------------------------------
  # Case 1: Parameter belongs to a “global” group
  #   Update the parameter list directly, then regenerate inputs.
  # ---------------------------------------------------------------------------
  if(param[[3]] %in% c('cost','pop','prob_all_param')){
    
    # Update the parameter value in the master parameter list
    l_all_params[[name_param]] <- value_param
    
    # Recompute dependent model inputs
    decision_model_pop   <- generate_population(l_all_params)
    decision_model_probs <- generate_probs_df(l_all_params)

  }
  
  else{
  
    # -------------------------------------------------------------------------
    # Case 2: Parameter is treated as living inside the probability matrix
    #   Generate the standard inputs first, then overwrite that column/value.
    # -------------------------------------------------------------------------
    
  decision_model_pop   <- generate_population(l_all_params)
  decision_model_probs <- generate_probs_df(l_all_params)
  
  # Overwrite the relevant probability entry/column
  decision_model_probs[names(decision_model_probs) == name_param] <- value_param
  }
  
  # Return a full input bundle for the decision model
  return(list(
    l_all_params = l_all_params,
    decision_model_pop = decision_model_pop,
    decision_model_probs = decision_model_probs,
    name_tree = name_tree
  ))
}

