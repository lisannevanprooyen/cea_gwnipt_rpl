#' Generate PSA dataset of CEA parameters
#'
#' Purpose
#'   Create the probabilistic sensitivity analysis (PSA) input dataset by sampling
#'   uncertain model parameters from user-specified probability distributions.
#'   Each “draw” column represents one Monte Carlo sample (parameter set).
#'
#' How this function is used
#'   The PSA input file (`file.dm_psa`) is expected to contain, per parameter:
#'     - parameter name (e.g., Variable)
#'     - base-case value
#'     - standard deviation (sd)
#'     - distribution name (e.g., "beta", "gamma")
#'   For each row (parameter), the function:
#'     1) derives distribution parameters (e.g., alpha/beta for Beta; shape/scale for Gamma)
#'     2) samples `n_sim` values
#'     3) stores those values in columns draw_1 ... draw_n_sim
#'
#' Important notes / assumptions
#'   - Distribution parameterization is delegated to helper functions named
#'     `<distribution>_params` (e.g., `beta_params`, `gamma_params`), which must
#'     exist in the environment.
#'   - If sampling fails (e.g., returns NA), the function falls back to the
#'     base-case value for all draws for that parameter.
#'   - The supplied seed is applied using set.seed(), so repeated runs with the
#'     same seed generate identical PSA draws.
#'
#' @param file.dm_psa
#'   Path to the PSA specification file (Excel), containing distributions and
#'   base-case uncertainty inputs.
#'
#' @param n_sim
#'   Number of PSA samples (draws) to generate.
#'
#' @param seed
#'   Seed for reproducibility of Monte Carlo sampling.
#'
#' @return
#'   A data frame with one row per parameter and additional columns:
#'     - param1, param2: distribution parameters (e.g., alpha/beta; shape/scale)
#'     - draw_1 ... draw_n_sim: sampled parameter values
#'
#' @examples
#' # generate_psa_params("raw-data/05a_psa input.xlsx", n_sim = 1000, seed = 1)
#'
#' @export
generate_psa_params <- function(file.dm_psa, n_sim, seed){ # User defined
  
  # Apply seed for reproducible PSA draws
  set.seed(seed)
  
  # ---------------------------------------------------------------------------
  # Load PSA specification table
  # ---------------------------------------------------------------------------
  
  df_psa_inputs <- read_excel(file.dm_psa, sheet = 1, col_names = TRUE)
  
  # Basic input checks before sampling
  validate_psa_specification(df_psa_inputs)
  
  # Pre-allocate columns for distribution parameters
  df_psa_inputs$param1 <- NA_real_
  df_psa_inputs$param2 <- NA_real_
  
  # Pre-allocate draw columns (one per simulation)
  draw_columns <- paste0("draw_", 1:n_sim)
  df_psa_inputs[, draw_columns] <- NA_real_
  
  # ---------------------------------------------------------------------------
  # Loop over parameters and sample from their specified distributions
  # ---------------------------------------------------------------------------
  
  for(i in 1:nrow(df_psa_inputs)){
    
    # Helper function name, e.g. "beta_params" or "gamma_params"
    func <- paste0(df_psa_inputs$distribution[i], "_params")
    
    if (func == "beta_params"){
      
      # Convert mean/sd to alpha/beta parameters
      beta_pars <- do.call(
        func,
        list(
          df_psa_inputs$`base case value`[i],
          df_psa_inputs$sd[i]
        )
      )
      
      df_psa_inputs$param1[i] <- beta_pars$alpha
      df_psa_inputs$param2[i] <- beta_pars$beta
      
      # Sample draws
      temp <- rbeta(
        n_sim,
        shape1 = df_psa_inputs$param1[i],
        shape2 = df_psa_inputs$param2[i]
      )
      
      # If sampling fails, use base-case value for all draws
      if(any(!is.finite(temp))){
        df_psa_inputs[i, draw_columns] <- as.list(
          rep(df_psa_inputs$`base case value`[i], n_sim)
        )
      } else {
        df_psa_inputs[i, draw_columns] <- as.list(temp)
      }
      
      # -----------------------------------------------------------------------
      # Gamma-distributed parameter
      # -----------------------------------------------------------------------
      
    } else if (func == "gamma_params"){
      
      # Convert mean/sd to shape/scale parameters
      gamma_pars <- do.call(
        func,
        list(
          df_psa_inputs$`base case value`[i],
          df_psa_inputs$sd[i]
        )
      )
      
      df_psa_inputs$param1[i] <- gamma_pars$shape
      df_psa_inputs$param2[i] <- gamma_pars$scale
      
      # Sample draws
      temp <- rgamma(
        n_sim,
        shape = df_psa_inputs$param1[i],
        scale = df_psa_inputs$param2[i]
      )
      
      # If sampling fails, use base-case value for all draws
      if(any(!is.finite(temp))){
        df_psa_inputs[i, draw_columns] <- as.list(
          rep(df_psa_inputs$`base case value`[i], n_sim)
        )
      } else {
        df_psa_inputs[i, draw_columns] <- as.list(temp)
      }
      
      # -----------------------------------------------------------------------
      # Fixed / unsupported / unspecified distribution
      # -----------------------------------------------------------------------
      
    } else {
      
      # No distribution recognized: keep params NA and set all draws to base case
      df_psa_inputs$param1[i] <- NA_real_
      df_psa_inputs$param2[i] <- NA_real_
      df_psa_inputs[i, draw_columns] <- as.list(
        rep(df_psa_inputs$`base case value`[i], n_sim)
      )
    }
  }
  
  return(df_psa_inputs)
}

redraw_invalid_ga_probabilities <- function(
    df_psa_inputs,
    draw_columns = grep("^draw_", names(df_psa_inputs), value = TRUE),
    max_iterations = 10000L
) {
  row_underGA6 <- which(
    df_psa_inputs$Variable == "p_rpl_underGA6"
  )
  
  row_GA6_10 <- which(
    df_psa_inputs$Variable == "p_rpl_GA6_10"
  )
  
  if (
    length(row_underGA6) != 1L ||
    length(row_GA6_10) != 1L
  ) {
    stop(
      "Could not uniquely identify p_rpl_underGA6 ",
      "and p_rpl_GA6_10."
    )
  }
  
  if (length(draw_columns) == 0L) {
    return(df_psa_inputs)
  }
  
  missing_draw_columns <- setdiff(draw_columns, names(df_psa_inputs))
  
  if (length(missing_draw_columns) > 0L) {
    stop(
      "Unknown PSA draw column(s): ",
      paste(missing_draw_columns, collapse = ", ")
    )
  }
  
  alpha_under <- df_psa_inputs$param1[row_underGA6]
  beta_under  <- df_psa_inputs$param2[row_underGA6]
  
  alpha_6_10 <- df_psa_inputs$param1[row_GA6_10]
  beta_6_10  <- df_psa_inputs$param2[row_GA6_10]
  
  beta_parameters <- c(
    alpha_under,
    beta_under,
    alpha_6_10,
    beta_6_10
  )
  
  if (
    any(!is.finite(beta_parameters)) ||
    any(beta_parameters <= 0)
  ) {
    stop(
      "Valid beta parameters are required to redraw the ",
      "gestational-age probabilities."
    )
  }
  
  under_draws <- as.numeric(
    unlist(
      df_psa_inputs[row_underGA6, draw_columns, drop = FALSE],
      use.names = FALSE
    )
  )
  
  ga6_10_draws <- as.numeric(
    unlist(
      df_psa_inputs[row_GA6_10, draw_columns, drop = FALSE],
      use.names = FALSE
    )
  )
  
  is_invalid <- function(under, ga6_10) {
    !is.finite(under) |
      !is.finite(ga6_10) |
      under < 0 |
      under > 1 |
      ga6_10 < 0 |
      ga6_10 > 1 |
      under + ga6_10 > 1
  }
  
  invalid <- is_invalid(under_draws, ga6_10_draws)
  n_invalid_initial <- sum(invalid)
  iteration <- 0L
  
  while (any(invalid)) {
    iteration <- iteration + 1L
    
    if (iteration > max_iterations) {
      stop(
        "Could not generate valid gestational-age probability draws ",
        "within max_iterations."
      )
    }
    
    n_invalid <- sum(invalid)
    
    under_draws[invalid] <- stats::rbeta(
      n_invalid,
      shape1 = alpha_under,
      shape2 = beta_under
    )
    
    ga6_10_draws[invalid] <- stats::rbeta(
      n_invalid,
      shape1 = alpha_6_10,
      shape2 = beta_6_10
    )
    
    invalid <- is_invalid(under_draws, ga6_10_draws)
  }
  
  df_psa_inputs[
    row_underGA6,
    draw_columns
  ] <- as.list(under_draws)
  
  df_psa_inputs[
    row_GA6_10,
    draw_columns
  ] <- as.list(ga6_10_draws)
  
  if (n_invalid_initial > 0L) {
    message(
      n_invalid_initial,
      " invalid gestational-age draw pair(s) redrawn."
    )
  }
  
  return(df_psa_inputs)
}

redraw_invalid_etiology_probabilities <- function(
    df_psa_inputs,
    max_iterations = 10000L
) {
  parameters <- c(
    "p_pl_chrom", "p_pl_non_chrom",
    "p_pl_unb_chrom", "p_pl_sex_chrom"
  )
  rows <- match(parameters, df_psa_inputs$Variable)
  draw_columns <- grep("^draw_", names(df_psa_inputs), value = TRUE)
  
  stopifnot(
    !anyNA(rows),
    !anyDuplicated(df_psa_inputs$Variable),
    length(draw_columns) > 0L
  )
  
  alpha <- df_psa_inputs$param1[rows]
  beta <- df_psa_inputs$param2[rows]
  stopifnot(all(is.finite(c(alpha, beta))), all(alpha > 0), all(beta > 0))
  
  draws <- as.matrix(df_psa_inputs[rows, draw_columns, drop = FALSE])
  
  invalid_columns <- function(x) {
    colSums(!is.finite(x) | x < 0 | x > 1) > 0L |
      x[1L, ] + x[2L, ] > 1 |
      x[3L, ] + x[4L, ] > x[1L, ]
  }
  
  initial_excess <- sum(draws[1L, ] + draws[2L, ] > 1, na.rm = TRUE)
  invalid <- invalid_columns(draws)
  initial_invalid <- sum(invalid)
  rejected_sets <- 0L
  
  for (iteration in seq_len(max_iterations)) {
    if (!any(invalid)) break
    
    rejected_sets <- rejected_sets + sum(invalid)
    for (i in seq_along(rows)) {
      draws[i, invalid] <- stats::rbeta(sum(invalid), alpha[i], beta[i])
    }
    invalid <- invalid_columns(draws)
  }
  
  if (any(invalid)) {
    stop("Could not generate valid etiology draws within max_iterations.")
  }
  
  for (i in seq_along(rows)) {
    df_psa_inputs[rows[i], draw_columns] <- as.list(draws[i, ])
  }
  
  attr(df_psa_inputs, "etiology_redraw_audit") <- list(
    initial_total_over_one = initial_excess,
    initial_invalid_sets = initial_invalid,
    rejected_sets_including_retries = rejected_sets,
    final_invalid_sets = sum(invalid)
  )
  
  df_psa_inputs
}
#' Validate PSA specification
#'
#' Purpose
#'   Check the PSA input table before draws are generated.
#'
#' @param df_psa_inputs
#'   PSA specification table as read from Excel.
#'
#' @return
#'   Invisibly returns TRUE; stops when an invalid specification is found.
validate_psa_specification <- function(df_psa_inputs){
  
  required_columns <- c(
    "Variable",
    "base case value",
    "sd",
    "distribution"
  )
  
  missing_columns <- setdiff(required_columns, names(df_psa_inputs))
  
  if(length(missing_columns) > 0){
    stop(
      "Missing required PSA input column(s): ",
      paste(missing_columns, collapse = ", ")
    )
  }
  
  if(anyDuplicated(df_psa_inputs$Variable)){
    stop("Duplicate parameter names were found in the PSA input file.")
  }
  
  if(any(!is.finite(df_psa_inputs$`base case value`))){
    stop("All PSA base-case values must be finite.")
  }
  
  distributions <- tolower(trimws(as.character(df_psa_inputs$distribution)))
  distributions[is.na(distributions)] <- ""
  
  allowed_distributions <- c("", "fixed", "beta", "gamma")
  unknown_distributions <- setdiff(unique(distributions), allowed_distributions)
  
  if(length(unknown_distributions) > 0){
    stop(
      "Unknown PSA distribution(s): ",
      paste(unknown_distributions, collapse = ", ")
    )
  }
  
  beta_rows <- distributions == "beta"
  
  if(any(beta_rows)){
    beta_mean <- df_psa_inputs$`base case value`[beta_rows]
    beta_sd <- df_psa_inputs$sd[beta_rows]
    
    invalid_beta <- (
      !is.finite(beta_sd) |
        beta_mean <= 0 |
        beta_mean >= 1 |
        beta_sd <= 0 |
        beta_sd^2 >= beta_mean * (1 - beta_mean)
    )
    
    if(any(invalid_beta)){
      stop(
        "Invalid beta mean/SD specification for: ",
        paste(df_psa_inputs$Variable[beta_rows][invalid_beta], collapse = ", ")
      )
    }
  }
  
  gamma_rows <- distributions == "gamma"
  
  if(any(gamma_rows)){
    gamma_mean <- df_psa_inputs$`base case value`[gamma_rows]
    gamma_sd <- df_psa_inputs$sd[gamma_rows]
    
    invalid_gamma <- (
      !is.finite(gamma_sd) |
        gamma_mean <= 0 |
        gamma_sd <= 0
    )
    
    if(any(invalid_gamma)){
      stop(
        "Invalid gamma mean/SD specification for: ",
        paste(df_psa_inputs$Variable[gamma_rows][invalid_gamma], collapse = ", ")
      )
    }
  }
  
  invisible(TRUE)
}


#' Load all parameters for PSA run
#'
#' Purpose
#'   Convert a single PSA draw (a table of parameter names and values) into the
#'   full parameter list required by the decision model, including:
#'     - derived parameters (computed from sampled values)
#'     - shared NIPT parameters mapped to the appropriate GA groups
#'     - fixed model bookkeeping objects (strategy names, category vectors)
#'
#' How it works
#'   - The input `df_psa_params` is expected to be a two-column table:
#'       * column 1: Variable (parameter name)
#'       * column 2: value for the current draw
#'   - A named numeric list is created from the draw.
#'   - Derived values are computed:
#'       * p_pl_chrom: total chromosomal share in the PSA input
#'       * p_pl_chrom_other: total chromosomal share excluding unbalanced
#'         structural and sex-chromosomal causes
#'       * p_rpl_overGA10: remaining GA share after <6w and 6–10w
#'   - Shared GW-NIPT parameters are copied to the model-specific GA parameters.
#'   - Strategy and category labels are added.
#'   - The sampled parameters are appended to the base list.
#'
#' @param df_psa_params
#'   Data frame for one PSA draw (Variable + value).
#'
#' @return
#'   A list containing all parameters needed for model input generation.
load_all_params_psa <- function(df_psa_params){ # User defined
  
  # Convert the draw to a named numeric list: list(param_name = value, ...)
  df_psa_params_m <- as.matrix(df_psa_params)
  temp <- as.list(
    setNames(
      as.numeric(df_psa_params_m[, 2]),
      df_psa_params_m[, 1]
    )
  )
  
  # ---------------------------------------------------------------------------
  # Shared NIPT parameters
  # ---------------------------------------------------------------------------
  
  if(is.null(temp$p_nipt_sens)){
    stop("PSA input does not contain 'p_nipt_sens'.")
  }
  
  temp$p_nipt_sens_underGA6 <- temp$p_nipt_sens
  temp$p_nipt_sens_GA6_10 <- temp$p_nipt_sens
  temp$p_nipt_sens_overGA10 <- temp$p_nipt_sens
  
  if(is.null(temp$p_nipt_success_overGA6)){
    stop("PSA input does not contain 'p_nipt_success_overGA6'.")
  }
  
  temp$p_nipt_success_GA6_10 <- temp$p_nipt_success_overGA6
  temp$p_nipt_success_overGA10 <- temp$p_nipt_success_overGA6
  
  # ---------------------------------------------------------------------------
  # Derived parameters computed from sampled values
  # ---------------------------------------------------------------------------
  
  # Total chromosomal cause probability from the PSA input
  p_pl_chrom_total <- temp$p_pl_chrom
  
  # Chromosomal causes excluding unbalanced structural and sex chromosomal
  p_pl_chrom_other <-
    p_pl_chrom_total -
    temp$p_pl_unb_chrom -
    temp$p_pl_sex_chrom
  
  # Remaining GA group share (>10w)
  p_rpl_overGA10 <-
    1 -
    temp$p_rpl_underGA6 -
    temp$p_rpl_GA6_10
  
  # Check the dependent GA probabilities
  ga_probabilities <- c(
    p_rpl_underGA6 = temp$p_rpl_underGA6,
    p_rpl_GA6_10 = temp$p_rpl_GA6_10,
    p_rpl_overGA10 = p_rpl_overGA10
  )
  
  if(
    any(!is.finite(ga_probabilities)) ||
    any(ga_probabilities < 0) ||
    any(ga_probabilities > 1) ||
    abs(sum(ga_probabilities) - 1) > 1e-10
  ){
    stop("Invalid gestational-age probability draw.")
  }
  
  # Check the chromosomal subdivisions
  chromosomal_probabilities <- c(
    p_pl_chrom_other = p_pl_chrom_other,
    p_pl_sex_chrom = temp$p_pl_sex_chrom,
    p_pl_unb_chrom = temp$p_pl_unb_chrom
  )
  
  if(
    any(!is.finite(chromosomal_probabilities)) ||
    any(chromosomal_probabilities < 0) ||
    p_pl_chrom_total < 0 ||
    p_pl_chrom_total > 1
  ){
    stop("Invalid chromosomal probability draw.")
  }
  
  # ---------------------------------------------------------------------------
  # Fixed model bookkeeping (labels and category vectors)
  # ---------------------------------------------------------------------------
  
  v_names_str <- c(
    'standard care',
    'standard care and NIPT',
    'NIPT as first tier',
    'POC as first tier'
  )
  n_str <- length(v_names_str)
  
  v_ga_groups <- c(
    "rpl_underGA6",
    "rpl_GA6_10",
    "rpl_overGA10"
  )
  n_ga_groups <- length(v_ga_groups)
  
  v_rpl_cat <- c(
    "Unexplained",
    "Non-chromosomal",
    "Chromosomal",
    "Sex chromosomal",
    "Unbalanced Structural Aberrations"
  )
  n_rpl_cat <- length(v_rpl_cat)
  
  # ---------------------------------------------------------------------------
  # Assemble final parameter list
  # ---------------------------------------------------------------------------
  
  l_params_all <- list(
    # Keep p_pl_chrom as the "other chromosomal" model category, matching the
    # original model input structure.
    p_pl_chrom = p_pl_chrom_total,
    p_karyo_sens = 1.0,
    p_rpl_overGA10 = p_rpl_overGA10,
    v_names_str = v_names_str,
    n_str = n_str,
    v_ga_groups = v_ga_groups,
    n_ga_groups = n_ga_groups,
    v_rpl_cat = v_rpl_cat,
    n_rpl_cat = n_rpl_cat
  )
  
  # Remove source-only parameters to prevent duplicate names in the final list
  temp$p_pl_chrom <- NULL
  temp$p_nipt_sens <- NULL
  temp$p_nipt_success_overGA6 <- NULL
  
  # Append sampled and mapped parameters from this draw
  l_params_all <- c(l_params_all, temp)
  
  return(l_params_all)
}


#' Validate loaded PSA parameters
#'
#' Purpose
#'   Validate the parameter list returned by load_all_params_psa(). This function
#'   is called directly by the updated PSA analysis script before the decision
#'   model is run.
#'
#' @param params
#'   Named parameter list returned by load_all_params_psa().
#'
#' @return
#'   Invisibly returns TRUE; stops when an invalid parameter set is found.
validate_loaded_psa_params <- function(params){
  
  if(anyDuplicated(names(params))){
    stop("Duplicate parameter names were found in the loaded PSA parameter list.")
  }
  
  required_parameters <- c(
    "p_nipt_sens_underGA6",
    "p_nipt_sens_GA6_10",
    "p_nipt_sens_overGA10",
    "p_nipt_success_underGA6",
    "p_nipt_success_GA6_10",
    "p_nipt_success_overGA10",
    "p_rpl_underGA6",
    "p_rpl_GA6_10",
    "p_rpl_overGA10",
    "p_pl_chrom",
    "p_pl_non_chrom",
    "p_karyo_sens",
    "p_pl_sex_chrom",
    "p_pl_unb_chrom"
  )
  
  missing_parameters <- setdiff(required_parameters, names(params))
  
  if(length(missing_parameters) > 0){
    stop(
      "Missing parameter(s) in loaded PSA list: ",
      paste(missing_parameters, collapse = ", ")
    )
  }
  
  # Shared NIPT sensitivity must be identical for all GA strata
  if(
    !isTRUE(all.equal(
      params$p_nipt_sens_underGA6,
      params$p_nipt_sens_GA6_10
    )) ||
    !isTRUE(all.equal(
      params$p_nipt_sens_GA6_10,
      params$p_nipt_sens_overGA10
    ))
  ){
    stop("Shared GW-NIPT sensitivity was not mapped correctly.")
  }
  
  # Shared success probability above 6 weeks must be identical
  if(
    !isTRUE(all.equal(
      params$p_nipt_success_GA6_10,
      params$p_nipt_success_overGA10
    ))
  ){
    stop("Shared GW-NIPT success probability was not mapped correctly.")
  }
  
  ga_probabilities <- c(
    params$p_rpl_underGA6,
    params$p_rpl_GA6_10,
    params$p_rpl_overGA10
  )
  
  if(
    any(!is.finite(ga_probabilities)) ||
    any(ga_probabilities < 0) ||
    any(ga_probabilities > 1) ||
    abs(sum(ga_probabilities) - 1) > 1e-10
  ){
    stop("Loaded gestational-age probabilities are invalid.")
  }
  
  # p_pl_chrom is now the residual "other chromosomal" category in the model.
  chromosomal_total <- params$p_pl_chrom
  non_chromosomal <- params$p_pl_non_chrom
  chromosomal_subtypes <- c(params$p_pl_unb_chrom, params$p_pl_sex_chrom)
  
  if (
    any(!is.finite(c(chromosomal_total, non_chromosomal, chromosomal_subtypes))) ||
    any(c(chromosomal_total, non_chromosomal, chromosomal_subtypes) < 0) ||
    chromosomal_total + non_chromosomal > 1 ||
    sum(chromosomal_subtypes) > chromosomal_total
  ) {
    stop("Invalid etiology probabilities in the loaded PSA draw.")
  }
  
  # Check all probability-like parameters in the final list
  probability_names <- names(params)[grepl("^p_", names(params))]
  probability_values <- unlist(params[probability_names], use.names = TRUE)
  
  if(
    any(!is.finite(probability_values)) ||
    any(probability_values < 0) ||
    any(probability_values > 1)
  ){
    stop("One or more loaded probability parameters are outside [0,1].")
  }
  
  invisible(TRUE)
}