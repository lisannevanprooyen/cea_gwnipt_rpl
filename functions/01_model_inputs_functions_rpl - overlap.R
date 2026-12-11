#' Generate decision tree containing all screening strategies
#'
#' Background
#'   `create_tree()` and `open_tree()` are standard functions in the OpenTree
#'   (DARTH) workflow.
#'
#' Important
#'   - `create_tree()` ALWAYS creates a new, blank tree.
#'     Do not use it to access or modify an existing tree, because you will
#'     overwrite/erase the existing structure.
#'   - Use `open_tree()` to open and modify an existing tree.
#'
#' Output
#'   Changes made in OpenTree are automatically saved as a `.json` file in the
#'   working directory.
#'
#' @return
#'   A `.json` decision tree file saved to disk (side-effect of OpenTree).
#'
#' @export
# create_tree(file_name = "cea_tree_rpl_screening", dir_name = paste0(getwd()))
#'
#' Tree file used in this project
#'   The decision tree describing the four RPL screening strategies is stored in
#'   the JSON file: 'cea_tree_rpl_screening_3.json'
# open_tree(file_name = "cea_tree_rpl_screening_overlap", dir_name = getwd())

#' Load all parameters
#'
#' Purpose
#'   Initialize and return a single list that contains all model parameters used
#'   by the decision tree (population inputs, test characteristics, uptake, and
#'   costs).
#'
#' Parameters included
#'   1) Population data
#'   2) Test characteristics
#'   3) Test uptake
#'   4) Costs
#'   5) Strategy labels and category definitions used throughout the model
#'
#' Notes
#'   Parameter name abbreviations used in this code:
#'     - GA: gestational age
#'     - pl: pregnancy loss
#'     - rpl: recurrent pregnancy loss
#'     - wu: (standard) work-up
#'     - nipt: genome-wide NIPT (GW-NIPT)
#'     - poc: products of conception testing
#'     - karyo: karyotyping
#'     - chrom: chromosomal cause
#'     - non_chrom: non-chromosomal cause
#'     - unb_chrom: unbalanced structural aberrations
#'
#' @return
#'   A named list containing all model parameters.
#'
#' @examples
#' params <- load_all_params()
#' print(params)
#'
#' # rm(list = ls()) # Optional: clear the workspace before running
load_all_params <- function() {
  
  # ---------------------------------------------------------------------------
  # Define all parameters (grouped by purpose)
  # ---------------------------------------------------------------------------
  
  params <- list(
    
    # -------------------------------------------------------------------------
    # 1) Population data
    # -------------------------------------------------------------------------
    n_singleton_over22GA = 168409,  # Peristat 2021 (most recent published)
    p_pl = 0.153,                   # Quenby 2021 (15.3 95% CI [12.5-18.7])
    p_rpl = 0.026,                  # Quenby 2021 (2.6 95% CI [2.3-2.9])
    p_rpl_underGA6 = 0.37,          # Ticonni 2016 (37% 95% CI +-10%)
    p_rpl_GA6_10 = 0.479,           # Ticonni 2016 (47.9% 95% CI +-10%)
    
    # Etiology shares among pregnancy losses
    p_pl_unb_chrom = 0.034,         # Grande 2012
    p_pl_sex_chrom = 0.167,         # Grande 2012
    p_pl_chrom = 0.652,             # Grande 2012 (overall chromosomal causes)
    p_pl_non_chrom = 0.236,         # Youssef 2020 (also referenced via Quenby/Jaslow)
    p_overlap = 0.152,              # Fréchet–Hoeffding
    
    # -------------------------------------------------------------------------
    # 2) Test characteristics
    # -------------------------------------------------------------------------
    p_sens_stand_wu_non_chrom = 1.0,  # Assumption (standard work-up sensitivity for non-chrom)
    p_nipt_success_underGA6 = 0.50,   # Hartwig 2023
    p_nipt_success_GA6_10 = 0.90,     # Hartwig 2023
    p_nipt_success_overGA10 = 0.90,   # Hartwig 2023
    
    # POC success (collection + technical feasibility)
    # Base case reflects: 6% collection not possible + 27% high-risk MCC
    p_poc_success =  (1-0.33),        # Hartwig 2023 
    
    # GW-NIPT sensitivity by gestational age (assumed constant here)
    p_nipt_sens_underGA6 = 0.72,  # Pauta 2025
    p_nipt_sens_GA6_10 = 0.72,    # Pauta 2025
    p_nipt_sens_overGA10 = 0.72,  # Pauta 2025
    
    # POC sensitivity assumed as gold standard
    p_poc_sens = 1.0, # Assumption

    # Probability that parental karyotype explains structural aberrations
    p_karyo_sens = 1.0,
    p_karyo_struct_aber = 0.10,  # Assumption / sources noted in comment
    
    # -------------------------------------------------------------------------
    # 3) Test uptake
    # -------------------------------------------------------------------------
    p_upt_nipt_screen = 0.678,       # Monitor 2022 (base case; scenarios noted)
    p_upt_nipt_rpl_under6 = 1.0,     # Assumption (scenario variants noted)
    p_upt_nipt_rpl_over6 = 1.0,      # Assumption (scenario variants noted)
    p_upt_stand_wu = 1.0,            # Assumption
    p_upt_par_karyo_stand_wu = 0.20, # Assumption
    p_upt_poc = 1.0,                 # Assumption (scenario variants noted)

    # -------------------------------------------------------------------------
    # 4) Costs
    # -------------------------------------------------------------------------
    c_nipt = (350+77.46),                   # Base case: GW-NIPT + pre-test counseling
    c_karyo = (19.54+771.70+19.54+771.70),  # NZA 2024 / EMC 2023
    c_wu = 755,                             # EMC internal price (G29)
    c_couns_clin_gen_complex = 1513.34,     # NZA 2024
    c_poc = (19.54+769.24+769.24)           # NZA 2024 (blood draw + 2x array)
  )
  
  # ---------------------------------------------------------------------------
  # Derived parameters (computed from inputs above)
  # ---------------------------------------------------------------------------
  
  # Remaining GA category share
  params$p_rpl_overGA10 = (1-params$p_rpl_underGA6-params$p_rpl_GA6_10)  # Ticonni 2016
  
  # ---------------------------------------------------------------------------
  # Model bookkeeping (strategy labels and category definitions)
  # ---------------------------------------------------------------------------
  
  # Strategy identifiers (must align with downstream model outputs)
  params$v_names_str <- c(
    'standard care',
    'standard care and NIPT',
    'NIPT as first tier',
    'POC as first tier'
    )
  params$n_str <- length(params$v_names_str)
  
  # Gestational age groups used for the model’s stratification
  params$v_ga_groups <- c("rpl_underGA6", "rpl_GA6_10", "rpl_overGA10")
  params$n_ga_groups <- length(params$v_ga_groups)
  
  # Etiology categories used throughout the decision model
  params$v_rpl_cat <- c(
    "Unexplained",
    "Non-chromosomal",
    "Chromosomal",
    "Sex chromosomal",
    "Unbalanced Structural Aberrations",
    "Chromosomal + Non-chromosomal",
    "Sex chromosomal + Non-chromosomal",
    "Unbalanced Structural Aberrations + Non-chromosomal"
    )
  params$n_rpl_cat <- length(params$v_rpl_cat)

  return(params)
}


#' Generate population estimates
#'
#' Purpose
#'   Translate population parameters into:
#'     - total pregnancies
#'     - number of RPL cases
#'     - a matrix of RPL cases stratified by etiology and gestational age group
#'
#' @param params
#'   A parameter list generated by `load_all_params()`.
#'
#' @return
#'   A list with:
#'     - total_pregnancies: estimated total pregnancies in the modeled population
#'     - num_rpl: estimated number of RPL cases
#'     - rpl_matrix: 5x3 matrix (etiology rows x GA columns), rounded to whole cases
#'
#' @examples
#' params <- load_all_params()
#' population <- generate_population(params)
#' print(population)
#' 
generate_population <- function(params) {
  
  # 1. Calculate the total RPL population
  total_pregnancies <- params$n_singleton_over22GA * (1 + params$p_pl)
  num_rpl <- total_pregnancies * params$p_rpl
  
  # 2. Define marginal prevalences and overlap
  p_chrom <- params$p_pl_chrom
  p_nonchrom <- params$p_pl_non_chrom
  p_overlap <- params$p_overlap
  
  # Check if the overlap is compatible with the marginal prevalences
  stopifnot(
    length(p_overlap) == 1L,
    is.finite(p_overlap),
    p_chrom >= 0, p_chrom <= 1,
    p_nonchrom >= 0, p_nonchrom <= 1,
    p_overlap >= max(0, p_chrom + p_nonchrom - 1),
    p_overlap <= min(p_chrom, p_nonchrom)
  )
  
  # 3. Define chromosomal subtypes, including cases with overlap
  p_chrom_subtypes <- c(
    "Chromosomal" =
      p_chrom - params$p_pl_sex_chrom - params$p_pl_unb_chrom,
    "Sex chromosomal" =
      params$p_pl_sex_chrom,
    "Unbalanced Structural Aberrations" =
      params$p_pl_unb_chrom
  )
  
  stopifnot(all(p_chrom_subtypes >= 0))
  
  # Assumption: allocate overlap proportionally across chromosomal subtypes
  p_overlap_subtypes <- if (p_chrom > 0) {
    p_overlap * p_chrom_subtypes / p_chrom
  } else {
    p_chrom_subtypes * 0
  }
  
  p_chrom_only <- p_chrom_subtypes - p_overlap_subtypes
  
  # 4. Define eight mutually exclusive population categories
  p_categories <- c(
    "Unexplained" =
      1 - p_chrom - p_nonchrom + p_overlap,
    "Non-chromosomal" =
      p_nonchrom - p_overlap,
    "Chromosomal" =
      unname(p_chrom_only[1]),
    "Sex chromosomal" =
      unname(p_chrom_only[2]),
    "Unbalanced Structural Aberrations" =
      unname(p_chrom_only[3]),
    "Chromosomal + Non-chromosomal" =
      unname(p_overlap_subtypes[1]),
    "Sex chromosomal + Non-chromosomal" =
      unname(p_overlap_subtypes[2]),
    "Unbalanced Structural Aberrations + Non-chromosomal" =
      unname(p_overlap_subtypes[3])
  )
  
  # 5. Define gestational age proportions
  p_ga <- c(
    "Under GA6" = params$p_rpl_underGA6,
    "GA6-10" = params$p_rpl_GA6_10,
    "Over GA10" =
      1 - params$p_rpl_underGA6 - params$p_rpl_GA6_10
  )
  
  stopifnot(
    all(p_categories >= 0),
    abs(sum(p_categories) - 1) < 1e-10,
    all(p_ga >= 0),
    abs(sum(p_ga) - 1) < 1e-10
  )
  
  # 6. Create the matrix: eight etiology categories × three GA groups
  # Assumption: use the same GA distribution within each etiology category.
  # Retain expected counts without intermediate rounding.
  rpl_matrix <- num_rpl * outer(p_categories, p_ga)
  
  stopifnot(
    nrow(rpl_matrix) == 8L,
    ncol(rpl_matrix) == 3L,
    abs(sum(rpl_matrix) - num_rpl) < 1e-8
  )
  
  return(list(
    total_pregnancies = total_pregnancies,
    num_rpl = num_rpl,
    rpl_matrix = rpl_matrix
  ))
}


#' Generate probability data frame for the decision model
#'
#' Purpose
#'   Create the probability input table required by the decision model.
#'   Rows represent (etiology x gestational age) combinations; columns represent
#'   probabilities used across strategies (uptake, success, sensitivity, and
#'   diagnosis probabilities).
#'
#' @param params
#'   A parameter list generated by `load_all_params()`.
#'
#' @return
#'   A data frame of probabilities with:
#'     - rows: "<etiology>_<GA group>"
#'     - columns: uptake / success / sensitivity / diagnosis probability fields
#'
#' @examples
#' params <- load_all_params()
#' probs_df <- generate_probs_df(params)
#' print(probs_df)

generate_probs_df <- function(params) {
  
  # 1. Define the expected population categories and GA groups
  expected_categories <- c(
    "Unexplained",
    "Non-chromosomal",
    "Chromosomal",
    "Sex chromosomal",
    "Unbalanced Structural Aberrations",
    "Chromosomal + Non-chromosomal",
    "Sex chromosomal + Non-chromosomal",
    "Unbalanced Structural Aberrations + Non-chromosomal"
  )
  
  expected_ga_groups <- c(
    "rpl_underGA6",
    "rpl_GA6_10",
    "rpl_overGA10"
  )
  
  stopifnot(
    identical(params$v_rpl_cat, expected_categories),
    identical(params$v_ga_groups, expected_ga_groups)
  )
  
  # 2. Describe the underlying etiologies in each population category
  # Presence of an etiology does not imply that it is detected.
  category_info <- data.frame(
    category = expected_categories,
    
    has_nonchrom = c(
      FALSE, TRUE, FALSE, FALSE, FALSE, TRUE, TRUE, TRUE
    ),
    
    has_chrom = c(
      FALSE, FALSE, TRUE, TRUE, TRUE, TRUE, TRUE, TRUE
    ),
    
    nipt_detectable = c(
      FALSE, FALSE, TRUE, FALSE, TRUE, TRUE, FALSE, TRUE
    ),
    
    has_structural = c(
      FALSE, FALSE, FALSE, FALSE, TRUE, FALSE, FALSE, TRUE
    ),
    
    stringsAsFactors = FALSE
  )
  
  # 3. Create category-by-GA combinations
  # Row order matches the column-wise vectorization of rpl_matrix.
  n_categories <- length(params$v_rpl_cat)
  n_ga_groups <- length(params$v_ga_groups)
  n_rows <- n_categories * n_ga_groups
  
  category_index <- rep(
    seq_len(n_categories),
    times = n_ga_groups
  )
  
  ga_index <- rep(
    seq_len(n_ga_groups),
    each = n_categories
  )
  
  info <- category_info[category_index, , drop = FALSE]
  
  row_names <- paste(
    params$v_rpl_cat[category_index],
    params$v_ga_groups[ga_index],
    sep = "_"
  )
  
  # 4. Initialize the probability table
  probability_names <- c(
    "p_upt_stand_wu",
    "p_upt_par_karyo_stand_wu",
    "p_upt_nipt_rpl",
    "p_upt_nipt_screen",
    "p_nipt_sens",
    "p_nipt_success",
    "p_diag_wu",
    "p_diag_wu_karyo",
    "p_diag_wu_nipt",
    "p_upt_poc",
    "p_poc_success",
    "p_poc_sens",
    "p_karyo_sens"
  )
  
  df_probs <- as.data.frame(
    matrix(
      0,
      nrow = n_rows,
      ncol = length(probability_names),
      dimnames = list(row_names, probability_names)
    )
  )

  # 5. Assign uptake probabilities
  df_probs$p_upt_stand_wu <- params$p_upt_stand_wu
  
  df_probs$p_upt_par_karyo_stand_wu <-
    params$p_upt_par_karyo_stand_wu
  
  df_probs$p_upt_poc <- params$p_upt_poc
  
  df_probs$p_upt_nipt_rpl <- c(
    params$p_upt_nipt_rpl_under6,
    params$p_upt_nipt_rpl_over6,
    params$p_upt_nipt_rpl_over6
  )[ga_index]
  
  # Routine prenatal screening applies only to the >10-week group.
  df_probs$p_upt_nipt_screen <- c(
    0,
    0,
    params$p_upt_nipt_screen
  )[ga_index]
  
  # 6. Assign probabilities of obtaining a reportable result
  df_probs$p_nipt_success <- c(
    params$p_nipt_success_underGA6,
    params$p_nipt_success_GA6_10,
    params$p_nipt_success_overGA10
  )[ga_index]
  
  df_probs$p_poc_success <- params$p_poc_success
  
  # 7. Assign genetic test sensitivities conditional on successful testing
  nipt_sensitivity_by_ga <- c(
    params$p_nipt_sens_underGA6,
    params$p_nipt_sens_GA6_10,
    params$p_nipt_sens_overGA10
  )[ga_index]
  
  # Retain the original model assumption that NIPT does not detect
  # abnormalities in the sex-chromosomal category.
  df_probs$p_nipt_sens <-
    as.numeric(info$nipt_detectable) *
    nipt_sensitivity_by_ga
  
  df_probs$p_poc_sens <-
    as.numeric(info$has_chrom) *
    params$p_poc_sens
  
  # Assign karyotyping sensitivity only to structural abnormality categories.
  df_probs$p_karyo_sens <-
    as.numeric(info$has_structural) * params$p_karyo_sens
  
  # 8. Calculate component-specific detection probabilities
  # Conditional on completion of the relevant investigations.
  p_detect_nonchrom <-
    as.numeric(info$has_nonchrom) *
    params$p_sens_stand_wu_non_chrom
  
  p_detect_karyo <-
    as.numeric(info$has_structural) *
    params$p_karyo_struct_aber *
    params$p_karyo_sens
  
  # 9. Calculate probabilities of identifying at least one etiology
  
  # Standard work-up without parental karyotyping.
  df_probs$p_diag_wu <- p_detect_nonchrom
  
  # Standard work-up with parental karyotyping.
  # Assumption: independent detection of the two components,
  # conditional on subgroup and completion of both investigations.
  df_probs$p_diag_wu_karyo <-
    1 - (1 - p_detect_nonchrom) * (1 - p_detect_karyo)
  
  # Retain the original interpretation for routes where a positive
  # NIPT finding has already established a chromosomal diagnosis.
  # This is not the unconditional probability of a positive NIPT result.
  df_probs$p_diag_wu_nipt <-
    1 - (1 - p_detect_nonchrom) *
    (1 - as.numeric(info$nipt_detectable))
  
  # 10. Validate dimensions and probability bounds
  probability_values <- as.matrix(df_probs)
  
  stopifnot(
    nrow(df_probs) == n_rows,
    ncol(df_probs) == length(probability_names),
    all(is.finite(probability_values)),
    all(probability_values >= 0),
    all(probability_values <= 1)
  )
  return(df_probs)
}


#' Generate decision model input data
#'
#' Purpose
#'   Assemble all inputs needed to run the decision model:
#'     - population object (counts and matrices)
#'     - probability input data frame
#'     - decision tree name (JSON identifier)
#'
#' @param params
#'   A parameter list generated by `load_all_params()`.
#'
#' @return
#'   A structured list used as input to `decision_model()` and related functions.
#'
#' @examples
#' params <- load_all_params()
#' model_input <- generate_decision_model_input(params)
#' print(model_input)

generate_decision_model_input <- function(params) {
  
  # Build required components
  decision_model_pop <- generate_population(params)
  decision_model_probs <- generate_probs_df(params)
  
  # Name of the JSON decision tree file (without extension)
  name_tree <- "cea_tree_rpl_screening_overlap"
  
  return(list(
    l_all_params = params,
    decision_model_pop = decision_model_pop,
    decision_model_probs = decision_model_probs,
    name_tree = name_tree
  ))
}




