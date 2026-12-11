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
#'  'cea_tree_rpl_screening_4.json'. The commented OpenTree calls below are`
# `# for opening the existing tree for editing.`
# open_tree(file_name = "cea_tree_rpl_screening_4", dir_name = getwd())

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
    n_singleton_over22GA = 168409,  # Peristat 2021: singleton pregnancies reaching at least 22 weeks
    p_pl = 0.153,                   # Quenby 2021: miscarriage risk among recognised pregnancies 
    p_rpl = 0.026,                  # Quenby 2021: prevalence of a history of ≥2 miscarriages 
    p_rpl_underGA6 = 0.37,          # Ticonni 2016: share of RPL losses at ≤6+6 weeks
    p_rpl_GA6_10 = 0.479,           # Ticonni 2016: share of RPL losses at 7+0–9+6 weeks
    
    # Etiology shares among pregnancy losses
    p_pl_unb_chrom = 0.034,         # Grande 2012
    p_pl_sex_chrom = 0.167,         # Grande 2012
    p_pl_chrom = 0.652,             # Grande 2012 (overall chromosomal causes)
    p_pl_non_chrom = 0.236,         # Youssef 2020 (also referenced via Quenby/Jaslow)
    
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
    
    # GW-NIPT sensitivity given a reportable result, assumed equal across gestational-age groups in the base case.
    p_nipt_sens_underGA6 = 0.72,  # Pauta 2025
    p_nipt_sens_GA6_10 = 0.72,    # Pauta 2025
    p_nipt_sens_overGA10 = 0.72,  # Pauta 2025
    
    # POC microarray sensitivity given successful analysis, assumed to be 100% in the base case.
    p_poc_sens = 1.0, # Assumption

    # Assumed sensitivity of parental karyotyping for a balanced rearrangement.
    p_karyo_sens = 1.0,
    # Assumed share of fetal unbalanced structural aberrations inherited from a parent with a balanced rearrangement.
    p_karyo_struct_aber = 0.10,  # Assumption / sources noted in comment
    
    # -------------------------------------------------------------------------
    # 3) Test uptake
    # -------------------------------------------------------------------------
    p_upt_nipt_screen = 0.678,       # Base-case uptake of GW-NIPT in the national prenatal screening programme (Monitor 2024)
    p_upt_nipt_rpl_under6 = 1.0,     # Assumption (scenario variants noted)
    p_upt_nipt_rpl_over6 = 1.0,      # Assumption (scenario variants noted)
    p_upt_stand_wu = 1.0,            # Assumption
    p_upt_par_karyo_stand_wu = 0.20, # Uptake of selective parental karyotyping in standard work-up (EMC routine)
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
  
  # Derive the share at ≥10+0 weeks as the remainder.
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
    "Unbalanced Structural Aberrations"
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
#'     - num_rpl: unrounded estimate of annual RPL cases
#'     - rpl_matrix: counts by etiology and gestational age, rounded per cell; the sum may differ from num_rpl
#'
#' @examples
#' params <- load_all_params()
#' population <- generate_population(params)
#' print(population)
#' 
generate_population <- function(params) {
  # Approximate total pregnancies by increasing the count reaching ≥22 weeks by p_pl
  total_pregnancies <- params$n_singleton_over22GA * (1 + params$p_pl)
  
  # Use RPL prevalence to approximate annual entry into RPL care.
  num_rpl <- total_pregnancies * params$p_rpl
  
  # Derive the remaining chromosomal share after subtracting sex chromosomal and unbalanced structural aberrations.
  params$p_pl_chrom_2 = params$p_pl_chrom - params$p_pl_unb_chrom - params$p_pl_sex_chrom # Grande 2012
  
  # ---------------------------------------------------------------------------
  # Split RPL by gestational age group
  # ---------------------------------------------------------------------------
  rpl_underGA6 <- num_rpl * params$p_rpl_underGA6
  rpl_GA6_10   <- num_rpl * params$p_rpl_GA6_10
  rpl_overGA10 <- num_rpl * params$p_rpl_overGA10
  
  # ---------------------------------------------------------------------------
  # Split RPL by etiology
  # ---------------------------------------------------------------------------
  rpl_chrom       <- num_rpl * params$p_pl_chrom_2
  rpl_sex_chrom   <- num_rpl * params$p_pl_sex_chrom
  rpl_unb_chrom   <- num_rpl * params$p_pl_unb_chrom
  rpl_non_chrom   <- num_rpl * params$p_pl_non_chrom
  rpl_unexplained <- num_rpl - (rpl_chrom + rpl_sex_chrom + rpl_unb_chrom + rpl_non_chrom)
  
  # ---------------------------------------------------------------------------
  # Create RPL matrix: rows = etiology, columns = gestational age group
  #   Apply the same gestational-age distribution within every etiology group.
  # ---------------------------------------------------------------------------
  
  rpl_matrix <- round(matrix(
    c(
      rpl_unexplained * params$p_rpl_underGA6, rpl_unexplained * params$p_rpl_GA6_10, rpl_unexplained * params$p_rpl_overGA10,
      rpl_non_chrom * params$p_rpl_underGA6, rpl_non_chrom * params$p_rpl_GA6_10, rpl_non_chrom * params$p_rpl_overGA10,
      rpl_chrom * params$p_rpl_underGA6, rpl_chrom * params$p_rpl_GA6_10, rpl_chrom * params$p_rpl_overGA10,
      rpl_sex_chrom * params$p_rpl_underGA6, rpl_sex_chrom * params$p_rpl_GA6_10, rpl_sex_chrom * params$p_rpl_overGA10,
      rpl_unb_chrom * params$p_rpl_underGA6, rpl_unb_chrom * params$p_rpl_GA6_10, rpl_unb_chrom * params$p_rpl_overGA10
    ),
    nrow = 5, byrow = TRUE,
    dimnames = list(c("Unexplained", "Non-chromosomal", "Chromosomal", "Sex chromosomal","Unbalanced Structural Aberrations"),
                    c("Under GA6", "GA6-10", "Over GA10")
    )
  )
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
  

  # Row names: all etiology-by-GA combinations
  v_row_names <- as.vector(outer(params$v_rpl_cat, params$v_ga_groups, paste, sep = "_"))

  # Column names: probabilities used in decision model calculations
  v_col_names <- c(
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
  
  # Initialize output table (filled below)
  df_probs <- data.frame(matrix(0, nrow = length(v_row_names), ncol = length(v_col_names)))
  colnames(df_probs) <- v_col_names
  rownames(df_probs) <- v_row_names
  
  # ---------------------------------------------------------------------------
  # Fill constants (apply to all rows unless overwritten later)
  # ---------------------------------------------------------------------------
  df_probs$p_upt_stand_wu <- params$p_upt_stand_wu
  df_probs$p_upt_par_karyo_stand_wu <- params$p_upt_par_karyo_stand_wu
  df_probs$p_upt_poc <- params$p_upt_poc
  df_probs$p_poc_success <- params$p_poc_success
  
  # ---------------------------------------------------------------------------
  # Fill gestational age–dependent fields
  #   These blocks use repeated vectors to match the row structure:
  #   (etiology categories repeated within each GA group)
  # ---------------------------------------------------------------------------
  
  # Apply national screening uptake only to the ≥10+0-week group
  df_probs$p_upt_nipt_screen <- c(
    rep(0, length(params$v_rpl_cat)),
    rep(0, length(params$v_rpl_cat)),
    rep(params$p_upt_nipt_screen, length(params$v_rpl_cat))
  )  
  
  # Use separate GW-NIPT uptake inputs for RPL losses at ≤6+6 weeks and ≥7+0 weeks.
  df_probs$p_upt_nipt_rpl <- c(
    rep(params$p_upt_nipt_rpl_under6, length(params$v_rpl_cat)),
    rep(params$p_upt_nipt_rpl_over6, length(params$v_rpl_cat)),
    rep(params$p_upt_nipt_rpl_over6, length(params$v_rpl_cat))
  )
  
  # GW-NIPT test success by GA
    df_probs$p_nipt_success <- c(
    rep(params$p_nipt_success_underGA6, length(params$v_rpl_cat)),
    rep(params$p_nipt_success_GA6_10, length(params$v_rpl_cat)),
    rep(params$p_nipt_success_overGA10, length(params$v_rpl_cat))
  )
  
    # Apply GA-specific GW-NIPT sensitivity to the Chromosomal and Unbalanced Structural Aberrations categories; set other rows to zero.
  df_probs$p_nipt_sens <- c(
    0,0,params$p_nipt_sens_underGA6,0,params$p_nipt_sens_underGA6,
    0,0,params$p_nipt_sens_GA6_10,0,params$p_nipt_sens_GA6_10,
    0,0,params$p_nipt_sens_overGA10,0,params$p_nipt_sens_overGA10
  )
  
  # Apply the same POC microarray sensitivity to all three chromosomal categories across gestational-age groups; set other rows to zero.
  df_probs$p_poc_sens <- c(
    0,0,params$p_poc_sens,params$p_poc_sens,params$p_poc_sens,
    0,0,params$p_poc_sens,params$p_poc_sens,params$p_poc_sens,
    0,0,params$p_poc_sens,params$p_poc_sens,params$p_poc_sens
  )
  
  
  # ---------------------------------------------------------------------------
  # Diagnosis probabilities
  #   These define which etiologies can be identified by which test pathway.
  #   (Model-specific; update if your tree logic changes.)
  # ---------------------------------------------------------------------------
  
  df_probs$p_diag_wu <- rep(
    c(0, params$p_sens_stand_wu_non_chrom, 0, 0, 0),
    length(params$v_ga_groups)
    )
  df_probs$p_diag_wu_karyo <- rep(
    c(0, params$p_sens_stand_wu_non_chrom, 0, 0, params$p_karyo_struct_aber*params$p_karyo_sens),
    length(params$v_ga_groups)
    )
  df_probs$p_diag_wu_nipt <- rep(
    c(0, params$p_sens_stand_wu_non_chrom, 1, 0, 1),
    length(params$v_ga_groups)
    )
  df_probs$p_karyo_sens <- rep(
    c(0, params$p_karyo_sens, 0, 0, params$p_karyo_sens),
    length(params$v_ga_groups)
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
#'     - the supplied model parameter list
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
  name_tree <- "cea_tree_rpl_screening_4"
  
  return(list(
    l_all_params = params,
    decision_model_pop = decision_model_pop,
    decision_model_probs = decision_model_probs,
    name_tree = name_tree
  ))
}




