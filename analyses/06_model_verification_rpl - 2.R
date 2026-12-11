################################################################################
# 06_model_verification_rpl.R
#
# Purpose
#   Perform a concise set of internal verification checks for the RPL decision
#   model and its uncertainty/scenario analyses.
#
# Scope
#   This script checks:
#     1) base-case execution and strategy completeness
#     2) non-negative and finite costs/effects
#     3) diagnoses do not exceed the modeled cohort
#     4) PSA output dimensions and validity
#     5) DSA output availability and validity
#     6) successful execution of all predefined scenario analyses
#
# Required objects before running
#   Base case:
#     - cea_input
#     - l_out_dm
#
#   PSA:
#     - n_sim
#     - df_c_tt
#     - df_e
#
#   DSA:
#     - dsa_full
#       or, for a short test, dsa_test_3_parameters
#
#   Scenario analyses:
#     - supplementary_scenario_tables
#     - scenario_runs (current format)
#       or scenario_numeric_results (legacy format)
################################################################################


#### 06.1 Helper ####

check_message <- function(message) {
  cat("✓ ", message, "\n", sep = "")
}


#### 06.2 Base-case verification ####

expected_strategies <- c(
  "standard care",
  "standard care and NIPT",
  "NIPT as first tier",
  "POC as first tier"
)

stopifnot(
  exists("cea_input"),
  exists("l_out_dm"),
  is.data.frame(l_out_dm$df_cea_icer),
  nrow(l_out_dm$df_cea_icer) == 4L
)

returned_strategies <- as.character(
  l_out_dm$df_cea_icer$Strategy
)

stopifnot(
  all(expected_strategies %in% returned_strategies)
)

check_message(
  "Base-case model returned all four expected strategies."
)


#### 06.3 Plausibility of base-case outputs ####

base_case_costs <- as.numeric(
  l_out_dm$df_cea_icer$Cost
)

base_case_effects <- as.numeric(
  l_out_dm$df_cea_icer$Effect
)

cohort_size <- as.numeric(
  cea_input$decision_model_pop$num_rpl
)

stopifnot(
  length(base_case_costs) == 4L,
  length(base_case_effects) == 4L,
  is.finite(cohort_size),
  cohort_size > 0,
  all(is.finite(base_case_costs)),
  all(is.finite(base_case_effects)),
  all(base_case_costs >= 0),
  all(base_case_effects >= 0),
  all(base_case_effects <= cohort_size + 1e-8)
)

check_message(
  "Base-case costs and effects are finite, non-negative, and plausible."
)

check_message(
  "Diagnosed cases do not exceed the modeled RPL cohort."
)


#### 06.4 Parental karyotyping verification ####

if (!is.null(l_out_dm$karyo)) {
  
  parental_karyotypes <- as.numeric(
    l_out_dm$karyo[
      expected_strategies,
      "n_karyo"
    ]
  )
  
  stopifnot(
    length(parental_karyotypes) == 4L,
    all(is.finite(parental_karyotypes)),
    all(parental_karyotypes >= 0),
    all(parental_karyotypes <= cohort_size + 1e-8)
  )
  
  check_message(
    "Parental karyotyping counts are finite, non-negative, and within the cohort."
  )
}


#### 06.5 PSA verification ####

if (
  exists("n_sim") &&
  exists("df_c_tt") &&
  exists("df_e")
) {
  
  psa_costs <- as.matrix(df_c_tt)
  psa_effects <- as.matrix(df_e)
  
  stopifnot(
    nrow(psa_costs) == n_sim,
    nrow(psa_effects) == n_sim,
    ncol(psa_costs) == 4L,
    ncol(psa_effects) == 4L,
    all(is.finite(psa_costs)),
    all(is.finite(psa_effects)),
    all(psa_costs >= 0),
    all(psa_effects >= 0)
  )
  
  check_message(
    "PSA outputs have the expected dimensions."
  )
  
  check_message(
    "PSA costs and effects are finite and non-negative."
  )
  
} else {
  
  warning(
    "PSA objects were not found; PSA verification was skipped."
  )
}


#### 06.6 DSA verification ####

dsa_object <- NULL

if (exists("dsa_full")) {
  
  dsa_object <- dsa_full
  
} else if (exists("dsa_test_3_parameters")) {
  
  dsa_object <- dsa_test_3_parameters
}

if (!is.null(dsa_object)) {
  
  required_dsa_outputs <- c(
    "df_owsa_effects",
    "df_owsa_costs",
    "df_owsa_cost_per_diagnosis"
  )
  
  stopifnot(
    all(required_dsa_outputs %in% names(dsa_object))
  )
  
  dsa_effects <- dsa_object$df_owsa_effects
  dsa_costs <- dsa_object$df_owsa_costs
  dsa_cost_per_diagnosis <-
    dsa_object$df_owsa_cost_per_diagnosis
  
  stopifnot(
    nrow(dsa_effects) > 0L,
    nrow(dsa_costs) > 0L,
    nrow(dsa_cost_per_diagnosis) > 0L,
    all(is.finite(dsa_effects$outcome_val)),
    all(is.finite(dsa_costs$outcome_val)),
    all(
      is.finite(
        dsa_cost_per_diagnosis$outcome_val
      )
    ),
    all(dsa_effects$outcome_val >= 0),
    all(dsa_costs$outcome_val >= 0),
    all(
      dsa_cost_per_diagnosis$outcome_val >= 0
    )
  )
  
  check_message(
    "DSA outputs for effects, total costs, and cost per diagnosis are valid."
  )
  
} else {
  
  warning(
    "No DSA object was found; DSA verification was skipped."
  )
}


#### 06.7 Scenario verification ####

scenario_results_for_check <- NULL

if (exists("scenario_runs")) {
  scenario_results_for_check <- lapply(
    scenario_runs,
    function(x) x$results
  )
} else if (exists("scenario_numeric_results")) {
  scenario_results_for_check <- scenario_numeric_results
}

if (
  exists("supplementary_scenario_tables") &&
  !is.null(scenario_results_for_check)
) {
  
  stopifnot(
    length(supplementary_scenario_tables) ==
      length(scenario_results_for_check),
    length(supplementary_scenario_tables) > 0L
  )
  
  scenario_check <- lapply(
    scenario_results_for_check,
    function(result) {
      
      stopifnot(
        is.data.frame(result),
        nrow(result) == 4L,
        all(is.finite(result$Cohort_size)),
        all(result$Cohort_size > 0),
        all(is.finite(result$Total_diagnoses)),
        all(result$Total_diagnoses >= 0),
        all(
          result$Total_diagnoses <=
            result$Cohort_size + 1e-8
        ),
        all(is.finite(result$Parental_karyotypes)),
        all(result$Parental_karyotypes >= 0),
        all(is.finite(result$Total_costs)),
        all(result$Total_costs >= 0),
        all(
          is.finite(
            result$Average_cost_per_diagnosis
          )
        ),
        all(
          result$Average_cost_per_diagnosis >= 0
        )
      )
      
      TRUE
    }
  )
  
  stopifnot(all(unlist(scenario_check)))
  
  check_message(
    paste0(
      "All ",
      length(scenario_results_for_check),
      " predefined scenario analyses completed successfully."
    )
  )
  
} else {
  warning(
    "Scenario-analysis objects were not found; scenario verification was skipped."
  )
}


#### 06.8 Optional deterministic reproducibility check ####

# Re-run the base-case model once and compare costs/effects.
# This is intentionally lightweight and can be commented out if runtime is an issue.

base_case_repeat <- decision_model(
  cea_input = cea_input,
  file.init_tree = "raw-data/parameter setup.csv"
)

repeat_order <- match(
  expected_strategies,
  base_case_repeat$df_cea_icer$Strategy
)

original_order <- match(
  expected_strategies,
  l_out_dm$df_cea_icer$Strategy
)

stopifnot(
  isTRUE(
    all.equal(
      as.numeric(
        base_case_repeat$df_cea_icer$Cost[
          repeat_order
        ]
      ),
      as.numeric(
        l_out_dm$df_cea_icer$Cost[
          original_order
        ]
      ),
      tolerance = 1e-10
    )
  ),
  isTRUE(
    all.equal(
      as.numeric(
        base_case_repeat$df_cea_icer$Effect[
          repeat_order
        ]
      ),
      as.numeric(
        l_out_dm$df_cea_icer$Effect[
          original_order
        ]
      ),
      tolerance = 1e-10
    )
  )
)

check_message(
  "Repeated deterministic base-case run reproduced identical costs and effects."
)


#### 06.9 Summary ####

cat(
  "\n",
  "=====================================\n",
  "MODEL VERIFICATION COMPLETED\n",
  "All executed verification checks PASSED\n",
  "=====================================\n",
  sep = ""
)