################################################################################
# 05c_scenario_analysis_rpl_compact.R
#
# Purpose
#   Reproduce the existing scenario analyses using the same workflow as the
#   manual approach:
#
#     load_all_params()
#     -> modify one or more parameters
#     -> generate_decision_model_input()
#     -> decision_model()
#     -> create one revised supplementary table per scenario
#
# Scenarios
#   S2  Uptake of all offered diagnostic tests at 75%\n#   S3  Uptake of all offered diagnostic tests at 50%\n#   S4  GW-NIPT restricted to miscarriages >6 weeks
#   S5  Genetic-test uptake in strategies 2-4 at 25%
#   S6  Genetic-test uptake in strategies 2-4 at 50%
#   S7  Genetic-test uptake in strategies 2-4 at 75%
#   S8  Background prenatal GW-NIPT uptake at 0%
#   S9  Background prenatal GW-NIPT uptake at 25%
#   S10 Background prenatal GW-NIPT uptake at 50%
#   S11 Background prenatal GW-NIPT uptake at 75%
#   S12 Background prenatal GW-NIPT uptake at 100%
#   S13 Inherited structural abnormalities at 25%
#   S14 Inherited structural abnormalities at 50%
#
#
# Incremental presentation
#   Uses the formal sequential frontier results returned by calculate_icers():
#     - dominance status
#     - incremental cost
#     - incremental diagnosed cases
#     - incremental cost per additional diagnosis
#   Ratios are not shown for dominated strategies or negligible effects.
#
# Required functions
#   - load_all_params()
#   - generate_decision_model_input()
#   - decision_model()
################################################################################


#### 05c.1 Settings ####

file_init_tree <- "raw-data/parameter setup.csv"

strategy_order <- c(
  "standard care",
  "standard care and NIPT",
  "NIPT as first tier",
  "POC as first tier"
)

strategy_labels <- c(
  "Standard RPL work-up",
  "Standard RPL work-up including routine GW-NIPT",
  "First-tier GW-NIPT with standard RPL work-up only if no chromosomal etiology identified",
  "First-tier POC SNP microarray with standard RPL work-up only if no chromosomal etiology identified"
)

chromosomal_categories <- c(
  "Chromosomal",
  "Sex chromosomal",
  "Unbalanced Structural Aberrations"
)

incremental_effect_tolerance <- 1e-8


#### 05c.2 Formatting helpers ####

fmt_n_pct <- function(x, denominator) {
  paste0(
    format(
      round(x, 0),
      big.mark = ",",
      scientific = FALSE,
      trim = TRUE
    ),
    " (",
    formatC(
      100 * x / denominator,
      format = "f",
      digits = 1
    ),
    "%)"
  )
}

fmt_num <- function(x) {
  ifelse(
    is.na(x) | !is.finite(x),
    "n/a",
    format(
      round(x, 0),
      big.mark = ",",
      scientific = FALSE,
      trim = TRUE
    )
  )
}

safe_ratio <- function(
    target_cost,
    reference_cost,
    target_effect,
    reference_effect
) {
  
  delta_cost <- target_cost - reference_cost
  delta_effect <- target_effect - reference_effect
  
  if (
    !is.finite(delta_cost) ||
    !is.finite(delta_effect) ||
    abs(delta_effect) <= incremental_effect_tolerance
  ) {
    return("n/a")
  }
  
  fmt_num(delta_cost / delta_effect)
}


#### 05c.3 Run one scenario ####

run_scenario <- function(
    scenario_id,
    scenario_title,
    updates = list()
) {
  
  # Always start from a fresh base case.
  params <- load_all_params()
  
  # Apply scenario-specific changes.
  if (length(updates) > 0L) {
    
    missing_parameters <- setdiff(
      names(updates),
      names(params)
    )
    
    if (length(missing_parameters) > 0L) {
      stop(
        "Parameter(s) not found for scenario ",
        scenario_id,
        ": ",
        paste(missing_parameters, collapse = ", ")
      )
    }
    
    for (parameter_name in names(updates)) {
      params[[parameter_name]] <- updates[[parameter_name]]
    }
  }
  
  # Rebuild the full model input exactly as in the base-case workflow.
  scenario_input <- generate_decision_model_input(
    params
  )
  
  scenario_output <- decision_model(
    cea_input = scenario_input,
    file.init_tree = file_init_tree
  )
  
  strategy_index <- match(
    strategy_order,
    scenario_output$df_cea_icer$Strategy
  )
  
  if (anyNA(strategy_index)) {
    stop(
      "Not all four strategies were returned for scenario ",
      scenario_id,
      "."
    )
  }
  
  ordered_cea <- scenario_output$df_cea_icer[
    strategy_index,
    ,
    drop = FALSE
  ]
  
  # Extract chromosomal and non-chromosomal diagnoses from the same
  # strategy-specific model outputs used in the base-case analysis.
  chromosomal_diagnoses <- numeric(4)
  non_chromosomal_diagnoses <- numeric(4)
  
  for (i in seq_len(4)) {
    
    outcome_table <- scenario_output[[
      paste0("df_screen_outc_tt_strat", i)
    ]]
    
    chromosomal_diagnoses[i] <- sum(
      outcome_table$diagnosis[
        outcome_table$cat %in% chromosomal_categories
      ],
      na.rm = TRUE
    )
    
    non_chromosomal_diagnoses[i] <- sum(
      outcome_table$diagnosis[
        outcome_table$cat == "Non-chromosomal"
      ],
      na.rm = TRUE
    )
  }
  
  cohort_size <- as.numeric(
    scenario_input$decision_model_pop$num_rpl
  )
  
  parental_karyotypes <- as.numeric(
    scenario_output$karyo[
      strategy_order,
      "n_karyo"
    ]
  )
  
  total_diagnoses <- as.numeric(
    ordered_cea$Effect
  )
  
  total_costs <- as.numeric(
    ordered_cea$Cost
  )
  
  results <- data.frame(
    Scenario_ID = scenario_id,
    Scenario_title = scenario_title,
    Strategy_internal = strategy_order,
    Strategy = strategy_labels,
    Cohort_size = cohort_size,
    Chromosomal_diagnoses = chromosomal_diagnoses,
    Non_chromosomal_diagnoses = non_chromosomal_diagnoses,
    Total_diagnoses = total_diagnoses,
    Parental_karyotypes = parental_karyotypes,
    Total_costs = total_costs,
    Average_cost_per_RPL_case =
      total_costs / cohort_size,
    Average_cost_per_diagnosis =
      total_costs / total_diagnoses,
    Dominance_status = as.character(
      ordered_cea$Status
    ),
    Incremental_cost = as.numeric(
      ordered_cea$Inc_Cost
    ),
    Incremental_diagnoses = as.numeric(
      ordered_cea$Inc_Effect
    ),
    Incremental_cost_per_diagnosis = as.numeric(
      ordered_cea$ICER
    ),
    stringsAsFactors = FALSE
  )
  
  stopifnot(
    nrow(results) == 4L,
    all(is.finite(results$Cohort_size)),
    all(results$Cohort_size > 0),
    all(is.finite(results$Total_diagnoses)),
    all(results$Total_diagnoses >= 0),
    all(
      results$Total_diagnoses <=
        results$Cohort_size + 1e-8
    ),
    all(is.finite(results$Total_costs)),
    all(results$Total_costs >= 0)
  )
  
  list(
    results = results,
    input = scenario_input,
    output = scenario_output
  )
}


#### 05c.4 Create one supplementary table ####

create_scenario_table <- function(scenario_run) {
  
  x <- scenario_run$results
  denominator <- x$Cohort_size[1]
  
  # ---------------------------------------------------------------------------
  # Publication-friendly dominance labels
  # ---------------------------------------------------------------------------
  
  status_labels <- as.character(
    x$Dominance_status
  )
  
  status_labels[
    is.na(status_labels) |
      status_labels == ""
  ] <- "Reference strategy"
  
  status_labels[
    grepl(
      "^reference$",
      status_labels,
      ignore.case = TRUE
    )
  ] <- "Reference strategy"
  
  status_labels[
    grepl(
      "non[- ]?dominated|not dominated|frontier",
      status_labels,
      ignore.case = TRUE
    )
  ] <- "Efficiency frontier"
  
  status_labels[
    grepl(
      "extended",
      status_labels,
      ignore.case = TRUE
    )
  ] <- "Extendedly dominated"
  
  status_labels[
    grepl(
      "dominated",
      status_labels,
      ignore.case = TRUE
    ) &
      !grepl(
        "extended",
        status_labels,
        ignore.case = TRUE
      ) &
      !grepl(
        "non[- ]?dominated|not dominated",
        status_labels,
        ignore.case = TRUE
      )
  ] <- "Strictly dominated"
  
  dominated <- grepl(
    "dominated",
    status_labels,
    ignore.case = TRUE
  )
  
  # Sequential incremental outcomes are only presented for strategies on the
  # efficiency frontier. For dominated strategies, the dominance status is
  # reported and the incremental cells are left blank.
  incremental_cost <- ifelse(
    is.na(x$Incremental_cost) |
      !is.finite(x$Incremental_cost),
    "—",
    fmt_num(x$Incremental_cost)
  )
  
  incremental_diagnoses <- ifelse(
    is.na(x$Incremental_diagnoses) |
      !is.finite(x$Incremental_diagnoses),
    "—",
    format(
      round(x$Incremental_diagnoses, 1),
      big.mark = ",",
      scientific = FALSE,
      trim = TRUE,
      nsmall = 1
    )
  )
  
  incremental_ratio <- ifelse(
    is.na(x$Incremental_cost_per_diagnosis) |
      !is.finite(
        x$Incremental_cost_per_diagnosis
      ) |
      abs(x$Incremental_diagnoses) <=
      incremental_effect_tolerance,
    "—",
    fmt_num(
      x$Incremental_cost_per_diagnosis
    )
  )
  
  incremental_cost[dominated] <- "—"
  incremental_diagnoses[dominated] <- "—"
  incremental_ratio[dominated] <- "—"
  
  # ---------------------------------------------------------------------------
  # Build table using the same presentation as the revised Table 2
  # ---------------------------------------------------------------------------
  
  table_out <- data.frame(
    Outcome = c(
      "Clinical outcomes (n, % of modeled cohort)",
      "Chromosomal cause of miscarriage detected",
      "Non-chromosomal cause of miscarriage detected",
      "Total diagnosed cases",
      "RPL cases with parental karyotyping",
      
      "Economic outcomes",
      "Total cost of RPL care (€)",
      "Average cost per RPL case (€)",
      "Average cost per diagnosed RPL case (€)",
      
      "Incremental economic outcomes",
      "Dominance status",
      "Incremental cost (€)",
      "Incremental diagnosed RPL cases",
      "Incremental cost per additional diagnosed RPL case (€)"
    ),
    
    `Standard RPL work-up` = c(
      "",
      fmt_n_pct(
        x$Chromosomal_diagnoses[1],
        denominator
      ),
      fmt_n_pct(
        x$Non_chromosomal_diagnoses[1],
        denominator
      ),
      fmt_n_pct(
        x$Total_diagnoses[1],
        denominator
      ),
      fmt_n_pct(
        x$Parental_karyotypes[1],
        denominator
      ),
      
      "",
      fmt_num(x$Total_costs[1]),
      fmt_num(
        x$Average_cost_per_RPL_case[1]
      ),
      fmt_num(
        x$Average_cost_per_diagnosis[1]
      ),
      
      "",
      status_labels[1],
      incremental_cost[1],
      incremental_diagnoses[1],
      incremental_ratio[1]
    ),
    
    `Standard RPL work-up including routine GW-NIPT` = c(
      "",
      fmt_n_pct(
        x$Chromosomal_diagnoses[2],
        denominator
      ),
      fmt_n_pct(
        x$Non_chromosomal_diagnoses[2],
        denominator
      ),
      fmt_n_pct(
        x$Total_diagnoses[2],
        denominator
      ),
      fmt_n_pct(
        x$Parental_karyotypes[2],
        denominator
      ),
      
      "",
      fmt_num(x$Total_costs[2]),
      fmt_num(
        x$Average_cost_per_RPL_case[2]
      ),
      fmt_num(
        x$Average_cost_per_diagnosis[2]
      ),
      
      "",
      status_labels[2],
      incremental_cost[2],
      incremental_diagnoses[2],
      incremental_ratio[2]
    ),
    
    `First-tier GW-NIPT with standard RPL work-up only if no chromosomal etiology identified` = c(
      "",
      fmt_n_pct(
        x$Chromosomal_diagnoses[3],
        denominator
      ),
      fmt_n_pct(
        x$Non_chromosomal_diagnoses[3],
        denominator
      ),
      fmt_n_pct(
        x$Total_diagnoses[3],
        denominator
      ),
      fmt_n_pct(
        x$Parental_karyotypes[3],
        denominator
      ),
      
      "",
      fmt_num(x$Total_costs[3]),
      fmt_num(
        x$Average_cost_per_RPL_case[3]
      ),
      fmt_num(
        x$Average_cost_per_diagnosis[3]
      ),
      
      "",
      status_labels[3],
      incremental_cost[3],
      incremental_diagnoses[3],
      incremental_ratio[3]
    ),
    
    `First-tier POC SNP microarray with standard RPL work-up only if no chromosomal etiology identified` = c(
      "",
      fmt_n_pct(
        x$Chromosomal_diagnoses[4],
        denominator
      ),
      fmt_n_pct(
        x$Non_chromosomal_diagnoses[4],
        denominator
      ),
      fmt_n_pct(
        x$Total_diagnoses[4],
        denominator
      ),
      fmt_n_pct(
        x$Parental_karyotypes[4],
        denominator
      ),
      
      "",
      fmt_num(x$Total_costs[4]),
      fmt_num(
        x$Average_cost_per_RPL_case[4]
      ),
      fmt_num(
        x$Average_cost_per_diagnosis[4]
      ),
      
      "",
      status_labels[4],
      incremental_cost[4],
      incremental_diagnoses[4],
      incremental_ratio[4]
    ),
    
    check.names = FALSE,
    stringsAsFactors = FALSE
  )
  
  attr(table_out, "title") <-
    x$Scenario_title[1]
  
  table_out
}


#### 05c.5 Scenario definitions ####

scenario_definitions <- list(
  
  S2 = list(
    title = "Table S2. Outcomes of scenario analysis 1: Uptake of all offered diagnostic tests at 75% (base case 100%)",
    updates = list(
      p_upt_stand_wu = 0.75, # please note > change the fixed value '1' in the decision tree to p_upt_stand_wu
      p_upt_nipt_rpl_under6 = 0.75,
      p_upt_nipt_rpl_over6 = 0.75,
      p_upt_poc = 0.75
    )
  ),
  
  S3 = list(
    title = "Table S3. Outcomes of scenario analysis 2: Uptake of all offered diagnostic tests at 50% (base case 100%)",
    updates = list(
      p_upt_stand_wu = 0.50, # please note > change the fixed value '1' in the decision tree to p_upt_stand_wu
      p_upt_nipt_rpl_under6 = 0.50,
      p_upt_nipt_rpl_over6 = 0.50,
      p_upt_poc = 0.50
    )
  ),
  
  S4 = list(
    title = "Table S4. Outcomes of scenario analysis 3: Restricting GW-NIPT to miscarriages after six weeks of gestation",
    updates = list(
      p_upt_nipt_rpl_under6 = 0
    )
  ),
  
  S5 = list(
    title = "Table S5. Outcomes of scenario analysis 4: Uptake of the genetic test in strategies 2 to 4 at 25% (base case 100%)",
    updates = list(
      p_upt_nipt_rpl_under6 = 0.25,
      p_upt_nipt_rpl_over6 = 0.25,
      p_upt_poc = 0.25
    )
  ),
  
  S6 = list(
    title = "Table S6. Outcomes of scenario analysis 5: Uptake of the genetic test in strategies 2 to 4 at 50% (base case 100%)",
    updates = list(
      p_upt_nipt_rpl_under6 = 0.50,
      p_upt_nipt_rpl_over6 = 0.50,
      p_upt_poc = 0.50
    )
  ),
  
  S7 = list(
    title = "Table S7. Outcomes of scenario analysis 6: Uptake of the genetic test in strategies 2 to 4 at 75% (base case 100%)",
    updates = list(
      p_upt_nipt_rpl_under6 = 0.75,
      p_upt_nipt_rpl_over6 = 0.75,
      p_upt_poc = 0.75
    )
  ),
  
  S8 = list(
    title = "Table S8. Outcomes of scenario analysis 7: Background programme uptake of prenatal GW-NIPT at 0% (base case 67.8%)",
    updates = list(
      p_upt_nipt_screen = 0
    )
  ),
  
  S9 = list(
    title = "Table S9. Outcomes of scenario analysis 8: Background programme uptake of prenatal GW-NIPT at 25% (base case 67.8%)",
    updates = list(
      p_upt_nipt_screen = 0.25
    )
  ),
  
  S10 = list(
    title = "Table S10. Outcomes of scenario analysis 9: Background programme uptake of prenatal GW-NIPT at 50% (base case 67.8%)",
    updates = list(
      p_upt_nipt_screen = 0.50
    )
  ),
  
  S11 = list(
    title = "Table S11. Outcomes of scenario analysis 10: Background programme uptake of prenatal GW-NIPT at 75% (base case 67.8%)",
    updates = list(
      p_upt_nipt_screen = 0.75
    )
  ),
  
  S12 = list(
    title = "Table S12. Outcomes of scenario analysis 11: Background programme uptake of prenatal GW-NIPT at 100% (base case 67.8%)",
    updates = list(
      p_upt_nipt_screen = 1.00
    )
  ),
  
  S13 = list(
    title = "Table S13. Outcomes of scenario analysis 12: Assuming that 25% of fetal structural chromosome abnormalities are inherited from a parent with a balanced rearrangement (base case 10%)",
    updates = list(
      p_karyo_struct_aber = 0.25
    )
  ),
  
  S14 = list(
    title = "Table S14. Outcomes of scenario analysis 13: Assuming that 50% of fetal structural chromosome abnormalities are inherited from a parent with a balanced rearrangement (upper-bound scenario; base case 10%)",
    updates = list(
      p_karyo_struct_aber = 0.50
    )
  )
)


#### 05c.6 Run all scenarios ####

scenario_runs <- lapply(
  names(scenario_definitions),
  function(id) {
    
    definition <- scenario_definitions[[id]]
    
    run_scenario(
      scenario_id = id,
      scenario_title = definition$title,
      updates = definition$updates
    )
  }
)

names(scenario_runs) <- names(
  scenario_definitions
)


#### 05c.7 Create all tables ####

supplementary_scenario_tables <- lapply(
  scenario_runs,
  create_scenario_table
)

table_S2 <- supplementary_scenario_tables$S2
table_S3 <- supplementary_scenario_tables$S3
table_S4 <- supplementary_scenario_tables$S4
table_S5 <- supplementary_scenario_tables$S5
table_S6 <- supplementary_scenario_tables$S6
table_S7 <- supplementary_scenario_tables$S7
table_S8 <- supplementary_scenario_tables$S8
table_S9 <- supplementary_scenario_tables$S9
table_S10 <- supplementary_scenario_tables$S10
table_S11 <- supplementary_scenario_tables$S11
table_S12 <- supplementary_scenario_tables$S12
table_S13 <- supplementary_scenario_tables$S13
table_S14 <- supplementary_scenario_tables$S14

# Quick inspection.
attr(table_S2, "title")
table_S2

attr(table_S14, "title")
table_S14


#### 05c.8 Optional Excel export ####

# Uncomment after checking the tables.

 if (!requireNamespace("openxlsx", quietly = TRUE)) {
   stop("Install `openxlsx` to export the scenario tables.")
 }
 
 openxlsx::write.xlsx(
   supplementary_scenario_tables,
   file = "tables manuscript/05c_scenario_tables_S2-S14_v2.xlsx",
   overwrite = TRUE,
   rowNames = FALSE
 )
