#' Decision model
#'
#' Purpose
#'   Run the RPL screening decision tree for all four strategies, across all
#'   subgroups (gestational age group × RPL etiology category). For each subgroup,
#'   the function evaluates the decision tree, scales outcomes by the subgroup
#'   population size, and aggregates results into strategy-level totals.
#'
#' What this function returns
#'   A list of aggregated outcomes per strategy, including:
#'     - Screening outcomes (diagnosis vs no diagnosis), aggregated by category
#'     - Test-route counts (which pathway was followed), by category
#'     - Karyotyping counts (confirmation, history-based, and “double” karyos)
#'     - Total costs per strategy (including additional karyotyping costs)
#'     - ICER table across strategies (via dampack::calculate_icers)
#'
#' How the model is evaluated
#'   - The decision tree is evaluated using `evaluate_model(tree_name, n_payoffs)`.
#'   - Parameters used inside the decision tree are assigned into the global
#'     environment so `evaluate_model()` can access them.
#'   - A first evaluation with placeholder parameters (from `file.init_tree`) is
#'     used only to:
#'       1) determine the number of paths per strategy, and
#'       2) create correctly-sized outcome tables.
#'   - The tree is then evaluated once per subgroup, with subgroup-specific
#'     probabilities pulled from `cea_input$decision_model_probs`.
#'
#' Inputs
#'   - cea_input: list created by `generate_decision_model_input()`, containing:
#'       * l_all_params          : master parameter list (incl. strategy names)
#'       * decision_model_pop    : subgroup population sizes (rpl_matrix)
#'       * decision_model_probs  : subgroup probability matrix
#'       * name_tree             : OpenTree JSON tree name
#'   - file.init_tree: CSV containing placeholder parameter values used only to
#'     initialize tree evaluation and outcome table sizes.
#'
#' @param cea_input
#'   List with all decision model inputs (population, probabilities, tree name).
#'
#' @param file.init_tree
#'   Path to CSV with placeholder parameters for initializing the tree evaluation
#'   (e.g., "raw-data/parameter setup.csv").
#'
#' @return
#'   A list with outcome data frames and summary objects for all strategies.
#'
#' @export
#' 
decision_model <- function(cea_input, file.init_tree = NULL){ # User defined
  
  # ---------------------------------------------------------------------------
  # Initialize: determine number of analyses and allocate output containers
  # ---------------------------------------------------------------------------
  
  # Placeholder parameter file used only for tree initialization
  df_params_init_tree <- read.csv(file = file.init_tree, sep=";",stringsAsFactors = F)
  
  # Number of subgroup analyses (GA groups × RPL categories)
  n_analyses <- cea_input$l_all_params$n_ga_groups * cea_input$l_all_params$n_rpl_cat
  
  # ---------------------------------------------------------------------------
  # 1) Screening outcomes (diagnosis / no diagnosis)
  #    Stored per subgroup (columns) and later transposed to long-ish format.
  # ---------------------------------------------------------------------------
  
  v_screen_outc           <- c('diagnosis','nodiagnosis')
  df_screen_outc_strat1 <- as.data.frame(matrix(0,nrow = length(v_screen_outc),ncol = n_analyses))
  rownames(df_screen_outc_strat1) <- v_screen_outc
  colnames(df_screen_outc_strat1) <- rownames(cea_input[[c(3)]])
  
  df_screen_outc_strat2 <- df_screen_outc_strat3 <- df_screen_outc_strat4 <- df_screen_outc_strat1
  
  # ---------------------------------------------------------------------------
  # 2) Test-route outcomes (which pathway was followed)
  # ---------------------------------------------------------------------------
  
  v_test_route <- c('screen','screen_wu','wu_karyo','no_test','nipt_wu','wu','nipt','poc','poc_wu')
  df_test_route_outc_strat1 <- as.data.frame(matrix(0,nrow = length(v_test_route),ncol = n_analyses))
  rownames(df_test_route_outc_strat1) <- v_test_route
  colnames(df_test_route_outc_strat1) <- rownames(cea_input[[c(3)]])
  
  df_test_route_outc_strat2 <- df_test_route_outc_strat3 <- df_test_route_outc_strat4 <- df_test_route_outc_strat1
  
  # ---------------------------------------------------------------------------
  # 3) Karyotyping counts
  #    - karyo_conf: karyotyping to confirm carriership after GW-NIPT finding in RPL care
  #      (karyos after abnormal GW-NIPT in screening program are NOT included)
  #    - karyo_count: karyotyping triggered by medical/family history in standard RPL care
  #    - double_karyo: identifies overlap between the two (to avoid double counting)
  # ---------------------------------------------------------------------------
  
  v_karyo_conf <- c('karyo_yes','karyo_no')
  df_karyo_conf_outc_strat1 <- as.data.frame(matrix(0,nrow = length(v_karyo_conf),ncol = n_analyses))
  rownames(df_karyo_conf_outc_strat1) <- v_karyo_conf
  colnames(df_karyo_conf_outc_strat1) <- rownames(cea_input[[c(3)]])
  df_karyo_conf_outc_strat4 <- df_karyo_conf_outc_strat3 <- df_karyo_conf_outc_strat2 <- df_karyo_conf_outc_strat1
  
  v_karyo_count <- c('karyo_1','karyo_0')
  df_karyo_count_outc_strat1 <- as.data.frame(matrix(0,nrow = length(v_karyo_conf),ncol = n_analyses))
  rownames(df_karyo_count_outc_strat1) <- v_karyo_count
  colnames(df_karyo_count_outc_strat1) <- rownames(cea_input[[c(3)]])
  df_karyo_count_outc_strat4 <- df_karyo_count_outc_strat3 <- df_karyo_count_outc_strat2 <- df_karyo_count_outc_strat1
  
  v_karyo_double <- c('double_karyo')
  df_karyo_double_strat1 <- as.data.frame(matrix(0,nrow = n_analyses, ncol = length(v_karyo_double)))
  colnames(df_karyo_double_strat1) <- v_karyo_double
  rownames(df_karyo_double_strat1) <- rownames(cea_input[[c(3)]])
  df_karyo_double_strat4 <- df_karyo_double_strat3 <- df_karyo_double_strat2 <- df_karyo_double_strat1
  
  # ---------------------------------------------------------------------------
  # 4) Costs per subgroup (later summed to strategy totals)
  # ---------------------------------------------------------------------------
  
  df_costs_strat1 <- as.data.frame(matrix(0,nrow=n_analyses))
  rownames(df_costs_strat1) <- rownames(cea_input[[c(3)]])
  colnames(df_costs_strat1) <- 'tt_costs'
  df_costs_strat2 <- df_costs_strat3 <- df_costs_strat4 <- df_costs_strat1
  
  # ---------------------------------------------------------------------------
  # Tree “warm start”: evaluate once using placeholder parameters
  #   Purpose: obtain number of paths per strategy and pre-allocate tables.
  # ---------------------------------------------------------------------------
  
  v_1 <- colnames(df_params_init_tree)
  v_2 <- as.numeric(df_params_init_tree[1,])
  sapply(1:length(v_1),function(i) assign(v_1[i],v_2[i],envir = globalenv())) # store parameters in global environment to be accessible for evaluate_model function
  
  tree_outc <- evaluate_model(cea_input$name_tree,n_payoffs = 5)
  
  
  # tree_outc structure per strategy (as documented in code):
  #   [,1] path id
  #   [,2] path probability
  #   [,3] payoff1: diagnosis / no diagnosis
  #   [,4] payoff2: test route
  #   [,5] payoff3: karyo confirmation indicator
  #   [,6] payoff4: history-based karyo indicator
  #   [,7] payoff5: costs
  
  # Temporary per-path outcome tables (used inside subgroup loop)
  v_tree_outc_names <- c('diagnosis','test_route','karyo_conf','karyo_count','costs','n_cases')
  n_col_outc <- length(v_tree_outc_names)
  
  n_paths_strat1 <- length(tree_outc[[c(1,1)]])
  n_paths_strat2 <- length(tree_outc[[c(2,1)]])
  n_paths_strat3 <- length(tree_outc[[c(3,1)]])
  n_paths_strat4 <- length(tree_outc[[c(4,1)]])
  
  df_outcomes_strat1 <- as.data.frame(matrix(0,nrow=n_paths_strat1,ncol=n_col_outc))
  df_outcomes_strat2 <- as.data.frame(matrix(0,nrow=n_paths_strat2,ncol=n_col_outc))
  df_outcomes_strat3 <- as.data.frame(matrix(0,nrow=n_paths_strat3,ncol=n_col_outc))
  df_outcomes_strat4 <- as.data.frame(matrix(0,nrow=n_paths_strat4,ncol=n_col_outc))
  
  colnames(df_outcomes_strat1)  <- v_tree_outc_names
  colnames(df_outcomes_strat2)  <- v_tree_outc_names
  colnames(df_outcomes_strat3)  <- v_tree_outc_names
  colnames(df_outcomes_strat4)  <- v_tree_outc_names
  
  # Populate per-path payoff “labels” (these do not depend on subgroup)
  df_outcomes_strat1[,1] <- tree_outc[[c(1,3)]]
  df_outcomes_strat1[,2] <- tree_outc[[c(1,4)]]
  df_outcomes_strat1[,3] <- tree_outc[[c(1,5)]]
  df_outcomes_strat1[,4] <- tree_outc[[c(1,6)]]
  df_outcomes_strat1[,5] <- tree_outc[[c(1,7)]]
  
  df_outcomes_strat2[,1] <- tree_outc[[c(2,3)]]
  df_outcomes_strat2[,2] <- tree_outc[[c(2,4)]]
  df_outcomes_strat2[,3] <- tree_outc[[c(2,5)]]
  df_outcomes_strat2[,4] <- tree_outc[[c(2,6)]]
  df_outcomes_strat2[,5] <- tree_outc[[c(2,7)]]
  
  df_outcomes_strat3[,1] <- tree_outc[[c(3,3)]]
  df_outcomes_strat3[,2] <- tree_outc[[c(3,4)]]
  df_outcomes_strat3[,3] <- tree_outc[[c(3,5)]]
  df_outcomes_strat3[,4] <- tree_outc[[c(3,6)]]
  df_outcomes_strat3[,5] <- tree_outc[[c(3,7)]]
  
  df_outcomes_strat4[,1] <- tree_outc[[c(4,3)]]
  df_outcomes_strat4[,2] <- tree_outc[[c(4,4)]]
  df_outcomes_strat4[,3] <- tree_outc[[c(4,5)]]
  df_outcomes_strat4[,4] <- tree_outc[[c(4,6)]]
  df_outcomes_strat4[,5] <- tree_outc[[c(4,7)]]
  
  # ---------------------------------------------------------------------------
  # Main evaluation loop: run decision tree once per subgroup (n_analyses)
  # ---------------------------------------------------------------------------
  
  df_probs <- cea_input[[c(3)]]
  
  # Expose cost parameters to evaluate_model() via global environment
  v_cost_names <- c('c_couns_clin_gen_complex','c_karyo','c_nipt','c_wu','c_poc')
  v_cost_values <- c(
    cea_input$l_all_params$c_couns_clin_gen_complex,
    cea_input$l_all_params$c_karyo,
    cea_input$l_all_params$c_nipt,
    cea_input$l_all_params$c_wu,
    cea_input$l_all_params$c_poc
  )
  sapply(1:length(v_cost_names),function(i) assign(v_cost_names[i],v_cost_values[i],envir = globalenv()))
  
  # Parameter names used by the tree; values are updated per subgroup
  v_param_names_i <- c(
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
  
  # Subgroup population sizes (vectorized from rpl_matrix)
  v_pop_cea <- as.data.frame(as.vector(cea_input$decision_model_pop$rpl_matrix))
  
  diagnostic_totals <- matrix(
    0, nrow = 4, ncol = 5,
    dimnames = list(
      cea_input$l_all_params$v_names_str,
      c(
        "chrom_identified", "nonchrom_identified", "both_identified",
        "any_identified", "structural_identified"
      )
    )
  )
  
  # Evaluate the decision tree for each subgroup (GA × etiology)
  for(i in 1:n_analyses){
    
    # Subgroup-specific probability values
    v_param_values_i <- c(
      df_probs[i,"p_upt_stand_wu"],df_probs[i,"p_upt_par_karyo_stand_wu"],df_probs[i,"p_upt_nipt_rpl"],
      df_probs[i,"p_upt_nipt_screen"],df_probs[i,"p_nipt_sens"],df_probs[i,"p_nipt_success"],
      df_probs[i,"p_diag_wu"],df_probs[i,"p_diag_wu_karyo"],df_probs[i,"p_diag_wu_nipt"],
      df_probs[i,"p_upt_poc"],df_probs[i,"p_poc_success"],df_probs[i,"p_poc_sens"],df_probs[i,"p_karyo_sens"]
    )
    
    # Expose subgroup-specific parameters to evaluate_model()
    sapply(1:length(v_param_values_i),function(i) assign(v_param_names_i[i],v_param_values_i[i],envir = globalenv()))     
    
    # Evaluate tree and obtain path probabilities and payoffs for this subgroup
    decision_model_outc <- evaluate_model(cea_input$name_tree, n_payoffs = 5)
    
    # Convert path probabilities to case counts (path_prob × subgroup population)
    df_outcomes_strat1[,6] <- decision_model_outc[[c(1,2)]] * v_pop_cea[i,1] 
    df_outcomes_strat2[,6] <- decision_model_outc[[c(2,2)]] * v_pop_cea[i,1] 
    df_outcomes_strat3[,6] <- decision_model_outc[[c(3,2)]] * v_pop_cea[i,1] 
    df_outcomes_strat4[,6] <- decision_model_outc[[c(4,2)]] * v_pop_cea[i,1] 
    
    # Ensure karyo_conf is treated consistently as a 2-level factor (1/2)
    df_outcomes_strat1$karyo_conf <- factor(df_outcomes_strat1$karyo_conf, levels = c(1, 2))
    df_outcomes_strat2$karyo_conf <- factor(df_outcomes_strat2$karyo_conf, levels = c(1, 2))
    df_outcomes_strat3$karyo_conf <- factor(df_outcomes_strat3$karyo_conf, levels = c(1, 2))
    df_outcomes_strat4$karyo_conf <- factor(df_outcomes_strat4$karyo_conf, levels = c(1, 2))
    
    subgroup <- rownames(df_probs)[i]
    structural <- startsWith(subgroup, "Unbalanced Structural Aberrations")
    
    p_nonchrom <- df_probs$p_diag_wu[i]
    p_karyo <- if (structural) {
      cea_input$l_all_params$p_karyo_struct_aber *
        cea_input$l_all_params$p_karyo_sens
    } else {
      0
    }
    p_any_workup_karyo <- df_probs$p_diag_wu_karyo[i]
    
    path_tables <- list(
      df_outcomes_strat1, df_outcomes_strat2,
      df_outcomes_strat3, df_outcomes_strat4
    )
    
    for (strategy_index in seq_along(path_tables)) {
      paths <- path_tables[[strategy_index]]
      diagnosed <- paths$diagnosis == po_diag
      
      # A positive genetic result has already identified a chromosomal cause.
      genetic_positive <- diagnosed & (
        paths$karyo_conf == 1 | paths$test_route == po_screen
      )
      
      # On the remaining karyotyping paths, the diagnosis can be
      # chromosomal, non-chromosomal, or both.
      workup_with_karyo <- diagnosed & !genetic_positive &
        paths$karyo_count == 1
      
      chrom <- sum(paths$n_cases[genetic_positive])
      both <- 0
      
      # Routine GW-NIPT can identify a chromosomal cause while the
      # standard work-up identifies a coexisting non-chromosomal cause.
      if (strategy_index == 2L) {
        parallel_workup <- genetic_positive & paths$test_route == po_nipt_wu
        both <- sum(paths$n_cases[parallel_workup]) * p_nonchrom
      }
      
      if (p_any_workup_karyo > 0) {
        diagnosed_on_path <- sum(paths$n_cases[workup_with_karyo])
        chrom <- chrom + diagnosed_on_path * p_karyo / p_any_workup_karyo
        both <- both +
          diagnosed_on_path * p_nonchrom * p_karyo / p_any_workup_karyo
      }
      
      any_diagnosis <- sum(paths$n_cases[diagnosed])
      nonchrom <- any_diagnosis - chrom + both
      
      diagnostic_totals[strategy_index, ] <-
        diagnostic_totals[strategy_index, ] +
        c(chrom, nonchrom, both, any_diagnosis, chrom * structural)
    }
    
    # -------------------------------------------------------------------------
    # Aggregate and store subgroup outcomes
    # -------------------------------------------------------------------------
    
    # Screening outcomes (diagnosis vs no diagnosis)
    outc1_strat1 <- df_outcomes_strat1 %>% group_by(diagnosis) %>% summarize(n = sum(n_cases)) 
    df_screen_outc_strat1[,i] <- outc1_strat1[,2] 
    
    outc1_strat2 <- df_outcomes_strat2 %>% group_by(diagnosis) %>% summarize(n = sum(n_cases)) 
    df_screen_outc_strat2[,i] <- outc1_strat2[,2]
    
    outc1_strat3 <- df_outcomes_strat3 %>% group_by(diagnosis) %>% summarize(n = sum(n_cases)) 
    df_screen_outc_strat3[,i] <- outc1_strat3[,2]
    
    outc1_strat4 <- df_outcomes_strat4 %>% group_by(diagnosis) %>% summarize(n = sum(n_cases)) 
    df_screen_outc_strat4[,i] <- outc1_strat4[,2]
    
    # Test routes (subset routes to those applicable per strategy)
    outc2_strat1 <- df_outcomes_strat1 %>% group_by(test_route) %>% summarize(n = sum(n_cases))
    df_test_route_outc_strat1[c('screen','screen_wu','wu_karyo','no_test','wu'),i] <- outc2_strat1[,2] # sub selection as not all test routes are applicable for this strategy
    
    outc2_strat2 <- df_outcomes_strat2 %>% group_by(test_route) %>% summarize(n = sum(n_cases))
    df_test_route_outc_strat2[c('screen','screen_wu','wu_karyo','no_test','nipt_wu','wu'),i] <- outc2_strat2[,2] # sub selection..
    
    outc2_strat3 <- df_outcomes_strat3 %>% group_by(test_route) %>% summarize(n = sum(n_cases))
    df_test_route_outc_strat3[c('screen','screen_wu','wu_karyo','no_test','nipt_wu','wu','nipt'),i] <- outc2_strat3[,2]
    
    outc2_strat4 <- df_outcomes_strat4 %>% group_by(test_route) %>% summarize(n = sum(n_cases))
    df_test_route_outc_strat4[c('screen','screen_wu','wu_karyo','no_test','wu','poc','poc_wu'),i] <- outc2_strat4[,2]
    
    
    # Karyotyping to confirm carriership (ensure both levels present)
    outc3_strat1 <- df_outcomes_strat1 %>% 
      group_by(karyo_conf) %>%
      summarize(n = sum(n_cases), .groups = "drop") %>%
      tidyr::complete(karyo_conf = factor(c(1, 2), levels = c(1, 2)), fill = list(n = 0)) %>%
      arrange(karyo_conf)
    df_karyo_conf_outc_strat1[, i] <- outc3_strat1$n
    
    outc3_strat2 <- df_outcomes_strat2 %>% group_by(karyo_conf) %>% summarize(n = sum(n_cases))
    df_karyo_conf_outc_strat2[,i] <- outc3_strat2[,2] 
    
    outc3_strat3 <- df_outcomes_strat3 %>% group_by(karyo_conf) %>% summarize(n = sum(n_cases))
    df_karyo_conf_outc_strat3[,i] <- outc3_strat3[,2]
    
    outc3_strat4 <- df_outcomes_strat4 %>% group_by(karyo_conf) %>% summarize(n = sum(n_cases))
    df_karyo_conf_outc_strat4[,i] <- outc3_strat4[,2]
    
    
    # History-based karyotyping counts
    outc3_strat1 <- df_outcomes_strat1 %>% group_by(karyo_count) %>% summarize(n = sum(n_cases))
    df_karyo_count_outc_strat1[,i] <- outc3_strat1[,2] 
    
    outc3_strat2 <- df_outcomes_strat2 %>% group_by(karyo_count) %>% summarize(n = sum(n_cases))
    df_karyo_count_outc_strat2[,i] <- outc3_strat2[,2] 
    
    outc3_strat3 <- df_outcomes_strat3 %>% group_by(karyo_count) %>% summarize(n = sum(n_cases))
    df_karyo_count_outc_strat3[,i] <- outc3_strat3[,2]
    
    outc3_strat4 <- df_outcomes_strat4 %>% group_by(karyo_count) %>% summarize(n = sum(n_cases))
    df_karyo_count_outc_strat4[,i] <- outc3_strat4[,2]
    
    # Double-counting (cases that trigger both karyo_conf and karyo_count)
    df_karyo_double_strat1[i,1] = sum(df_outcomes_strat1$n_cases[df_outcomes_strat1$karyo_conf == 1 & df_outcomes_strat1$karyo_count == 1])
    df_karyo_double_strat2[i,1] = sum(df_outcomes_strat2$n_cases[df_outcomes_strat2$karyo_conf == 1 & df_outcomes_strat2$karyo_count == 1])
    df_karyo_double_strat3[i,1] = sum(df_outcomes_strat3$n_cases[df_outcomes_strat3$karyo_conf == 1 & df_outcomes_strat3$karyo_count == 1])
    df_karyo_double_strat4[i,1] = sum(df_outcomes_strat4$n_cases[df_outcomes_strat4$karyo_conf == 1 & df_outcomes_strat4$karyo_count == 1])
    
    # Costs: sum over paths (n_cases × payoff_costs)
    df_costs_strat1[i,1] <- t(df_outcomes_strat1[,'n_cases']) %*% decision_model_outc[[c(1,7)]]
    df_costs_strat2[i,1] <- t(df_outcomes_strat2[,'n_cases']) %*% decision_model_outc[[c(2,7)]]
    df_costs_strat3[i,1] <- t(df_outcomes_strat3[,'n_cases']) %*% decision_model_outc[[c(3,7)]]
    df_costs_strat4[i,1] <- t(df_outcomes_strat4[,'n_cases']) %*% decision_model_outc[[c(4,7)]]
    
  }
  
  # ---------------------------------------------------------------------------
  # Reshape: transpose subgroup outcome matrices to data frames (rows=subgroups)
  # ---------------------------------------------------------------------------
  
  df_screen_outc_strat1 <- as.data.frame(t(df_screen_outc_strat1))
  df_screen_outc_strat2 <- as.data.frame(t(df_screen_outc_strat2))
  df_screen_outc_strat3 <- as.data.frame(t(df_screen_outc_strat3))
  df_screen_outc_strat4 <- as.data.frame(t(df_screen_outc_strat4))
  
  df_test_route_outc_strat1 <- as.data.frame(t(df_test_route_outc_strat1))
  df_test_route_outc_strat2 <- as.data.frame(t(df_test_route_outc_strat2))
  df_test_route_outc_strat3 <- as.data.frame(t(df_test_route_outc_strat3))
  df_test_route_outc_strat4 <- as.data.frame(t(df_test_route_outc_strat4))
  
  df_karyo_conf_outc_strat1 <- as.data.frame(t(df_karyo_conf_outc_strat1))
  df_karyo_conf_outc_strat2 <- as.data.frame(t(df_karyo_conf_outc_strat2))
  df_karyo_conf_outc_strat3 <- as.data.frame(t(df_karyo_conf_outc_strat3))
  df_karyo_conf_outc_strat4 <- as.data.frame(t(df_karyo_conf_outc_strat4))
  
  df_karyo_count_outc_strat1 <- as.data.frame(t(df_karyo_count_outc_strat1))
  df_karyo_count_outc_strat2 <- as.data.frame(t(df_karyo_count_outc_strat2))
  df_karyo_count_outc_strat3 <- as.data.frame(t(df_karyo_count_outc_strat3))
  df_karyo_count_outc_strat4 <- as.data.frame(t(df_karyo_count_outc_strat4))
  
  # Combine karyotyping outputs into one table per strategy
  df_karyo_total_strat1 <- cbind(df_karyo_conf_outc_strat1, df_karyo_count_outc_strat1, df_karyo_double_strat1)
  df_karyo_total_strat2 <- cbind(df_karyo_conf_outc_strat2, df_karyo_count_outc_strat2, df_karyo_double_strat2)
  df_karyo_total_strat3 <- cbind(df_karyo_conf_outc_strat3, df_karyo_count_outc_strat3, df_karyo_double_strat3)
  df_karyo_total_strat4 <- cbind(df_karyo_conf_outc_strat4, df_karyo_count_outc_strat4, df_karyo_double_strat4)
  
  # ---------------------------------------------------------------------------
  # Add etiology category labels to allow aggregation over RPL categories
  # ---------------------------------------------------------------------------
  
  v_cat_names <-rep(cea_input$l_all_params$v_rpl_cat,times=cea_input$l_all_params$n_ga_groups)
  df_screen_outc_strat1$cat = df_screen_outc_strat2$cat = df_screen_outc_strat3$cat = df_screen_outc_strat4$cat <- v_cat_names
  df_karyo_total_strat1$cat = df_karyo_total_strat2$cat = df_karyo_total_strat3$cat = df_karyo_total_strat4$cat <- v_cat_names
  
  # Aggregate screening outcomes by etiology category
  df_screen_outc_tt_strat1 <- df_screen_outc_strat1 %>% group_by(cat) %>% summarize_all(sum)
  df_screen_outc_tt_strat2 <- df_screen_outc_strat2 %>% group_by(cat) %>% summarize_all(sum)
  df_screen_outc_tt_strat3 <- df_screen_outc_strat3 %>% group_by(cat) %>% summarize_all(sum)
  df_screen_outc_tt_strat4 <- df_screen_outc_strat4 %>% group_by(cat) %>% summarize_all(sum)
  
  # ---------------------------------------------------------------------------
  # Strategy-level karyotyping totals (with adjustments for double counting)
  # ---------------------------------------------------------------------------
  structural1 <- startsWith(
    df_karyo_total_strat1$cat, "Unbalanced Structural Aberrations"
  )
  structural2 <- startsWith(
    df_karyo_total_strat2$cat, "Unbalanced Structural Aberrations"
  )
  structural3 <- startsWith(
    df_karyo_total_strat3$cat, "Unbalanced Structural Aberrations"
  )
  structural4 <- startsWith(
    df_karyo_total_strat4$cat, "Unbalanced Structural Aberrations"
  )
  
  n_karyo_strat1 <- sum(df_karyo_total_strat1$karyo_1) +
    sum(df_karyo_total_strat1$karyo_yes[structural1])
  
  n_karyo_strat2 <- sum(df_karyo_total_strat2$karyo_1) +
    sum(df_karyo_total_strat2$karyo_yes[structural2]) -
    sum(df_karyo_total_strat2$double_karyo[structural2])
  
  n_karyo_strat3 <- sum(df_karyo_total_strat3$karyo_1) +
    sum(df_karyo_total_strat3$karyo_yes[structural3]) -
    sum(df_karyo_total_strat3$double_karyo[structural3])
  
  n_karyo_strat4 <- sum(df_karyo_total_strat4$karyo_1) +
    sum(df_karyo_total_strat4$karyo_yes[structural4]) -
    sum(df_karyo_total_strat4$double_karyo[structural4])
  
  karyo = as.data.frame(c(n_karyo_strat1,n_karyo_strat2,n_karyo_strat3,n_karyo_strat4))
  colnames(karyo) = c('n_karyo')
  rownames(karyo) = cea_input$l_all_params$v_names_str
  
  # ---------------------------------------------------------------------------
  # Number of cases with counseling by clinical geneticist
  # ---------------------------------------------------------------------------
  
  n_strat1_sa_couns <- diagnostic_totals[1, "structural_identified"]
  n_strat2_sa_couns <- diagnostic_totals[2, "structural_identified"]
  n_strat3_sa_couns <- diagnostic_totals[3, "structural_identified"]
  n_strat4_sa_couns <- diagnostic_totals[4, "structural_identified"]
  
  
  # ---------------------------------------------------------------------------
  # Total costs per strategy (tree costs + additional karyotyping costs)
  # ---------------------------------------------------------------------------
  
  df_costs_tt_strat1 = as.data.frame(sum(df_costs_strat1) + n_karyo_strat1*c_karyo + n_strat1_sa_couns*c_couns_clin_gen_complex)
  df_costs_tt_strat2 = as.data.frame( sum(df_costs_strat2) + n_karyo_strat2*c_karyo + n_strat2_sa_couns*c_couns_clin_gen_complex)
  df_costs_tt_strat3 = as.data.frame(sum(df_costs_strat3) + n_karyo_strat3*c_karyo + n_strat3_sa_couns*c_couns_clin_gen_complex)
  df_costs_tt_strat4 = as.data.frame(sum(df_costs_strat4) + n_karyo_strat4*c_karyo + n_strat4_sa_couns*c_couns_clin_gen_complex)
  
  colnames(df_costs_tt_strat1) <- "tt_costs_strat1"
  colnames(df_costs_tt_strat2) <- "tt_costs_strat2"
  colnames(df_costs_tt_strat3) <- "tt_costs_strat3"
  colnames(df_costs_tt_strat4) <- "tt_costs_strat4"
  
  # ---------------------------------------------------------------------------
  # Effectiveness definition + ICERs
  #   Effect = total number of diagnoses (summed over categories)
  # ---------------------------------------------------------------------------
  
  eff_strat1 <- sum(
    df_screen_outc_tt_strat1$diagnosis,
    na.rm = TRUE
  )
  
  eff_strat2 <- sum(
    df_screen_outc_tt_strat2$diagnosis,
    na.rm = TRUE
  )
  
  eff_strat3 <- sum(
    df_screen_outc_tt_strat3$diagnosis,
    na.rm = TRUE
  )
  
  eff_strat4 <- sum(
    df_screen_outc_tt_strat4$diagnosis,
    na.rm = TRUE
  )
  
  cost = c(df_costs_tt_strat1[1,1],df_costs_tt_strat2[1,1],df_costs_tt_strat3[1,1],df_costs_tt_strat4[1,1])
  effect = c(eff_strat1,eff_strat2,eff_strat3,eff_strat4)
  
  strategies = cea_input$l_all_params$v_names_str      # https://cran.r-project.org/web/packages/dampack/vignettes/basic_cea.html
  
  df_cea_icer <- calculate_icers(
    cost = cost,    
    effect     = effect,
    strategies = strategies
  )
  
  # ---------------------------------------------------------------------------
  # Return all strategy outputs in one list
  # ---------------------------------------------------------------------------
  
  return(list(
    diagnostic_summary = data.frame(
      Strategy = rownames(diagnostic_totals),
      diagnostic_totals,
      row.names = NULL
    ),
    
    df_screen_outc_tt_strat1 = df_screen_outc_tt_strat1, 
    df_screen_outc_tt_strat2 = df_screen_outc_tt_strat2, 
    df_screen_outc_tt_strat3 = df_screen_outc_tt_strat3, 
    df_screen_outc_tt_strat4 = df_screen_outc_tt_strat4,
    
    df_test_route_outc_strat1 = df_test_route_outc_strat1,
    df_test_route_outc_strat2 = df_test_route_outc_strat2,
    df_test_route_outc_strat3 = df_test_route_outc_strat3,
    df_test_route_outc_strat4 = df_test_route_outc_strat4,
    
    df_karyo_total_strat1 = df_karyo_total_strat1,
    df_karyo_total_strat2 = df_karyo_total_strat2,
    df_karyo_total_strat3 = df_karyo_total_strat3,
    df_karyo_total_strat4 = df_karyo_total_strat4,
    
    costs_strat1 = df_costs_tt_strat1,
    costs_strat2 = df_costs_tt_strat2,
    costs_strat3 = df_costs_tt_strat3,
    costs_strat4 = df_costs_tt_strat4,
    
    karyo = karyo,
    df_cea_icer = df_cea_icer
  ))
}


