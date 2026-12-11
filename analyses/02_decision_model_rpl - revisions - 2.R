################################################################################
# Decision tree run script
#
# Purpose
#   Run the decision tree model, extract CEA outputs, generate Table 2 for the
#   manuscript, create the main CEA plot, and export detailed strategy results.
#
# Credits
#   Original authors:
#     - Fernando Alarid-Escudero, PhD (<fernando.alarid@cide.edu>)
#     - Eline Krijkamp, MS
#     - Petros Pechlivanoglou, PhD
#     - Hawre Jalal, MD, PhD
#     - Eva A. Enns, PhD
#
#   Adapted for GW-NIPT in RPL diagnostics by:
#     - Lisanne van Prooyen Schuurman
#
# Code framework
#   Structure follows the DARTH framework:
#   https://github.com/DARTH-git/Decision-Modeling-Framework
################################################################################

# rm(list = ls()) # Optional: clear the workspace for a clean run

#### 02.1 Load packages and functions ####
# No additional packages or custom functions are required in this section.

#### 02.2 Run DT ####
# Run the decision model and store the full output list
l_out_dm <- decision_model(cea_input = cea_input, file.init_tree = "raw-data/parameter setup.csv")

# Reorder ICER/CEA output to match the strategy order defined in cea_input
ordered_df_icer <- l_out_dm$df_cea_icer[
  match(cea_input$l_all_params$v_names_str, l_out_dm$df_cea_icer$Strategy), 
]

# ------------------------------------------------------------------------------
# Combined manuscript table: descriptive and incremental outcomes
#   - Clinical outcomes are shown as n (% of 5,049 RPL cases).
#   - Economic outcomes are shown as rounded monetary values.
#   - Sequential incremental outcomes are appended below the descriptive rows.
# ------------------------------------------------------------------------------

# Fixed modeled RPL cohort denominator used for percentages in the manuscript.
# Update this value if the modeled cohort size changes in a future analysis.
n_rpl_table <- 5049

# Shared publication-facing strategy labels
v_cols_table <- c(
  "Standard work-up (current practice)",
  "Standard work-up incl. routine GW-NIPT",
  "First tier GW-NIPT",
  "First tier POC"
)

# Descriptive outcome row labels
v_rows_descriptive <- c(
  "Chromosomal cause of miscarriage detected, n (% of 5,049)",
  "Non-chromosomal cause of miscarriage detected, n (% of 5,049)",
  "Total diagnosed cases, n (% of 5,049)",
  "RPL cases with parental karyotyping, n (% of 5,049)",
  "Total cost of RPL care (€)",
  "Cost per RPL case (€)",
  "Cost per diagnosed RPL case (€)"
)

# Incremental outcome row labels
v_rows_incremental <- c(
  "Dominance status",
  "Incremental cost (€)",
  "Incremental diagnosed RPL cases",
  "Incremental cost per additional diagnosed RPL case (€)"
)

# ------------------------------------------------------------------------------
# Calculate descriptive outcomes
# ------------------------------------------------------------------------------

chromosomal_categories <- c(
  "Chromosomal",
  "Sex chromosomal",
  "Unbalanced Structural Aberrations"
)

chromosomal_diagnoses <- c(
  sum(
    l_out_dm$df_screen_outc_tt_strat1$diagnosis[
      l_out_dm$df_screen_outc_tt_strat1$cat %in% chromosomal_categories
    ],
    na.rm = TRUE
  ),
  sum(
    l_out_dm$df_screen_outc_tt_strat2$diagnosis[
      l_out_dm$df_screen_outc_tt_strat2$cat %in% chromosomal_categories
    ],
    na.rm = TRUE
  ),
  sum(
    l_out_dm$df_screen_outc_tt_strat3$diagnosis[
      l_out_dm$df_screen_outc_tt_strat3$cat %in% chromosomal_categories
    ],
    na.rm = TRUE
  ),
  sum(
    l_out_dm$df_screen_outc_tt_strat4$diagnosis[
      l_out_dm$df_screen_outc_tt_strat4$cat %in% chromosomal_categories
    ],
    na.rm = TRUE
  )
)

non_chromosomal_diagnoses <- c(
  sum(
    l_out_dm$df_screen_outc_tt_strat1$diagnosis[
      l_out_dm$df_screen_outc_tt_strat1$cat == "Non-chromosomal"
    ],
    na.rm = TRUE
  ),
  sum(
    l_out_dm$df_screen_outc_tt_strat2$diagnosis[
      l_out_dm$df_screen_outc_tt_strat2$cat == "Non-chromosomal"
    ],
    na.rm = TRUE
  ),
  sum(
    l_out_dm$df_screen_outc_tt_strat3$diagnosis[
      l_out_dm$df_screen_outc_tt_strat3$cat == "Non-chromosomal"
    ],
    na.rm = TRUE
  ),
  sum(
    l_out_dm$df_screen_outc_tt_strat4$diagnosis[
      l_out_dm$df_screen_outc_tt_strat4$cat == "Non-chromosomal"
    ],
    na.rm = TRUE
  )
)

total_diagnosed <- ordered_df_icer$Effect

parental_karyotyping <- as.numeric(
  l_out_dm$karyo[
    cea_input$l_all_params$v_names_str,
    "n_karyo"
  ]
)

total_costs <- ordered_df_icer$Cost
cost_per_rpl_case <- total_costs / cea_input$decision_model_pop$num_rpl
cost_per_diagnosed_case <- total_costs / total_diagnosed

# ------------------------------------------------------------------------------
# Formatting helpers
# ------------------------------------------------------------------------------

# Format clinical outcomes as n (percentage of the modeled cohort).
format_n_percent <- function(x, denominator = n_rpl_table, digits = 1) {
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
      digits = digits
    ),
    "%)"
  )
}

# Format monetary or incremental numeric outcomes.
format_table_number <- function(x, digits = 0) {
  ifelse(
    is.na(x) | !is.finite(x),
    "—",
    format(
      round(x, digits),
      big.mark = ",",
      scientific = FALSE,
      trim = TRUE,
      nsmall = digits
    )
  )
}

# ------------------------------------------------------------------------------
# Build descriptive section
# ------------------------------------------------------------------------------

table_descriptive <- as.data.frame(
  matrix(
    "—",
    nrow = length(v_rows_descriptive),
    ncol = length(v_cols_table)
  ),
  stringsAsFactors = FALSE
)

rownames(table_descriptive) <- v_rows_descriptive
colnames(table_descriptive) <- v_cols_table

table_descriptive[
  "Chromosomal cause of miscarriage detected, n (% of 5,049)",
] <- format_n_percent(chromosomal_diagnoses)

table_descriptive[
  "Non-chromosomal cause of miscarriage detected, n (% of 5,049)",
] <- format_n_percent(non_chromosomal_diagnoses)

table_descriptive[
  "Total diagnosed cases, n (% of 5,049)",
] <- format_n_percent(total_diagnosed)

table_descriptive[
  "RPL cases with parental karyotyping, n (% of 5,049)",
] <- format_n_percent(parental_karyotyping)

table_descriptive["Total cost of RPL care (€)", ] <-
  format_table_number(total_costs, digits = 0)

table_descriptive["Cost per RPL case (€)", ] <-
  format_table_number(cost_per_rpl_case, digits = 0)

table_descriptive["Cost per diagnosed RPL case (€)", ] <-
  format_table_number(cost_per_diagnosed_case, digits = 0)

# ------------------------------------------------------------------------------
# Build sequential incremental section
# ------------------------------------------------------------------------------

table_incremental <- as.data.frame(
  matrix(
    "—",
    nrow = length(v_rows_incremental),
    ncol = length(v_cols_table)
  ),
  stringsAsFactors = FALSE
)

rownames(table_incremental) <- v_rows_incremental
colnames(table_incremental) <- v_cols_table

# Publication-friendly dominance labels while retaining unrecognized labels.
status_incremental <- as.character(ordered_df_icer$Status)
status_incremental[
  is.na(status_incremental) | status_incremental == ""
] <- "Reference strategy"
status_incremental[
  grepl("^reference$", status_incremental, ignore.case = TRUE)
] <- "Reference strategy"
status_incremental[
  grepl(
    "non[- ]?dominated|not dominated|frontier",
    status_incremental,
    ignore.case = TRUE
  )
] <- "Efficiency frontier"
status_incremental[
  grepl("extended", status_incremental, ignore.case = TRUE)
] <- "Extendedly dominated"
status_incremental[
  grepl("dominated", status_incremental, ignore.case = TRUE) &
    !grepl("extended", status_incremental, ignore.case = TRUE) &
    !grepl(
      "non[- ]?dominated|not dominated",
      status_incremental,
      ignore.case = TRUE
    )
] <- "Strictly dominated"

table_incremental["Dominance status", ] <- status_incremental

table_incremental["Incremental cost (€)", ] <-
  format_table_number(ordered_df_icer$Inc_Cost, digits = 0)

table_incremental["Incremental diagnosed RPL cases", ] <-
  format_table_number(ordered_df_icer$Inc_Effect, digits = 1)

table_incremental[
  "Incremental cost per additional diagnosed RPL case (€)",
] <- format_table_number(ordered_df_icer$ICER, digits = 0)

# Sequential incremental outcomes are not reported for dominated strategies.
dominated_columns <- grepl(
  "dominated",
  status_incremental,
  ignore.case = TRUE
)

table_incremental[
  c(
    "Incremental cost (€)",
    "Incremental diagnosed RPL cases",
    "Incremental cost per additional diagnosed RPL case (€)"
  ),
  dominated_columns
] <- "—"

# ------------------------------------------------------------------------------
# Combine both sections into one manuscript table with section headers
# ------------------------------------------------------------------------------

section_clinical <- as.data.frame(
  matrix("", nrow = 1, ncol = ncol(table_descriptive)),
  stringsAsFactors = FALSE
)
colnames(section_clinical) <- colnames(table_descriptive)
rownames(section_clinical) <- "Clinical outcomes (n, % of 5,049)"

section_economic <- as.data.frame(
  matrix("", nrow = 1, ncol = ncol(table_descriptive)),
  stringsAsFactors = FALSE
)
colnames(section_economic) <- colnames(table_descriptive)
rownames(section_economic) <- "Economic outcomes"

section_incremental <- as.data.frame(
  matrix("", nrow = 1, ncol = ncol(table_descriptive)),
  stringsAsFactors = FALSE
)
colnames(section_incremental) <- colnames(table_descriptive)
rownames(section_incremental) <- "Incremental economic outcomes"

table2 <- rbind(
  section_clinical,
  table_descriptive[c(
    "Chromosomal cause of miscarriage detected, n (% of 5,049)",
    "Non-chromosomal cause of miscarriage detected, n (% of 5,049)",
    "Total diagnosed cases, n (% of 5,049)",
    "RPL cases with parental karyotyping, n (% of 5,049)"
  ), ],
  section_economic,
  table_descriptive[c(
    "Total cost of RPL care (€)",
    "Cost per RPL case (€)",
    "Cost per diagnosed RPL case (€)"
  ), ],
  section_incremental,
  table_incremental
)

# Print the combined table in the console.
table2

# Optional consistency check: the fixed manuscript denominator should closely
# match the modeled base-case RPL cohort.
if (abs(cea_input$decision_model_pop$num_rpl - n_rpl_table) > 1) {
  warning(
    "The modeled RPL cohort (",
    round(cea_input$decision_model_pop$num_rpl, 1),
    ") differs from the fixed table denominator (",
    n_rpl_table,
    ")."
  )
}

# Optional export: save the combined manuscript table to Excel.
 # openxlsx::write.xlsx(
 #   table2,
 #   file = "../NIPT RPL CEA/tables manuscript/Table2_revised_17072026.xlsx",
 #   rowNames = TRUE,
 #   overwrite = TRUE
 # )

# ------------------------------------------------------------------------------
# Strategy labels for plotting and reporting
#   Convert internal strategy names to publication-friendly labels.
# ------------------------------------------------------------------------------

ordered_df_icer$Strategy <- factor(
  ordered_df_icer$Strategy,
  levels = c(
    "standard care",
    "standard care and NIPT",
    "NIPT as first tier",
    "POC as first tier"
  ),
  labels = c(
    "Standard RPL work-up",
    "Standard RPL work-up incl. routine GW-NIPT",
    "First-tier GW-NIPT",
    "First-tier POC SNP microarray"
  )
)

# ------------------------------------------------------------------------------
# Plot: CEA output (cost vs. diagnostic yield)
#   Saves the figure to figs/Figure_1_CEA_output_2.png
# ------------------------------------------------------------------------------

plot(
  ordered_df_icer,
  currency = "€",
  effect_units="Total RPL cases with an identified etiology",
  label="all"
) + 
  theme_classic() +
  ggtitle("Diagnostic yield of four RPL care strategies to identify the etiology of miscarriage") +
  theme(plot.title = element_text(hjust = 0.5))  +
  xlab("Total number of RPL cases with an identified etiology") + 
  ylab("Total cost of RPL care (€)")  # Change Y-axis label

# ggsave("figs/Figure_1_CEA_output_2.png", width = 8, height = 6)

