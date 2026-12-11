# Genome-wide non-invasive prenatal testing in recurrent pregnancy loss care

This repository contains the R code and model inputs for the study
“Clinical and economic impact of genome-wide non-invasive prenatal testing
(NIPT) in recurrent pregnancy loss care: A modelling study.”

The decision-tree model compares four diagnostic strategies for recurrent
pregnancy loss in the Netherlands. The repository includes the base-case
analysis, deterministic sensitivity analysis (DSA), probabilistic sensitivity
analysis (PSA), and scenario analyses.

## Requirements

The analyses were developed in R version 4.5.1. Open a fresh R session with
the repository root as the working directory. Load the decision-tree
evaluation functions and the R packages required by the analysis scripts
before running the model.


## Reproducing the results
Always start with: 00_prep
| Analysis | What to run | Manuscript output |
| --- | --- | --- |
| Base case | 01_model_inputs_functions_rpl - revisions - 2; 01_model_inputs_rpl - revisions - 2; 02_decision_model_rpl - revisions - 2; 02_decision_model_functions_rpl - revisions - 2 | Table 2 and Fig 1 |
| Deterministic sensitivity analysis | 01_model_inputs_functions_rpl_dsa - revisions - 2; 05b_deterministic_analysis_functions_rpl - revisions - 2; 05b_deterministic_analysis_rpl - revisions - 2| Fig 2 and Figs S7–S19 |
| Probabilistic sensitivity analysis |05a_probabilistic_analysis_functions_rpl - revisions - 2; 05a_probabilistic_analysis_rpl - revisions - 2 | Table S1 and Figs S5–S6 |
| Scenario analyses | 05c_scenario_analysis_rpl - 2 | Tables S2–S14 |

For the full PSA, use 1,000 simulations and seed `20260104`. The PSA input
workbook, model initialisation files, and decision-tree JSON files must be
available at the paths used by the scripts. Use the same corrected PSA
results file to generate Table S1 and both incremental cost-effectiveness
planes.

For the overlap scenarios, use the overlap-specific decision tree and input
functions. The independence scenario uses the product of the chromosomal
and non-chromosomal prevalences. The maximum-overlap scenario uses the
smaller of the two prevalences.

## Citation and licence

Cite the archived software release when reproducing the manuscript results.
[Add the Zenodo release DOI once it is available.]

See `LICENSE` for the terms of reuse. The model was adapted from the
Decision Analysis in R for Technologies in Health (DARTH) framework.
