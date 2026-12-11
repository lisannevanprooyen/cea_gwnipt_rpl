################################################################################
# Decision tree input parameter generation script
#
# Purpose
#   Generate all required input parameters for the decision tree model, then
#   assemble these into the decision model input object used by downstream runs.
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

#### 01.1 Load packages and functions ####
# Packages: none required for this script section.

#### 01.1.2 Load functions ####
# Functions: none loaded here (assumes functions are available via your project setup).

#### 01.2 Load all parameters and build the model input ####
# 1) Load all model parameters from the project’s parameter sources.
params <- load_all_params()

# 2) Convert parameters into the decision model input object used by decision_model().
cea_input <- generate_decision_model_input(params)
