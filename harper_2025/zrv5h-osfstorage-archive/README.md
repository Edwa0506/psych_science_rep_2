# Assortative Mating Agent-Based Models

This repository contains R code for running and analyzing a series of agent-based models (ABMs) exploring assortative mating under various evolutionary scenarios, as described in "Assortative Mating is a Natural Consequence of Heritable Variation in Preferences and Preferred Traits."

## Environment

-   R version: 4.2.1

## Required R Packages

-   dplyr – data manipulation\
-   tidyr – data manipulation\
-   truncnorm – truncated normal distribution\
-   ggplot2 – plotting results\
-   colorspace – color palettes for plots\
-   iterators – HPC batch processing\
-   parallel – parallelization\
-   foreach – looping in parallel\
-   doParallel – backend for `foreach`

## Code Files

-   ABM_Analyses.R\
    One click script for reading model output files, generating correlation analyses, and producing figures reported in the manuscript.

-   ABM_Assortative_selection.R\
    Script for model with selection (reported in the main document).

-   ABM_Assortative_no-selection.R\
    Script for model without selection (reported in the main document).

-   ABM_Assortative_non-heritable-preferences.R\
    Script for model with zero heritability of preferences (reported in the main document and supplementary material).

-   ABM_Assortative_lekking.R\
    Script for model with lekking mating structure (reported in supplementary material).

    Note: When sourced, each ABM_Assortative\* model script above will run 100 simulations (parallelised as much as possible on your device) and sweep through models with 1:10 number of preferences - this would take multiple days. Number of simulations and number of preferences to sweep through can be modified in the RUNNING SIMULATIONS section of each script. To test on a small scale on your local device, I recommend running a max number of simulations equal or less than your device's number of cores. You could also run number of preferences for only 1 and 10 preferences - c(1,10) instead of 1:10 - to get a good idea of the result pattern in a fifth of the time. Additionally, there is commented out code in RUNNING SIMULATIONS to show how I passed in number of preferences and simulations as arguments to run on a cluster.

## Output Files

-   Combined_Assortative_Output_N300g0_M.01_diff-rep0.csv\
    No selection model (main document)

-   Combined_Assortative_Output_N300g0_M.01_diff-rep1.csv\
    Selection model (main document)

-   Combined_Assortative_Output_N300g0_M.01_diff-rep1_lek.csv\
    Lekking model (supplementary)

-   Combined_Assortative_Output_N300g0_M.01_diff-rep0_0h2.csv\
    Zero heritability model (main document + supplementary)
