# Preferential-Sampling-Framework-MCMC-and-INLA

This repository consists of the code using in our paper "Preferential Sampling of Environmental Monitoring Networks Method Comparison: A Bayesian MCMC Framework and INLA".

Julia must be installed to run the Gibbs/Metropolis-Hastings (GMH) algorithm. Download the latest version here: https://julialang.org/downloads/manual-downloads/. This code was written for a Windows machine, use the Windows 64-bit installer. 

The main R file is pref_samp_workflow.R. (Be sure to download all files, including renv.lock, to the same location before running). This file establishes the environment the authors used when running the case study reported in the paper. Inputs include the state, time frame (years), temporal density, and air pollutant of interest. An Ouput folder will be generated where all outputs will be stored. 

1. clean_air_data_2011-2021.RData - cleaned air pollutant data in the United States from 2011 to 2021 (sulfur dioxide, nitrogen dioxide, ozone, carbon monoxide)
2. pref_samp_data.R - pulls the data of interest from clean_air_data_2011-2021.RData and recommends a method based on spatial sparsity

   INPUT: pref_samp_region.RData

   OUTPUT: pref_samp_data.RData
  
3. pref_samp_GMH_test.R - runs an initial GMH run of 1000 samples, determines the number of samples (chain length) needed for full GMH run

   INPUT: pref_samp_region.RData, pref_samp_data.RData

   OUTPUT: pref_samp_GMH_test.RData
  
4. pref_samp_GMH.R - full run of the GMH algorithm using the identified chain length from pref_samp_GMH_test.R. Outputs posterior parameter estimates, all posterior samples, run time, and imputed daily measurements aggregated at the county level. 

   INPUT: pref_samp_region.RData, pref_samp_GMH_test.RData

   OUTPUT: pref_samp_GMH_results.RData
  
5. pref_samp_INLA.R - uses Integrated Nested Laplace Approximation to fit the model. Outputs posterior parameter estimates, all posterior samples, run time, and imputed daily measurements aggregated at the county level.

   INPUT: pref_samp_region.RData, pref_samp_data.RData

   OUTPUT: pref_samp_INLA_results.RData
