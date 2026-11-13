##-------------------------------- Info ----------------------------------------
## Emma Glackin
## Preferential Sampling Workflow
## 10/27/2026
## R-version: 4.5.3

# make sure pref_samp_workflow.R, renv.lock, and clean_air_data_2011-2021.RData are in the same location

install.packages(c("rstudioapi", "renv"))

# set working directory to file location
library(rstudioapi)
setwd(dirname(getActiveDocumentContext()$path)) 

# restore environment from author, make sure renv.lock is with this file
library(renv)
renv::restore() # choose option 1

# install INLA - may not be needed if using renv.lock file
# renv::install("INLA", repos = c(getOption("repos"), INLA="https://inla.r-inla-download.org/R/stable"), 
#               type = "binary", 
#               rebuild = TRUE, 
#               dep = TRUE)

##-------------------------------- Libraries -----------------------------------
library(dplyr)
library(sf)
library(tigris)
library(ggplot2)
library(matrixStats)
library(gstat)
library(spacetime)
library(lubridate)
library(sp)
library(Matrix)
library(MASS)
library(parallel)
library(doParallel)
library(foreach)
library(JuliaCall)
library(coda)
library(fmesher)
library(mvtnorm)
library(fields)
library(INLA)
library(sn)

# set up Julia environment for Windows machine, used in GMH
# download and install latest version: https://julialang.org/downloads/manual-downloads/
# run below in command prompt 
#     julia
#     import Pkg; Pkg.add("Distributions")
#     import Pkg; Pkg.add("LinearAlgebra)

# initialize Julia environment and add libraries
# if this throws an error, enter 'where julia' in command prompt and replace 'julia_path' with that file path
# this may take ~5 minutes the first time it's run
julia_path <- file.path(Sys.getenv("USERPROFILE"), "AppData", "Local", "Programs", "Julia-1.13.3", "bin")
julia <- julia_setup(JULIA_HOME = julia_path, verbose = TRUE)
julia_library("Distributions") 
julia_library("LinearAlgebra")

##-------------------------------- Constants -----------------------------------
# create output folder
dir.create("Output")

# indicate state of interest: Minnesota, South Dakota, Nebraska, etc.
state <- "South Dakota"

# indicate years of interest: 2011 to 2021 available
start_year <- 2011
end_year <- 2011

# indicate pollutant of interest: ozone, SO2, CO, NO2
pollutant <- "ozone"

# indicate burnin period for GHM
burnin <- 1000

# indicate spatial range (km) of interest around each site (used for repulsion parameter)
km_range <- 50

# indicate how often (%) a site should be operational to include in model fitting
temporal_density <- 0.2

save(state, start_year, end_year, pollutant, burnin, km_range, temporal_density,
     file = "Output/pref_samp_region.RData")

##-------------------------------- Data Manipulation ---------------------------
# input:  Output/pref_samp_region.RData
# output: Output/pref_samp_data.Rdata - study region air pollution data set
source("pref_samp_data.R", local = TRUE) # print file output in console

##-------------------------------- Preferential Sampling -----------------------
### Adaptive Element-wise Gibbs/Metropolis Hastings ----------------------------

## Preliminary data from initial chain of 1,000, gives estimated time for 
## full run given samples  needed from Raftery-Lewis diagnostic

# input:  Output/pref_samp_region.RData 
#         Output/pref_samp_data.RData
# output: Output/pref_samp_GMH_test.RData
source("pref_samp_GMH_test.R", local = TRUE) # print file output in console

## Final model fitting with imputed pollution surfaces for each time 

# input:  Output/pref_samp_region.RData 
#         Output/pref_samp_GMH_test.RData 
# output: Output/pref_samp_GMH_results.RData 
source("pref_samp_GMH.R", local = TRUE) # print file output in console

### Integrated Nested Laplace Approximation (INLA) -----------------------------

##  Fitted model with imputed pollution surfaces for each time point

# input:  Output/pref_samp_region.RData 
#         Output/pref_samp_data.RData
# output: Output/pref_samp_INLA_results.RData
source("pref_samp_INLA.R", local = TRUE) # print file output in console
