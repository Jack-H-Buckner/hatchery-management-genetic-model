# Install external packages 
install.packages(c("ggplot2","reshape2","dplyr","pracma","mgcv","lme4","ggpubr"),
                 repos='http://cran.us.r-project.org')


# load external libraries 
require(ggplot2)
require(reshape2)
require(dplyr)
require(pracma)
require(mgcv)
require(lme4)
require(ggpubr)

## load custom functions
source("src/roots.R")
source("src/palettes.R")
source("src/parameters.R")
source("src/transformed_variance.R")
source("src/StochasticGeneticModel.R")


# run analysis 
Nsteps = 3000
#print("var analysis")
#source("analysis/variance_analysis.R")
# print("design figure")
# source("analysis/program_design_figure.R")
# print("local analysis")
# source("analysis/sensitivity_analysis.R")
print("similar vrs diff")
source("src/similar_vrs_different.R")
source("analysis/similar_vrs_different.R")
# print("sim diff cv")
# source("src/similar_vrs_different_cv.R")
# source("analysis/similar_vrs_different_cv.R")
# print("one large event")
# source("analysis/one_large_event.R")
# print("program sims 1")
# source("src/program_sims.R")
# source("analysis/program_sims_before_s005.R")
# print("program sims 2")
# source("analysis/program_sims_before_s01.R")
# print("program sims 3")
# source("analysis/program_sims_after_s005.R")
# print("program sims 4")
# source("analysis/program_sims_after_s01.R")
# print("program type comprison ")
# source("analysis/program_type_comparison.R")
# source("analysis/program_type_comparison_lower_pnob.R")
# source("analysis/program_type_comparison_Chinook.R")

