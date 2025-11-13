time_step_ <- function(model){
  model <- update_proportions(model)
  model <- reproduciton_with_selection(model)
  return(model)
}
selection_ <- 0.05
bias <- 0.15
file <- "program_sims_after_s005"
#program_simulations(time_step_,selection_,Nsteps,file)
#program_simulations_lower_PNOB(time_step_,selection_,bias,Nsteps,file)
program_simulations_chinook(time_step_,selection_,Nsteps,file)