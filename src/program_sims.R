simulation <- function(model, time_step, T_ = 5000){
  
  zw <- rep(0,T_)
  zc <- rep(0,T_)
  PHOS <- rep(0,T_)
  PNOB <- rep(0,T_)
  
  age_weights <- model@fecundity_at_age * model@spawners_at_age
  age_weights <- age_weights / sum(age_weights)
  
  for(t in 1:T_){
    model <- time_step(model)
    PNOB[t] <- model@PNOB
    PHOS[t] <- model@PHOS
    zw[t] <- sum(age_weights * model@average_genotype_wild)
    Vw <- sum(age_weights*model@genotype_variance_wild)
    zc[t] <- sum(age_weights * model@average_genotype_hatchery)
  }
  
  max_z = model@optimum_genotype_hatchery
  return(list(zw = zw/max_z, zc = zc/max_z, PNOB = PNOB, PHOS = PHOS))
}


simulate_data <- function(mu_PNOB,sigma_PNOB,rho_PNOB,
                          mu_PHOS,sigma_PHOS,rho_PHOS,
                          time_step,
                          max_age,spawners_at_age,fecundity_at_age,
                          reletive_fitness_,selection_, Nsteps, RRS_p = RRS_p){
  
  
  mod <- init_2(mu_PNOB,sigma_PNOB,rho_PNOB,mu_PHOS,sigma_PHOS,rho_PHOS,0,
                max_age,spawners_at_age,fecundity_at_age,
                reletive_fitness_,selection_,RRS_p = RRS_p)
  
  sim_dat <- simulation(mod,time_step,T_ = Nsteps)
  
  sim_dat_df <- data.frame(t = seq(1,Nsteps,1), zw = sim_dat$zw, zc = sim_dat$zc, 
                           PNOB = sim_dat$PNOB, PHOS = sim_dat$PHOS)
  
  return(sim_dat_df)
  
}




program_simulations <- function(time_step,selection_,Nsteps,file){
  # Cascade R. Chinook	
  mu_PNOB <- -15.0
  sigma_PNOB  <- 0.0001
  rho_PNOB  <- 0.0
  mu_PHOS  <- -2.62			
  sigma_PHOS  <- 2.00
  rho_PHOS  <- -0.25
  
  Cascade_Chinook <- simulate_data(mu_PNOB, sigma_PNOB,rho_PNOB,
                                   mu_PHOS, sigma_PHOS,rho_PHOS,time_step,
                                   max_age,spawners_at_age_chinook,fecundity_at_age_chinook,
                                   reletive_fitness_,selection_, Nsteps, RRS_p = RRS_p_)
  
  Cascade_Chinook$population <- "Cascade Chinook"
  Cascade_Chinook$Species <- "Chinook"
  Cascade_Chinook$management <- "Isolated"
  data <- Cascade_Chinook
  
  # Nooksack R. Chinook	
  mu_PNOB <- -15.0
  sigma_PNOB  <- 0.0001
  rho_PNOB  <- 0.0
  mu_PHOS  <- 1.26		
  sigma_PHOS  <- 1.41
  rho_PHOS  <- 0.8
  
  Nooksack_Chinook <- simulate_data(mu_PNOB, sigma_PNOB,rho_PNOB,
                                    mu_PHOS, sigma_PHOS,rho_PHOS,time_step,
                                    max_age,spawners_at_age_chinook,fecundity_at_age_chinook,
                                    reletive_fitness_,selection_, Nsteps, RRS_p = RRS_p_)
  
  Nooksack_Chinook$population <- "Nooksack Chinook"
  Nooksack_Chinook$Species <- "Chinook"
  Nooksack_Chinook$management <- "Isolated"
  data <- rbind(data,Nooksack_Chinook)
  
  # Nehalem R. Coho
  mu_PNOB <- -15.0
  sigma_PNOB  <- 0.0001
  rho_PNOB  <- 0.0
  mu_PHOS  <- -2.87
  sigma_PHOS  <- 2.19
  rho_PHOS  <- 0.54


  Nehalem_Coho <- simulate_data(mu_PNOB, sigma_PNOB,rho_PNOB,
                                mu_PHOS, sigma_PHOS,rho_PHOS,time_step,
                                max_age,spawners_at_age_coho,fecundity_at_age_coho,
                                reletive_fitness_,selection_, Nsteps, RRS_p = RRS_p_)

  Nehalem_Coho$population <- "Nehalem Coho"
  Nehalem_Coho$Species <- "Coho"
  Nehalem_Coho$management <- "Isolated"
  data <- rbind(data,Nehalem_Coho)


  # N. Umpqua R. Coho
  mu_PNOB <- -15.0
  sigma_PNOB  <- 0.0001
  rho_PNOB  <- 0.0
  mu_PHOS  <- -1.47
  sigma_PHOS  <- 3.57
  rho_PHOS  <- 0.93


  N_Umpqua_Coho <- simulate_data(mu_PNOB, sigma_PNOB,rho_PNOB,
                                 mu_PHOS, sigma_PHOS,rho_PHOS,time_step,
                                 max_age,spawners_at_age_coho,fecundity_at_age_coho,
                                 reletive_fitness_,selection_, Nsteps, RRS_p = RRS_p_)

  N_Umpqua_Coho$population <- "N. Umpqua Coho"
  N_Umpqua_Coho$Species <- "Coho"
  N_Umpqua_Coho$management <- "Isolated"
  data <- rbind(data,N_Umpqua_Coho)


  # S. Umpqua R. Coho
  mu_PNOB <- -15.0
  sigma_PNOB  <- 0.0001
  rho_PNOB  <- 0.0
  mu_PHOS  <- -2.64
  sigma_PHOS  <- 1.64
  rho_PHOS  <- 0.25

  S_Umpqua_Coho <- simulate_data(mu_PNOB, sigma_PNOB,rho_PNOB,
                                 mu_PHOS, sigma_PHOS,rho_PHOS,time_step,
                                 max_age,spawners_at_age_coho,fecundity_at_age_coho,
                                 reletive_fitness_,selection_, Nsteps, RRS_p = RRS_p_)

  S_Umpqua_Coho$population <- "S. Umpqua Coho"
  S_Umpqua_Coho$Species <- "Coho"
  S_Umpqua_Coho$management <- "Isolated"
  data <- rbind(data,S_Umpqua_Coho)


  # Tillamook Bay Coho
  mu_PNOB <- -15.0
  sigma_PNOB  <- 0.0001
  rho_PNOB  <- 0.0
  mu_PHOS  <- -2.70
  sigma_PHOS  <- 1.57
  rho_PHOS  <- 0.54

  Tillamook_Coho <- simulate_data(mu_PNOB, sigma_PNOB,rho_PNOB,
                                  mu_PHOS, sigma_PHOS,rho_PHOS,time_step,
                                  max_age,spawners_at_age_coho,fecundity_at_age_coho,
                                  reletive_fitness_,selection_, Nsteps, RRS_p = RRS_p_)

  Tillamook_Coho$population <- "Tillamook Coho"
  Tillamook_Coho$Species <- "Coho"
  Tillamook_Coho$management <- "Isolated"
  data <- rbind(data,Tillamook_Coho)


  # Clackamas R. W. Steelhead
  mu_PNOB <- -15.0
  sigma_PNOB  <- 0.0001
  rho_PNOB  <- 0.0
  mu_PHOS  <- -1.61
  sigma_PHOS  <- 1.23
  rho_PHOS  <- 0.54

  Clackamas_steelhead <- simulate_data(mu_PNOB, sigma_PNOB,rho_PNOB,
                                       mu_PHOS, sigma_PHOS,rho_PHOS,time_step,
                                       max_age,spawners_at_age_steelhead,fecundity_at_age_steelhead,
                                       reletive_fitness_,selection_, Nsteps, RRS_p = RRS_p_)

  Clackamas_steelhead$population <- "Clackamas Steelhead"
  Clackamas_steelhead$Species <- "Steelhead"
  Clackamas_steelhead$management <- "Isolated"
  data <- rbind(data,Clackamas_steelhead)


  # E. Deschutes Steelhead
  mu_PNOB <- -15.0
  sigma_PNOB  <- 0.0001
  rho_PNOB  <- 0.0
  mu_PHOS  <- -1.42
  sigma_PHOS  <- 1.25
  rho_PHOS  <-0.61

  E_Desch_steelhead <- simulate_data(mu_PNOB, sigma_PNOB,rho_PNOB,
                                     mu_PHOS,sigma_PHOS,rho_PHOS,time_step,
                                     max_age,spawners_at_age_steelhead,fecundity_at_age_steelhead,
                                     reletive_fitness_,selection_, Nsteps, RRS_p = RRS_p_)
  E_Desch_steelhead$population <- "E. Deschutes Steelhead"
  E_Desch_steelhead$Species <- "Steelhead"
  E_Desch_steelhead$management <- "Isolated"
  data <- rbind(data,E_Desch_steelhead)



  # W. Deschutes Steelhead
  mu_PNOB <- -15.0
  sigma_PNOB  <- 0.0001
  rho_PNOB  <- 0.0
  mu_PHOS  <- -1.87
  sigma_PHOS  <- 1.45
  rho_PHOS  <- 0.82

  W_Desch_steelhead <- simulate_data(mu_PNOB, sigma_PNOB,rho_PNOB,
                                     mu_PHOS, sigma_PHOS,rho_PHOS,time_step,
                                     max_age,spawners_at_age_steelhead,fecundity_at_age_steelhead,
                                     reletive_fitness_,selection_, Nsteps, RRS_p = RRS_p_)

  W_Desch_steelhead$population <- "W. Deschutes Steelhead"
  W_Desch_steelhead$Species <- "Steelhead"
  W_Desch_steelhead$management <- "Isolated"
  data <- rbind(data,W_Desch_steelhead)


  # integrated programs

  # Wenatchee R. Steelhead
  mu_PNOB <- 0.10
  sigma_PNOB  <- 0.33
  rho_PNOB  <- 0.26
  mu_PHOS  <- -0.30
  sigma_PHOS  <- 1.01
  rho_PHOS  <- 0.61

  Wenatchee_steelhead <- simulate_data(mu_PNOB, sigma_PNOB,rho_PNOB,
                                       mu_PHOS, sigma_PHOS,rho_PHOS,time_step,
                                       max_age,spawners_at_age_steelhead,fecundity_at_age_steelhead,
                                       reletive_fitness_,selection_, Nsteps, RRS_p = RRS_p_)

  Wenatchee_steelhead$population <- "Wenatchee Steelhead"
  Wenatchee_steelhead$Species <- "Steelhead"
  Wenatchee_steelhead$management <- "Integrated"
  data <- rbind(data,Wenatchee_steelhead)


  # Methow R. Steelhead
  mu_PNOB <- -2.77
  sigma_PNOB  <- 2.06
  rho_PNOB  <- 0.34
  mu_PHOS  <- -1.39
  sigma_PHOS  <- 1.10
  rho_PHOS  <- 0.80

  Methow_steelhead <- simulate_data(mu_PNOB, sigma_PNOB,rho_PNOB,
                                    mu_PHOS, sigma_PHOS,rho_PHOS,time_step,
                                    max_age,spawners_at_age_steelhead,fecundity_at_age_steelhead,
                                    reletive_fitness_,selection_, Nsteps, RRS_p = RRS_p_)

  Methow_steelhead$population <- "Methow Steelhead"
  Methow_steelhead$Species <- "Steelhead"
  Methow_steelhead$management <- "Integrated"
  data <- rbind(data,Methow_steelhead)


  # Twisp R. Steelhead
  mu_PNOB <- 2.13
  sigma_PNOB  <- 1.40
  rho_PNOB  <- 0.13
  mu_PHOS  <- -1.39
  sigma_PHOS  <- 1.10
  rho_PHOS  <- 0.80

  Twisp_steelhead <- simulate_data(mu_PNOB, sigma_PNOB,rho_PNOB,
                                   mu_PHOS, sigma_PHOS,rho_PHOS,time_step,
                                   max_age,spawners_at_age_steelhead,fecundity_at_age_steelhead,
                                   reletive_fitness_,selection_, Nsteps, RRS_p = RRS_p_)

  Twisp_steelhead$population <- "Twisp Steelhead"
  Twisp_steelhead$Species <- "Steelhead"
  Twisp_steelhead$management <- "Integrated"
  data <- rbind(data,Twisp_steelhead)


  # Nason Chinook
  mu_PNOB <- 1.71
  sigma_PNOB  <- 1.93
  rho_PNOB  <- 0.32
  mu_PHOS  <- -0.34
  sigma_PHOS  <- 1.05
  rho_PHOS  <- 0.40

  Nason_Chinook <- simulate_data(mu_PNOB, sigma_PNOB,rho_PNOB,
                                 mu_PHOS, sigma_PHOS,rho_PHOS,time_step,
                                 max_age,spawners_at_age_chinook,fecundity_at_age_chinook,
                                 reletive_fitness_,selection_, Nsteps, RRS_p = RRS_p_)

  Nason_Chinook$population <- "Nason Chinook"
  Nason_Chinook$Species <- "Chinook"
  Nason_Chinook$management <- "Integrated"
  data <- rbind(data,Nason_Chinook)


  # Chiwawa Chinook
  mu_PNOB <- 1.02
  sigma_PNOB  <- 1.92
  rho_PNOB  <- 0.22
  mu_PHOS  <- -0.34
  sigma_PHOS  <- 1.05
  rho_PHOS  <- 0.40

  Chiwawa_Chinook <- simulate_data(mu_PNOB, sigma_PNOB,rho_PNOB,
                                   mu_PHOS, sigma_PHOS,rho_PHOS,time_step,
                                   max_age,spawners_at_age_chinook,fecundity_at_age_chinook,
                                   reletive_fitness_,selection_, Nsteps, RRS_p = RRS_p_)

  Chiwawa_Chinook$population <- "Chiwawa Chinook"
  Chiwawa_Chinook$Species <- "Chinook"
  Chiwawa_Chinook$management <- "Integrated"
  data <- rbind(data,Chiwawa_Chinook)



  # Twisp Chinook
  mu_PNOB <- -0.03 
  sigma_PNOB  <- 1.49
  rho_PNOB  <- 0.26
  mu_PHOS  <- -0.22
  sigma_PHOS  <- 1.16
  rho_PHOS  <- 0.74

  Twisp_Chinook <- simulate_data(mu_PNOB, sigma_PNOB,rho_PNOB,
                                 mu_PHOS, sigma_PHOS,rho_PHOS,time_step,
                                 max_age,spawners_at_age_chinook,fecundity_at_age_chinook,
                                 reletive_fitness_,selection_, Nsteps, RRS_p = RRS_p_)


  Twisp_Chinook$population <- "Twisp Chinook"
  Twisp_Chinook$Species <- "Chinook"
  Twisp_Chinook$management <- "Integrated"
  data <- rbind(data,Twisp_Chinook)



  # Methow Chinook
  mu_PNOB <- 0.45
  sigma_PNOB  <- 2.28
  rho_PNOB  <- 0.16
  mu_PHOS  <- -0.22
  sigma_PHOS  <- 1.16
  rho_PHOS  <- 0.74

  Methow_Chinook <- simulate_data(mu_PNOB, sigma_PNOB,rho_PNOB,
                                  mu_PHOS, sigma_PHOS,rho_PHOS,time_step,
                                  max_age,spawners_at_age_chinook,fecundity_at_age_chinook,
                                  reletive_fitness_,selection_, Nsteps, RRS_p = RRS_p_)

  Methow_Chinook$population <- "Methow Chinook"
  Methow_Chinook$Species <- "Chinook"
  Methow_Chinook$management <- "Integrated"
  data <- rbind(data,Methow_Chinook)


  # Tucannon Chinook
  mu_PNOB <- 0.44
  sigma_PNOB  <- 1.02
  rho_PNOB  <- 0.32
  mu_PHOS  <- 0.00
  sigma_PHOS  <- 1.14
  rho_PHOS  <- 0.29

  Tucannon_Chinook <- simulate_data(mu_PNOB, sigma_PNOB,rho_PNOB,
                                    mu_PHOS, sigma_PHOS,rho_PHOS,time_step,
                                    max_age,spawners_at_age_chinook,fecundity_at_age_chinook,
                                    reletive_fitness_,selection_, Nsteps, RRS_p = RRS_p_)

  Tucannon_Chinook$population <- "Tucannon Chinook"
  Tucannon_Chinook$Species <- "Chinook"
  Tucannon_Chinook$management <- "Integrated"
  data <- rbind(data,Tucannon_Chinook)


  # Wenatchee Chinook
  mu_PNOB <- 5.30
  sigma_PNOB  <- 2.52
  rho_PNOB  <- 0.15
  mu_PHOS  <- -0.34
  sigma_PHOS  <- 1.05
  rho_PHOS  <- 0.40

  Wenatchee_Chinook <- simulate_data(mu_PNOB, sigma_PNOB,rho_PNOB,
                                     mu_PHOS, sigma_PHOS,rho_PHOS,time_step,
                                     max_age,spawners_at_age_chinook,fecundity_at_age_chinook,
                                     reletive_fitness_,selection_, Nsteps, RRS_p = RRS_p_)

  Wenatchee_Chinook$population <- "Wenatchee Chinook"
  Wenatchee_Chinook$Species <- "Chinook"
  Wenatchee_Chinook$management <- "Integrated"
  data <- rbind(data,Wenatchee_Chinook)

  summary_data <- data %>% 
    reshape2::melt(id.vars = c("t","population","Species","management"))%>%
    filter(t > round(Nsteps/2))%>%
    group_by(population,variable,Species,management)%>%
    filter(variable %in% c("zw","PHOS","PNOB"))%>%
    summarize(mean = mean(value),sd = sd(value))
  
  
  cast_summary_data <- summary_data %>% 
    reshape2::melt(id.var = c("variable","population","Species","management"),
                   variable.name = "statistic")%>%
    reshape2::dcast(population+Species+management~variable+statistic)
  
  
  
  write.csv(cast_summary_data,
            paste0("~/github/HatcheriesModeling/results/data/",file,".csv"))
  
}



# lower pNOB
simulation <- function(model, time_step, T_ = 5000){
  
  zw <- rep(0,T_)
  zc <- rep(0,T_)
  PHOS <- rep(0,T_)
  PNOB <- rep(0,T_)
  
  age_weights <- model@fecundity_at_age * model@spawners_at_age
  age_weights <- age_weights / sum(age_weights)
  
  for(t in 1:T_){
    model <- time_step(model)
    PNOB[t] <- model@PNOB
    PHOS[t] <- model@PHOS
    zw[t] <- sum(age_weights * model@average_genotype_wild)
    Vw <- sum(age_weights*model@genotype_variance_wild)
    zc[t] <- sum(age_weights * model@average_genotype_hatchery)
  }
  
  max_z = model@optimum_genotype_hatchery
  return(list(zw = zw/max_z, zc = zc/max_z, PNOB = PNOB, PHOS = PHOS))
}


simulate_data_lower_pnob <- function(mu_PNOB,sigma_PNOB,rho_PNOB,
                          mu_PHOS,sigma_PHOS,rho_PHOS,
                          time_step,
                          max_age,spawners_at_age,fecundity_at_age,
                          reletive_fitness_,selection_, Nsteps, RRS_p = RRS_p){
  
  
  mod <- init_2(mu_PNOB,sigma_PNOB,rho_PNOB,mu_PHOS,sigma_PHOS,rho_PHOS,0,
                max_age,spawners_at_age,fecundity_at_age,
                reletive_fitness_,selection_,RRS_p = RRS_p)
  
  sim_dat <- simulation(mod,time_step,T_ = Nsteps)
  
  sim_dat_df <- data.frame(t = seq(1,Nsteps,1), zw = sim_dat$zw, zc = sim_dat$zc, 
                           PNOB = sim_dat$PNOB, PHOS = sim_dat$PHOS)
  
  return(sim_dat_df)
  
}




program_simulations_lower_PNOB <- function(time_step,selection_,bias,Nsteps,file){
  # Cascade R. Chinook	
  mu_PNOB <- -15.0
  sigma_PNOB  <- 0.0001
  rho_PNOB  <- 0.0
  mu_PHOS  <- -2.62			
  sigma_PHOS  <- 2.00
  rho_PHOS  <- -0.25
  
  Cascade_Chinook <- simulate_data(mu_PNOB, sigma_PNOB,rho_PNOB,
                                   mu_PHOS, sigma_PHOS,rho_PHOS,time_step,
                                   max_age,spawners_at_age_chinook,fecundity_at_age_chinook,
                                   reletive_fitness_,selection_, Nsteps, RRS_p = RRS_p_)
  
  Cascade_Chinook$population <- "Cascade Chinook"
  Cascade_Chinook$Species <- "Chinook"
  Cascade_Chinook$management <- "Isolated"
  data <- Cascade_Chinook
  
  # Nooksack R. Chinook	
  mu_PNOB <- -15.0
  sigma_PNOB  <- 0.0001
  rho_PNOB  <- 0.0
  mu_PHOS  <- 1.26		
  sigma_PHOS  <- 1.41
  rho_PHOS  <- 0.8
  
  Nooksack_Chinook <- simulate_data(mu_PNOB, sigma_PNOB,rho_PNOB,
                                    mu_PHOS, sigma_PHOS,rho_PHOS,time_step,
                                    max_age,spawners_at_age_chinook,fecundity_at_age_chinook,
                                    reletive_fitness_,selection_, Nsteps, RRS_p = RRS_p_)
  
  Nooksack_Chinook$population <- "Nooksack Chinook"
  Nooksack_Chinook$Species <- "Chinook"
  Nooksack_Chinook$management <- "Isolated"
  data <- rbind(data,Nooksack_Chinook)
  
  # Nehalem R. Coho
  mu_PNOB <- -15.0
  sigma_PNOB  <- 0.0001
  rho_PNOB  <- 0.0
  mu_PHOS  <- -2.87
  sigma_PHOS  <- 2.19
  rho_PHOS  <- 0.54
  
  
  Nehalem_Coho <- simulate_data(mu_PNOB, sigma_PNOB,rho_PNOB,
                                mu_PHOS, sigma_PHOS,rho_PHOS,time_step,
                                max_age,spawners_at_age_coho,fecundity_at_age_coho,
                                reletive_fitness_,selection_, Nsteps, RRS_p = RRS_p_)
  
  Nehalem_Coho$population <- "Nehalem Coho"
  Nehalem_Coho$Species <- "Coho"
  Nehalem_Coho$management <- "Isolated"
  data <- rbind(data,Nehalem_Coho)
  
  
  # N. Umpqua R. Coho
  mu_PNOB <- -15.0
  sigma_PNOB  <- 0.0001
  rho_PNOB  <- 0.0
  mu_PHOS  <- -1.47
  sigma_PHOS  <- 3.57
  rho_PHOS  <- 0.93
  
  
  N_Umpqua_Coho <- simulate_data(mu_PNOB, sigma_PNOB,rho_PNOB,
                                 mu_PHOS, sigma_PHOS,rho_PHOS,time_step,
                                 max_age,spawners_at_age_coho,fecundity_at_age_coho,
                                 reletive_fitness_,selection_, Nsteps, RRS_p = RRS_p_)
  
  N_Umpqua_Coho$population <- "N. Umpqua Coho"
  N_Umpqua_Coho$Species <- "Coho"
  N_Umpqua_Coho$management <- "Isolated"
  data <- rbind(data,N_Umpqua_Coho)
  
  
  # S. Umpqua R. Coho
  mu_PNOB <- -15.0
  sigma_PNOB  <- 0.0001
  rho_PNOB  <- 0.0
  mu_PHOS  <- -2.64
  sigma_PHOS  <- 1.64
  rho_PHOS  <- 0.25
  
  S_Umpqua_Coho <- simulate_data(mu_PNOB, sigma_PNOB,rho_PNOB,
                                 mu_PHOS, sigma_PHOS,rho_PHOS,time_step,
                                 max_age,spawners_at_age_coho,fecundity_at_age_coho,
                                 reletive_fitness_,selection_, Nsteps, RRS_p = RRS_p_)
  
  S_Umpqua_Coho$population <- "S. Umpqua Coho"
  S_Umpqua_Coho$Species <- "Coho"
  S_Umpqua_Coho$management <- "Isolated"
  data <- rbind(data,S_Umpqua_Coho)
  
  
  # Tillamook Bay Coho
  mu_PNOB <- -15.0
  sigma_PNOB  <- 0.0001
  rho_PNOB  <- 0.0
  mu_PHOS  <- -2.70
  sigma_PHOS  <- 1.57
  rho_PHOS  <- 0.54
  
  Tillamook_Coho <- simulate_data(mu_PNOB, sigma_PNOB,rho_PNOB,
                                  mu_PHOS, sigma_PHOS,rho_PHOS,time_step,
                                  max_age,spawners_at_age_coho,fecundity_at_age_coho,
                                  reletive_fitness_,selection_, Nsteps, RRS_p = RRS_p_)
  
  Tillamook_Coho$population <- "Tillamook Coho"
  Tillamook_Coho$Species <- "Coho"
  Tillamook_Coho$management <- "Isolated"
  data <- rbind(data,Tillamook_Coho)
  
  
  # Clackamas R. W. Steelhead
  mu_PNOB <- -15.0
  sigma_PNOB  <- 0.0001
  rho_PNOB  <- 0.0
  mu_PHOS  <- -1.61
  sigma_PHOS  <- 1.23
  rho_PHOS  <- 0.54
  
  Clackamas_steelhead <- simulate_data(mu_PNOB, sigma_PNOB,rho_PNOB,
                                       mu_PHOS, sigma_PHOS,rho_PHOS,time_step,
                                       max_age,spawners_at_age_steelhead,fecundity_at_age_steelhead,
                                       reletive_fitness_,selection_, Nsteps, RRS_p = RRS_p_)
  
  Clackamas_steelhead$population <- "Clackamas Steelhead"
  Clackamas_steelhead$Species <- "Steelhead"
  Clackamas_steelhead$management <- "Isolated"
  data <- rbind(data,Clackamas_steelhead)
  
  
  # E. Deschutes Steelhead
  mu_PNOB <- -15.0
  sigma_PNOB  <- 0.0001
  rho_PNOB  <- 0.0
  mu_PHOS  <- -1.42
  sigma_PHOS  <- 1.25
  rho_PHOS  <-0.61
  
  E_Desch_steelhead <- simulate_data(mu_PNOB, sigma_PNOB,rho_PNOB,
                                     mu_PHOS,sigma_PHOS,rho_PHOS,time_step,
                                     max_age,spawners_at_age_steelhead,fecundity_at_age_steelhead,
                                     reletive_fitness_,selection_, Nsteps, RRS_p = RRS_p_)
  E_Desch_steelhead$population <- "E. Deschutes Steelhead"
  E_Desch_steelhead$Species <- "Steelhead"
  E_Desch_steelhead$management <- "Isolated"
  data <- rbind(data,E_Desch_steelhead)
  
  
  
  # W. Deschutes Steelhead
  mu_PNOB <- -15.0
  sigma_PNOB  <- 0.0001
  rho_PNOB  <- 0.0
  mu_PHOS  <- -1.87
  sigma_PHOS  <- 1.45
  rho_PHOS  <- 0.82
  
  W_Desch_steelhead <- simulate_data(mu_PNOB, sigma_PNOB,rho_PNOB,
                                     mu_PHOS, sigma_PHOS,rho_PHOS,time_step,
                                     max_age,spawners_at_age_steelhead,fecundity_at_age_steelhead,
                                     reletive_fitness_,selection_, Nsteps, RRS_p = RRS_p_)
  
  W_Desch_steelhead$population <- "W. Deschutes Steelhead"
  W_Desch_steelhead$Species <- "Steelhead"
  W_Desch_steelhead$management <- "Isolated"
  data <- rbind(data,W_Desch_steelhead)
  
  
  # integrated programs
  
  # Wenatchee R. Steelhead
  
  mu_PNOB <- 0.10
  
  # reduce pnob mean 
  pNOB <- (1-bias)*exp(mu_PNOB )/(1+exp(mu_PNOB ))
  mu_PNOB <- log(pNOB/(1-pNOB ))
  
  sigma_PNOB  <- 0.33
  rho_PNOB  <- 0.26
  mu_PHOS  <- -0.30
  sigma_PHOS  <- 1.01
  rho_PHOS  <- 0.61
  
  Wenatchee_steelhead <- simulate_data(mu_PNOB, sigma_PNOB,rho_PNOB,
                                       mu_PHOS, sigma_PHOS,rho_PHOS,time_step,
                                       max_age,spawners_at_age_steelhead,fecundity_at_age_steelhead,
                                       reletive_fitness_,selection_, Nsteps, RRS_p = RRS_p_)
  
  Wenatchee_steelhead$population <- "Wenatchee Steelhead"
  Wenatchee_steelhead$Species <- "Steelhead"
  Wenatchee_steelhead$management <- "Integrated"
  data <- rbind(data,Wenatchee_steelhead)
  
  
  # Methow R. Steelhead
  mu_PNOB <- -2.77
  
  # reduce pnob mean 
  pNOB <- (1-bias)*exp(mu_PNOB )/(1+exp(mu_PNOB ))
  mu_PNOB <- log(pNOB/(1-pNOB ))
  
  sigma_PNOB  <- 2.06
  rho_PNOB  <- 0.34
  mu_PHOS  <- -1.39
  sigma_PHOS  <- 1.10
  rho_PHOS  <- 0.80
  
  Methow_steelhead <- simulate_data(mu_PNOB, sigma_PNOB,rho_PNOB,
                                    mu_PHOS, sigma_PHOS,rho_PHOS,time_step,
                                    max_age,spawners_at_age_steelhead,fecundity_at_age_steelhead,
                                    reletive_fitness_,selection_, Nsteps, RRS_p = RRS_p_)
  
  Methow_steelhead$population <- "Methow Steelhead"
  Methow_steelhead$Species <- "Steelhead"
  Methow_steelhead$management <- "Integrated"
  data <- rbind(data,Methow_steelhead)
  
  
  # Twisp R. Steelhead
  mu_PNOB <- 2.13
  
  # reduce pnob mean 
  pNOB <- (1-bias)*exp(mu_PNOB )/(1+exp(mu_PNOB ))
  mu_PNOB <- log(pNOB/(1-pNOB ))
  
  sigma_PNOB  <- 1.40
  rho_PNOB  <- 0.13
  mu_PHOS  <- -1.39
  sigma_PHOS  <- 1.10
  rho_PHOS  <- 0.80
  
  Twisp_steelhead <- simulate_data(mu_PNOB, sigma_PNOB,rho_PNOB,
                                   mu_PHOS, sigma_PHOS,rho_PHOS,time_step,
                                   max_age,spawners_at_age_steelhead,fecundity_at_age_steelhead,
                                   reletive_fitness_,selection_, Nsteps, RRS_p = RRS_p_)
  
  Twisp_steelhead$population <- "Twisp Steelhead"
  Twisp_steelhead$Species <- "Steelhead"
  Twisp_steelhead$management <- "Integrated"
  data <- rbind(data,Twisp_steelhead)
  
  
  # Nason Chinook
  mu_PNOB <- 1.71
  
  # reduce pnob mean 
  pNOB <- (1-bias)*exp(mu_PNOB )/(1+exp(mu_PNOB ))
  mu_PNOB <- log(pNOB/(1-pNOB ))
  
  sigma_PNOB  <- 1.93
  rho_PNOB  <- 0.32
  mu_PHOS  <- -0.34
  sigma_PHOS  <- 1.05
  rho_PHOS  <- 0.40
  
  Nason_Chinook <- simulate_data(mu_PNOB, sigma_PNOB,rho_PNOB,
                                 mu_PHOS, sigma_PHOS,rho_PHOS,time_step,
                                 max_age,spawners_at_age_chinook,fecundity_at_age_chinook,
                                 reletive_fitness_,selection_, Nsteps, RRS_p = RRS_p_)
  
  Nason_Chinook$population <- "Nason Chinook"
  Nason_Chinook$Species <- "Chinook"
  Nason_Chinook$management <- "Integrated"
  data <- rbind(data,Nason_Chinook)
  
  
  # Chiwawa Chinook
  mu_PNOB <- 1.02
  
  # reduce pnob mean 
  pNOB <- (1-bias)*exp(mu_PNOB )/(1+exp(mu_PNOB ))
  mu_PNOB <- log(pNOB/(1-pNOB ))
  
  sigma_PNOB  <- 1.92
  rho_PNOB  <- 0.22
  mu_PHOS  <- -0.34
  sigma_PHOS  <- 1.05
  rho_PHOS  <- 0.40
  
  Chiwawa_Chinook <- simulate_data(mu_PNOB, sigma_PNOB,rho_PNOB,
                                   mu_PHOS, sigma_PHOS,rho_PHOS,time_step,
                                   max_age,spawners_at_age_chinook,fecundity_at_age_chinook,
                                   reletive_fitness_,selection_, Nsteps, RRS_p = RRS_p_)
  
  Chiwawa_Chinook$population <- "Chiwawa Chinook"
  Chiwawa_Chinook$Species <- "Chinook"
  Chiwawa_Chinook$management <- "Integrated"
  data <- rbind(data,Chiwawa_Chinook)
  
  
  
  # Twisp Chinook
  mu_PNOB <- -0.03 
  
  # reduce pnob mean 
  pNOB <- (1-bias)*exp(mu_PNOB )/(1+exp(mu_PNOB ))
  mu_PNOB <- log(pNOB/(1-pNOB ))
  
  sigma_PNOB  <- 1.49
  rho_PNOB  <- 0.26
  mu_PHOS  <- -0.22
  sigma_PHOS  <- 1.16
  rho_PHOS  <- 0.74
  
  Twisp_Chinook <- simulate_data(mu_PNOB, sigma_PNOB,rho_PNOB,
                                 mu_PHOS, sigma_PHOS,rho_PHOS,time_step,
                                 max_age,spawners_at_age_chinook,fecundity_at_age_chinook,
                                 reletive_fitness_,selection_, Nsteps, RRS_p = RRS_p_)
  
  
  Twisp_Chinook$population <- "Twisp Chinook"
  Twisp_Chinook$Species <- "Chinook"
  Twisp_Chinook$management <- "Integrated"
  data <- rbind(data,Twisp_Chinook)
  
  
  
  # Methow Chinook
  mu_PNOB <- 0.45
  
  # reduce pnob mean 
  pNOB <- (1-bias)*exp(mu_PNOB )/(1+exp(mu_PNOB ))
  mu_PNOB <- log(pNOB/(1-pNOB ))
  
  sigma_PNOB  <- 2.28
  rho_PNOB  <- 0.16
  mu_PHOS  <- -0.22
  sigma_PHOS  <- 1.16
  rho_PHOS  <- 0.74
  
  Methow_Chinook <- simulate_data(mu_PNOB, sigma_PNOB,rho_PNOB,
                                  mu_PHOS, sigma_PHOS,rho_PHOS,time_step,
                                  max_age,spawners_at_age_chinook,fecundity_at_age_chinook,
                                  reletive_fitness_,selection_, Nsteps, RRS_p = RRS_p_)
  
  Methow_Chinook$population <- "Methow Chinook"
  Methow_Chinook$Species <- "Chinook"
  Methow_Chinook$management <- "Integrated"
  data <- rbind(data,Methow_Chinook)
  
  
  # Tucannon Chinook
  mu_PNOB <- 0.44
  
  # reduce pnob mean 
  pNOB <- (1-bias)*exp(mu_PNOB )/(1+exp(mu_PNOB ))
  mu_PNOB <- log(pNOB/(1-pNOB ))
  
  sigma_PNOB  <- 1.02
  rho_PNOB  <- 0.32
  mu_PHOS  <- 0.00
  sigma_PHOS  <- 1.14
  rho_PHOS  <- 0.29
  
  Tucannon_Chinook <- simulate_data(mu_PNOB, sigma_PNOB,rho_PNOB,
                                    mu_PHOS, sigma_PHOS,rho_PHOS,time_step,
                                    max_age,spawners_at_age_chinook,fecundity_at_age_chinook,
                                    reletive_fitness_,selection_, Nsteps, RRS_p = RRS_p_)
  
  Tucannon_Chinook$population <- "Tucannon Chinook"
  Tucannon_Chinook$Species <- "Chinook"
  Tucannon_Chinook$management <- "Integrated"
  data <- rbind(data,Tucannon_Chinook)
  
  
  # Wenatchee Chinook
  mu_PNOB <- 5.30
  
  # reduce pnob mean 
  pNOB <- (1-bias)*exp(mu_PNOB )/(1+exp(mu_PNOB ))
  mu_PNOB <- log(pNOB/(1-pNOB ))
  
  
  sigma_PNOB  <- 2.52
  rho_PNOB  <- 0.15
  mu_PHOS  <- -0.34
  sigma_PHOS  <- 1.05
  rho_PHOS  <- 0.40
  
  Wenatchee_Chinook <- simulate_data(mu_PNOB, sigma_PNOB,rho_PNOB,
                                     mu_PHOS, sigma_PHOS,rho_PHOS,time_step,
                                     max_age,spawners_at_age_chinook,fecundity_at_age_chinook,
                                     reletive_fitness_,selection_, Nsteps, RRS_p = RRS_p_)
  
  Wenatchee_Chinook$population <- "Wenatchee Chinook"
  Wenatchee_Chinook$Species <- "Chinook"
  Wenatchee_Chinook$management <- "Integrated"
  data <- rbind(data,Wenatchee_Chinook)
  
  summary_data <- data %>% 
    reshape2::melt(id.vars = c("t","population","Species","management"))%>%
    filter(t > round(Nsteps/2))%>%
    group_by(population,variable,Species,management)%>%
    filter(variable %in% c("zw","PHOS","PNOB"))%>%
    summarize(mean = mean(value),sd = sd(value))
  
  
  cast_summary_data <- summary_data %>% 
    reshape2::melt(id.var = c("variable","population","Species","management"),
                   variable.name = "statistic")%>%
    reshape2::dcast(population+Species+management~variable+statistic)
  
  
  
  write.csv(cast_summary_data,
            paste0("~/github/HatcheriesModeling/results/data/",file,"_lower_pnob.csv"))
  
}





program_simulations_chinook <- function(time_step,selection_,Nsteps,file){
  # Cascade R. Chinook	
  mu_PNOB <- -15.0
  sigma_PNOB  <- 0.0001
  rho_PNOB  <- 0.0
  mu_PHOS  <- -2.62			
  sigma_PHOS  <- 2.00
  rho_PHOS  <- -0.25
  
  Cascade_Chinook <- simulate_data(mu_PNOB, sigma_PNOB,rho_PNOB,
                                   mu_PHOS, sigma_PHOS,rho_PHOS,time_step,
                                   max_age,spawners_at_age_chinook,fecundity_at_age_chinook,
                                   reletive_fitness_,selection_, Nsteps, RRS_p = RRS_p_)
  
  Cascade_Chinook$population <- "Cascade Chinook"
  Cascade_Chinook$Species <- "Chinook"
  Cascade_Chinook$management <- "Isolated"
  data <- Cascade_Chinook
  
  # Nooksack R. Chinook	
  mu_PNOB <- -15.0
  sigma_PNOB  <- 0.0001
  rho_PNOB  <- 0.0
  mu_PHOS  <- 1.26		
  sigma_PHOS  <- 1.41
  rho_PHOS  <- 0.8
  
  Nooksack_Chinook <- simulate_data(mu_PNOB, sigma_PNOB,rho_PNOB,
                                    mu_PHOS, sigma_PHOS,rho_PHOS,time_step,
                                    max_age,spawners_at_age_chinook,fecundity_at_age_chinook,
                                    reletive_fitness_,selection_, Nsteps, RRS_p = RRS_p_)
  
  Nooksack_Chinook$population <- "Nooksack Chinook"
  Nooksack_Chinook$Species <- "Chinook"
  Nooksack_Chinook$management <- "Isolated"
  data <- rbind(data,Nooksack_Chinook)
  
  # Nehalem R. Coho
  mu_PNOB <- -15.0
  sigma_PNOB  <- 0.0001
  rho_PNOB  <- 0.0
  mu_PHOS  <- -2.87
  sigma_PHOS  <- 2.19
  rho_PHOS  <- 0.54
  
  
  Nehalem_Coho <- simulate_data(mu_PNOB, sigma_PNOB,rho_PNOB,
                                mu_PHOS, sigma_PHOS,rho_PHOS,time_step,
                                max_age,spawners_at_age_chinook,fecundity_at_age_chinook,
                                reletive_fitness_,selection_, Nsteps, RRS_p = RRS_p_)
  
  Nehalem_Coho$population <- "Nehalem Coho"
  Nehalem_Coho$Species <- "Coho"
  Nehalem_Coho$management <- "Isolated"
  data <- rbind(data,Nehalem_Coho)
  
  
  # N. Umpqua R. Coho
  mu_PNOB <- -15.0
  sigma_PNOB  <- 0.0001
  rho_PNOB  <- 0.0
  mu_PHOS  <- -1.47
  sigma_PHOS  <- 3.57
  rho_PHOS  <- 0.93
  
  
  N_Umpqua_Coho <- simulate_data(mu_PNOB, sigma_PNOB,rho_PNOB,
                                 mu_PHOS, sigma_PHOS,rho_PHOS,time_step,
                                 max_age,spawners_at_age_chinook,fecundity_at_age_chinook,
                                 reletive_fitness_,selection_, Nsteps, RRS_p = RRS_p_)
  
  N_Umpqua_Coho$population <- "N. Umpqua Coho"
  N_Umpqua_Coho$Species <- "Coho"
  N_Umpqua_Coho$management <- "Isolated"
  data <- rbind(data,N_Umpqua_Coho)
  
  
  # S. Umpqua R. Coho
  mu_PNOB <- -15.0
  sigma_PNOB  <- 0.0001
  rho_PNOB  <- 0.0
  mu_PHOS  <- -2.64
  sigma_PHOS  <- 1.64
  rho_PHOS  <- 0.25
  
  S_Umpqua_Coho <- simulate_data(mu_PNOB, sigma_PNOB,rho_PNOB,
                                 mu_PHOS, sigma_PHOS,rho_PHOS,time_step,
                                 max_age,spawners_at_age_chinook,fecundity_at_age_chinook,
                                 reletive_fitness_,selection_, Nsteps, RRS_p = RRS_p_)
  
  S_Umpqua_Coho$population <- "S. Umpqua Coho"
  S_Umpqua_Coho$Species <- "Coho"
  S_Umpqua_Coho$management <- "Isolated"
  data <- rbind(data,S_Umpqua_Coho)
  
  
  # Tillamook Bay Coho
  mu_PNOB <- -15.0
  sigma_PNOB  <- 0.0001
  rho_PNOB  <- 0.0
  mu_PHOS  <- -2.70
  sigma_PHOS  <- 1.57
  rho_PHOS  <- 0.54
  
  Tillamook_Coho <- simulate_data(mu_PNOB, sigma_PNOB,rho_PNOB,
                                  mu_PHOS, sigma_PHOS,rho_PHOS,time_step,
                                  max_age,spawners_at_age_chinook,fecundity_at_age_chinook,
                                  reletive_fitness_,selection_, Nsteps, RRS_p = RRS_p_)
  
  Tillamook_Coho$population <- "Tillamook Coho"
  Tillamook_Coho$Species <- "Coho"
  Tillamook_Coho$management <- "Isolated"
  data <- rbind(data,Tillamook_Coho)
  
  
  # Clackamas R. W. Steelhead
  mu_PNOB <- -15.0
  sigma_PNOB  <- 0.0001
  rho_PNOB  <- 0.0
  mu_PHOS  <- -1.61
  sigma_PHOS  <- 1.23
  rho_PHOS  <- 0.54
  
  Clackamas_steelhead <- simulate_data(mu_PNOB, sigma_PNOB,rho_PNOB,
                                       mu_PHOS, sigma_PHOS,rho_PHOS,time_step,
                                       max_age,spawners_at_age_chinook,fecundity_at_age_chinook,
                                       reletive_fitness_,selection_, Nsteps, RRS_p = RRS_p_)
  
  Clackamas_steelhead$population <- "Clackamas Steelhead"
  Clackamas_steelhead$Species <- "Steelhead"
  Clackamas_steelhead$management <- "Isolated"
  data <- rbind(data,Clackamas_steelhead)
  
  
  # E. Deschutes Steelhead
  mu_PNOB <- -15.0
  sigma_PNOB  <- 0.0001
  rho_PNOB  <- 0.0
  mu_PHOS  <- -1.42
  sigma_PHOS  <- 1.25
  rho_PHOS  <-0.61
  
  E_Desch_steelhead <- simulate_data(mu_PNOB, sigma_PNOB,rho_PNOB,
                                     mu_PHOS,sigma_PHOS,rho_PHOS,time_step,
                                     max_age,spawners_at_age_chinook,fecundity_at_age_chinook,
                                     reletive_fitness_,selection_, Nsteps, RRS_p = RRS_p_)
  E_Desch_steelhead$population <- "E. Deschutes Steelhead"
  E_Desch_steelhead$Species <- "Steelhead"
  E_Desch_steelhead$management <- "Isolated"
  data <- rbind(data,E_Desch_steelhead)
  
  
  
  # W. Deschutes Steelhead
  mu_PNOB <- -15.0
  sigma_PNOB  <- 0.0001
  rho_PNOB  <- 0.0
  mu_PHOS  <- -1.87
  sigma_PHOS  <- 1.45
  rho_PHOS  <- 0.82
  
  W_Desch_steelhead <- simulate_data(mu_PNOB, sigma_PNOB,rho_PNOB,
                                     mu_PHOS, sigma_PHOS,rho_PHOS,time_step,
                                     max_age,spawners_at_age_chinook,fecundity_at_age_chinook,
                                     reletive_fitness_,selection_, Nsteps, RRS_p = RRS_p_)
  
  W_Desch_steelhead$population <- "W. Deschutes Steelhead"
  W_Desch_steelhead$Species <- "Steelhead"
  W_Desch_steelhead$management <- "Isolated"
  data <- rbind(data,W_Desch_steelhead)
  
  
  # integrated programs
  
  # Wenatchee R. Steelhead
  
  mu_PNOB <- 0.10
  sigma_PNOB  <- 0.33
  rho_PNOB  <- 0.26
  mu_PHOS  <- -0.30
  sigma_PHOS  <- 1.01
  rho_PHOS  <- 0.61
  
  Wenatchee_steelhead <- simulate_data(mu_PNOB, sigma_PNOB,rho_PNOB,
                                       mu_PHOS, sigma_PHOS,rho_PHOS,time_step,
                                       max_age,spawners_at_age_chinook,fecundity_at_age_chinook,
                                       reletive_fitness_,selection_, Nsteps, RRS_p = RRS_p_)
  
  Wenatchee_steelhead$population <- "Wenatchee Steelhead"
  Wenatchee_steelhead$Species <- "Steelhead"
  Wenatchee_steelhead$management <- "Integrated"
  data <- rbind(data,Wenatchee_steelhead)
  
  
  # Methow R. Steelhead
  mu_PNOB <- -2.77
  sigma_PNOB  <- 2.06
  rho_PNOB  <- 0.34
  mu_PHOS  <- -1.39
  sigma_PHOS  <- 1.10
  rho_PHOS  <- 0.80
  
  Methow_steelhead <- simulate_data(mu_PNOB, sigma_PNOB,rho_PNOB,
                                    mu_PHOS, sigma_PHOS,rho_PHOS,time_step,
                                    max_age,spawners_at_age_chinook,fecundity_at_age_chinook,
                                    reletive_fitness_,selection_, Nsteps, RRS_p = RRS_p_)
  
  Methow_steelhead$population <- "Methow Steelhead"
  Methow_steelhead$Species <- "Steelhead"
  Methow_steelhead$management <- "Integrated"
  data <- rbind(data,Methow_steelhead)
  
  
  # Twisp R. Steelhead
  mu_PNOB <- 2.13

  sigma_PNOB  <- 1.40
  rho_PNOB  <- 0.13
  mu_PHOS  <- -1.39
  sigma_PHOS  <- 1.10
  rho_PHOS  <- 0.80
  
  Twisp_steelhead <- simulate_data(mu_PNOB, sigma_PNOB,rho_PNOB,
                                   mu_PHOS, sigma_PHOS,rho_PHOS,time_step,
                                   max_age,spawners_at_age_chinook,fecundity_at_age_chinook,
                                   reletive_fitness_,selection_, Nsteps, RRS_p = RRS_p_)
  
  Twisp_steelhead$population <- "Twisp Steelhead"
  Twisp_steelhead$Species <- "Steelhead"
  Twisp_steelhead$management <- "Integrated"
  data <- rbind(data,Twisp_steelhead)
  
  
  # Nason Chinook
  mu_PNOB <- 1.71

  sigma_PNOB  <- 1.93
  rho_PNOB  <- 0.32
  mu_PHOS  <- -0.34
  sigma_PHOS  <- 1.05
  rho_PHOS  <- 0.40
  
  Nason_Chinook <- simulate_data(mu_PNOB, sigma_PNOB,rho_PNOB,
                                 mu_PHOS, sigma_PHOS,rho_PHOS,time_step,
                                 max_age,spawners_at_age_chinook,fecundity_at_age_chinook,
                                 reletive_fitness_,selection_, Nsteps, RRS_p = RRS_p_)
  
  Nason_Chinook$population <- "Nason Chinook"
  Nason_Chinook$Species <- "Chinook"
  Nason_Chinook$management <- "Integrated"
  data <- rbind(data,Nason_Chinook)
  
  
  # Chiwawa Chinook
  mu_PNOB <- 1.02

  sigma_PNOB  <- 1.92
  rho_PNOB  <- 0.22
  mu_PHOS  <- -0.34
  sigma_PHOS  <- 1.05
  rho_PHOS  <- 0.40
  
  Chiwawa_Chinook <- simulate_data(mu_PNOB, sigma_PNOB,rho_PNOB,
                                   mu_PHOS, sigma_PHOS,rho_PHOS,time_step,
                                   max_age,spawners_at_age_chinook,fecundity_at_age_chinook,
                                   reletive_fitness_,selection_, Nsteps, RRS_p = RRS_p_)
  
  Chiwawa_Chinook$population <- "Chiwawa Chinook"
  Chiwawa_Chinook$Species <- "Chinook"
  Chiwawa_Chinook$management <- "Integrated"
  data <- rbind(data,Chiwawa_Chinook)
  
  
  
  # Twisp Chinook
  mu_PNOB <- -0.03 

  sigma_PNOB  <- 1.49
  rho_PNOB  <- 0.26
  mu_PHOS  <- -0.22
  sigma_PHOS  <- 1.16
  rho_PHOS  <- 0.74
  
  Twisp_Chinook <- simulate_data(mu_PNOB, sigma_PNOB,rho_PNOB,
                                 mu_PHOS, sigma_PHOS,rho_PHOS,time_step,
                                 max_age,spawners_at_age_chinook,fecundity_at_age_chinook,
                                 reletive_fitness_,selection_, Nsteps, RRS_p = RRS_p_)
  
  
  Twisp_Chinook$population <- "Twisp Chinook"
  Twisp_Chinook$Species <- "Chinook"
  Twisp_Chinook$management <- "Integrated"
  data <- rbind(data,Twisp_Chinook)
  
  
  
  # Methow Chinook
  mu_PNOB <- 0.45

  sigma_PNOB  <- 2.28
  rho_PNOB  <- 0.16
  mu_PHOS  <- -0.22
  sigma_PHOS  <- 1.16
  rho_PHOS  <- 0.74
  
  Methow_Chinook <- simulate_data(mu_PNOB, sigma_PNOB,rho_PNOB,
                                  mu_PHOS, sigma_PHOS,rho_PHOS,time_step,
                                  max_age,spawners_at_age_chinook,fecundity_at_age_chinook,
                                  reletive_fitness_,selection_, Nsteps, RRS_p = RRS_p_)
  
  Methow_Chinook$population <- "Methow Chinook"
  Methow_Chinook$Species <- "Chinook"
  Methow_Chinook$management <- "Integrated"
  data <- rbind(data,Methow_Chinook)
  
  
  # Tucannon Chinook
  mu_PNOB <- 0.44

  sigma_PNOB  <- 1.02
  rho_PNOB  <- 0.32
  mu_PHOS  <- 0.00
  sigma_PHOS  <- 1.14
  rho_PHOS  <- 0.29
  
  Tucannon_Chinook <- simulate_data(mu_PNOB, sigma_PNOB,rho_PNOB,
                                    mu_PHOS, sigma_PHOS,rho_PHOS,time_step,
                                    max_age,spawners_at_age_chinook,fecundity_at_age_chinook,
                                    reletive_fitness_,selection_, Nsteps, RRS_p = RRS_p_)
  
  Tucannon_Chinook$population <- "Tucannon Chinook"
  Tucannon_Chinook$Species <- "Chinook"
  Tucannon_Chinook$management <- "Integrated"
  data <- rbind(data,Tucannon_Chinook)
  
  
  # Wenatchee Chinook
  mu_PNOB <- 5.30

  
  sigma_PNOB  <- 2.52
  rho_PNOB  <- 0.15
  mu_PHOS  <- -0.34
  sigma_PHOS  <- 1.05
  rho_PHOS  <- 0.40
  
  Wenatchee_Chinook <- simulate_data(mu_PNOB, sigma_PNOB,rho_PNOB,
                                     mu_PHOS, sigma_PHOS,rho_PHOS,time_step,
                                     max_age,spawners_at_age_chinook,fecundity_at_age_chinook,
                                     reletive_fitness_,selection_, Nsteps, RRS_p = RRS_p_)
  
  Wenatchee_Chinook$population <- "Wenatchee Chinook"
  Wenatchee_Chinook$Species <- "Chinook"
  Wenatchee_Chinook$management <- "Integrated"
  data <- rbind(data,Wenatchee_Chinook)
  
  summary_data <- data %>% 
    reshape2::melt(id.vars = c("t","population","Species","management"))%>%
    filter(t > round(Nsteps/2))%>%
    group_by(population,variable,Species,management)%>%
    filter(variable %in% c("zw","PHOS","PNOB"))%>%
    summarize(mean = mean(value),sd = sd(value))
  
  
  cast_summary_data <- summary_data %>% 
    reshape2::melt(id.var = c("variable","population","Species","management"),
                   variable.name = "statistic")%>%
    reshape2::dcast(population+Species+management~variable+statistic)
  
  
  
  write.csv(cast_summary_data,
            paste0("~/github/HatcheriesModeling/results/data/",file,"_chinnook.csv"))
  
}
