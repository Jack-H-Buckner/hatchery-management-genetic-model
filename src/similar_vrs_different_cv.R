
time_step <- function(model){
  model <- update_proportions(model)
  model <- reproduciton(model)
  model <- selection(model)
  return(model)
}

time_step_selection_timing <- function(model){
  model <- update_proportions(model)
  model <- reproduciton_with_selection(model)
  return(model)
}

simulation <- function(model, step_function, T_ = 5000){
  zw <- rep(0,T_)
  zc <- rep(0,T_)
  PHOS <- rep(0,T_)
  PNOB <- rep(0,T_)
  age_weights <- model@fecundity_at_age * model@spawners_at_age
  age_weights <- age_weights / sum(age_weights)
  for(t in 1:T_){
    model <- update_proportions(model)
    model <- step_function(model)
    PNOB[t] <- model@PNOB
    PHOS[t] <- model@PHOS
    zw[t] <- sum(age_weights * model@average_genotype_wild)
    Vw <- sum(age_weights*model@genotype_variance_wild)
    zc[t] <- sum(age_weights * model@average_genotype_hatchery)
  }
  
  max_z = model@optimum_genotype_hatchery
  return(list(zw = zw/max_z, zc = zc/max_z, PNOB = PNOB, PHOS = PHOS))
}


PNI <- function(model, step_function, T_ = 1000){
  model_det <- init_deterministic(model)
  vals <- simulation(model_det,step_function, T_ = T_)
  PNI <- 1-vals$zw[length(vals$zw)]
  return(PNI)
}


Solve_PHOS_target <- function(PHOS,PNI_,model,step_function, T_ ){
  model_det <- init_deterministic(model)
  model_PHOS <- update_PHOS(model_det,PHOS)
  return(PNI(model_PHOS,step_function,T_=T_) - PNI_)
}


solvePHOS <- function(PNI_,model,step_function,T_ = 1000){
  target = function(PHOS,p){
    val <- Solve_PHOS_target(PHOS,PNI_,model,step_function,T_)
    return(val)
  }
  roots(target, c(0.01,0.99),c())
}



zw_sd <- function(model,time_step,PNOB,PNI_,CVPHOS,T_=10000){
  model <- update_PNOB(model,PNOB)
  PHOS <- solvePHOS(PNI_,model,time_step, T_ = 250)
  model <- update_PHOS(model,PHOS)
  model <- update_sdPHOS(model,CVPHOS*PHOS)
  vals <- simulation(model, time_step_selection_timing, T_ = T_)
  vals <- list(sd = sd(vals$zw[round(T_/5):T_]), 
               mean = mean(vals$zw[round(T_/5):T_]),
               sdPHOS = sd(vals$PHOS), sdPNOB = sd(vals$PNOB),
               PHOS = model@PHOS,  PNOB = model@PNOB,
               p0.6 = sum(vals$zw[round(T_/5):T_] > 0.6),
               p0.5 = sum(vals$zw[round(T_/5):T_] > 0.5),
               p0.4 = sum(vals$zw[round(T_/5):T_] > 0.4),
               p0.3 = sum(vals$zw[round(T_/5):T_] > 0.3))
  return(vals)
}



similar_vrs_different_data_cv <- function(model,time_step,PNI_,CV,
                                          PNOB=seq(0.05,0.95, by = 0.1),T_=10000){
  # base scenario analysis
  sdzw <- rep(0,length(PNOB))
  Ezw <- rep(0,length(PNOB))
  PHOS_ <- rep(0,length(PNOB))
  PNOB_ <- rep(0,length(PNOB))
  sdPHOS <- rep(0,length(PNOB))
  sdPNOB <- rep(0,length(PNOB))
  p0.6 <- rep(0,length(PNOB))
  p0.5 <- rep(0,length(PNOB))
  p0.4 <- rep(0,length(PNOB))
  p0.3 <- rep(0,length(PNOB))
  i <- 0
  for(p in PNOB){
    i <- i+1
    print(i)
    vals <- zw_sd(model,time_step,p,PNI_,CV,T_=T_)
    sdzw[i] <- vals$sd
    Ezw[i] <- vals$mean
    PHOS_[i]<- vals$PHOS
    PNOB_[i]<- vals$PNOB
    sdPNOB[i]<-vals$sdPNOB
    sdPHOS[i]<-vals$sdPHOS
    p0.6 <- vals$p0.6
    p0.5 <- vals$p0.5
    p0.4 <- vals$p0.4
    p0.3 <- vals$p0.3
  }
  
  
  data <- data.frame(PNOB = PNOB, sdzw =sdzw, Ezw = Ezw, 
                     PHOS = PHOS_, PNOB_ = PNOB_,
                     sdPNOB = sdPNOB, sdPHOS = sdPHOS) %>%
    melt(id.var = "PNOB")
  return(data)
}

