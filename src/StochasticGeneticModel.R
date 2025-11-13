# Defines a class to store the data required to define an age structured
# quantitative genetic model based on Ford 2002 and functions to represent
# the effects of section and reproduction on the mean genotype value.source
setClass("StochasticGeneticModel", 
     slots=list(
       name = "character",
       average_genotype_wild = "numeric", 
       average_genotype_hatchery = "numeric", 
       genotype_variance_wild = "numeric", 
       genotype_variance_hatchery = "numeric", 
       max_age = "numeric", 
       spawners_at_age = "numeric", 
       fecundity_at_age = "numeric", 
       PNOB = "numeric",
       sdPNOB = "numeric",
       x_PNOB = "numeric",
       mu_PNOB = "numeric", 
       sigma_PNOB = "numeric", 
       rho_PNOB = "numeric",
       PHOS = "numeric",
       sdPHOS = "numeric",
       x_PHOS = "numeric",
       mu_PHOS = "numeric", 
       sigma_PHOS = "numeric", 
       rho_PHOS = "numeric", 
       PHOS_PNOB_cor = "numeric",
       RRS_p = "numeric", # plastic effect of hatchery on reproductive success
       optimum_genotype_wild = "numeric", 
       optimum_genotype_hatchery = "numeric", 
       selection_wild = "numeric", 
       selection_hatchery = "numeric", 
       recombination_variance = "numeric")
)

equibrium_genetic_variance <- function(recombination_variance,selection_){
  a = selection_
  b = (0.5-recombination_variance*selection_)
  c = -recombination_variance
  return((-b+sqrt(b^2-4*a*c))/(2*a))
}


average_fitness <- function(average_genotype,genotype_variance,optimum_genotype, selection_){
  s <- selection_
  mu <- average_genotype
  V <- genotype_variance
  theta <- optimum_genotype
  V1 = (1/V + s)^(-1)
  mu1 = (mu/V + s*theta)*V1
  w <-  exp(-1/2*((mu/sqrt(V))^2 + s*theta^2 -(mu1/sqrt(V1))^2))
  w <- w * sqrt(V1/V)
  return(w)
}

reletive_fitness <- function(opt_wild,opt_hatchery,selection_,recombination_variance){
  equilibrium_variance <- equibrium_genetic_variance(recombination_variance,selection_)
  fitness_wild <- average_fitness(opt_wild,equilibrium_variance,opt_wild,selection_)
  fitness_hatchery <- average_fitness(opt_wild,equilibrium_variance,opt_hatchery,selection_)
  return(fitness_hatchery/fitness_wild)
}


solve_trait_difference <- function(reletive_fitness_,selection_,recombination_variance){
  FUN <- function(x){
    val <- reletive_fitness_ - reletive_fitness(0.0,x,selection_,recombination_variance)
    return(val)
  }
  vals <- fzero(FUN,c(0.0,40.0*recombination_variance))
  if(vals$fval^2 > 10^-4){stop("root finder did not converge")}
  return(vals$x)
}

init <- function(PNOB,sdPNOB,CorPNOB,PHOS, sdPHOS,CorPHOS,PHOS_PNOB_cor,
                 max_age,spawners_at_age,fecundity_at_age,
                 reletive_fitness_,selection_,RRS_p=1){
  
  
  # solve auto regressive parameters
  v <- solve_pars(PHOS,sdPHOS)
  mu_PHOS <- v[1]; sigma_PHOS <- v[2]; rho_PHOS <- CorPHOS
  
  v <- solve_pars(PNOB,sdPNOB)
  mu_PNOB <- v[1]; sigma_PNOB <- v[2]; rho_PNOB <- CorPNOB
  
  
  # solve for trait differences
  recombination_variance <- 0.5
  genotype_variance <- equibrium_genetic_variance(recombination_variance,selection_)
  
  opt_hatchery <- solve_trait_difference(reletive_fitness_,selection_,recombination_variance)
  
  optimum_genotype_wild = 0.0
  optimum_genotype_hatchery = opt_hatchery
  
  genotype_wild <- rep(0.0,max_age)
  genotype_hatchery <- rep(0.0,max_age)
  
  genotype_variance_wild <- rep(genotype_variance,max_age)
  genotype_variance_hatchery <- rep(genotype_variance,max_age)
  
  selection_wild = 1/sqrt(selection_)
  selection_hatchery = 1/sqrt(selection_)
  
  
  model <- new("StochasticGeneticModel",
       name = "model",
       average_genotype_wild = genotype_wild,
       average_genotype_hatchery = genotype_hatchery, 
       genotype_variance_wild = genotype_variance_wild, 
       genotype_variance_hatchery = genotype_variance_hatchery,
       max_age = max_age,
       spawners_at_age = spawners_at_age,
       fecundity_at_age = fecundity_at_age,
       PNOB = PNOB, sdPHOS = sdPHOS, x_PNOB = mu_PNOB, mu_PNOB = mu_PNOB, sigma_PNOB = sigma_PNOB, rho_PNOB = rho_PNOB,
       PHOS = PHOS, sdPNOB = sdPNOB,x_PHOS = mu_PHOS, mu_PHOS = mu_PHOS, sigma_PHOS = sigma_PHOS, rho_PHOS = rho_PHOS,
       PHOS_PNOB_cor = PHOS_PNOB_cor,
       RRS_p = RRS_p,
       optimum_genotype_wild = optimum_genotype_wild,
       optimum_genotype_hatchery = optimum_genotype_hatchery,
       selection_wild = selection_wild,
       selection_hatchery = selection_hatchery,
       recombination_variance = recombination_variance
  )
  return(model)
}


init_2 <- function(mu_PNOB, sigma_PNOB,rho_PNOB,mu_PHOS,sigma_PHOS,rho_PHOS,PHOS_PNOB_cor,
                 max_age,spawners_at_age,fecundity_at_age,
                 reletive_fitness_,selection_,RRS_p=1){
  
  # solve mean and var from logit space parameters 
  v <- predict_pars(mu_PHOS,sigma_PHOS)
  PHOS <- v[1]; sdPHOS <- v[2] 
  
  v <- predict_pars(mu_PNOB,sigma_PNOB)
  PNOB <- v[1]; sdPNOB <- v[2] 
  
  
  # solve for trait differences
  recombination_variance <- 0.5
  genotype_variance <- equibrium_genetic_variance(recombination_variance,selection_)
  
  opt_hatchery <- solve_trait_difference(reletive_fitness_,selection_,recombination_variance)
  
  optimum_genotype_wild = 0.0
  optimum_genotype_hatchery = opt_hatchery
  
  genotype_wild <- rep(0.0,max_age)
  genotype_hatchery <- rep(0.0,max_age)
  
  genotype_variance_wild <- rep(genotype_variance,max_age)
  genotype_variance_hatchery <- rep(genotype_variance,max_age)
  
  selection_wild = 1/sqrt(selection_)
  selection_hatchery = 1/sqrt(selection_)
  
  
  model <- new("StochasticGeneticModel",
               name = "model",
               average_genotype_wild = genotype_wild,
               average_genotype_hatchery = genotype_hatchery, 
               genotype_variance_wild = genotype_variance_wild, 
               genotype_variance_hatchery = genotype_variance_hatchery,
               max_age = max_age,
               spawners_at_age = spawners_at_age,
               fecundity_at_age = fecundity_at_age,
               PNOB = PNOB, sdPHOS = sdPHOS, x_PNOB = mu_PNOB, mu_PNOB = mu_PNOB, sigma_PNOB = sigma_PNOB, rho_PNOB = rho_PNOB,
               PHOS = PHOS, sdPNOB = sdPNOB,x_PHOS = mu_PHOS, mu_PHOS = mu_PHOS, sigma_PHOS = sigma_PHOS, rho_PHOS = rho_PHOS,
               PHOS_PNOB_cor = PHOS_PNOB_cor,
               RRS_p = RRS_p,
               optimum_genotype_wild = optimum_genotype_wild,
               optimum_genotype_hatchery = optimum_genotype_hatchery,
               selection_wild = selection_wild,
               selection_hatchery = selection_hatchery,
               recombination_variance = recombination_variance
  )
  return(model)
}

init_deterministic <- function(model){
  new_model <- new("StochasticGeneticModel",
               name = "model",
               average_genotype_wild = model@average_genotype_wild,
               average_genotype_hatchery = model@average_genotype_hatchery, 
               genotype_variance_wild = model@genotype_variance_wild, 
               genotype_variance_hatchery = model@genotype_variance_hatchery,
               max_age = model@max_age,
               spawners_at_age = model@spawners_at_age,
               fecundity_at_age = model@fecundity_at_age,
               PNOB = model@PNOB, sdPNOB = 0.0, x_PNOB = model@x_PNOB, mu_PNOB = model@mu_PNOB, sigma_PNOB = 0, rho_PNOB = 0,
               PHOS = model@PHOS, sdPHOS = 0.0,x_PHOS = model@x_PHOS, mu_PHOS = model@mu_PHOS, sigma_PHOS = 0, rho_PHOS = 0,
               PHOS_PNOB_cor = 0,
               RRS_p = model@RRS_p,
               optimum_genotype_wild = model@optimum_genotype_wild,
               optimum_genotype_hatchery = model@optimum_genotype_hatchery,
               selection_wild = model@selection_wild,
               selection_hatchery = model@selection_hatchery,
               recombination_variance = model@recombination_variance
  )
  return(new_model)
}


update_PHOS <- function(model,PHOS){

  v <- solve_pars(PHOS,model@sdPHOS)
  mu_PHOS <- v[1]; sigma_PHOS <- v[2]
  
  new_model <- new("StochasticGeneticModel",
                   name = "model",
                   average_genotype_wild = model@average_genotype_wild,
                   average_genotype_hatchery = model@average_genotype_hatchery, 
                   genotype_variance_wild = model@genotype_variance_wild, 
                   genotype_variance_hatchery = model@genotype_variance_hatchery,
                   max_age = model@max_age,
                   spawners_at_age = model@spawners_at_age,
                   fecundity_at_age = model@fecundity_at_age,
                   PNOB = model@PNOB, sdPNOB = model@sdPNOB, x_PNOB = model@x_PNOB, mu_PNOB = model@mu_PNOB, sigma_PNOB = model@sigma_PNOB, rho_PNOB = model@rho_PNOB,
                   PHOS = PHOS, sdPHOS = model@sdPHOS,x_PHOS = mu_PHOS, mu_PHOS = mu_PHOS, sigma_PHOS = sigma_PHOS, rho_PHOS = model@rho_PHOS,
                   PHOS_PNOB_cor = model@PHOS_PNOB_cor,
                   RRS_p = model@RRS_p,
                   optimum_genotype_wild = model@optimum_genotype_wild,
                   optimum_genotype_hatchery = model@optimum_genotype_hatchery,
                   selection_wild = model@selection_wild,
                   selection_hatchery = model@selection_hatchery,
                   recombination_variance = model@recombination_variance
  )
  return(new_model)
}


update_sdPHOS <- function(model,sdPHOS){
  
  v <- solve_pars(model@PHOS,sdPHOS)
  mu_PHOS <- v[1]; sigma_PHOS <- v[2]
  
  new_model <- new("StochasticGeneticModel",
                   name = "model",
                   average_genotype_wild = model@average_genotype_wild,
                   average_genotype_hatchery = model@average_genotype_hatchery, 
                   genotype_variance_wild = model@genotype_variance_wild, 
                   genotype_variance_hatchery = model@genotype_variance_hatchery,
                   max_age = model@max_age,
                   spawners_at_age = model@spawners_at_age,
                   fecundity_at_age = model@fecundity_at_age,
                   PNOB = model@PNOB, sdPNOB = model@sdPNOB, x_PNOB = model@x_PNOB, mu_PNOB = model@mu_PNOB, sigma_PNOB = model@sigma_PNOB, rho_PNOB = model@rho_PNOB,
                   PHOS = PHOS, sdPHOS = model@sdPHOS,x_PHOS = mu_PHOS, mu_PHOS = mu_PHOS, sigma_PHOS = sigma_PHOS, rho_PHOS = model@rho_PHOS,
                   PHOS_PNOB_cor = model@PHOS_PNOB_cor,
                   RRS_p = model@RRS_p,
                   optimum_genotype_wild = model@optimum_genotype_wild,
                   optimum_genotype_hatchery = model@optimum_genotype_hatchery,
                   selection_wild = model@selection_wild,
                   selection_hatchery = model@selection_hatchery,
                   recombination_variance = model@recombination_variance
  )
  return(new_model)
}


update_PNOB <- function(model,PNOB){

  v <- solve_pars(PNOB,model@sdPNOB)
  mu_PNOB <- v[1]; sigma_PNOB <- v[2]
  
  new_model <- new("StochasticGeneticModel",
                   name = "model",
                   average_genotype_wild = model@average_genotype_wild,
                   average_genotype_hatchery = model@average_genotype_hatchery, 
                   genotype_variance_wild = model@genotype_variance_wild, 
                   genotype_variance_hatchery = model@genotype_variance_hatchery,
                   max_age = model@max_age,
                   spawners_at_age = model@spawners_at_age,
                   fecundity_at_age = model@fecundity_at_age,
                   PNOB = PNOB, sdPNOB = model@sdPNOB, x_PNOB = mu_PNOB, mu_PNOB = mu_PNOB, sigma_PNOB = sigma_PNOB, rho_PNOB = model@rho_PNOB,
                   PHOS = model@PHOS, sdPHOS = model@sdPHOS, x_PHOS = model@x_PHOS, mu_PHOS = model@mu_PHOS, sigma_PHOS = model@sigma_PHOS, rho_PHOS = model@rho_PHOS,
                   PHOS_PNOB_cor = model@PHOS_PNOB_cor,
                   RRS_p = model@RRS_p,
                   optimum_genotype_wild = model@optimum_genotype_wild,
                   optimum_genotype_hatchery = model@optimum_genotype_hatchery,
                   selection_wild = model@selection_wild,
                   selection_hatchery = model@selection_hatchery,
                   recombination_variance = model@recombination_variance
  )
  return(new_model)
}


update_proportions <- function(population) 0 

setGeneric(
  "update_proportions", 
  function(population) standardGeneric("update_proportions")
)

setMethod(
  "update_proportions",
  signature("StochasticGeneticModel"),
  function(population){
    
    corr = population@PHOS_PNOB_cor
    rands <- rnorm(2)
    eps1 <- (sqrt(1-corr^2)*rands[2]  + corr*rands[1])/sqrt((1-corr^2)+corr^2)
    eps2 <- rands[1]
    
    # PHOS
    rho_PHOS <- population@rho_PHOS
    x_PHOS <- rho_PHOS*population@x_PHOS+ (1-rho_PHOS)*population@mu_PHOS
    x_PHOS <- x_PHOS + population@sigma_PHOS*sqrt(1-rho_PHOS^2)*eps1
    PHOS <- 1/(1+exp(-x_PHOS))
    
    # PNOB
    rho_PNOB <- population@rho_PNOB
    x_PNOB <- rho_PNOB*population@x_PNOB+ (1-rho_PNOB)*population@mu_PNOB
    x_PNOB <- x_PNOB + population@sigma_PNOB*sqrt(1-rho_PNOB^2)*eps2
    PNOB <- 1/(1+exp(-x_PNOB))
  
    
    population@x_PNOB <- x_PNOB
    population@x_PHOS <- x_PHOS
    population@PNOB <- PNOB
    population@PHOS <- PHOS
    
    return(population)
  }
)

mixture_mean <- function(weights,means){
  return(sum(weights*means))
}

mixture_variance <- function(weights,means,varinaces){
  V <- sum(weights*varinaces)
  m2 <- sum(weights*means^2)
  Em2 <- sum(weights*means)^2
  return(V+m2-Em2)
}

selection_survival <- function(average_genotype, genotype_variance, optimum_genotype, selection){
  s <- 1/(selection^2)
  mu <- average_genotype
  V <- genotype_variance
  theta <- optimum_genotype
  
  V1 = (1/V + s)^(-1)
  mu1 = (mu/V + s*theta)*V1
  
  p <-  exp(-1/2*((mu/sqrt(V))^2 + s*theta^2 -(mu1/sqrt(V1))^2))
  p <- p * sqrt(V1/V)
  
  return(p)
}

reproduciton <- function(population) 0 
setGeneric(
  "reproduciton", 
  function(population) standardGeneric("reproduciton")
)
setMethod(
  "reproduciton",
  signature("StochasticGeneticModel"),
  function(population){
    # compute average genotypes 
    age_weights <- population@fecundity_at_age * population@spawners_at_age
    total <- sum(age_weights)
    wild_spawners_weights <- c((1-population@RRS_p*population@PHOS)*age_weights,population@RRS_p*population@PHOS*age_weights)/total
    hatchery_spawners_weights <- c(population@PNOB*age_weights,(1-population@PNOB)*age_weights)/total
    
    spawners_means <- c(population@average_genotype_wild,population@average_genotype_hatchery)
    spawners_varinaces <- c(population@genotype_variance_wild,population@genotype_variance_hatchery)
    
    average_genotype_wild_age0 <- mixture_mean(wild_spawners_weights,spawners_means)
    genotype_variance_wild_age0 <- mixture_variance(wild_spawners_weights,spawners_means,spawners_varinaces)
    
    average_genotype_hatchery_age0 <- mixture_mean(hatchery_spawners_weights,spawners_means)
    genotype_variance_hatchery_age0 <- mixture_variance(hatchery_spawners_weights,spawners_means,spawners_varinaces)
    
    
    # increment age structure 
    population@average_genotype_wild[2:population@max_age] <- population@average_genotype_wild[1:(population@max_age-1)]
    population@average_genotype_hatchery[2:population@max_age] <- population@average_genotype_hatchery[1:(population@max_age-1)]
    population@genotype_variance_wild[2:population@max_age] <- population@genotype_variance_wild[1:(population@max_age-1)]
    population@genotype_variance_hatchery[2:population@max_age] <- population@genotype_variance_hatchery[1:(population@max_age-1)]
    
    population@average_genotype_wild[1] <- average_genotype_wild_age0
    population@average_genotype_hatchery[1] <- average_genotype_hatchery_age0
    population@genotype_variance_wild[1] <- 0.5*genotype_variance_wild_age0+population@recombination_variance
    population@genotype_variance_hatchery[1] <- 0.5*genotype_variance_hatchery_age0+population@recombination_variance
    return(population)
  }
)

# compute effect of selection on the phenotype distribution 
update_mean_genotype<- function(average_genotype,genotype_variance,optimum_genotype,selection_){
  num = average_genotype*selection_^2+optimum_genotype*genotype_variance
  den = selection_^2+genotype_variance
  return(num/den)
}

# compute effect of selection on the phenotype distribution 
update_genotype_variance<- function(genotype_variance,selection_){
  var <- (1/(selection_^2)+1/genotype_variance)^-1
  return(var)
}


selection<- function(population) 0
setGeneric(
  "selection",
  function(population) standardGeneric("selection")
)
setMethod(
  "selection",
  signature("StochasticGeneticModel"),
  function(population){
    mean_genotype_wild <- update_mean_genotype(population@average_genotype_wild[1],
                                               population@genotype_variance_wild[1],
                                               population@optimum_genotype_wild,
                                               population@selection_wild)
    
    mean_genotype_hatchery <- update_mean_genotype(population@average_genotype_hatchery[1],
                                                   population@genotype_variance_hatchery[1],
                                                   population@optimum_genotype_hatchery,
                                                   population@selection_hatchery)
    
    
    # change in phenotype
    population@average_genotype_wild[1]<-mean_genotype_wild
    population@average_genotype_hatchery[1]<-mean_genotype_hatchery
    population@genotype_variance_wild[1]<-update_genotype_variance(population@genotype_variance_wild[1],population@selection_wild)
    population@genotype_variance_hatchery[1]<-update_genotype_variance(population@genotype_variance_hatchery[1],population@selection_hatchery)
    return(population)
  }
)




reproduciton_with_selection <- function(population) 0 
setGeneric(
  "reproduciton_with_selection", 
  function(population) standardGeneric("reproduciton_with_selection")
)
setMethod(
  "reproduciton_with_selection",
  signature("StochasticGeneticModel"),
  function(population){
    # collect genotypes before selection 
    age_weights <- population@fecundity_at_age * population@spawners_at_age
    total <- sum(age_weights)
    wild_spawners_weights <- c((1-population@PHOS)*age_weights,population@PHOS*age_weights)/total
    hatchery_spawners_weights <- c(population@PNOB*age_weights,(1-population@PNOB)*age_weights)/total
    
    spawners_means <- c(population@average_genotype_wild,population@average_genotype_hatchery)
    spawners_varinaces <- c(population@genotype_variance_wild,population@genotype_variance_hatchery)
    
    # compute effect of selection on spawning genotype dsns
    
    # natural selection 
    for(i in 1:length(wild_spawners_weights)){
      wild_spawners_weights[i] <- selection_survival(spawners_means[i],spawners_varinaces[i],population@optimum_genotype_wild,population@selection_wild) * wild_spawners_weights[i]
    }
    wild_spawners_weights <- wild_spawners_weights / sum(wild_spawners_weights)
    
    wild_spawners_means <- rep(0,length(spawners_means))
    for(i in 1:length(spawners_means)){
      wild_spawners_means[i] <- update_mean_genotype(spawners_means[i],spawners_varinaces[i],population@optimum_genotype_wild,population@selection_wild)
    }
    wild_spawner_variances <- rep(0,length(spawners_means))
    for(i in 1:length(spawners_means)){
      wild_spawner_variances[i] <- update_genotype_variance(spawners_varinaces[i],population@selection_wild)
    }
    
    # domestication selection 
    for(i in 1:length(hatchery_spawners_weights)){
      hatchery_spawners_weights[i] <- selection_survival(spawners_means[i],spawners_varinaces[i],population@optimum_genotype_hatchery,population@selection_hatchery) * hatchery_spawners_weights[i]
    }
    hatchery_spawners_weights <- hatchery_spawners_weights / sum(hatchery_spawners_weights)
    
    hatchery_spawners_means <- rep(0,length(spawners_means))
    for(i in 1:length(spawners_means)){
      hatchery_spawners_means[i] <- update_mean_genotype(spawners_means[i],spawners_varinaces[i],population@optimum_genotype_hatchery,population@selection_hatchery)
    }
    hatchery_spawner_variances <- rep(0,length(spawners_means))
    for(i in 1:length(spawners_means)){
      hatchery_spawner_variances[i] <- update_genotype_variance(spawners_varinaces[i],population@selection_hatchery)
    }
    
    
    
    # compute genotypes of next cohort
    average_genotype_wild_age0 <- mixture_mean(wild_spawners_weights,wild_spawners_means)
    genotype_variance_wild_age0 <- mixture_variance(wild_spawners_weights,wild_spawners_means,wild_spawner_variances)
    
    average_genotype_hatchery_age0 <- mixture_mean(hatchery_spawners_weights,hatchery_spawners_means)
    genotype_variance_hatchery_age0 <- mixture_variance(hatchery_spawners_weights,hatchery_spawners_means,hatchery_spawner_variances)
    
    
    # increment age structure 
    population@average_genotype_wild[2:population@max_age] <- population@average_genotype_wild[1:(population@max_age-1)]
    population@average_genotype_hatchery[2:population@max_age] <- population@average_genotype_hatchery[1:(population@max_age-1)]
    population@genotype_variance_wild[2:population@max_age] <- population@genotype_variance_wild[1:(population@max_age-1)]
    population@genotype_variance_hatchery[2:population@max_age] <- population@genotype_variance_hatchery[1:(population@max_age-1)]
    
    population@average_genotype_wild[1] <- average_genotype_wild_age0
    population@average_genotype_hatchery[1] <- average_genotype_hatchery_age0
    population@genotype_variance_wild[1] <- 0.5*genotype_variance_wild_age0+population@recombination_variance
    population@genotype_variance_hatchery[1] <- 0.5*genotype_variance_hatchery_age0+population@recombination_variance
    
    return(population)
  }
)

