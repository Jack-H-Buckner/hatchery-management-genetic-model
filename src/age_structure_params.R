
age_dsn_spawners <- function(maturation,natural_mortality){
  A <- length(maturation); a <- 1; p <- rep(0,A)
  for(i in 1:A){
    a <- (1-natural_mortality)*a
    p[i] <- maturation[i]*a
    a <- (1-maturation[i])*a
  }
  return(p/sum(p))
}


age_dsn_ocean <- function(maturation,natural_mortality){
  A <- length(maturation); a <- 1; p <- rep(0,A)
  for(i in 1:A){
    a <- (1-natural_mortality)*a
    a <- (1-maturation[i])*a
    p[i] <- a
  }
  return(p/sum(p))
}

age_dsn_target_coho <- function(maturation){
  natural_mortality <- 0.2
  p <- age_dsn_spawners(maturation, natural_mortality)
  return(p/sum(p) - age_dsn_coho$p)
}

age_dsn_target_chinook <- function(maturation){
  natural_mortality <- 0.2
  p <- age_dsn_spawners(maturation, natural_mortality)
  return(p/sum(p) - age_dsn_chinook$p)
}

age_dsn_target_steelhead <- function(maturation){
  natural_mortality <- 0.2
  p <- age_dsn_spawners(maturation, natural_mortality)
  return(p/sum(p) - age_dsn_steelhead$p)
}


