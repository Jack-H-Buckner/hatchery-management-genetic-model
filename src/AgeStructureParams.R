
# chinook
library(optimr)
spawners <- function(m,S,A=4){
  cohort <- 1
  spawners <- c()
  for(a in 1:A){
    cohort <- cohort * (1-m)
    spawners <- append(spawners, cohort*S[a])
    cohort <- cohort *(1-S[a])
  }
  return(spawners/sum(spawners))
}

maturation_proabilities <- function(age_proportions,m){
  target <- function(x){
    x <- 1/(1+exp(-x))
    x <- append(x,1.0)
    
    sum((age_proportions - spawners(m,x,A=length(age_proportions)))^2)
  }
  sol <- optimr(rep(0.5,length(age_proportions)-1),target)
  x <- 1/(1+exp(-sol$par))
  x <- append(x,1.0)
  x
}

chinook <- c(0.0,0.0,0.29,0.49,0.22)
Schinook <- maturation_proabilities(chinook ,0.2)
plot(chinook ,spawners(0.2,Schinook,A=5))
abline(0,1)

coho <- c(0.0,0.0,0.15,0.85,0.00)
Scoho <- maturation_proabilities(coho ,0.2)
plot(coho ,spawners(0.2,Scoho,A=5))
abline(0,1)

steelhead <- c(0.0,0.0,0.4,0.33,0.27)
Ssteelhead <- maturation_proabilities(steelhead ,0.2)
plot(steelhead ,spawners(0.2,Ssteelhead,A=5))
abline(0,1)


round(Schinook,digits = 2)
round(Scoho,digits = 2)
round(Ssteelhead,digits = 2)

