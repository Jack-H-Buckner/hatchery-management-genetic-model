transformed_variance <- function(mu,sigma,rho,N = 10000){
  samples <- rep(0,N)
  x <- mu
  for(i in 1:N){
    x <- rho*x+rnorm(1,0.0,sigma*sqrt(1-rho^2))+mu*(1-rho)
    samples[i] <- x
  }
  transformed <- 1/(1+exp(-samples))
  corr <- cor(transformed[1:(length(samples)-1)],transformed[2:length(samples)])
  return(c(mean(transformed),sd(transformed),corr))
}

if(!(file.exists("results/data/mean_var_data.csv"))){
  mus <- seq(-5.0,5.0,0.25)
  sigmas <- seq(0.05,7.05,0.125)
  N <- length(mus)*length(sigmas)
  zeros <- rep(0,N)
  df = data.frame(mu=zeros, sigma=zeros, mean=zeros, sd=zeros)
  n <- 0
  for(mu in mus){
    for(sigma in sigmas){
        n<-n+1
        vals <- transformed_variance(mu,sigma,0.0,N=10000)
        df$mu[n]<-mu
        df$sigma[n]<- sigma
        df$mean[n]<-vals[1]
        df$sd[n]<-vals[2]
    }
  }

  write.csv(df, "~/github/AdaptiveManagmentHatcheryReform/results/data/mean_var_data.csv")
}else{
  df <- read.csv("~/github/AdaptiveManagmentHatcheryReform/results/data/mean_var_data.csv")
}


gam_means <- gam(log(mean/(1-mean)) ~ te(sigma,mu,k=4), data = df)


gam_sds <- gam(sd ~ te(sigma,I(mu^2),k=9), data = df)


predict_pars <- function(mu,sigma){
  mean <- predict(gam_means, data.frame(sigma = sigma, mu = mu))
  sd <- predict(gam_sds, data.frame(sigma = sigma, mu = mu))
  return(c(mean,sd))
}

pars_target <- function(x,p){
  vals <- predict_pars(x[1],x[2])
  return(sum( (c(vals[1],vals[2]) - c(log(p[1]/(1-p[1])), p[2]))^2))
}

solve_pars <- function(mean,sd){
  if(sd == 0.0){
    return(c(log(mean/(1-mean)),0.0))
  }
  target <- function(x){pars_target(x,c(mean,sd))}
  results <- Nelder_Mead(target,par = c(0.0,0.05), 
                               lower = c(-5.0,0.0001),
                               upper = c(5.0,5.0),
                      control = list(FtolAbs = 10^-10,XtolRel = 10^-11))
  results$par
}


