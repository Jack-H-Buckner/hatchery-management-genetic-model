update_bounds <- function(f,bounds,parms){
  lower <- f(bounds[1],parms)
  mid <- f(bounds[2],parms)
  upper <- f(bounds[3],parms)
  if(lower*mid < 0.0){
    bounds <- c(bounds[1],0.5*(bounds[1]+bounds[2]),bounds[2])
  }else{
    bounds <- c(bounds[2],0.5*(bounds[2]+bounds[3]),bounds[3])
  }
  return(bounds)
}

roots <- function(f,interval,parms,iter = 25){
  bounds <- c(interval[1],0.5*(interval[1]+interval[2]), interval[2])
  for(i in 1:iter){
    bounds <- update_bounds(f,bounds,parms)
  }
  return(bounds[2])
}