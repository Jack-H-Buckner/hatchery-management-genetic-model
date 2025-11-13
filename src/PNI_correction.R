

PNIc <- function(PNOB,PHOS,Wc,Ww,Vc,Vw){ 
  N <- PNOB*Wc*Vw + Vc*Vw #(1-PHOS)*
  D <- PNOB*Wc*Vw + PHOS*Ww*Vc + Vc*Vw
  return(N/D)
}

PCIc <- function(PNOB,PHOS,Wc,Ww,Vc,Vw){ 
  N <- PHOS*Ww*Vc + Vc*Vw #(1-PNOB)*
  D <- PNOB*Wc*Vw + PHOS*Ww*Vc + Vc*Vw
  return(N/D)
}

Zw <- function(PNOB,PHOS,Wc,Ww,Vc,Vw,theta_c,theta_w){
  theta_c+(theta_w-theta_c)*PNIc(PNOB,PHOS,Wc,Ww,Vc,Vw)
}

Zc <- function(PNOB,PHOS,Wc,Ww,Vc,Vw,theta_c,theta_w){
  theta_w+(theta_c-theta_w)*PCIc(PNOB,PHOS,Wc,Ww,Vc,Vw)
}

cVar <- function(PNOB,PHOS,Wc,Ww,Vc,Vw,theta_c,theta_w){
  Zw_i <- Zw(PNOB,PHOS,Wc,Ww,Vc,Vw,theta_c,theta_w)
  Zc_i <- Zc(PNOB,PHOS,Wc,Ww,Vc,Vw,theta_c,theta_w)
  mean <- PNOB*Zw_i + (1-PNOB)*Zc_i
  PNOB*Zw_i^2 + (1-PNOB)*Zc_i^2 - mean^2
}


wVar <- function(PNOB,PHOS,Wc,Ww,Vc,Vw,theta_c,theta_w){
  Zw_i <- Zw(PNOB,PHOS,Wc,Ww,Vc,Vw,theta_c,theta_w)
  Zc_i <- Zc(PNOB,PHOS,Wc,Ww,Vc,Vw,theta_c,theta_w)
  mean <- (1-PHOS)*Zw_i + PHOS*Zc_i
  (1-PHOS)*Zw_i^2 + PHOS*Zc_i^2 - mean^2
}

wVprime <- function(PNOB,PHOS,Wc,Ww,Vc,Vw,theta_c,theta_w,Vr){
  wVar_i <- wVar(PNOB,PHOS,Wc,Ww,Vc,Vw,theta_c,theta_w)
  0.5*((1-PHOS)*Vw+PHOS*Vc+wVar_i)+Vr
}

cVprime <- function(PNOB,PHOS,Wc,Ww,Vc,Vw,theta_c,theta_w,Vr){
  cVar_i <- cVar(PNOB,PHOS,Wc,Ww,Vc,Vw,theta_c,theta_w)
  0.5*((1-PNOB)*Vc+PNOB*Vw+cVar_i)+Vr
}

target <- function(V,parms){
  Vw <- V[1];Vc <- V[2]
  PNOB<-parms[1];PHOS<-parms[2];Wc<-parms[3];Ww<-parms[4]
  theta_c<-parms[5];theta_w<-parms[6];Vr<-parms[7]
  wVar_i <- wVprime(PNOB,PHOS,Wc,Ww,Vc,Vw,theta_c,theta_w,Vr)
  cVar_i <- cVprime(PNOB,PHOS,Wc,Ww,Vc,Vw,theta_c,theta_w,Vr)
  v1<-Vw-wVar_i
  v2<-Vc-cVar_i
  return(c(v1,v2))
}


library(rootSolve)
solveVar <- function(PNOB,PHOS,Wc,Ww,theta_c,theta_w,Vr){
  p <- c(PNOB,PHOS,Wc,Ww,theta_c,theta_w,Vr)
  start <- c(2.0*Vr,2.0*Vr)
  v <- multiroot(target, start, parms = p)
  if(sum(v$f.root) > 10^-3){
    print("failed to converge")
  }
  return(v$root)
}

correctedPNI <- function(PNOB,PHOS,Wc,Ww,theta_c,theta_w,Vr){
  V <- solveVar(PNOB,PHOS,Wc,Ww,theta_c,theta_w,Vr)
  PNIc(PNOB,PHOS,Wc,Ww,V[2],V[1])
}

equilibrium <- function(PNOB,PHOS,Wc,Ww,theta_c,theta_w,Vr){
  V <- solveVar(PNOB,PHOS,Wc,Ww,theta_c,theta_w,Vr)
  Vw <- V[1]; Vc <- V[2]
  Zw <- Zw(PNOB,PHOS,Wc,Ww,Vc,Vw,theta_c,theta_w)
  Zc <- Zc(PNOB,PHOS,Wc,Ww,Vc,Vw,theta_c,theta_w)
  return(list(Zc = Zc, Zw = Zw, Vw = Vw, Vc = Vc))
}


targetPNI <- function(PHOS,parms){
  PNI<-parms[1];PNOB<-parms[2];Wc<-parms[3];Ww<-parms[4]
  theta_c<-parms[5];theta_w<-parms[6];Vr<-parms[7]
  PNI-correctedPNI(PNOB,PHOS[1],Wc,Ww,theta_c,theta_w,Vr)
}

update_bounds <- function(f,bounds,parms){
  lower <- targetPNI(bounds[1],parms)
  mid <- targetPNI(bounds[2],parms)
  upper <- targetPNI(bounds[3],parms)
  if(lower*mid < 0.0){
    bounds <- c(bounds[1],0.5*(bounds[1]+bounds[2]),bounds[2])
  }else{
    bounds <- c(bounds[2],0.5*(bounds[2]+bounds[3]),bounds[3])
  }
  return(bounds)
}

roots <- function(f,interval,parms,iter = 100){
  bounds <- c(interval[1],0.5*(interval[1]+interval[2]), interval[2])
  for(i in 1:iter){
    bounds <- update_bounds(f,bounds,parms)
  }
  return(bounds[2])
}


solvePHOS <- function(PNI,PNOB,Wc,Ww,theta_c,theta_w,Vr){
  p <- c(PNI,PNOB,Wc,Ww,theta_c,theta_w,Vr)
  roots(targetPNI, c(0,1),p)
}

PNOB <- 0.2
PNI <- 0.5
PHOS <- 0.45
Wc <- 10.0
Ww <- 10.0
theta_c <- 3.0
theta_w <- 0.0
Vr <- 0.5

PHOS <- solvePHOS(PNI,PNOB,Wc,Ww,theta_c,theta_w,Vr)
correctedPNI(PNOB,PHOS,Wc,Ww,theta_c,theta_w,Vr)
PHOS

