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

simulation <- function(model, step_function, T_ = 500){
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


zw <- function(model,step_function){
  T_ = 1000
  burnin = 990
  v <- simulation(model,step_function,T_=T_)
  zw <- mean(v$zw[burnin:T_])
  return(zw )
} 


dzwdPNOB <- function(model,step_function,PNOB,PHOS){
  h = 10^-3
  model <- update_PNOB(model,PNOB)
  model <- update_PHOS(model,PHOS)
  model_h <- update_PNOB(model,PNOB+h)
  return((zw(model,step_function) - zw(model_h,step_function))/h)
}

dzwdPHOS <- function(model,step_function,PNOB,PHOS){
  h = 10^-3
  model <- update_PNOB(model,PNOB)
  model <- update_PHOS(model,PHOS)
  model_h <- update_PHOS(model,PHOS+h)
  return((zw(model,step_function) - zw(model_h,step_function))/h)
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
  roots(target, c(0.01,0.99), c())
}


similar_vrs_different_data <- function(model,PNI_,step_function,PNOB=seq(0.05,0.95, by = 0.1)){
  # base scenario analysis
  dzwdPHOS_ <- rep(0,length(PNOB))
  dzwdPNOB_ <- rep(0,length(PNOB))
  PHOS_ <- rep(0,length(PNOB))
  PNOB_ <- rep(0,length(PNOB))

  i <- 0
  for(p in PNOB){
    i <- i+1
    print(100*i/length(PNOB))
    model <- update_PNOB(model,p)
    PHOS <- solvePHOS(PNI_,model,step_function)
    model <- update_PHOS(model,PHOS)
    print(model@PNOB)
    print(model@PHOS)
    dzwdPNOB_[i] <- dzwdPNOB(model,step_function,p,PHOS)
    dzwdPHOS_[i] <- dzwdPHOS(model,step_function,p,PHOS)
    PHOS_[i] <- PHOS
  }
  
  
  data <- data.frame(PNOB = PNOB, PHOS = PHOS_, 
                     dzwdPNOB = dzwdPNOB_, dzwdPHOS = dzwdPHOS_) %>%
    melt(id.var = "PNOB")
  
  return(data)
}


# base parameter case
PNOB <- 0.1; sdPNOB <- 0.0; CorPNOB <- 0.0
PHOS <- 0.1; sdPHOS <- 0.0; CorPHOS <- 0.0
PHOS_PNOB_cor <- 0

model <- init(PNOB,sdPNOB,CorPNOB,PHOS, sdPHOS,CorPHOS,PHOS_PNOB_cor,
              max_age,spawners_at_age_chinook,fecundity_at_age_chinook,
              reletive_fitness_,selection_,RRS_p=RRS_p_)


PNI_ = 0.5
df <- similar_vrs_different_data(model,PNI_,time_step,PNOB=seq(0.025,0.975, by = 0.1))
df$PNI <- PNI_
PNI_ = 0.667
df_2 <- similar_vrs_different_data(model,PNI_,time_step,PNOB=seq(0.025,0.975, by = 0.1))
df_2$PNI <- PNI_
PNI_ = 0.85
df_3 <- similar_vrs_different_data(model,PNI_,time_step,PNOB=seq(0.025,0.975, by = 0.1))
df_3$PNI <- PNI_

dat <- rbind(df,df_2)%>%rbind(df_3)



dat_cast <- dcast(dat,  PNOB + PNI ~variable) %>%
  mutate(ePNOB = PNOB*dzwdPNOB, ePHOS = PHOS*dzwdPHOS)%>%
  melt(id.vars = c("PNOB","PNI"))%>%
  filter(variable != "PHOS")
dat_cast$metric <- c(rep("sensitivity",60),rep("Elasticity",60))
dat_cast$parameters <- c(rep("PNOB",30),rep("PHOS",30),rep("PNOB",30),rep("PHOS",30))


ggplot(dat_cast,
       aes(x = PNOB, y = -value, color = as.factor(PNI)))+
  geom_line(linewidth = 1.5)+theme_bw()+
  geom_hline(aes(yintercept = 0), linetype = 2)+
  facet_grid(metric~parameters,scales = "free")+
  scale_color_manual(values = palette_3, name = "Target PNI")+
  ylab("Effect on domesticatin of the wild popualtion")+
  theme(axis.title = element_text(size = 20),
        axis.text = element_text(size = 16),
        strip.text = element_text(size = 20),
        legend.title = element_text(size = 20),
        legend.text = element_text(size = 16))


ggsave("~/github/HatcheriesModeling/results/figures/sim_diff_sensitivity.png",
       height = 6, width = 9)

# higher relative fitness
PNOB <- 0.1; sdPNOB <- 0.0; CorPNOB <- 0.0
PHOS <- 0.1; sdPHOS <- 0.0; CorPHOS <- 0.0
PHOS_PNOB_cor <- 0
reletive_fitness_higher <- 0.7

model <- init(PNOB,sdPNOB,CorPNOB,PHOS, sdPHOS,CorPHOS,PHOS_PNOB_cor,
              max_age,spawners_at_age_chinook,fecundity_at_age_chinook,
              reletive_fitness_higher,selection_,RRS_p=RRS_p_)

PNI_ = 0.5
df <- similar_vrs_different_data(model,PNI_,time_step,PNOB=seq(0.025,0.975, by = 0.1))
df$PNI <- PNI_
PNI_ = 0.667
df_2 <- similar_vrs_different_data(model,PNI_,time_step,PNOB=seq(0.025,0.975, by = 0.1))
df_2$PNI <- PNI_
PNI_ = 0.85
df_3 <- similar_vrs_different_data(model,PNI_,time_step,PNOB=seq(0.025,0.975, by = 0.1))
df_3$PNI <- PNI_

dat <- rbind(df,df_2)%>%rbind(df_3)


dat_cast <- dcast(dat,  PNOB + PNI ~variable) %>%
  mutate(ePNOB = PNOB*dzwdPNOB, ePHOS = PHOS*dzwdPHOS)%>%
  melt(id.vars = c("PNOB","PNI"))%>%
  filter(variable != "PHOS")
dat_cast$metric <- c(rep("sensitivity",60),rep("Elasticity",60))
dat_cast$parameters <- c(rep("PNOB",30),rep("PHOS",30),rep("PNOB",30),rep("PHOS",30))


ggplot(dat_cast,
       aes(x = PNOB, y = -value, color = as.factor(PNI)))+
  geom_line(linewidth = 1.5)+theme_bw()+
  geom_hline(aes(yintercept = 0), linetype = 2)+
  facet_grid(metric~parameters,scales = "free")+
  scale_color_manual(values = palette_3, name = "Target PNI")+
  ylab("Effect on domesticatin of the wild popualtion")+
  theme(axis.title = element_text(size = 20),
        axis.text = element_text(size = 16),
        strip.text = element_text(size = 20),
        legend.title = element_text(size = 20),
        legend.text = element_text(size = 16))


ggsave("~/github/HatcheriesModeling/results/figures/sim_diff_higher_fitness_sensitivity.png",
       height = 6, width = 9)



# lower relative fitness

PNOB <- 0.1; sdPNOB <- 0.0; CorPNOB <- 0.0
PHOS <- 0.1; sdPHOS <- 0.0; CorPHOS <- 0.0
PHOS_PNOB_cor <- 0
reletive_fitness_lower <- 0.1

model <- init(PNOB,sdPNOB,CorPNOB,PHOS, sdPHOS,CorPHOS,PHOS_PNOB_cor,
              max_age,spawners_at_age_chinook,fecundity_at_age_chinook,
              reletive_fitness_lower,selection_,RRS_p=RRS_p_)

PNI_ = 0.5
df <- similar_vrs_different_data(model,PNI_,time_step,PNOB=seq(0.025,0.975, by = 0.1))
df$PNI <- PNI_
PNI_ = 0.667
df_2 <- similar_vrs_different_data(model,PNI_,time_step,PNOB=seq(0.025,0.975, by = 0.1))
df_2$PNI <- PNI_
PNI_ = 0.85
df_3 <- similar_vrs_different_data(model,PNI_,time_step,PNOB=seq(0.025,0.975, by = 0.1))
df_3$PNI <- PNI_

dat <- rbind(df,df_2)%>%rbind(df_3)


dat_cast <- dcast(dat,  PNOB + PNI ~variable) %>%
  mutate(ePNOB = PNOB*dzwdPNOB, ePHOS = PHOS*dzwdPHOS)%>%
  melt(id.vars = c("PNOB","PNI"))%>%
  filter(variable != "PHOS")
dat_cast$metric <- c(rep("sensitivity",60),rep("Elasticity",60))
dat_cast$parameters <- c(rep("PNOB",30),rep("PHOS",30),rep("PNOB",30),rep("PHOS",30))


ggplot(dat_cast,
       aes(x = PNOB, y = -value, color = as.factor(PNI)))+
  geom_line(linewidth = 1.5)+theme_bw()+
  geom_hline(aes(yintercept = 0), linetype = 2)+
  facet_grid(metric~parameters,scales = "free")+
  scale_color_manual(values = palette_3, name = "Target PNI")+
  ylab("Effect on domesticatin of the wild popualtion")+
  theme(axis.title = element_text(size = 20),
        axis.text = element_text(size = 16),
        strip.text = element_text(size = 20),
        legend.title = element_text(size = 20),
        legend.text = element_text(size = 16))


ggsave("~/github/HatcheriesModeling/results/figures/sim_diff_lower_fitness_sensitivity.png",
       height = 6, width = 9)



# higher selection strength
PNOB <- 0.1; sdPNOB <- 0.0; CorPNOB <- 0.0
PHOS <- 0.1; sdPHOS <- 0.0; CorPHOS <- 0.0
PHOS_PNOB_cor <- 0
selection_higher <- 0.1
model <- init(PNOB,sdPNOB,CorPNOB,PHOS, sdPHOS,CorPHOS,PHOS_PNOB_cor,
              max_age,spawners_at_age_chinook,fecundity_at_age_chinook,
              reletive_fitness_,selection_higher,RRS_p=RRS_p_)


PNI_ = 0.5
df <- similar_vrs_different_data(model,PNI_,time_step,PNOB=seq(0.025,0.975, by = 0.1))
df$PNI <- PNI_
PNI_ = 0.667
df_2 <- similar_vrs_different_data(model,PNI_,time_step,PNOB=seq(0.025,0.975, by = 0.1))
df_2$PNI <- PNI_
PNI_ = 0.85
df_3 <- similar_vrs_different_data(model,PNI_,time_step,PNOB=seq(0.025,0.975, by = 0.1))
df_3$PNI <- PNI_

dat <- rbind(df,df_2)%>%rbind(df_3)



dat_cast <- dcast(dat,  PNOB + PNI ~variable) %>%
  mutate(ePNOB = PNOB*dzwdPNOB, ePHOS = PHOS*dzwdPHOS)%>%
  melt(id.vars = c("PNOB","PNI"))%>%
  filter(variable != "PHOS")
dat_cast$metric <- c(rep("sensitivity",60),rep("Elasticity",60))
dat_cast$parameters <- c(rep("PNOB",30),rep("PHOS",30),rep("PNOB",30),rep("PHOS",30))


ggplot(dat_cast,
       aes(x = PNOB, y = -value, color = as.factor(PNI)))+
  geom_line(linewidth = 1.5)+theme_bw()+
  geom_hline(aes(yintercept = 0), linetype = 2)+
  facet_grid(metric~parameters,scales = "free")+
  scale_color_manual(values = palette_3, name = "Target PNI")+
  ylab("Effect on domesticatin of the wild popualtion")+
  theme(axis.title = element_text(size = 20),
        axis.text = element_text(size = 16),
        strip.text = element_text(size = 20),
        legend.title = element_text(size = 20),
        legend.text = element_text(size = 16))


ggsave("~/github/HatcheriesModeling/results/figures/sim_diff_stronger_selection_sensitivity.png",
       height = 6, width = 9)


# weaker selection strength
PNOB <- 0.1; sdPNOB <- 0.0; CorPNOB <- 0.0
PHOS <- 0.1; sdPHOS <- 0.0; CorPHOS <- 0.0
PHOS_PNOB_cor <- 0
selection_lower <- 0.01
model <- init(PNOB,sdPNOB,CorPNOB,PHOS, sdPHOS,CorPHOS,PHOS_PNOB_cor,
              max_age,spawners_at_age_chinook,fecundity_at_age_chinook,
              reletive_fitness_,selection_lower,RRS_p=RRS_p_)


PNI_ = 0.5
df <- similar_vrs_different_data(model,PNI_,time_step,PNOB=seq(0.025,0.975, by = 0.1))
df$PNI <- PNI_
PNI_ = 0.667
df_2 <- similar_vrs_different_data(model,PNI_,time_step,PNOB=seq(0.025,0.975, by = 0.1))
df_2$PNI <- PNI_
PNI_ = 0.85
df_3 <- similar_vrs_different_data(model,PNI_,time_step,PNOB=seq(0.025,0.975, by = 0.1))
df_3$PNI <- PNI_

dat <- rbind(df,df_2)%>%rbind(df_3)



dat_cast <- dcast(dat,  PNOB + PNI ~variable) %>%
  mutate(ePNOB = PNOB*dzwdPNOB, ePHOS = PHOS*dzwdPHOS)%>%
  melt(id.vars = c("PNOB","PNI"))%>%
  filter(variable != "PHOS")
dat_cast$metric <- c(rep("sensitivity",60),rep("Elasticity",60))
dat_cast$parameters <- c(rep("PNOB",30),rep("PHOS",30),rep("PNOB",30),rep("PHOS",30))


ggplot(dat_cast,
       aes(x = PNOB, y = -value, color = as.factor(PNI)))+
  geom_line(linewidth = 1.5)+theme_bw()+
  geom_hline(aes(yintercept = 0), linetype = 2)+
  facet_grid(metric~parameters,scales = "free")+
  scale_color_manual(values = palette_3, name = "Target PNI")+
  ylab("Effect on domesticatin of the wild popualtion")+
  theme(axis.title = element_text(size = 20),
        axis.text = element_text(size = 16),
        strip.text = element_text(size = 20),
        legend.title = element_text(size = 20),
        legend.text = element_text(size = 16))


ggsave("~/github/HatcheriesModeling/results/figures/sim_diff_lower_selection_sensitivity.png",
       height = 6, width = 9)





############################
#### selection timing ######
############################


# base parameter case
PNOB <- 0.1; sdPNOB <- 0.0; CorPNOB <- 0.0
PHOS <- 0.1; sdPHOS <- 0.0; CorPHOS <- 0.0
PHOS_PNOB_cor <- 0

model <- init(PNOB,sdPNOB,CorPNOB,PHOS, sdPHOS,CorPHOS,PHOS_PNOB_cor,
              max_age,spawners_at_age_chinook,fecundity_at_age_chinook,
              reletive_fitness_,selection_,RRS_p=RRS_p_)


PNI_ = 0.5
df <- similar_vrs_different_data(model,PNI_,time_step_selection_timing,PNOB=seq(0.025,0.975, by = 0.1))
df$PNI <- PNI_
PNI_ = 0.667
df_2 <- similar_vrs_different_data(model,PNI_,time_step_selection_timing,PNOB=seq(0.025,0.975, by = 0.1))
df_2$PNI <- PNI_
PNI_ = 0.85
df_3 <- similar_vrs_different_data(model,PNI_,time_step_selection_timing,PNOB=seq(0.025,0.975, by = 0.1))
df_3$PNI <- PNI_

dat <- rbind(df,df_2)%>%rbind(df_3)



dat_cast <- dcast(dat,  PNOB + PNI ~variable) %>%
  mutate(ePNOB = PNOB*dzwdPNOB, ePHOS = PHOS*dzwdPHOS)%>%
  melt(id.vars = c("PNOB","PNI"))%>%
  filter(variable != "PHOS")
dat_cast$metric <- c(rep("sensitivity",60),rep("Elasticity",60))
dat_cast$parameters <- c(rep("PNOB",30),rep("PHOS",30),rep("PNOB",30),rep("PHOS",30))


ggplot(dat_cast,
       aes(x = PNOB, y = -value, color = as.factor(PNI)))+
  geom_line(linewidth = 1.5)+theme_bw()+
  geom_hline(aes(yintercept = 0), linetype = 2)+
  facet_grid(metric~parameters,scales = "free")+
  scale_color_manual(values = palette_3, name = "Target PNI")+
  ylab("Effect on domesticatin of the wild popualtion")+
  theme(axis.title = element_text(size = 20),
        axis.text = element_text(size = 16),
        strip.text = element_text(size = 20),
        legend.title = element_text(size = 20),
        legend.text = element_text(size = 16))


ggsave("~/github/HatcheriesModeling/results/figures/sim_diff_timing_sensitivity.png",
       height = 6, width = 9)



# higher relative fitness
PNOB <- 0.1; sdPNOB <- 0.0; CorPNOB <- 0.0
PHOS <- 0.1; sdPHOS <- 0.0; CorPHOS <- 0.0
PHOS_PNOB_cor <- 0
reletive_fitness_higher <- 0.7

model <- init(PNOB,sdPNOB,CorPNOB,PHOS, sdPHOS,CorPHOS,PHOS_PNOB_cor,
              max_age,spawners_at_age_chinook,fecundity_at_age_chinook,
              reletive_fitness_higher,selection_,RRS_p=RRS_p_)

PNI_ = 0.5
df <- similar_vrs_different_data(model,PNI_,time_step_selection_timing,PNOB=seq(0.025,0.975, by = 0.1))
df$PNI <- PNI_
PNI_ = 0.667
df_2 <- similar_vrs_different_data(model,PNI_,time_step_selection_timing,PNOB=seq(0.025,0.975, by = 0.1))
df_2$PNI <- PNI_
PNI_ = 0.85
df_3 <- similar_vrs_different_data(model,PNI_,time_step_selection_timing,PNOB=seq(0.025,0.975, by = 0.1))
df_3$PNI <- PNI_

dat <- rbind(df,df_2)%>%rbind(df_3)


dat_cast <- dcast(dat,  PNOB + PNI ~variable) %>%
  mutate(ePNOB = PNOB*dzwdPNOB, ePHOS = PHOS*dzwdPHOS)%>%
  melt(id.vars = c("PNOB","PNI"))%>%
  filter(variable != "PHOS")
dat_cast$metric <- c(rep("sensitivity",60),rep("Elasticity",60))
dat_cast$parameters <- c(rep("PNOB",30),rep("PHOS",30),rep("PNOB",30),rep("PHOS",30))


ggplot(dat_cast,
       aes(x = PNOB, y = -value, color = as.factor(PNI)))+
  geom_line(linewidth = 1.5)+theme_bw()+
  geom_hline(aes(yintercept = 0), linetype = 2)+
  facet_grid(metric~parameters,scales = "free")+
  scale_color_manual(values = palette_3, name = "Target PNI")+
  ylab("Effect on domesticatin of the wild popualtion")+
  theme(axis.title = element_text(size = 20),
        axis.text = element_text(size = 16),
        strip.text = element_text(size = 20),
        legend.title = element_text(size = 20),
        legend.text = element_text(size = 16))


ggsave("~/github/HatcheriesModeling/results/figures/sim_diff_higher_fitness_timing_sensitivity.png",
       height = 6, width = 9)



# lower relative fitness

PNOB <- 0.1; sdPNOB <- 0.0; CorPNOB <- 0.0
PHOS <- 0.1; sdPHOS <- 0.0; CorPHOS <- 0.0
PHOS_PNOB_cor <- 0
reletive_fitness_lower <- 0.1

model <- init(PNOB,sdPNOB,CorPNOB,PHOS, sdPHOS,CorPHOS,PHOS_PNOB_cor,
              max_age,spawners_at_age_chinook,fecundity_at_age_chinook,
              reletive_fitness_lower,selection_,RRS_p=RRS_p_)

PNI_ = 0.5
df <- similar_vrs_different_data(model,PNI_,time_step_selection_timing,PNOB=seq(0.025,0.975, by = 0.1))
df$PNI <- PNI_
PNI_ = 0.667
df_2 <- similar_vrs_different_data(model,PNI_,time_step_selection_timing,PNOB=seq(0.025,0.975, by = 0.1))
df_2$PNI <- PNI_
PNI_ = 0.85
df_3 <- similar_vrs_different_data(model,PNI_,time_step_selection_timing,PNOB=seq(0.025,0.975, by = 0.1))
df_3$PNI <- PNI_

dat <- rbind(df,df_2)%>%rbind(df_3)


dat_cast <- dcast(dat,  PNOB + PNI ~variable) %>%
  mutate(ePNOB = PNOB*dzwdPNOB, ePHOS = PHOS*dzwdPHOS)%>%
  melt(id.vars = c("PNOB","PNI"))%>%
  filter(variable != "PHOS")
dat_cast$metric <- c(rep("sensitivity",60),rep("Elasticity",60))
dat_cast$parameters <- c(rep("PNOB",30),rep("PHOS",30),rep("PNOB",30),rep("PHOS",30))


ggplot(dat_cast,
       aes(x = PNOB, y = -value, color = as.factor(PNI)))+
  geom_line(linewidth = 1.5)+theme_bw()+
  geom_hline(aes(yintercept = 0), linetype = 2)+
  facet_grid(metric~parameters,scales = "free")+
  scale_color_manual(values = palette_3, name = "Target PNI")+
  ylab("Effect on domesticatin of the wild popualtion")+
  theme(axis.title = element_text(size = 20),
        axis.text = element_text(size = 16),
        strip.text = element_text(size = 20),
        legend.title = element_text(size = 20),
        legend.text = element_text(size = 16))


ggsave("~/github/HatcheriesModeling/results/figures/sim_diff_low_fitness_timing_sensitivity.png",
       height = 6, width = 9)



# higher selection strength
PNOB <- 0.1; sdPNOB <- 0.0; CorPNOB <- 0.0
PHOS <- 0.1; sdPHOS <- 0.0; CorPHOS <- 0.0
PHOS_PNOB_cor <- 0
selection_higher <- 0.1
model <- init(PNOB,sdPNOB,CorPNOB,PHOS, sdPHOS,CorPHOS,PHOS_PNOB_cor,
              max_age,spawners_at_age_chinook,fecundity_at_age_chinook,
              reletive_fitness_,selection_higher,RRS_p=RRS_p_)


PNI_ = 0.5
df <- similar_vrs_different_data(model,PNI_,time_step_selection_timing,PNOB=seq(0.025,0.975, by = 0.1))
df$PNI <- PNI_
PNI_ = 0.667
df_2 <- similar_vrs_different_data(model,PNI_,time_step_selection_timing,PNOB=seq(0.025,0.975, by = 0.1))
df_2$PNI <- PNI_
PNI_ = 0.85
df_3 <- similar_vrs_different_data(model,PNI_,time_step_selection_timing,PNOB=seq(0.025,0.975, by = 0.1))
df_3$PNI <- PNI_

dat <- rbind(df,df_2)%>%rbind(df_3)



dat_cast <- dcast(dat,  PNOB + PNI ~variable) %>%
  mutate(ePNOB = PNOB*dzwdPNOB, ePHOS = PHOS*dzwdPHOS)%>%
  melt(id.vars = c("PNOB","PNI"))%>%
  filter(variable != "PHOS")
dat_cast$metric <- c(rep("sensitivity",60),rep("Elasticity",60))
dat_cast$parameters <- c(rep("PNOB",30),rep("PHOS",30),rep("PNOB",30),rep("PHOS",30))


ggplot(dat_cast,
       aes(x = PNOB, y = -value, color = as.factor(PNI)))+
  geom_line(linewidth = 1.5)+theme_bw()+
  geom_hline(aes(yintercept = 0), linetype = 2)+
  facet_grid(metric~parameters,scales = "free")+
  scale_color_manual(values = palette_3, name = "Target PNI")+
  ylab("Effect on domesticatin of the wild popualtion")+
  theme(axis.title = element_text(size = 20),
        axis.text = element_text(size = 16),
        strip.text = element_text(size = 20),
        legend.title = element_text(size = 20),
        legend.text = element_text(size = 16))


ggsave("~/github/HatcheriesModeling/results/figures/sim_diff_stronger_selection_timing_sensitivity.png",
       height = 6, width = 9)


# weaker selection strength
PNOB <- 0.1; sdPNOB <- 0.0; CorPNOB <- 0.0
PHOS <- 0.1; sdPHOS <- 0.0; CorPHOS <- 0.0
PHOS_PNOB_cor <- 0
selection_lower <- 0.01
model <- init(PNOB,sdPNOB,CorPNOB,PHOS, sdPHOS,CorPHOS,PHOS_PNOB_cor,
              max_age,spawners_at_age_chinook,fecundity_at_age_chinook,
              reletive_fitness_,selection_lower,RRS_p=RRS_p_)


PNI_ = 0.5
df <- similar_vrs_different_data(model,PNI_,time_step_selection_timing,PNOB=seq(0.025,0.975, by = 0.1))
df$PNI <- PNI_
PNI_ = 0.667
df_2 <- similar_vrs_different_data(model,PNI_,time_step_selection_timing,PNOB=seq(0.025,0.975, by = 0.1))
df_2$PNI <- PNI_
PNI_ = 0.85
df_3 <- similar_vrs_different_data(model,PNI_,time_step_selection_timing,PNOB=seq(0.025,0.975, by = 0.1))
df_3$PNI <- PNI_

dat <- rbind(df,df_2)%>%rbind(df_3)



dat_cast <- dcast(dat,  PNOB + PNI ~variable) %>%
  mutate(ePNOB = PNOB*dzwdPNOB, ePHOS = PHOS*dzwdPHOS)%>%
  melt(id.vars = c("PNOB","PNI"))%>%
  filter(variable != "PHOS")
dat_cast$metric <- c(rep("sensitivity",60),rep("Elasticity",60))
dat_cast$parameters <- c(rep("PNOB",30),rep("PHOS",30),rep("PNOB",30),rep("PHOS",30))


ggplot(dat_cast,
       aes(x = PNOB, y = -value, color = as.factor(PNI)))+
  geom_line(linewidth = 1.5)+theme_bw()+
  geom_hline(aes(yintercept = 0), linetype = 2)+
  facet_grid(metric~parameters,scales = "free")+
  scale_color_manual( values = palette_3, name = "Target PNI")+
  ylab("Effect on domesticatin of the wild popualtion")+
  theme(axis.title = element_text(size = 20),
        axis.text = element_text(size = 16),
        strip.text = element_text(size = 20),
        legend.title = element_text(size = 20),
        legend.text = element_text(size = 16))


ggsave("~/github/HatcheriesModeling/results/figures/sim_diff_lower_selection_timing_sensitivity.png",
       height = 6, width = 9)
