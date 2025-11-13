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


simulation_one_event <- function(model, step_function, T_ = 500){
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

delta_zw_PHOS <- function(model, step_function, Burnin = 500, After = 5){
  age_weights <- model@fecundity_at_age * model@spawners_at_age
  age_weights <- age_weights / sum(age_weights)
  for(t in 1:Burnin){
    model <- update_proportions(model)
    model <- step_function(model)
  }
  zw0 <- sum(age_weights * model@average_genotype_wild)
  PHOS_ <- model@PHOS
  model <- update_PHOS(model,0.99)
  model <- step_function(model)
  model <- update_PHOS(model,PHOS_)
  for(t in 1:After){
    model <- update_proportions(model)
    model <- step_function(model)
  }
  zw1 <- sum(age_weights * model@average_genotype_wild)
  max_z = model@optimum_genotype_hatchery
  return((zw1-zw0)/max_z)
}




delta_zw_PNOB <- function(model, step_function, Burnin = 500, After = 5){
  age_weights <- model@fecundity_at_age * model@spawners_at_age
  age_weights <- age_weights / sum(age_weights)
  for(t in 1:Burnin){
    model <- update_proportions(model)
    model <- step_function(model)
  }
  zw0 <- sum(age_weights * model@average_genotype_wild)
  PHOS_ <- model@PHOS
  model <- update_PNOB(model,0.01)
  model <- step_function(model)
  model <- update_PHOS(model,PHOS_)
  for(t in 1:After){
    model <- update_proportions(model)
    model <- step_function(model)
  }
  zw1 <- sum(age_weights * model@average_genotype_wild)
  max_z = model@optimum_genotype_hatchery
  print((zw1-zw0)/max_z)
  return((zw1-zw0)/max_z)
}


zw_one_event <- function(model,step_function){
  T_ = 1000
  burnin = 990
  v <- simulation_one_event(model,step_function,T_=T_)
  zw <- mean(v$zw[burnin:T_])
  return(zw )
} 



PNI <- function(model, step_function, T_ = 500){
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


solvePHOS <- function(PNI_,model,step_function,T_ = 500){
  target = function(PHOS,p){
    val <- Solve_PHOS_target(PHOS,PNI_,model,step_function,T_)
    return(val)
  }
  roots(target, c(0.01,0.99), c())
}


similar_vrs_different_data_one_event <- function(model,step_function,PNI_,PNOB=seq(0.05,0.95, by = 0.1)){
  # base scenario analysis
  dzwdPHOS_ <- rep(0,length(PNOB))
  #dzwdPNOB_ <- rep(0,length(PNOB))
  PHOS_ <- rep(0,length(PNOB))
  PNOB_ <- rep(0,length(PNOB))
  
  i <- 0
  for(p in PNOB){
    i <- i+1
    print(100*i/length(PNOB))
    model <- update_PNOB(model,p)
    PHOS <- solvePHOS(PNI_,model,step_function)
    model <- update_PHOS(model,PHOS)
    dzwdPHOS_[i] <- delta_zw_PHOS(model,step_function)
    PHOS_[i] <- PHOS
    PNOB_[i] <- p
  }
  
  
  data <- data.frame(PNOB = PNOB_, PHOS = PHOS_, dzwdPHOS = dzwdPHOS_) %>%
    melt(id.var = "PNOB")
  
  return(data)
}



PNOB <- 0.0
sdPNOB <- 0.0*(PNOB*(1-PNOB))
CorPNOB <- 0.8
sdPHOS <- 0.0001
CorPHOS <- 0.25
PHOS_PNOB_cor = 0

model <- init(PNOB,sdPNOB,CorPNOB,PHOS, sdPHOS,CorPHOS,PHOS_PNOB_cor,
              max_age,spawners_at_age_chinook,fecundity_at_age_chinook,
              reletive_fitness_,selection_)


data_05 <- similar_vrs_different_data_one_event(model,time_step,0.5 )
data_05$PNI <- 0.5
data_0667 <- similar_vrs_different_data_one_event(model,time_step,0.667 )
data_0667$PNI <- 0.667
data_085 <- similar_vrs_different_data_one_event(model,time_step,0.85 )
data_085$PNI <- 0.85


data <- rbind(data_05,data_0667) %>% rbind(data_085)
ggplot(data %>% filter(variable == "dzwdPHOS"),
       aes(x = PNOB, y = value, color = as.factor(PNI)))+
  geom_point(size = 3)+geom_line(linewidth = 1.5)+
  scale_color_manual(
    values = palette_3,
    name = "Target PNI")+
  theme_classic()+xlab("PNOB")+ylab("Change in domesticaiton (DI)")+
  theme(axis.title = element_text(size = 24),axis.text = element_text(size = 20),
        legend.title = element_text(size = 24),legend.text = element_text(size = 20))

ggsave("~/github/HatcheriesModeling/results/figures/sim_diff_one_event.png",
       height = 6, width = 8)

print(data_0667)

## Life history parameters
model_coho <- init(PNOB,sdPNOB,CorPNOB,PHOS, sdPHOS,CorPHOS,PHOS_PNOB_cor,max_age,spawners_at_age_coho,fecundity_at_age_coho,reletive_fitness_,selection_)
data_coho <- similar_vrs_different_data_one_event(model_coho,time_step,PNI_)

model_steelhead <- init(PNOB,sdPNOB,CorPNOB,PHOS, sdPHOS,CorPHOS,PHOS_PNOB_cor,max_age,spawners_at_age_steelhead,fecundity_at_age_steelhead,reletive_fitness_,selection_)
data_steelhead <- similar_vrs_different_data_one_event(model_steelhead,time_step,PNI_)

model_pink <- init(PNOB,sdPNOB,CorPNOB,PHOS, sdPHOS,CorPHOS,PHOS_PNOB_cor,2,c(0,1),c(0,1),reletive_fitness_,selection_)
data_pink <- similar_vrs_different_data_one_event(model_pink,time_step,PNI_)

model_chinook_2.0 <- init(PNOB,sdPNOB,CorPNOB,PHOS, sdPHOS,CorPHOS,PHOS_PNOB_cor,
                          max_age,spawners_at_age_chinook,fecundity_at_age_chinook_2.0, reletive_fitness_,selection_)
data_chinook_2.0 <- similar_vrs_different_data_one_event(model_chinook_2.0,time_step,PNI_)

model_chinook_4.0 <- init(PNOB,sdPNOB,CorPNOB,PHOS, sdPHOS,CorPHOS,PHOS_PNOB_cor,
                          max_age,spawners_at_age_chinook,fecundity_at_age_chinook_4.0, reletive_fitness_,selection_)
data_chinook_4.0 <- similar_vrs_different_data_one_event(model_chinook_2.0,time_step,PNI_)


data_ <- data_0667[,c("PNOB","variable","value")]
data_$species <- "Chinook"
data_coho$species <- "Coho"
data_steelhead$species <- "Steelhead"
data_pink$species <- "Pink"
data_chinook_2.0$species <- "Chinook 2.0"
data_chinook_4.0$species <- "Chinook 4.0"

data_<-rbind(data_,data_coho)%>%rbind(data_steelhead)%>%
  rbind(data_pink)%>%rbind(data_chinook_2.0)%>%rbind(data_chinook_4.0)



ggplot(data_ %>% filter(variable == "dzwdPHOS"),
       aes(x = PNOB, y = value,color = as.factor(species)))+
  geom_point(size = 3)+geom_line(linewidth = 1.5)+
  scale_color_manual(values = palette_6, name = "Species")+
  theme_classic()+xlab("PNOB")+ylab("Change in DI")+
  theme(axis.text = element_text(size = 28), axis.title = element_text(size = 32),
        legend.title = element_text(size = 32),legend.text = element_text(size = 28))

ggsave("~/github/HatcheriesModeling/results/figures/sim_diff_one_event_species.png",
       height = 6, width = 8)


## selection timing

data_before <- similar_vrs_different_data_one_event(model,time_step_selection_timing,0.667 )

data_ <- data_0667[,c("PNOB","variable","value")]
data_$selection <- "After"
data_before$selection <- "Before"
data_<-rbind(data_,data_before)



ggplot(data_ %>% filter(variable == "dzwdPHOS"),
       aes(x = PNOB, y = value,color = as.factor(selection)))+
  geom_point(size = 3)+geom_line(size = 1.5)+
  scale_color_manual(values = palette_2, name = "Select. timing")+
  theme_classic()+xlab("PNOB")+ylab("Change in DI")+
  theme(axis.text = element_text(size = 28), axis.title = element_text(size = 32),
        legend.title = element_text(size = 32),legend.text = element_text(size = 28))

ggsave("~/github/HatcheriesModeling/results/figures/sim_diff_one_event_select_timing.png",
       height = 6, width = 8)


# selection strength
model_weaker_s <- init(PNOB,sdPNOB,CorPNOB,PHOS, sdPHOS,CorPHOS,PHOS_PNOB_cor,max_age,
                       spawners_at_age_chinook,fecundity_at_age_chinook,reletive_fitness_,0.01)
data_weaker_s <- similar_vrs_different_data_one_event(model_weaker_s,time_step,PNI_)

model_stronger_s <- init(PNOB,sdPNOB,CorPNOB,PHOS, sdPHOS,CorPHOS,PHOS_PNOB_cor,max_age,
                         spawners_at_age_chinook,fecundity_at_age_chinook,reletive_fitness_,0.1)
data_stronger_s <- similar_vrs_different_data_one_event(model_stronger_s,time_step,PNI_)


data_ <- data_0667[,c("PNOB","variable","value")]
data_$selection_s <- 0.05
data_weaker_s$selection_s <- 0.01
data_stronger_s$selection_s <- 0.1
data_<-rbind(data_,data_weaker_s)%>%rbind(data_stronger_s)


ggplot(data_ %>% filter(variable == "dzwdPHOS"),
       aes(x = PNOB, y = value,color = as.factor(selection_s)))+
  geom_point(size = 3)+geom_line(size = 1.5)+
  scale_color_manual(values = palette_3, name = "Select. str.")+
  theme_classic()+xlab("PNOB")+ylab("Change in DI")+
  theme(axis.text = element_text(size = 28), axis.title = element_text(size = 32),
        legend.title = element_text(size = 32),legend.text = element_text(size = 28))

ggsave("~/github/HatcheriesModeling/results/figures/sim_diff_one_event_selection.png",
       height = 6, width = 8)




# relative fitness
model_RRS01 <- init(PNOB,sdPNOB,CorPNOB,PHOS, sdPHOS,CorPHOS,PHOS_PNOB_cor,max_age,
                    spawners_at_age_chinook,fecundity_at_age_chinook,0.1,selection_)
data_RRS01 <- similar_vrs_different_data_one_event(model_RRS01,time_step,PNI_)

model_RRS05 <- init(PNOB,sdPNOB,CorPNOB,PHOS, sdPHOS,CorPHOS,PHOS_PNOB_cor,max_age,
                    spawners_at_age_chinook,fecundity_at_age_chinook,0.5,selection_)
data_RRS05 <- similar_vrs_different_data_one_event(model_RRS05,time_step,PNI_)

model_RRS07 <- init(PNOB,sdPNOB,CorPNOB,PHOS, sdPHOS,CorPHOS,PHOS_PNOB_cor,max_age,
                    spawners_at_age_chinook,fecundity_at_age_chinook,0.7,selection_)
data_RRS07 <- similar_vrs_different_data_one_event(model_RRS07,time_step,PNI_)


data_ <- data_0667[,c("PNOB","variable","value")]
data_$RRS <- 0.3
data_RRS01$RRS <- 0.1
data_RRS05$RRS <- 0.5
data_RRS07$RRS <- 0.7
data_<-rbind(data_,data_RRS01)%>%rbind(data_RRS05)%>%rbind(data_RRS07)


ggplot(data_ %>% filter(variable == "dzwdPHOS"),
       aes(x = PNOB, y = value,color = as.factor(RRS)))+
  geom_point(size = 3)+geom_line(size = 1.5)+
  scale_color_manual(values = palette_4 ,name = "RRS")+
  theme_classic()+xlab("PNOB")+ylab("Change in DI")+
  theme(axis.text = element_text(size = 28), axis.title = element_text(size = 32),
        legend.title = element_text(size = 32), legend.text = element_text(size = 28))

ggsave("~/github/HatcheriesModeling/results/figures/sim_diff_one_event_RRS.png",
       height = 6, width = 8)


