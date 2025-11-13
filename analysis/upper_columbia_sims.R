
source("~/github/HatcheriesModeling/src/StochasticGeneticModel.R")
source("~/github/HatcheriesModeling/src/parameters.R")

# simulation functions

time_step <- function(model){
  model <- update_proportions(model)
  model <- selection(model)
  model <- reproduciton(model)
  return(model)
}


time_step_selection_after <- function(model){
  model <- update_proportions(model)
  model <- reproduciton_with_selection(model)
  return(model)
}


selection_ = 0.1
RRS_p = 0.75

simulation <- function(model, T_ = 5000){
  zw <- rep(0,T_)
  zc <- rep(0,T_)
  PHOS <- rep(0,T_)
  PNOB <- rep(0,T_)
  age_weights <- model@fecundity_at_age * model@spawners_at_age
  age_weights <- age_weights / sum(age_weights)
  for(t in 1:T_){
    model <- update_proportions(model)
    model <- reproduciton(model)
    model <- selection(model)
    PNOB[t] <- model@PNOB
    PHOS[t] <- model@PHOS
    zw[t] <- sum(age_weights * model@average_genotype_wild)
    Vw <- sum(age_weights*model@genotype_variance_wild)
    zc[t] <- sum(age_weights * model@average_genotype_hatchery)
  }
  
  max_z = model@optimum_genotype_hatchery
  return(list(zw = zw/max_z, zc = zc/max_z, PNOB = PNOB, PHOS = PHOS))
}



# Wenatchee steelhead
mu_PNOB_WSt <- 0.101
sigma_PNOB_WSt <- 0.165
rho_PNOB_WSt <- 0.30
mu_PHOS_WSt <- -0.25
sigma_PHOS_WSt <- 0.770
rho_PHOS_WSt <- 0.64

wenatchee_steelhead <- init_2(mu_PNOB_WSt,sigma_PNOB_WSt,rho_PNOB_WSt,
                              mu_PHOS_WSt,sigma_PHOS_WSt,rho_PHOS_WSt,0,
                              max_age,spawners_at_age_steelhead,fecundity_steelhead,
                              reletive_fitness_,selection_)

sim_dat <- simulation(wenatchee_steelhead,T_ = 5000)

WSt<- data.frame(t = seq(1,5000,1), zw = sim_dat$zw, zc = sim_dat$zc, 
                      PNOB = sim_dat$PNOB, PHOS = sim_dat$PHOS)

ggplot(WSt%>% reshape2::melt(id.var = "t") %>%
         filter(t > 1000, variable %in% c("zw","zc")),
       aes(x = t, y = value, color = variable))+
  geom_line()+theme_classic()+ylim(0,1)



# Wenatchee Spring Chinook
mu_PNOB_WSprC <- 0.500
sigma_PNOB_WSprC  <- 1.10
rho_PNOB_WSprC  <- 0.070
mu_PHOS_WSprC  <- -0.290
sigma_PHOS_WSprC  <- 0.922
rho_PHOS_WSprC  <- 0.54

wenatchee_spr_chinook <- init_2(mu_PNOB_WSprC,sigma_PNOB_WSprC,rho_PNOB_WSprC,
                              mu_PHOS_WSprC,sigma_PHOS_WSprC,rho_PHOS_WSprC,0,
                              max_age,spawners_at_age,fecundity_chinook,
                              reletive_fitness_,selection_,RRS_p=RRS_p)

sim_dat <- simulation(wenatchee_spr_chinook ,T_ = 5000)

WSprC <- data.frame(t = seq(1,5000,1), zw = sim_dat$zw, zc = sim_dat$zc, 
                      PNOB = sim_dat$PNOB, PHOS = sim_dat$PHOS)

ggplot(WSprC %>% reshape2::melt(id.var = "t") %>%
         filter(t > 1000, variable %in% c("zw","zc")),
       aes(x = t, y = value, color = variable))+
  geom_line()+theme_classic()+ylim(0,1)



# Wenatchee summer Chinook
mu_PNOB_WSumC <- 5.260
sigma_PNOB_WSumC  <- 2.550
rho_PNOB_WSumC  <- 0.10

wenatchee_sum_chinook <- init_2(mu_PNOB_WSumC,sigma_PNOB_WSumC,rho_PNOB_WSumC,
                                mu_PHOS_WSprC,sigma_PHOS_WSprC,rho_PHOS_WSprC,0,
                                max_age,spawners_at_age,fecundity_chinook,
                                reletive_fitness_,selection_,RRS_p=RRS_p)

sim_dat <- simulation(wenatchee_sum_chinook ,T_ = 5000)

WSsumC <- data.frame(t = seq(1,5000,1), zw = sim_dat$zw, zc = sim_dat$zc, 
                        PNOB = sim_dat$PNOB, PHOS = sim_dat$PHOS)

ggplot(WSsumC  %>% reshape2::melt(id.var = "t") %>%
         filter(t > 1000, variable %in% c("zw","zc")),
       aes(x = t, y = value, color = variable))+
  geom_line()+theme_classic()+ylim(0,1)



# Tucannon spring Chinook
mu_PNOB_TSprC <- 0.450
sigma_PNOB_TSprC   <- 1.62
rho_PNOB_TSprC   <- 0.230
mu_PHOS_TSprC <- 0.064
sigma_PHOS_TSprC   <- 1.060
rho_PHOS_TSprC   <- 0.28

tuccannon_spr_chinook <- init_2(mu_PNOB_TSprC ,sigma_PNOB_TSprC ,rho_PNOB_TSprC ,
                                mu_PHOS_TSprC ,sigma_PHOS_TSprC ,rho_PHOS_TSprC ,0,
                                max_age,spawners_at_age,fecundity_chinook,
                                reletive_fitness_,selection_,RRS_p=RRS_p)

sim_dat <- simulation(tuccannon_spr_chinook ,T_ = 5000)

TSprC  <- data.frame(t = seq(1,5000,1), zw = sim_dat$zw, zc = sim_dat$zc, 
                         PNOB = sim_dat$PNOB, PHOS = sim_dat$PHOS)


# Methow spring Chinook
mu_PNOB_MSprC <- -0.14
sigma_PNOB_MSprC   <- 2.07
rho_PNOB_MSprC   <- 0.13
mu_PHOS_MSprC <- -0.141
sigma_PHOS_MSprC   <- 0.77
rho_PHOS_MSprC   <- 0.73

methow_spr_chinook <- init_2(mu_PNOB_MSprC ,sigma_PNOB_MSprC ,rho_PNOB_MSprC ,
                                mu_PHOS_MSprC ,sigma_PHOS_MSprC ,rho_PHOS_MSprC ,0,
                                max_age,spawners_at_age,fecundity_chinook,
                                reletive_fitness_,selection_,RRS_p=RRS_p)

sim_dat <- simulation(methow_spr_chinook ,T_ = 5000)

MSprC  <- data.frame(t = seq(1,5000,1), zw = sim_dat$zw, zc = sim_dat$zc, 
                         PNOB = sim_dat$PNOB, PHOS = sim_dat$PHOS)

ggplot(MSprC, aes(x = t, y = PNOB))+geom_line()+theme_classic()


# grouped data 

MSprC$population <- "Methow Spring Chinook" 
TSprC$population <- "Tucannon Spring Chinook" 
WSsumC$population <- "Wenatchee Summer Chinook" 
WSprC$population <- "Wenatchee Spring Chinook"
WSt$population <- "Wenatchee Steelhead"

data <- rbind(MSprC,TSprC)%>%rbind(WSsumC)%>%
  rbind(WSprC)%>%rbind(WSt)

summary_data <- data %>% 
  reshape2::melt(id.vars = c("t","population"))%>%
  filter(t > 1000)%>%
  group_by(population,variable)%>%
  filter(variable %in% c("zw","PHOS","PBOB"))%>%
  summarize(mean = mean(value),sd = sd(value))



cast_summary_data_integrated <- summary_data %>% 
  reshape2::melt(id.var = c("variable","population"),
                 variable.name = "statistic")%>%
  reshape2::dcast(population~variable+statistic)
  


ggplot(cast_summary_data_integrated, 
       aes(x = zw_mean, y = zw_sd))+
  geom_point(size = 3)+viridis::scale_color_viridis()+
  theme_classic()+ylim(0,0.15)

cast_summary_data_integrated$management <- "Integrated"

write.csv(cast_summary_data_integrated,"~/github/HatcheriesModeling/Integrated_programs_sims_s01_after.csv")


