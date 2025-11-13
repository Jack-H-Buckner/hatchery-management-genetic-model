# set up initial parameters
PNOB <- 0.0
sdPNOB <- 0.0*(PNOB*(1-PNOB))
CorPNOB <- 0.5
sdPHOS <- 0.15
CorPHOS <- 0.25
PHOS_PNOB_cor = 0

model <- init(PNOB,sdPNOB,CorPNOB,PHOS, sdPHOS,CorPHOS,PHOS_PNOB_cor,
              max_age,spawners_at_age_chinook,fecundity_at_age_chinook,
              reletive_fitness_,selection_,RRS_p=RRS_p_)

# set different cases for levels of PNI
data_05 <- similar_vrs_different_data(model,time_step,0.5,T_=Nsteps)
data_05$PNI <- 0.5
data_0667 <- similar_vrs_different_data(model,time_step,PNI_,T_=Nsteps)
data_0667$PNI <- 0.667
data_085 <- similar_vrs_different_data(model,time_step,0.85,T_=Nsteps)
data_085$PNI <- 0.85

data <- rbind(data_05,data_0667) %>% rbind(data_085)
ggplot(data, aes(x = PNOB, y = value))+
  geom_point(color="black")+geom_line(color = "black")+
  facet_wrap(~variable, ncol = 2, scales = "free")+
  theme_classic()+xlab("PNOB")


ggplot(data %>% filter(variable == "sdzw"),
       aes(x = PNOB, y = value, color = as.factor(PNI)))+
  geom_point(size = 3)+geom_line(size = 1.5)+
  scale_color_manual(values = palette_3, name = "Target PNI")+
  theme_classic()+xlab("PNOB")+ylab("SD of domestication (DI) : SD pHOS")+
  theme(axis.title = element_text(size = 24),axis.text = element_text(size = 20),
        legend.title = element_text(size = 24),legend.text = element_text(size = 20))

#ggsave("results/figures/sim_diff.png",height = 6, width = 8)

ggplot(data %>% 
         filter(variable %in% c("p0.6","p0.5","p0.4","p0.3")),
       aes(x = PNOB, y = value, color = as.factor(PNI)))+
  geom_point(size = 3)+geom_line(size = 1.5)+
  facet_wrap(~variable, ncol = 2)+
  scale_color_manual(values = palette_3, name = "Target PNI")+
  theme_classic()+xlab("PNOB")+ylab("SD of domestication (DI) : SD pHOS")+
  theme(axis.title = element_text(size = 24),axis.text = element_text(size = 20),
        legend.title = element_text(size = 24),legend.text = element_text(size = 20))

ggsave("results/figures/sim_diff_VAR.png",height = 9, width = 12)
# 
# ## Life history parameters
# model_coho <- init(PNOB,sdPNOB,CorPNOB,PHOS, sdPHOS,CorPHOS,PHOS_PNOB_cor,max_age,spawners_at_age_coho,fecundity_at_age_coho,reletive_fitness_,selection_,RRS_p=RRS_p_)
# data_coho <- similar_vrs_different_data(model_coho,time_step,PNI_,T_=Nsteps)
# 
# model_steelhead <- init(PNOB,sdPNOB,CorPNOB,PHOS, sdPHOS,CorPHOS,PHOS_PNOB_cor,max_age,spawners_at_age_steelhead,fecundity_at_age_steelhead,reletive_fitness_,selection_,RRS_p=RRS_p_)
# data_steelhead <- similar_vrs_different_data(model_steelhead,time_step,PNI_,T_=Nsteps)
# 
# model_pink <- init(PNOB,sdPNOB,CorPNOB,PHOS, sdPHOS,CorPHOS,PHOS_PNOB_cor,2,c(0,1),c(0,1),reletive_fitness_,selection_,RRS_p=RRS_p_)
# data_pink <- similar_vrs_different_data(model_pink,time_step,PNI_,T_=Nsteps)
# 
# model_chinook_2.0 <- init(PNOB,sdPNOB,CorPNOB,PHOS, sdPHOS,CorPHOS,PHOS_PNOB_cor, max_age,spawners_at_age_chinook,fecundity_at_age_chinook_2.0, reletive_fitness_,selection_,RRS_p=RRS_p_)
# data_chinook_2.0 <- similar_vrs_different_data(model_chinook_2.0,time_step,PNI_,T_=Nsteps)
# 
# model_chinook_4.0 <- init(PNOB,sdPNOB,CorPNOB,PHOS, sdPHOS,CorPHOS,PHOS_PNOB_cor, max_age,spawners_at_age_chinook,fecundity_at_age_chinook_4.0, reletive_fitness_,selection_,RRS_p=RRS_p_)
# data_chinook_4.0 <- similar_vrs_different_data(model_chinook_4.0,time_step,PNI_,T_=Nsteps)
# 
# data_ <- data_0667[,c("PNOB","variable","value")]
# data_$species <- "Chinook"
# data_coho$species <- "Coho"
# data_steelhead$species <- "Steelhead"
# data_pink$species <- "Pink"
# data_chinook_2.0$species <- "chinook_2.0"
# data_chinook_4.0$species <- "chinook_4.0"
# data_<-rbind(data_,data_coho)%>%rbind(data_steelhead)%>%rbind(data_pink)%>%
#   rbind(data_chinook_2.0)%>%rbind(data_chinook_4.0)
# 
# ggplot(data_,aes(x = PNOB, y = value, color = species))+
#   geom_point()+geom_line()+
#   facet_wrap(~variable, ncol = 2, scales = "free")+
#   theme_classic()+xlab("PNOB")
# 
# 
# ggplot(data_ %>% filter(variable == "sdzw"),
#        aes(x = PNOB, y = value,color = as.factor(species)))+
#   geom_point(size = 3)+geom_line(size = 1.5)+
#   scale_color_manual(values = palette_6,name = "Species")+
#   theme_classic()+xlab("PNOB")+ylab("SD of domestication (DI) : SD pHOS")+
#   theme(axis.title = element_blank(),axis.text = element_text(size = 28),
#         legend.title = element_text(size = 32),legend.text = element_text(size = 28))
# 
# ggsave("results/figures/sim_diff_species.png",
#        height = 6, width = 8)
# 
# 
# ## selection timing
# 
# data_before <- similar_vrs_different_data(model,time_step_selection_timing,PNI_,T_=Nsteps)
# 
# data_ <- data_0667[,c("PNOB","variable","value")]
# data_$selection <- "After"
# data_before$selection <- "Before"
# data_<-rbind(data_,data_before)
# 
# 
# ggplot(data_,aes(x = PNOB, y = value, color = selection))+
#   geom_point()+geom_line()+
#   facet_wrap(~variable, ncol = 2, scales = "free")+
#   theme_classic()+xlab("PNOB")
# 
# ggplot(data_ %>% filter(variable == "sdzw"),
#        aes(x = PNOB, y = value,color = as.factor(selection)))+
#   geom_point(size = 3)+geom_line(size = 1.5)+
#   scale_color_manual(values = palette_2,name = "Select. timing")+
#   theme_classic()+xlab("PNOB")+ylab("SD of domestication (DI) : SD pHOS")+
#   theme(axis.title = element_blank(),axis.text = element_text(size = 28),
#         legend.title = element_text(size = 32),legend.text = element_text(size = 28))
# 
# ggsave("results/figures/sim_diff_select_timing.png",
#        height = 6, width = 8)
# 
# 
# # selection strength
# model_weaker_s <- init(PNOB,sdPNOB,CorPNOB,PHOS, sdPHOS,CorPHOS,PHOS_PNOB_cor,max_age,spawners_at_age_chinook,fecundity_at_age_chinook,reletive_fitness_,0.01,RRS_p=RRS_p_)
# data_weaker_s <- similar_vrs_different_data(model_weaker_s,time_step,PNI_,T_=Nsteps)
# 
# model_stronger_s <- init(PNOB,sdPNOB,CorPNOB,PHOS, sdPHOS,CorPHOS,PHOS_PNOB_cor,max_age,spawners_at_age_chinook,fecundity_at_age_chinook,reletive_fitness_,0.1,RRS_p=RRS_p_)
# data_stronger_s <- similar_vrs_different_data(model_stronger_s,time_step,PNI_,T_=Nsteps)
# 
# 
# data_ <- data_0667[,c("PNOB","variable","value")]
# data_$selection_s <- 0.05
# data_weaker_s$selection_s <- 0.01
# data_stronger_s$selection_s <- 0.1
# data_<-rbind(data_,data_weaker_s)%>%rbind(data_stronger_s)
# 
# ggplot(data_,aes(x = PNOB, y = value, color = as.factor(selection_s)))+
#   geom_point()+geom_line()+
#   facet_wrap(~variable, ncol = 2, scales = "free")+
#   theme_classic()+xlab("PNOB")
# 
# ggplot(data_ %>% filter(variable == "sdzw"),
#        aes(x = PNOB, y = value,color = as.factor(selection_s)))+
#   geom_point(size = 3)+geom_line(size = 1.5)+
#   scale_color_manual(values = palette_3, name = "Select. str.")+
#   theme_classic()+xlab("PNOB")+ylab("SD of domestication (DI) : SD pHOS")+
#   theme(axis.title = element_blank(),axis.text = element_text(size = 28),
#         legend.title = element_text(size = 32),legend.text = element_text(size = 28))
# 
# ggsave("~/github/HatcheriesModeling/results/figures/sim_diff_selection.png",
#        height = 6, width = 8)
# 
# # auto corr
# model_corr05 <- init(PNOB,sdPNOB,CorPNOB,PHOS, sdPHOS,0.5,PHOS_PNOB_cor,max_age,spawners_at_age_chinook,fecundity_at_age_chinook,reletive_fitness_,selection_,RRS_p=RRS_p_)
# data_corr05 <- similar_vrs_different_data(model_corr05,time_step,PNI_,T_=Nsteps)
# 
# model_corr07 <- init(PNOB,sdPNOB,CorPNOB,PHOS, sdPHOS,0.7,PHOS_PNOB_cor,max_age,spawners_at_age_chinook,fecundity_at_age_chinook,reletive_fitness_,selection_,RRS_p=RRS_p_)
# data_corr07 <- similar_vrs_different_data(model_corr07,time_step,PNI_,T_=Nsteps)
# 
# model_corr09 <- init(PNOB,sdPNOB,CorPNOB,PHOS, sdPHOS,0.9,PHOS_PNOB_cor,max_age,spawners_at_age_chinook,fecundity_at_age_chinook,reletive_fitness_,selection_,RRS_p=RRS_p_)
# data_corr09 <- similar_vrs_different_data(model_corr09,time_step,PNI_,T_=Nsteps)
# 
# 
# data_ <- data_0667[,c("PNOB","variable","value")]
# data_$corr <- 0.25
# data_corr05$corr <- 0.5
# data_corr07$corr <- 0.7
# data_corr09$corr <- 0.9
# data_<-rbind(data_,data_corr05)%>%rbind(data_corr07)%>%rbind(data_corr09)
# 
# ggplot(data_,aes(x = PNOB, y = value, color = as.factor(corr)))+
#   geom_point()+geom_line()+
#   facet_wrap(~variable, ncol = 2, scales = "free")+
#   theme_classic()+xlab("PNOB")
# 
# 
# ggplot(data_ %>% filter(variable == "sdzw"),
#        aes(x = PNOB, y = value,color = as.factor(corr)))+
#   geom_point(size = 3)+geom_line(size = 1.5)+
#   scale_color_manual(values = palette_4 ,name = "Auto cor.")+
#   theme_classic()+xlab("PNOB")+ylab("SD of domestication (DI) : SD pHOS")+
#   theme(axis.title = element_blank(),axis.text = element_text(size = 28),
#         legend.title = element_text(size = 32),legend.text = element_text(size = 28))
# 
# ggsave("~/github/HatcheriesModeling/results/figures/sim_diff_AutoCor.png",
#        height = 6, width = 8)
# 
# 
# 
# # relative fitness
# model_RRS01 <- init(PNOB,sdPNOB,CorPNOB,PHOS, sdPHOS,CorPHOS,PHOS_PNOB_cor,max_age,spawners_at_age_chinook,fecundity_at_age_chinook,0.1,selection_,RRS_p=RRS_p_)
# data_RRS01 <- similar_vrs_different_data(model_corr05,time_step,PNI_,T_=Nsteps)
# 
# model_RRS05 <- init(PNOB,sdPNOB,CorPNOB,PHOS, sdPHOS,CorPHOS,PHOS_PNOB_cor,max_age,spawners_at_age_chinook,fecundity_at_age_chinook,0.5,selection_,RRS_p=RRS_p_)
# data_RRS05 <- similar_vrs_different_data(model_corr07,time_step,PNI_,T_=Nsteps)
# 
# model_RRS07 <- init(PNOB,sdPNOB,CorPNOB,PHOS, sdPHOS,CorPHOS,PHOS_PNOB_cor,max_age,spawners_at_age_chinook,fecundity_at_age_chinook,0.7,selection_,RRS_p=RRS_p_)
# data_RRS07 <- similar_vrs_different_data(model_corr09,time_step,PNI_,T_=Nsteps)
# 
# 
# data_ <- data_0667[,c("PNOB","variable","value")]
# data_$RRS <- 0.3
# data_RRS01$RRS <- 0.1
# data_RRS05$RRS <- 0.5
# data_RRS07$RRS <- 0.7
# data_<-rbind(data_,data_RRS01)%>%rbind(data_RRS05)%>%rbind(data_RRS07)
# 
# 
# ggplot(data_ %>% filter(variable == "sdzw"),
#        aes(x = PNOB, y = value,color = as.factor(RRS)))+
#   geom_point(size = 3)+geom_line(size = 1.5)+
#   scale_color_manual(values = palette_4, name = "RRS")+
#   theme_classic()+xlab("PNOB")+ylab("SD of domestication (DI) : SD pHOS")+
#   theme(axis.title = element_blank(),axis.text = element_text(size = 28),
#         legend.title = element_text(size = 32),legend.text = element_text(size = 28))
# 
# ggsave("results/figures/sim_diff_RRS.png",
#        height = 6, width = 8)
# 
# 
