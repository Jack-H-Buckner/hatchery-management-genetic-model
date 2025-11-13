
time_step <- function(model){
  model <- update_proportions(model)
  model <- reproduciton(model)
  model <- selection(model)
  return(model)
}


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


var_zw <- function(model, T_ = 5000, burnin = 1000){
  v <- simulation(model,T_=T_)
  Ezw <- mean(v$zw[burnin:T_])
  sdzw <- sd(v$zw[burnin:T_])
  sdPNOB <- sd(v$PNOB[burnin:T_])
  sdPHOS <- sd(v$PHOS[burnin:T_])
  return(list(Ezw=Ezw, sdzw=sdzw, sdPNOB=sdPNOB, sdPHOS=sdPHOS))
} 



PNOB <- 0.1
sdPNOB <- 0.0*(PNOB*(1-PNOB))
CorPNOB <- 0.8
PHOS <- 0.1
sdPHOS <- 0.5*sqrt(PHOS*(1-PHOS))
CorPHOS <- 0.0
PHOS_PNOB_cor = 0

model <- init(PNOB,sdPNOB,CorPNOB,PHOS, sdPHOS,CorPHOS,PHOS_PNOB_cor,
              max_age,spawners_at_age_chinook,fecundity_at_age_chinook,reletive_fitness_,selection_)



variances <- function(PNOB,PHOS, T_ = 10000, burnin = 1000,
                        CorPNOB = c(0.0,0.3,0.6, 0.9),
                        CorPHOS = c(0.0,0.3,0.6,0.9),
                        sd_length.out = 10, max_sd = 0.5,
                        max_age_i=max_age,spawners_at_age_i=spawners_at_age_chinook,
                        fecundity_at_age_chinook_i=fecundity_at_age_chinook,
                        reletive_fitness_i=reletive_fitness_,selection_i=selection_){
  
  # set parameter ranges
  sdPNOB = seq(0.0,max_sd*sqrt(PNOB*(1-PNOB)), length.out = sd_length.out)
  sdPHOS = seq(0.0,max_sd*sqrt(PHOS*(1-PHOS)), length.out = sd_length.out)
  
  # set accumulator
  N <- length(sdPNOB)*length(CorPNOB)+length(sdPHOS)*length(CorPHOS)
  df <- data.frame(variable=rep(0,N), sd=rep(0,N), rho=rep(0,N),
                   PHOS=rep(0,N), PNOB=rep(0,N),Ezw=rep(0,N), sdzw=rep(0,N))
  
  # PNOB variance
  n=0
  for(sd in sdPNOB){
    model <- init(PNOB,sd,0.0,PHOS,0.0,0.0,0.0,
                  max_age_i,spawners_at_age_i,
                  fecundity_at_age_chinook_i,
                  reletive_fitness_i,selection_i)
    for(rho in CorPNOB){
      n=n+1
      model@rho_PNOB <- rho
      V <- var_zw(model,T_=T_,burnin=burnin)
      df$sd[n]=V$sdPNOB;df$rho[n]=rho;df$variable[n]="PNOB"
      df$PHOS[n]=PHOS; df$PNOB[n]=PNOB
      df$Ezw[n]=V$Ezw; df$sdzw[n]=V$sdzw
    }
  }
  
  # PHOS variance
  
  for(sd in sdPHOS){
    model <- init(PNOB,0.0,0.0,PHOS,sd,0.0,0.0,
                  max_age_i,spawners_at_age_i,
                  fecundity_at_age_chinook_i,
                  reletive_fitness_i,selection_i)
    for(rho in CorPHOS){
      n=n+1
      model@rho_PHOS <- rho
      V <- var_zw(model,T_=T_,burnin=burnin)
      df$sd[n]=V$sdPHOS;df$rho[n]=rho;df$variable[n]="PHOS"
      df$PHOS[n]=PHOS; df$PNOB[n]=PNOB
      df$Ezw[n]=V$Ezw; df$sdzw[n]=V$sdzw
    }
  }
  return(df)
}


# was 0.1
PNOB <- 0.001; PHOS <- 0.075
isolated_df <- variances(PNOB,PHOS,sd_length.out = 5, T_ = 20000,burnin=100)


PNOB <- 0.5; PHOS <- 0.5
integrated_df <- variances(PNOB,PHOS,sd_length.out = 5, T_ = 20000,burnin=1000)


isolated_df$design <- "Isolated"
integrated_df$design <- "Integrated"

full_df <- rbind(isolated_df,integrated_df)


p <- ggplot(full_df
       ,aes(x = sd, color = as.factor(rho), group = rho, y = sdzw))+
  geom_point()+geom_line()+
  geom_abline(aes(slope = 1, intercept = 0), linetype = 2)+
  scale_color_manual(values = palette_4,name="Autocorrelation")+
  facet_grid(design~variable)+
  ylim(0,0.275)+xlim(0,0.275)+
  theme_classic()+xlab("SD of Demographic variable")+
  ylab("SD of domestication (DI)")+
  theme(legend.position = "bottom",
        strip.text = element_text(size = 20),
        legend.text = element_text(size = 16),legend.title = element_text(size = 20),
        axis.text = element_text(size = 12),axis.title = element_text(size = 20))

ggsave(p,file = "results/figures/variance_plot.png",
       height = 5.0, width = 6.5)


### simulation plots
# isolated var PHOS
PNOB <- 0.001
sdPNOB <- 0.0*sqrt(PNOB*(1-PNOB))
CorPNOB <- 0.9
PHOS <- 0.075
sdPHOS <- 0.25*sqrt(PHOS*(1-PHOS))
CorPHOS <- 0.90
PHOS_PNOB_cor = 0
max_time = 750
model <- init(PNOB,sdPNOB,CorPNOB,PHOS, sdPHOS,CorPHOS,PHOS_PNOB_cor,max_age,spawners_at_age_chinook, fecundity_at_age_chinook,reletive_fitness_,selection_)

vals <- simulation(model,T_ = max_time)
df1 <- data.frame(time = 1:max_time, zw = vals$zw, zc = vals$zc,PHOS = vals$PHOS, PNOB = vals$PNOB)
df1$scenario <- "Isolated";df1$var <- "Variable pHOS"


# integrated var PNOB
PNOB <- 0.5; sdPNOB <- 0.25*sqrt((PNOB*(1-PNOB)))
PHOS <- 0.5; sdPHOS <- 0.0*sqrt(PHOS*(1-PHOS))
model <- init(PNOB,sdPNOB,CorPNOB,PHOS, sdPHOS,CorPHOS,PHOS_PNOB_cor,max_age,spawners_at_age_chinook, fecundity_at_age_chinook,reletive_fitness_,selection_)
vals <- simulation(model,T_ = max_time)
df2 <- data.frame(time = 1:max_time, zw = vals$zw, zc = vals$zc,PHOS = vals$PHOS, PNOB = vals$PNOB)
df2$scenario <- "Integrated"; df2$var <- "Variable pNOB"


# isolated var PNOB
PNOB <- 0.001;sdPNOB <- 0.25*sqrt(PNOB*(1-PNOB))
PHOS <- 0.075;sdPHOS <- 0.0*sqrt(PHOS*(1-PHOS))
model <- init(PNOB,sdPNOB,CorPNOB,PHOS, sdPHOS,CorPHOS,PHOS_PNOB_cor,max_age,spawners_at_age_chinook, fecundity_at_age_chinook,reletive_fitness_,selection_)
vals <- simulation(model,T_ = max_time)
df3 <- data.frame(time = 1:max_time, zw = vals$zw, zc = vals$zc,PHOS = vals$PHOS, PNOB = vals$PNOB)
df3$scenario <- "Isolated";df3$var <- "Variable pNOB"

# integrated var PHOS
PNOB <- 0.5;sdPNOB <- 0.0*sqrt((PNOB*(1-PNOB)))
PHOS <- 0.5;sdPHOS <- 0.25*sqrt(PHOS*(1-PHOS))
model <- init(PNOB,sdPNOB,CorPNOB,PHOS, sdPHOS,CorPHOS,PHOS_PNOB_cor,max_age,spawners_at_age_chinook, fecundity_at_age_chinook,reletive_fitness_,selection_)
vals <- simulation(model,T_ = max_time)
df4 <- data.frame(time = 1:max_time, zw = vals$zw, zc = vals$zc,PHOS = vals$PHOS, PNOB = vals$PNOB)
df4$scenario <- "Integrated";df4$var <- "Variable pHOS"


# data frame 
df <- rbind(df1,df2) %>% rbind(df3)%>%rbind(df4)%>%
  reshape2::melt(id.vars = c("time","scenario","var"))%>%
  filter(time > 250,variable != "zc")

df0 <- rbind(df1,df2) %>% rbind(df3)%>%rbind(df4)%>%
  reshape2::melt(id.vars = c("time","scenario","var"))%>%
  filter(time > 250)

scaleFUN <- function(x) sprintf("%.2f", x)
p1<-ggplot(df %>%filter(variable == "zw", var == "Variable pHOS"), 
           aes(x = time-250,y = value, color = scenario))+geom_line()+
  scale_color_manual(values = palette_2, name = "Scenario")+
  theme_classic()+ggtitle("Variable PHOS")+xlab("Time")+ylab("Domestication Index")+
  scale_y_continuous(labels=scaleFUN, limits = c(0,1))+
  theme(legend.position= "bottom",strip.text = element_text(size = 20),
        legend.text = element_text(size = 20),legend.title = element_text(size = 24),
        axis.text = element_text(size = 14),axis.title.y = element_text(size = 20),
        title = element_text(size = 20),axis.title.x = element_blank())

p2<-ggplot(df %>%filter(variable == "zw", var == "Variable pNOB"), 
           aes(x = time-250,y = value, color = scenario))+geom_line()+
  scale_color_manual(values = palette_2, name = "Scenario")+
  theme_classic()+ggtitle("Variable PNOB")+xlab("Time")+ylab("Domestication Index")+
  scale_y_continuous(labels=scaleFUN, limits = c(0,1))+
  theme(legend.position= "bottom",strip.text = element_text(size = 20),
        legend.text = element_text(size = 20),legend.title = element_text(size = 24),
        axis.text = element_text(size = 14),axis.title.y = element_text(size = 20),
        title = element_text(size = 20),axis.title.x = element_blank())


p3<-ggplot(df %>%filter(variable == "PHOS", var == "Variable pHOS"), 
           aes(x = time-250,y = value, color = scenario))+geom_line()+
  scale_color_manual(values = palette_2, name = "Scenario")+
  theme_classic()+xlab("time (years)")+ylab("pHOS")+ylim(0,1)+
  theme(legend.position = "bottom",strip.text = element_text(size = 20),
        legend.text = element_text(size = 20),legend.title = element_text(size = 24),
        axis.text = element_text(size = 14),axis.title = element_text(size = 20),
        title = element_text(size = 20))

p4<-ggplot(df %>%filter(variable == "PNOB", var == "Variable pNOB"), 
           aes(x = time-250,y = value, color = scenario))+geom_line()+
  scale_color_manual(values = palette_2, name = "Scenario")+
  theme_classic()+xlab("time (years)")+ylab("pNOB")+ylim(0,1)+
  theme(legend.position = "bottom",strip.text = element_text(size = 20),
        legend.text = element_text(size = 20),legend.title = element_text(size = 24),
        axis.text = element_text(size = 14),axis.title = element_text(size = 20),
        title = element_text(size = 20))


p<-ggarrange(p1,p2,p3,p4,  # Subplots in the bottom row
          ncol = 2,nrow = 2,
          common.legend = TRUE, legend="bottom")

ggsave(p,file = "results/figures/variance_plot_time_PNI05.png",
       height = 6.0, width = 8.0)






df0$variable <- plyr::mapvalues(df0$variable, c("zw","zc"),c("gw","gh"))
df0 <- df0 %>% mutate(scenario = paste(scenario, var))
df0$scenario <- plyr::mapvalues(df0$scenario, 
                      c("Isolated Variable PHOS","Integrated Variable PNOB","Isolated Variable PNOB",
                        "Integrated Variable PHOS"),c("S1","S2","S3","S4"))

p <- ggplot(df0, aes(x = time, y = value, color = scenario))+
  geom_line()+theme_classic()+facet_wrap(~variable, ncol = 2)+ylim(0,1)+
  scale_color_manual(values = palette_4)

ggsave(p,file = "results/figures/scenario_example_plot.png",
       height = 3.0, width = 6.0)



### example simulation
# isolated var PHOS
PNOB <- 0.001
sdPNOB <- 0.25*sqrt(PNOB*(1-PNOB))
CorPNOB <- 0.8
PHOS <- 0.05
sdPHOS <- 0.25*sqrt(PHOS*(1-PHOS))
CorPHOS <- 0.8
PHOS_PNOB_cor = 0
max_time = 1000
model <- init(PNOB,sdPNOB,CorPNOB,PHOS, sdPHOS,CorPHOS,PHOS_PNOB_cor,max_age,spawners_at_age_chinook, fecundity_at_age_chinook,reletive_fitness_,selection_)

vals <- simulation(model,T_ = max_time)
df1 <- data.frame(time = 1:max_time, zw = vals$zw, zc = vals$zc,PHOS = vals$PHOS, PNOB = vals$PNOB)
names(df1) <- c("time","Genotype wild","Genotype hatchery","PHOS","PNOB")

p <- ggplot(df1 %>% reshape2::melt(id.var = "time") %>% filter(time > 500),
       aes(x = time-500, y = value))+
  geom_line()+theme_classic()+xlab("Time")+
  facet_wrap(~variable)+ylim(0,1)

ggsave(p,file = "results/figures/example_simulaiton.png",
       height = 3.0, width = 6.0)





### example simulation
# isolated var PHOS
PNOB <- 0.5
sdPNOB <- 0.25*sqrt(PNOB*(1-PNOB))
CorPNOB <- 0.8
PHOS <- 0.5
sdPHOS <- 0.25*sqrt(PHOS*(1-PHOS))
CorPHOS <- 0.8
PHOS_PNOB_cor = 0
max_time = 1000
model <- init(PNOB,sdPNOB,CorPNOB,PHOS, sdPHOS,CorPHOS,PHOS_PNOB_cor,max_age,spawners_at_age_chinook, fecundity_at_age_chinook,reletive_fitness_,selection_)

vals <- simulation(model,T_ = max_time)
df1 <- data.frame(time = 1:max_time, zw = vals$zw, zc = vals$zc,PHOS = vals$PHOS, PNOB = vals$PNOB)
names(df1) <- c("time","Genotype wild","Genotype hatchery","PHOS","PNOB")

p <- ggplot(df1 %>% reshape2::melt(id.var = "time") %>% filter(time > 500),
            aes(x = time-500, y = value))+
  geom_line()+theme_classic()+xlab("Time")+
  facet_wrap(~variable)+ylim(0,1)

ggsave(p,file = "results/figures/example_simulaiton_integrated.png",
       height = 3.0, width = 6.0)

