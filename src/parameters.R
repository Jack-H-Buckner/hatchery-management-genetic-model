# fecundity
fecundity_steelhead<-read.csv("~/github/HatcheriesModeling/results/data/steelhead_fecundity_at_age.csv") %>% select(-X)
fecundity_steelhead_2.0 <- fecundity_steelhead$fecundity_2.0/max(fecundity_steelhead$fecundity_2.0)
fecundity_steelhead_3.0 <- fecundity_steelhead$fecundity_3.0/max(fecundity_steelhead$fecundity_3.0)
fecundity_steelhead_4.0<- fecundity_steelhead$fecundity_4.0/max(fecundity_steelhead$fecundity_4.0)

fecundity_coho<-read.csv("~/github/HatcheriesModeling/results/data/coho_fecundity_at_age.csv") %>% select(-X)
fecundity_coho_2.0 <-c(0,fecundity_coho$fecundity_2.0,0)/max(fecundity_coho$fecundity_2.0)
fecundity_coho_3.0 <-c(0,fecundity_coho$fecundity_3.0,0)/max(fecundity_coho$fecundity_3.0)
fecundity_coho_4.0 <-c(0,fecundity_coho$fecundity_4.0,0)/max(fecundity_coho$fecundity_4.0)

fecundity_chinook<-read.csv("~/github/HatcheriesModeling/results/data/chinook_fecundity_at_age.csv") %>% select(-X)
fecundity_chinook_2.0 <-fecundity_chinook$fecundity_2.0[1:5]/max(fecundity_chinook$fecundity_2.0[1:5])
fecundity_chinook_3.0 <-fecundity_chinook$fecundity_3.0[1:5]/max(fecundity_chinook$fecundity_3.0[1:5])
fecundity_chinook_4.0 <-fecundity_chinook$fecundity_4.0[1:5]/max(fecundity_chinook$fecundity_4.0[1:5])

# age distributions
age_dsn_steelhead<-read.csv("~/github/HatcheriesModeling/results/data/steehlead_age_dsn.csv") %>% select(-X)
age_dsn_coho<-read.csv("~/github/HatcheriesModeling/results/data/coho_age_dsn.csv") %>% select(-X)
age_dsn_chinook<-read.csv("~/github/HatcheriesModeling/results/data/chinook_age_dsn.csv") %>% select(-X)

age_dsn_chinook$p

# default parameter values 
max_age = 5
natural_mortality_ = 0.2
fecundity_at_age_chinook_2.0 = fecundity_chinook_2.0
fecundity_at_age_chinook = fecundity_chinook_3.0
fecundity_at_age_chinook_4.0 = fecundity_chinook_4.0
fecundity_at_age_coho = fecundity_coho_3.0
fecundity_at_age_steelhead = fecundity_steelhead_3.0
spawners_at_age_chinook = age_dsn_chinook$p[1:5]
spawners_at_age_coho = age_dsn_coho$p[1:5]
spawners_at_age_steelhead = age_dsn_steelhead$p[1:5]
R0_wild = 4.0
R0_hatchery = 8.0
Seq_wild = 1.0
competition_hatchery = 0.0
competition_wild_hatchery = 0.0
recruitment_sd_wild = 0.5
recruitment_sd_hatchery = 0.5
recruitment_auto_corr = 0.5
recruitment_corr = 0.75
max_collection_wild = 0.25
max_collection_hatchery = 0.75
release_mortaltiy = 0.05
reletive_fitness_ = 0.3
selection_ = 0.05
RRS_p_ = 0.75
PHOS = 0.05
PNOB = 0.05
brood_stock_ = 0.25
PHOS_standard_deviation = 0.1
PNI_ = 0.6667
