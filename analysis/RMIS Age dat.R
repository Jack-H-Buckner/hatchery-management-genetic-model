library(dplyr)
library(ggplot2)
recoveries_14 <- read.csv("~/github/HatcheriesModeling/data/WA_recoveries_2014.csv")
recoveries_15 <- read.csv("~/github/HatcheriesModeling/data/WA_recoveries_2015.csv")
recoveries_16 <- read.csv("~/github/HatcheriesModeling/data/WA_recoveries_2016.csv")

recoveries <- recoveries_14 %>% rbind(recoveries_15) %>% rbind(recoveries_16) %>%
  filter(fishery %in% c(50:59)) # isolate ecapement fisheries 
recovery_locations <- read.csv("~/github/HatcheriesModeling/data/recovery_locations.csv")%>%
  mutate(recovery_location_code = location_code)
recoveries <- merge(recoveries, recovery_locations, by = "recovery_location_code")%>%
  filter(rmis_region %in% c("CECR","LOCR","UPCR","SNAK"))



releases_14 <- read.csv("~/github/HatcheriesModeling/data/WA_releases_2014.csv")
releases_15 <- read.csv("~/github/HatcheriesModeling/data/WA_releases_2015.csv")
releases_16 <- read.csv("~/github/HatcheriesModeling/data/WA_releases_2016.csv")
releases <- releases_14 %>% rbind(releases_15) %>% rbind(releases_16)
releases <- mutate(releases, tag_code = tag_code_or_release_id)%>%
  select(tag_code, brood_year, run)

dat <- merge(releases,recoveries, by = "tag_code")

# define differnt fecundity at age relationship found in the literiture
##fecundity at length from Ohlberger 2018
allometric <- function(L,a){L^a}


FA_dat <- dat %>% filter(species %in% c(1,2,3),length_code == 0)%>%
  mutate(species_run = paste(species,run))%>%
  filter(species_run %in% c("3 2", "2 7", "1 3"))%>%
  mutate(age =as.numeric(substr(recovery_date,1,4)) - brood_year,
         fecundity_2.0 = allometric(length,2.0),
         fecundity_3.0 = allometric(length,3.0),
         fecundity_4.0 = allometric(length,4.))%>%
  filter(age %in% 1:5)%>%select(age,species_run,fecundity_2.0,fecundity_3.0,fecundity_4.0)%>%
  reshape2::melt(id.var=c("age", "species_run"))%>%group_by(age,species_run, variable)%>%
  summarize(fecundity = mean(value))%>%ungroup()%>% group_by(variable,species_run)%>%
  mutate(max_F = mean(fecundity))%>%mutate(fecundity = fecundity / max_F)

FA_dat$species_run <- plyr::mapvalues(FA_dat$species_run, c("1 3", "2 7", "3 2"),
                                      c("Fall Chinook", "Late Fall Coho", "Summer Steelhead"))

# compare for the most common run type of each species 
ggplot(FA_dat,
       aes(x = age, y = fecundity, color = variable))+
  geom_point()+geom_line()+theme_classic()+facet_wrap(~species_run, ncol = 2)+
  xlab("Age")+ylab("Fecundity")
ggsave("~/github/HatcheriesModeling/results/figures/fecundity_at_age.png", height = 3, width = 6.0)

# most of the variation is caused by size - are relationships 

## Chinook data
# reletive abundance 
chinook_age_dsn <- dat %>% filter(species == 1, run == 3)%>%
         mutate(n = n(),age = as.numeric(substr(recovery_date,1,4)) - brood_year )%>%
         group_by(age)%>%summarize(p = n()/mean(n))
chinook_age_dsn <- filter(chinook_age_dsn, age < 6)
write.csv(chinook_age_dsn, "~/github/HatcheriesModeling/results/data/chinook_age_dsn.csv")

chinook_fecundity_at_age <- dat %>% filter(species == 1,run == 3,length_code == 0)%>%
  mutate(age =as.numeric(substr(recovery_date,1,4)) - brood_year, 
         fecundity_2.0 = allometric(length,2.0),
         fecundity_3.0 = allometric(length,3.0),
         fecundity_4.0 = allometric(length,4.0)) %>%
  group_by(age)%>%summarize(fecundity_2.0 = mean(fecundity_2.0),
                            fecundity_3.0 = mean(fecundity_3.0),
                            fecundity_4.0 = mean(fecundity_4.0))
chinook_age_dsn <- filter(chinook_fecundity_at_age, age < 6)
write.csv(chinook_fecundity_at_age, "~/github/HatcheriesModeling/results/data/chinook_fecundity_at_age.csv")

dat_chinook <- melt(chinook_fecundity_at_age, id.var = "age")%>%
  group_by(variable)%>%
  mutate(max_F = mean(value))%>%mutate(value = value / max_F)

ggplot(merge(dat_chinook,chinook_age_dsn, by = "age"),
       aes(x = age, y = p*value, color = variable))+
  geom_point()+geom_line()+theme_classic()

### Coho (late fall) ###
coho_age_dsn <- dat %>% filter(species == 2, run == 7)%>%
  mutate(n = n(),age = as.numeric(substr(recovery_date,1,4)) - brood_year )%>%
  group_by(age)%>%summarize(p = n()/mean(n))
coho_age_dsn <- rbind(coho_age_dsn, data.frame(age = c(1,5),p = c(0,0)))
coho_age_dsn <- coho_age_dsn[order(coho_age_dsn$age, decreasing = FALSE), ]
write.csv(coho_age_dsn, "~/github/HatcheriesModeling/results/data/coho_age_dsn.csv")


coho_fecundity_at_age <- dat %>% filter(species == 2,run == 7,length_code == 0)%>%
  mutate(age =as.numeric(substr(recovery_date,1,4)) - brood_year, 
         fecundity_2.0 = allometric(length,2.0),
         fecundity_3.0 = allometric(length,3.0),
         fecundity_4.0 = allometric(length,4.0)) %>%
  group_by(age)%>%summarize(fecundity_2.0 = mean(fecundity_2.0),
                            fecundity_3.0 = mean(fecundity_3.0),
                            fecundity_4.0 = mean(fecundity_4.0))
write.csv(coho_fecundity_at_age, "~/github/HatcheriesModeling/results/data/coho_fecundity_at_age.csv")

dat_coho <- melt(coho_fecundity_at_age, id.var = "age")%>%
  group_by(variable)%>%
  mutate(max_F = mean(value))%>%mutate(value = value / max_F)

ggplot(merge(dat_coho,coho_age_dsn, by = "age"),
       aes(x = age, y = p*value, color = variable))+
  geom_point()+geom_line()+theme_classic()

## steelhead ###
steehlead_age_dsn <- dat %>% filter(species == 3, run == 2)%>%
  mutate(n = n(),age = as.numeric(substr(recovery_date,1,4)) - brood_year )%>%
  group_by(age)%>%summarize(p = n()/mean(n))
write.csv(steehlead_age_dsn, "~/github/HatcheriesModeling/results/data/steehlead_age_dsn.csv")


steelhead_fecundity_at_age <- dat %>% filter(species == 3,run == 2,length_code == 0)%>%
  mutate(age =as.numeric(substr(recovery_date,1,4)) - brood_year, 
         fecundity_2.0 = allometric(length,2.0),
         fecundity_3.0 = allometric(length,3.0),
         fecundity_4.0 = allometric(length,4.0)) %>%
  group_by(age)%>%summarize(fecundity_2.0 = mean(fecundity_2.0),
                            fecundity_3.0 = mean(fecundity_3.0),
                            fecundity_4.0 = mean(fecundity_4.0))
write.csv(steelhead_fecundity_at_age, "~/github/HatcheriesModeling/results/data/steelhead_fecundity_at_age.csv")

dat_steelhead <- melt(steelhead_fecundity_at_age, id.var = "age")%>%
  group_by(variable)%>%
  mutate(max_F = mean(value))%>%mutate(value = value / max_F)

ggplot(merge(dat_steelhead,steehlead_age_dsn, by = "age"),
       aes(x = age, y = p*value, color = variable))+
  geom_point()+geom_line()+theme_classic()


