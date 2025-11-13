programs_sims_s01_after <- read.csv("results/data/program_sims_after_s01_lower_pnob.csv")
programs_sims_s005_after <- read.csv("results/data/program_sims_after_s005_lower_pnob.csv")
programs_sims_s01_before <- read.csv("results/data/program_sims_before_s01_lower_pnob.csv")
programs_sims_s005_before <- read.csv("results/data/program_sims_before_s005_lower_pnob.csv")



programs_sims_s01_after$s <- "Selection strength: 0.1"
programs_sims_s01_after$timing <- "Selection timing: after"

programs_sims_s005_after$s <- "Selection strength: 0.05"
programs_sims_s005_after$timing <- "Selection timing: after"

programs_sims_s01_before$s <- "Selection strength: 0.1"
programs_sims_s01_before$timing <- "Selection timing: before"

programs_sims_s005_before$s <- "Selection strength: 0.05"
programs_sims_s005_before$timing <- "Selection timing: before"


dat <- rbind(programs_sims_s01_after,programs_sims_s005_after)%>%
  rbind(programs_sims_s01_before)%>%rbind(programs_sims_s005_before)



ggplot(dat,aes(x = zw_mean, y = zw_sd, color = management, shape = Species ))+
  geom_point(size = 3)+
  scale_color_manual(values = palette_2, name = "Management")+
  facet_grid(timing~s)+theme_bw()+ylab("Standard deviation DI")+
  xlab("Average DI")+
  theme(strip.text = element_text(size = 16),
        axis.text = element_text(size = 16),
        axis.title = element_text(size = 20),
        legend.text = element_text(size = 16),
        legend.title = element_text(size = 20))

ggsave("results/figures/Progam_type_sims_lower_pnob.png",
       height = 6, width = 9)


ggplot(dat,aes(x = PNOB_mean, y = zw_sd, color = management, shape = Species ))+
  geom_point(size = 3)+
  scale_color_manual(values = palette_2, name = "Management")+
  facet_grid(timing~s)+theme_bw()+ylab("Genotype standard deviation (SD[zw])")+
  xlab("PNOB")+
  theme(strip.text = element_text(size = 16),
        axis.text = element_text(size = 16),
        axis.title = element_text(size = 20),
        legend.text = element_text(size = 16),
        legend.title = element_text(size = 20))


ggplot(dat,aes(x = PNOB_mean, y = zw_sd/zw_mean, color = management, shape = Species ))+
  geom_point(size = 3)+
  scale_color_manual(values = palette_2, name = "Management")+
  geom_smooth(mapping = aes(group = 1), color = "black")+
  facet_grid(timing~s)+theme_bw()+
  scale_x_continuous(breaks = c(0.0,0.25,0.50,0.75))+
  ylab("CV of domestication (DI)")+
  xlab("PNOB")+
  theme(strip.text = element_text(size = 16),
        axis.text = element_text(size = 16),
        axis.title = element_text(size = 20),
        legend.text = element_text(size = 16),
        legend.title = element_text(size = 20))

ggsave("results/figures/Progam_type_sims_pnob_lower_pnob.png",
       height = 6, width = 9)

ggplot(dat,aes(x = management, y = zw_sd/zw_mean, fill = management))+
  geom_boxplot()+
  scale_fill_manual(values = palette_2, name = "Management")+
  facet_grid(timing~s)+theme_bw()+ylab("CV of domestication (DI)")+
  xlab("PNOB")+
  theme(strip.text = element_text(size = 16),
        axis.text = element_text(size = 16),
        axis.title = element_text(size = 20),
        legend.text = element_text(size = 16),
        legend.title = element_text(size = 20))

ggsave("results/figures/Progam_type_sims_boxplot_lower_pnob.png",
       height = 6, width = 9)


res <- wilcox.test(zw_sd/zw_mean ~ management, 
                   data = dat%>% filter(s=="Selection strength: 0.1",
                                        timing == "Selection timing: after"),
                   exact = FALSE)
p_val_1 <- round(res$p.value,4)


res <- wilcox.test(zw_sd/zw_mean ~ management, 
                   data = dat%>% filter(s=="Selection strength: 0.05",
                                        timing == "Selection timing: after"),
                   exact = FALSE)
p_val_2 <- round(res$p.value,4)


res <- wilcox.test(zw_sd/zw_mean ~ management, 
                   data = dat%>% filter(s=="Selection strength: 0.05",
                                        timing == "Selection timing: before"),
                   exact = FALSE)
p_val_3 <- round(res$p.value,4)

res <- wilcox.test(zw_sd/zw_mean ~ management, 
                   data = dat%>% filter(s=="Selection strength: 0.1",
                                        timing == "Selection timing: before"),
                   exact = FALSE)
p_val_4 <- round(res$p.value,4)


wilcox.test_dat <- data.frame(s = c("Selection strength: 0.1","Selection strength: 0.1", "Selection strength: 0.05","Selection strength: 0.05"),
                              timing = c("Selection timing: before", "Selection timing: after", "Selection timing: before", "Selection timing: after"),
                              p_value = c(p_val_1, p_val_2, p_val_3, p_val_4), p_symbol = c("*","*",".","*"),
                              management = c("Integrated","Integrated","Integrated","Integrated"))


ggplot(dat,aes(x = management, y = zw_sd/zw_mean, fill = management))+
  geom_boxplot()+
  scale_fill_manual(values = palette_2,
                    name = "Management")+
  facet_grid(timing~s)+theme_bw()+ylab("CV of domestication (DI)")+
  xlab("PNOB")+
  geom_text(data = wilcox.test_dat,
            mapping = aes(x = "Integrated", y = 0.3, 
                          label = paste("   p = ", p_value)),
            color = "black", size = 6)+
  theme(strip.text = element_text(size = 16),
        axis.text = element_text(size = 16),
        axis.title = element_text(size = 20),
        legend.text = element_text(size = 16),
        legend.title = element_text(size = 20))

ggsave("results/figures/Progam_type_sims_boxplot_lower_pnob.png",
       height = 6, width = 9)