###Biomass data exploration###
library(tidyverse)
library(ggplot2)
library(ggpubr)

#load data
plot_info <- read.csv("data/plot_info.csv")
biomass <- read.csv("data/biomass_all.csv")
plot_vars <- read.csv("data/plot_variables.csv") %>% mutate(plotid = as.character(plotid), pdog = as.factor(pdog))
grassland_type <- read.csv("data/plot_pdog_veg_type.csv")

#summarize biomass per plot
biomass_summary <- biomass %>%
  mutate(obs_biomass_g_m2 = (standingdry/(75*plotsize))*10000) %>% #calculate observed biomass gram/m2 
  mutate(litter = (litterdry/(75*plotsize))*10000) %>% #g/m2
  mutate(dead_1H_load = ((standingdry*(100-propgreen)/100))/(75*plotsize)*10000) %>% #g/m2
  mutate(live_herb_load = ((standingdry*propgreen/100))/(75*plotsize)*10000) %>% #g/m2
  mutate(fuelbed_depth = (standheight1 + standheight2 + standheight3)/3) %>% #cm
  group_by(plotid, season, year, sampledate) %>%
  summarize(mean_obs_biomass_g_m2 = mean(obs_biomass_g_m2, na.rm = TRUE),
            mean_litter = mean(litter, na.rm = TRUE),
            mean_dead_1H_load = mean(dead_1H_load, na.rm = TRUE),
            mean_live_herb_load = mean(live_herb_load, na.rm = TRUE),
            mean_fuelbed_depth = mean(fuelbed_depth, na.rm = TRUE))

biomass_grassland_types <- left_join(biomass_summary, grassland_type, by = "plotid") %>%
  filter(vegetation_type != "NA") %>%
  #filter(vegetation_type %in% c("XTGP","MGP", "MTGP", "BROINE", "PDOG")) %>%
  mutate(simple_veg_type = case_when(
    vegetation_type == "MTGP" ~ "Mesic Tallgrass",
    vegetation_type == "XTGP" ~ "Xeric Tallgrass",
    vegetation_type == "MGP" ~ "Mixedgrass",
    vegetation_type == "PDOG" ~ "Prairie dog",
    vegetation_type == "BROINE" ~ "Smooth brome",
    TRUE ~ vegetation_type
  )) %>%
  na.omit(.)

biomass_grassland_types$simple_veg_type <- factor(biomass_grassland_types$simple_veg_type,
                                                  levels = c("Mesic Tallgrass", "Xeric Tallgrass", "Mixedgrass", "Smooth brome", "Prairie dog", "Agropyron", "Cheatgrass", "Kochia"))

biomass_grassland_types$season <- factor(biomass_grassland_types$season, 
                                         levels = c("summer", "fall"))

#Figure S1 Observed fine fuel characteristics
f_litter <- ggplot(biomass_grassland_types %>%
                     #filter(year != 2025) %>%
                     filter(simple_veg_type %in% c("Mesic Tallgrass", "Xeric Tallgrass","Mixedgrass",  "Smooth brome", "Prairie dog")), 
                   aes(x = mean_litter/100,  color = season, fill = season))+
  geom_histogram(alpha = 0.5, position = "identity")+
  scale_color_manual(values = c( "#999999", "#E69F00"))+
  scale_fill_manual(values = c(  "#999999", "#E69F00"))+
  xlim(0, 6)+
  facet_grid(~simple_veg_type)+
  theme_bw()+
  labs(x = "Litter Load (Mg/ha)", y = "Count")+
  #scale_fill_manual(values = c("#ffa345", "#624185", "#204800"))+
  geom_vline(xintercept = 0, color = "red", linetype = "dashed", linewidth = 0.6)+
  geom_vline(xintercept = 0, color = "red", linetype = "solid", linewidth = 0.6)

f_dead_1hr <- ggplot(biomass_grassland_types %>%
                       #filter(year != 2025) %>%
                       filter(simple_veg_type %in% c("Mesic Tallgrass", "Xeric Tallgrass","Mixedgrass",  "Smooth brome", "Prairie dog")), 
                     aes(x = mean_dead_1H_load/100, fill = season, color = season))+
  geom_histogram(alpha = 0.5, position = "identity")+
  scale_color_manual(values = c( "#999999", "#E69F00"))+
  scale_fill_manual(values = c(  "#999999", "#E69F00"))+
  xlim(0, 6)+
  facet_grid(~simple_veg_type)+
  theme_bw()+
  labs(x = "Dead 1hr Load (Mg/ha)", y = "Count")+
  #scale_fill_manual(values = c("#ffa345", "#624185"))+
  geom_vline(xintercept = 0.22, color = "red", linetype = "dashed", linewidth = 0.6)+
  geom_vline(xintercept = 0.22, color = "red", linetype = "solid", linewidth = 0.6)

f_live_herb <- ggplot(biomass_grassland_types %>%
                        #filter(year != 2025) %>%
                        filter(simple_veg_type %in% c("Mesic Tallgrass", "Xeric Tallgrass","Mixedgrass",  "Smooth brome", "Prairie dog")), 
                      aes(x = mean_live_herb_load/100, fill = season, color = season))+
  geom_histogram(alpha = 0.5, position = "identity")+
  scale_color_manual(values = c( "#999999", "#E69F00"))+
  scale_fill_manual(values = c(  "#999999", "#E69F00"))+
  xlim(0, 4.8)+
  facet_grid(~simple_veg_type)+
  theme_bw()+
  labs(x = "Live Herbaceous Load (Mg/ha)", y = "Count")+
  #scale_fill_manual(values = c("#ffa345", "#624185"))+
  geom_vline(xintercept = 2.24, color = "red", linetype = "dashed", linewidth = 0.6)+
  geom_vline(xintercept = 0.67, color = "red", linetype = "solid", linewidth = 0.6)

f_fuelbed <- ggplot(biomass_grassland_types %>% 
                      #filter(year != 2025) %>%
                      filter(simple_veg_type %in% c("Mesic Tallgrass", "Xeric Tallgrass","Mixedgrass",  "Smooth brome", "Prairie dog")), 
                    aes(x = mean_fuelbed_depth, fill = season, color = season))+
  geom_histogram(alpha = 0.5, position = "identity")+
  scale_color_manual(values = c( "#999999", "#E69F00"))+
  scale_fill_manual(values = c(  "#999999", "#E69F00"))+
  xlim(0, 125)+
  facet_grid(~simple_veg_type)+
  theme_bw()+
  labs(x = "Fuelbed Depth (cm)", y = "Count")+
  #scale_fill_manual(values = c("#ffa345", "#624185"))+
  geom_vline(xintercept = 30, color = "red", linetype = "dashed", linewidth = 0.6)+
  geom_vline(xintercept = 12, color = "red", linetype = "solid", linewidth = 0.6)

ggarrange(f_litter, f_dead_1hr, f_live_herb, f_fuelbed, nrow = 4, common.legend = TRUE)

#Figure S2. Observed mean standing biomass in October of 2023-2025
#standing biomass by year
ggplot(biomass_summary%>%filter(season == "fall"), aes(x = as.factor(year), y = mean_obs_biomass_g_m2/100, group = as.factor(year)))+
  geom_boxplot()+
  geom_jitter(width = 0.1, alpha = 0.25)+
  theme_bw()+
  ylab("Observed mean standing biomass (Mg/ha)")+
  xlab("Year")+
  geom_hline(yintercept = 2.46, color = "red", linetype = "dashed", linewidth = 0.6)+
  geom_hline(yintercept = 0.89, color = "red", linetype = "solid", linewidth = 0.6)
biomass_summary %>%
  group_by(year, season) %>%
  summarize(mean_standing = mean(mean_obs_biomass_g_m2, na.rm = TRUE),
            se_standing = se(mean_obs_biomass_g_m2))