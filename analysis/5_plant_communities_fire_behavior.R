############################################
#Extract fire behavior metrics for each grassland types
library(tidyverse)
library(sf)
library(raster)

#load grassland type data
grassland_type <- read.csv("data/plot_pdog_veg_type.csv")
plot_info <- read.csv("data/plot_info.csv")

##load predicted ros raster files
ros_raster_D1L4_Jun_2025 <- raster::raster("output/rasters/ROS_06212025_D1L4_all_green_unmasked.tif")
ros_raster_D1L3_Aug_2025 <- raster("output/rasters/ROS_06212025_D1L3_some_green_unmasked.tif")
ros_raster_D1L2_Oct_2025 <- raster("output/rasters/ROS_10172025_D1L2_some_brown_unmasked.tif")
ros_raster_D1L1_Dec_2025 <- raster("output/rasters/ROS_10172025_D1L1_all_brown_unmasked.tif")

##load predicted ros raster files
ros_raster_D1L4_Jun_2025 <- raster::raster("output/rasters/ROS_06212025_D1L4_lit_dead_unmasked.tif")
ros_raster_D1L3_Aug_2025 <- raster("output/rasters/ROS_06212025_D1L3_lit_dead_unmasked.tif")
ros_raster_D1L2_Oct_2025 <- raster("output/rasters/ROS_10172025_D1L2_lit_dead_unmasked.tif")
ros_raster_D1L1_Dec_2025 <- raster("output/rasters/ROS_10172025_D1L1_lit_dead_unmasked.tif")

#join grassland_type and plot coordinates
grassland_type_coord <- left_join(grassland_type, plot_info) %>%
  st_as_sf(., coords = c("lon", "lat"), crs = st_crs(ros_raster_D1L4_Jun_2025))

#extract values at point locations
ros_grassland_extracted <- data.frame(
  plotid = grassland_type_coord$plotid,  
  plottype = grassland_type_coord$plottype,
  pdog = grassland_type_coord$pdog,
  grazing = grassland_type$grazing,
  veg_type = grassland_type_coord$vegetation_type,
  Jun = raster::extract(ros_raster_D1L4_Jun_2025,as(grassland_type_coord, "Spatial")),
  Aug = raster::extract(ros_raster_D1L3_Aug_2025,as(grassland_type_coord, "Spatial")),
  Oct = raster::extract(ros_raster_D1L2_Oct_2025,as(grassland_type_coord, "Spatial")),
  Dec = raster::extract(ros_raster_D1L1_Dec_2025,as(grassland_type_coord, "Spatial")))

ros_grassland_extracted_long <- ros_grassland_extracted %>%
  pivot_longer(cols = 6:9, names_to = "month", values_to = "ros")

##load predicted intensity raster files
intensity_raster_D1L4_Jun_2025 <- raster::raster("output/rasters/intensity_06212025_D1L4_all_green_unmasked.tif")
intensity_raster_D1L3_Aug_2025 <- raster("output/rasters/intensity_06212025_D1L3_some_green_unmasked.tif")
intensity_raster_D1L2_Oct_2025 <- raster("output/rasters/intensity__10172025_D1L2_some_brown_unmasked.tif")
intensity_raster_D1L1_Dec_2025 <- raster("output/rasters/intensity__10172025_D1L1_all_brown_unmasked.tif")

#extract values at point locations
intensity_grassland_extracted <- data.frame(
  plotid = grassland_type_coord$plotid,  
  plottype = grassland_type_coord$plottype,
  pdog = grassland_type_coord$pdog,
  grazing = grassland_type$grazing,
  veg_type = grassland_type_coord$vegetation_type,
  Jun = raster::extract(intensity_raster_D1L4_Jun_2025,as(grassland_type_coord, "Spatial")),
  Aug = raster::extract(intensity_raster_D1L3_Aug_2025,as(grassland_type_coord, "Spatial")),
  Oct = raster::extract(intensity_raster_D1L2_Oct_2025,as(grassland_type_coord, "Spatial")),
  Dec = raster::extract(intensity_raster_D1L1_Dec_2025,as(grassland_type_coord, "Spatial")))

intensity_grassland_extracted_long <- intensity_grassland_extracted %>%
  pivot_longer(cols = 6:9, names_to = "month", values_to = "intensity")

##load predicted flame length raster files
flame_length_raster_D1L4_Jun_2025 <- raster::raster("output/rasters/flame_length_06212025_D1L4_all_green_unmasked.tif")
flame_length_raster_D1L3_Aug_2025 <- raster("output/rasters/flame_length_06212025_D1L3_some_green_unmasked.tif")
flame_length_raster_D1L2_Oct_2025 <- raster("output/rasters/flame_length__10172025_D1L2_some_brown_unmasked.tif")
flame_length_raster_D1L1_Dec_2025 <- raster("output/rasters/flame_length__10172025_D1L1_all_brown_unmasked.tif")

#extract values at point locations
flame_length_grassland_extracted <- data.frame(
  plotid = grassland_type_coord$plotid,  
  plottype = grassland_type_coord$plottype,
  pdog = grassland_type_coord$pdog,
  grazing = grassland_type$grazing,
  veg_type = grassland_type_coord$vegetation_type,
  Jun = raster::extract(flame_length_raster_D1L4_Jun_2025,as(grassland_type_coord, "Spatial")),
  Aug = raster::extract(flame_length_raster_D1L3_Aug_2025,as(grassland_type_coord, "Spatial")),
  Oct = raster::extract(flame_length_raster_D1L2_Oct_2025,as(grassland_type_coord, "Spatial")),
  Dec = raster::extract(flame_length_raster_D1L1_Dec_2025,as(grassland_type_coord, "Spatial")))

flame_length_grassland_extracted_long <- flame_length_grassland_extracted %>%
  pivot_longer(cols = 6:9, names_to = "month", values_to = "flame_length")

#combined fire metrics table
fire_behavior_grassland_extracted <- left_join(ros_grassland_extracted_long, intensity_grassland_extracted_long, 
                                               by = c("plotid", "veg_type", "month", "plottype", "pdog", "grazing")) %>%
  left_join(., flame_length_grassland_extracted_long,
            by = c("plotid", "veg_type", "month", "plottype", "pdog", "grazing"))
#save fire metrics table
#write.csv(fire_behavior_grassland_extracted, "output/fire_behavior_grassland_extracted_2025.csv")

#change order of months 
fire_behavior_grassland_extracted$month <- factor(fire_behavior_grassland_extracted$month,
                                                  levels = c("Jun", "Aug", "Oct", "Dec"))
#change order of veg
fire_behavior_grassland_extracted$veg_type <- factor(fire_behavior_grassland_extracted$veg_type,
                                                     levels = c("MTGP", "XTGP", "MGP", "BROINE", "PDOG"))
#rename veg names in facet grid
veg_names <-  c(
  "MTGP"   = "Mesic tallgrass",
  "XTGP"   = "Xeric tallgrass",
  "MGP"    = "Mixedgrass",
  "BROINE" = "Smooth brome",
  "PDOG"   = "Prairie dog"
)

#plot ros by grassland types
df <- data.frame(
  x = rep(c(1, 2, 3, 4), 5),
  y = 31,
  veg_type = factor(c(rep("MTGP", 4), rep("XTGP", 4), rep("MGP", 4), rep("BROINE", 4),rep("PDOG", 4)),
                    levels = c("MTGP", "XTGP", "MGP", "BROINE", "PDOG")), 
  label_text = c("a", "b", "c", "d", 
                 "a", "b", "b", "c",
                 "a", "b", "b", "c", 
                 "a", "b", "b", "c",
                 "a", "a", "a", "a")
)

#Figure 5 ROS by grassland type and month
ggplot(fire_behavior_grassland_extracted %>% filter(veg_type%in%c("PDOG", "MGP", "XTGP", "MTGP", "BROINE")), 
       aes(x = month, y = ros, fill = veg_type))+
  geom_boxplot(outlier.shape = NA)+
  ylim(0, 32)+
  #geom_jitter(aes(col = grazing))+
  theme_classic()+
  facet_grid(~veg_type, labeller = as_labeller(veg_names))+
  labs(x = "Month", y = "Rate of Spread (m/min)", fill = "Grassland Types")+
  scale_fill_manual(values = c("#A9E4DE","#B0B5ED" , "#CBD3AD","#F9C5C7", "#F3D17C"),
                    labels = c("Mesic tallgrass", "Xeric tallgrass", "Mixedgrass",
                               "Smooth brome dominated", "Prairie dog dominated"))+
  theme(legend.position = "none")+
  geom_text(data = df, aes( x= x, y = y, label = label_text),  color = "black", size = 4)

#ANOVA and pairwise Tukey test of ROS:
ros_anova <- aov(ros ~ veg_type*month, 
                 data = fire_behavior_grassland_extracted %>% 
                   filter(veg_type%in%c("PDOG", "MGP", "XTGP", "MTGP", "BROINE")))
summary(ros_anova)
TukeyHSD(ros_anova)

ros_anova_PDOG <- aov(ros ~ month, 
                      data = fire_behavior_grassland_extracted %>% 
                        filter(veg_type%in%c("PDOG")))
summary(ros_anova_PDOG)
TukeyHSD(ros_anova_PDOG)

ros_anova_MGP <- aov(ros ~ month, 
                     data = fire_behavior_grassland_extracted %>% 
                       filter(veg_type%in%c("MGP")))
summary(ros_anova_MGP)
TukeyHSD(ros_anova_MGP)

ros_anova_XTGP <- aov(ros ~ month, 
                      data = fire_behavior_grassland_extracted %>% 
                        filter(veg_type%in%c("XTGP")))
summary(ros_anova_XTGP)
TukeyHSD(ros_anova_XTGP)

ros_anova_MTGP <- aov(ros ~ month, 
                      data = fire_behavior_grassland_extracted %>% 
                        filter(veg_type%in%c("MTGP")))
summary(ros_anova_MTGP)
TukeyHSD(ros_anova_MTGP)

ros_anova_BROINE <- aov(ros ~ month, 
                        data = fire_behavior_grassland_extracted %>% 
                          filter(veg_type%in%c("BROINE")))
summary(ros_anova_BROINE)
TukeyHSD(ros_anova_BROINE)

#Fig S8 plot intensity by grassland types
ggplot(fire_behavior_grassland_extracted %>% filter(veg_type%in%c("PDOG", "MGP", "XTGP", "MTGP", "BROINE")), 
       aes(x = month, y = intensity, fill = veg_type))+
  geom_boxplot(outlier.shape = NA)+
  #geom_jitter(aes(col = grazing))+
  theme_classic()+
  facet_grid(~veg_type, labeller = as_labeller(veg_names))+
  labs(x = "Month", y = "Fireline Intensity (kW/m)", fill = "Grassland Types")+
  scale_fill_manual(values = c("#A9E4DE","#B0B5ED" , "#CBD3AD","#F9C5C7", "#F3D17C"),
                    labels = c("Mesic tallgrass", "Xeric tallgrass", "Mixedgrass",
                               "Smooth brome dominated", "Prairie dog dominated"))+
  theme(legend.position = "none")

#ANOVA and pairwise Tukey test of intensity:
intensity_anova <- aov(intensity ~ veg_type*month, 
                       data = fire_behavior_grassland_extracted %>% 
                         filter(veg_type%in%c("PDOG", "MGP", "XTGP", "MTGP", "BROINE")))
summary(intensity_anova)
TukeyHSD(intensity_anova)

ggplot(fire_behavior_grassland_extracted %>% filter(veg_type%in%c("PDOG", "MGP", "XTGP", "MTGP", "BROINE")), 
       aes(x = month, y = flame_length, fill = veg_type))+
  geom_boxplot(outlier.shape = NA)+
  #geom_jitter(aes(col = grazing))+
  theme_classic()+
  facet_grid(~veg_type, labeller = as_labeller(veg_names))+
  labs(x = "Month", y = "Flame Length (m)", fill = "Grassland Types")+
  scale_fill_manual(values = c("#A9E4DE","#B0B5ED" , "#CBD3AD","#F9C5C7", "#F3D17C"),
                    labels = c("Mesic tallgrass", "Xeric tallgrass", "Mixedgrass",
                               "Smooth brome dominated", "Prairie dog dominated"))+
  theme(legend.position = "none")

#ANOVA and pairwise Tukey test of flame length:
length_anova <- aov(flame_length ~ veg_type*month, 
                    data = fire_behavior_grassland_extracted %>% 
                      filter(veg_type%in%c("PDOG", "MGP", "XTGP", "MTGP", "BROINE")))
summary(length_anova)
TukeyHSD(length_anova)

ggplot(fire_behavior_grassland_extracted %>% filter(veg_type%in%c("PDOG", "MGP", "XTGP", "MTGP", "BROINE")), 
       aes(x = veg_type, y = ros, fill = veg_type))+
  geom_boxplot(outlier.shape = NA)+
  #geom_jitter(aes(col = grazing))+
  theme_classic()+
  #facet_grid(~veg_type, labeller = as_labeller(veg_names))+
  labs(x = "Month", y = "Rate of Spread (m/min)", fill = "Grassland Types")+
  scale_fill_manual(values = c("#A9E4DE","#B0B5ED" , "#CBD3AD","#F9C5C7", "#F3D17C"),
                    labels = c("Mesic tallgrass", "Xeric tallgrass", "Mixedgrass",
                               "Smooth brome dominated", "Prairie dog dominated"))+
  theme(legend.position = "none")

