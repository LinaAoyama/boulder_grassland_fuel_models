#Sensitivity Analysis - Accumulated Local Effect (ALE)

#We are tying to understand how the fire behavior model outputs are sensitive to errors in inputs. 
#ALE assess the relative effect of changing the feature on the prediction 
#within a small interval of the feature.
#ALE handles correlated inputs better than partial deference plots like Monte Carlo. 

#load packages
library(terra)
library(iml)
library(firebehavioR)
library(ggplot2)
library(ggpubr)
library(purrr)

# 1. Define your 'typical' data environment 
# Load your custom rasters
litter_load <- rast("output/rasters/masked_pred_litter_10172025.tif")      # g/m2
dead_1hr_load <- rast("output/rasters/masked_pred_1hr_10172025.tif")  # g/m2
herb_load <- rast("output/rasters/masked_pred_herb_10172025.tif")          # g/m2
fuel_depth <- rast("output/rasters/masked_pred_depth_10172025.tif")    # cm

# Convert units
litter_load_Mg_ha <- litter_load/100 #Mg/ha
dead_1hr_load_Mg_ha <- dead_1hr_load/100 #Mg/ha
herb_load_Mg_ha <- herb_load/100 #Mg/ha

#combine litter and dead_1hr

# Stack all rasters
fuel_stack <- c(litter_load_Mg_ha, dead_1hr_load_Mg_ha, herb_load_Mg_ha, fuel_depth)

# Convert to data frame (each row = one pixel)
fuel_data <- spatSample(fuel_stack, size = 5000, method = "random", na.rm = TRUE)
colnames(fuel_data) <- c("loadLitter", "load1hr", "loadLiveHerb","fuelBedDepth")

# 2. Wrapper function for ROS (Rate of Spread)
predict_ros <- function(model, newdata) {
  # This runs the fire model for every row in the ALE sampling window
  surf <- data.frame(fuelModelType = "D",
                     loadLitter = newdata$loadLitter,
                     load1hr = newdata$load1hr,
                     load10hr =  0,                    
                     load100hr =   0,                    
                     loadLiveHerb = newdata$loadLiveHerb,
                     loadLiveWoody = 0,                   
                     savLitter = 6562,                   
                     sav1hr = 6561.68,                      
                     sav10hr =  358,                  
                     sav100hr =  98,                     
                     savLiveHerb =  5906,                    
                     savLiveWoody = 0,                     
                     fuelBedDepth = newdata$fuelBedDepth,
                     mxDead = 15,   
                     heat = 18622)
  moist <- data.frame(fmLitter =  3,
                      fm1hr =  3, 
                      fm10hr =  4,     
                      fm100hr =  5,    
                      fmLiveHerb = 30,
                      fmLiveWoody = 60)
  crown <- data.frame(CBD = 0.01, 
                      FMC =  100,
                      CBH =   3,
                      CFL =    1)
  env <- data.frame(slope = 15,
                    wind = 50,
                    dir = 0, 
                    waf = 0.3)
  results <- rothermel(surf, moist, crown, env)
  model_output <- results$fireBehavior
  ros_values <- model_output[,3]
  return(ros_values)
}

predict_intensity <- function(model, newdata) {
  # This runs the fire model for every row in the ALE sampling window
  surf <- data.frame(fuelModelType = "D",
                     loadLitter = newdata$loadLitter,
                     load1hr = newdata$load1hr,
                     load10hr =  0,                    
                     load100hr =   0,                    
                     loadLiveHerb = newdata$loadLiveHerb,
                     loadLiveWoody = 0,                   
                     savLitter = 6562,                   
                     sav1hr = 6561.68,                      
                     sav10hr =  358,                  
                     sav100hr =  98,                     
                     savLiveHerb =  5906,                    
                     savLiveWoody = 0,                     
                     fuelBedDepth = newdata$fuelBedDepth,
                     mxDead = 15,   
                     heat = 18622)
  moist <- data.frame(fmLitter =  3,
                      fm1hr =  3, 
                      fm10hr =  4,     
                      fm100hr =  5,    
                      fmLiveHerb = 30,
                      fmLiveWoody = 60)
  crown <- data.frame(CBD = 0.01, 
                      FMC =  100,
                      CBH =   3,
                      CFL =    1)
  env <- data.frame(slope = 15,
                    wind = 50,
                    dir = 0, 
                    waf = 0.3)
  results <- rothermel(surf, moist, crown, env)
  model_output <- results$fireBehavior
  intensity_values <- model_output[,5]
  return(intensity_values)
}

predict_length <- function(model, newdata) {
  # This runs the fire model for every row in the ALE sampling window
  surf <- data.frame(fuelModelType = "S",
                     loadLitter = newdata$loadLitter,
                     load1hr = newdata$load1hr,
                     load10hr =  0,                    
                     load100hr =   0,                    
                     loadLiveHerb = newdata$loadLiveHerb,
                     loadLiveWoody = 0,                   
                     savLitter = 6562,                   
                     sav1hr = 6561.68,                      
                     sav10hr =  358,                  
                     sav100hr =  98,                     
                     savLiveHerb =  5906,                    
                     savLiveWoody = 0,                     
                     fuelBedDepth = newdata$fuelBedDepth,
                     mxDead = 15,   
                     heat = 18622)
  moist <- data.frame(fmLitter =  3,
                      fm1hr =  3, 
                      fm10hr =  4,     
                      fm100hr =  5,    
                      fmLiveHerb = 30,
                      fmLiveWoody = 60)
  crown <- data.frame(CBD = 0.01, 
                      FMC =  100,
                      CBH =   3,
                      CFL =    1)
  env <- data.frame(slope = 15,
                    wind = 50,
                    dir = 0, 
                    waf = 0.3)
  results <- rothermel(surf, moist, crown, env)
  model_output <- results$fireBehavior
  length_values <- model_output[,6]
  return(length_values)
}


# 3. Create the Predictor Object
# We use 'model = NULL' because we are using a custom function
predictor_ros <- Predictor$new(predict.fun = predict_ros, data = fuel_data)
predictor_intensity <- Predictor$new(predict.fun = predict_intensity, data = fuel_data)
predictor_length <- Predictor$new(predict.fun = predict_length, data = fuel_data)

# 4. Calculate ALE 
ros_ale_litter <- FeatureEffect$new(predictor_ros, feature = "loadLitter", method = "ale")
#plot(ros_ale_litter)
ros_ale_litter_df <- ros_ale_litter$results
ros_ale_litter_df$feature <- "litter"
colnames(ros_ale_litter_df) <- c("type", "ale_ros", "load_Mg_ha", "feature")

intensity_ale_litter <- FeatureEffect$new(predictor_intensity, feature = "loadLitter", method = "ale")
#plot(intensity_ale_litter)
intensity_ale_litter_df <- intensity_ale_litter$results
intensity_ale_litter_df$feature <- "litter"
colnames(intensity_ale_litter_df) <- c("type", "ale_intensity", "load_Mg_ha", "feature")

length_ale_litter <- FeatureEffect$new(predictor_length, feature = "loadLitter", method = "ale")
#plot(length_ale_litter)
length_ale_litter_df <- length_ale_litter$results
length_ale_litter_df$feature <- "litter"
colnames(length_ale_litter_df) <- c("type", "ale_length", "load_Mg_ha", "feature")


ros_ale_dead1hr <- FeatureEffect$new(predictor_ros, feature = "load1hr", method = "ale")
#plot(ros_ale_dead1hr)
ros_ale_dead1hr_df <- ros_ale_dead1hr$results
ros_ale_dead1hr_df$feature <- "dead1hr"
colnames(ros_ale_dead1hr_df) <- c("type", "ale_ros", "load_Mg_ha", "feature")

intensity_ale_dead1hr <- FeatureEffect$new(predictor_intensity, feature = "load1hr", method = "ale")
#plot(intensity_ale_dead1hr)
intensity_ale_dead1hr_df <- intensity_ale_dead1hr$results
intensity_ale_dead1hr_df$feature <- "dead1hr"
colnames(intensity_ale_dead1hr_df) <- c("type", "ale_intensity", "load_Mg_ha", "feature")

length_ale_dead1hr <- FeatureEffect$new(predictor_length, feature = "load1hr", method = "ale")
#plot(length_ale_dead1hr)
length_ale_dead1hr_df <- length_ale_dead1hr$results
length_ale_dead1hr_df$feature <- "dead1hr"
colnames(length_ale_dead1hr_df) <- c("type", "ale_length", "load_Mg_ha", "feature")


ros_ale_herb <- FeatureEffect$new(predictor_ros, feature = "loadLiveHerb", method = "ale")
#plot(ros_ale_herb)
ros_ale_herb_df <- ros_ale_herb$results
ros_ale_herb_df$feature <- "herb"
colnames(ros_ale_herb_df) <- c("type", "ale_ros", "load_Mg_ha", "feature")

intensity_ale_herb <- FeatureEffect$new(predictor_intensity, feature = "loadLiveHerb", method = "ale")
#plot(intensity_ale_herb)
intensity_ale_herb_df <- intensity_ale_herb$results
intensity_ale_herb_df$feature <- "herb"
colnames(intensity_ale_herb_df) <- c("type", "ale_intensity", "load_Mg_ha", "feature")

length_ale_herb <- FeatureEffect$new(predictor_length, feature = "loadLiveHerb", method = "ale")
#plot(length_ale_herb)
length_ale_herb_df <- length_ale_herb$results
length_ale_herb_df$feature <- "herb"
colnames(length_ale_herb_df) <- c("type", "ale_length", "load_Mg_ha", "feature")


ros_ale_depth <- FeatureEffect$new(predictor_ros, feature = "fuelBedDepth", method = "ale")
#plot(ros_ale_depth)
ros_ale_depth_df <- ros_ale_depth$results

intensity_ale_depth <- FeatureEffect$new(predictor_intensity, feature = "fuelBedDepth", method = "ale")
#plot(intensity_ale_depth)
intensity_ale_depth_df <- intensity_ale_depth$results

length_ale_depth <- FeatureEffect$new(predictor_length, feature = "fuelBedDepth", method = "ale")
#plot(length_ale_depth)
length_ale_depth_df <- length_ale_depth$results

#combine ale litter, dead1hr, and herb
ros_ale_load_df <- rbind(ros_ale_litter_df, ros_ale_dead1hr_df, ros_ale_herb_df)
intensity_ale_load_df <- rbind(intensity_ale_litter_df, intensity_ale_dead1hr_df, intensity_ale_herb_df)
length_ale_load_df <- rbind(length_ale_litter_df, length_ale_dead1hr_df, length_ale_herb_df)

#Figure 6: plot ALE curves
f4_ros_load <- ggplot(ros_ale_load_df, aes(x = load_Mg_ha, y = ale_ros, col = feature))+
  geom_line(linewidth = 1)+
  theme_bw()+
  ylim(-10, 11)+
  scale_color_manual(values = c("#c837b3ff","#88aa00ff" , "#ffe680ff"),
                     labels = c("Dead 1hr", "Live herbaceous", "Litter"),
                     name = "Fuel characteristic")+
  ylab("ALE Rate of Spread \n (m/min)")+
  xlab("Load (Mg/ha)")

f4_ros_depth <- ggplot(ros_ale_depth_df, aes(x = fuelBedDepth, y = .value))+
  geom_line(linewidth = 1)+
  theme_bw()+
  ylim(-10, 11)+
  ylab("ALE Rate of Spread \n (m/min)")+
  xlab("Fuelbed Depth (cm)")

f4_intensity_load <- ggplot(intensity_ale_load_df, aes(x = load_Mg_ha, y = ale_intensity, col = feature))+
  geom_line(linewidth = 1)+
  theme_bw()+
  ylab("ALE Fireline Intensity \n (kW/m)")+
  xlab("Load (Mg/ha)")

f4_intensity_depth <- ggplot(intensity_ale_depth_df, aes(x = fuelBedDepth, y = .value*2.983))+
  geom_line(linewidth = 1)+
  theme_bw()+
  ylab("ALE Fireline Intensity \n (kW/m)")+
  xlab("Fuelbed Depth (cm)")

f4_length_load <- ggplot(length_ale_load_df, aes(x = load_Mg_ha, y = ale_length, col = feature))+
  geom_line(linewidth = 1)+
  theme_bw()+
  ylab("ALE Flame Length \n (m)")+
  xlab("Load (Mg/ha)")

f4_length_depth <- ggplot(length_ale_depth_df, aes(x = fuelBedDepth, y = .value*2.983))+
  geom_line(linewidth = 1)+
  theme_bw()+
  ylab("ALE Flame Length \n (m)")+
  xlab("Fuelbed Depth (cm)")

ggarrange(f4_ros_load, f4_ros_depth, 
          #f4_intensity_load, f4_intensity_depth,
          #f4_length_load, f4_length_depth, 
          ncol = 2, nrow = 1, common.legend = TRUE,
          align = "hv")

#calculate z-scores 
ros_ale_load_df_zscore <- ros_ale_load_df %>%
  group_by(feature) %>%
  mutate(zscore = (load_Mg_ha-mean(load_Mg_ha))/sd(load_Mg_ha) )

ros_ale_depth_df_zscore <- ros_ale_depth_df %>%
  mutate(zscore = (fuelBedDepth - mean(fuelBedDepth))/sd(fuelBedDepth))%>%
  rename(ale_ros = .value ) %>%
  rename(type = .type) %>%
  mutate(feature = c("depth"))

ros_ale_combined_df <- full_join(ros_ale_load_df_zscore, ros_ale_depth_df_zscore)

f4_ros_load_zscore <- ggplot(ros_ale_load_df_zscore, aes(x = zscore, y = ale_ros, col = feature))+
  geom_line(linewidth = 1)+
  theme_bw()+
  ylim(-10, 11)+
  scale_color_manual(values = c("#c837b3ff","#88aa00ff" , "#ffe680ff"),
                     labels = c("Dead 1hr", "Live herbaceous", "Litter"),
                     name = "Fuel characteristic")+
  ylab("ALE Rate of Spread \n (m/min)")+
  xlab("Z-score of load (Mg/ha)")

f4_ros_depth_zscore <- ggplot(ros_ale_depth_df_zscore, aes(x = zscore, y = ale_ros))+
  geom_line(linewidth = 1)+
  theme_bw()+
  ylim(-10, 11)+
  ylab("ALE Rate of Spread \n (m/min)")+
  xlab("Z-score of Fuelbed Depth (cm)")

f4_ros_zscore <- ggplot(ros_ale_combined_df, aes(x = zscore, y = ale_ros, col = feature))+
  geom_line(linewidth = 1)+
  theme_bw()+
  ylim(-10, 11)+
  scale_color_manual(values = c("#c837b3ff", "black","#88aa00ff" , "#ffe680ff"),
                     labels = c("Dead 1hr", "Fuel depth","Live herbaceous", "Litter" ),
                     name = "Fuel characteristic")+
  ylab("ALE Rate of Spread \n (m/min)")+
  xlab("Z-score ")