#Fuel spatial interpolation
#We are estimating values of spatially continuous variables (e.g. biomass) for
#spatial locations where they have not been observed, based on point observations.

#load packages
library(tidyverse)
library(ggplot2)
#library(raster)
library(sf)
library(terra)
library(ggpubr)
library(randomForest)
library(viridis)
library(ggplotify)

#load biomass vegetation index data
biomass_vegindex <- read.csv("output/biomass_vegindex_all_years.csv") 
plot_info <- read.csv("data/plot_info.csv")

#load study plots
study_plots <- st_as_sf(plot_info, coords = c("lon", "lat"), crs = st_crs(Blue))

###########################################################################
#Exclude treatment plots except for control and keep observational plots
biomass_vegindex_reduced <- biomass_vegindex[,-1] %>%
  left_join(., study_plots) %>%
  filter(treatment == "obs" | treatment == "C" ) 

################################################################################
###Subset data for model training and testing
#subset the data for testing without replacement
set.seed(123)
random_indices <- sample(
  x = 521,
  size = 141, 
  replace = FALSE
)

testing_data <- biomass_vegindex_reduced[random_indices, ] %>% na.omit()

training_data <- biomass_vegindex_reduced %>%
  anti_join(testing_data, by = c("plotid", "season", "year", "sampledate"))

################################################################################
###Random forest model for dead 1H load
results <- data.frame()

for (ntree in c(100, 300, 500, 1000)) {
  model <- randomForest(mean_dead_1H_load ~ ., data = training_data[,c(7, 12:25)], ntree = ntree)
  pred <- predict(model, testing_data[,c(7, 12:25)] )
  rmse <- sqrt(mean((pred - testing_data$mean_dead_1H_load)^2))
  
  results <- rbind(results, data.frame(ntree = ntree, rmse = rmse))
}

best_ntree <- results$ntree[which.min(results$rmse)]

#run the random forest model
RFmodel_dead_1H <- randomForest(mean_dead_1H_load ~ ., data = training_data[,c(7, 12:25)], ntree = 300)
print(RFmodel_dead_1H)
importance(RFmodel_dead_1H)#Fig S3
varImpPlot(RFmodel_dead_1H)
RFpredictions_dead_1H <- predict(RFmodel_dead_1H, newdata = testing_data[,c(7, 12:25)]) 

pred_obs_RF_dead_1H <- data.frame(RFpredictions_dead_1H) %>%
  cbind(., testing_data[, c(1:4, 7, 10)])

library(Metrics)
rmse_RF_dead_1H <- sqrt((mean((pred_obs_RF_dead_1H$mean_dead_1H_load - pred_obs_RF_dead_1H$RFpredictions_dead_1H)^2)))
rmse(pred_obs_RF_dead_1H$mean_dead_1H_load, pred_obs_RF_dead_1H$RFpredictions_dead_1H)

model_pred_obs_RF_dead_1H <- lm(RFpredictions_dead_1H ~ mean_dead_1H_load, pred_obs_RF_dead_1H)
summary(model_pred_obs_RF_dead_1H)

#Figure 3
ggplot(pred_obs_RF_dead_1H, aes(x = mean_dead_1H_load, y = RFpredictions_dead_1H, col = season)) +
  geom_point()+
  geom_abline(intercept = 0, slope = 1)+
  scale_y_continuous(limits = c(0,300))+
  scale_x_continuous(limits = c(0,300))+
  ylab("Random forest prediction\nDead 1hr load (g/m2)")+
  xlab("Dead 1hr load (g/m2)")+
  annotate("text", x = 25, y = 85, label = bquote(R^2== 0.7645))+
  annotate("text", x = 25, y = 75, label = " p < 0.001")+
  annotate("text", x = 25, y = 65, label = " RMSE = 12.184")+
  theme_bw()
################################################################################
###Create a raster of predicted dead 1H load
#set working directory to OneDrive Earth Data folder
setwd("C:/Users/........../Sentinel2/Fall_2025/")
# Load raster bands for the current date
Blue <- raster("2025-10-17-B02.tiff")
Green <- raster("2025-10-17-B03.tiff")
Red <- raster("2025-10-17-B04.tiff")
NIR <- raster("2025-10-17-B08.tiff")
SWIR1 <- raster("2025-10-17-B11.tiff")
SWIR2 <- raster("2025-10-17-B12.tiff")

# Calculate vegetation indices
NDVI <- (NIR - Red) / (NIR + Red)
DFI <- 100 * (1 - (SWIR2 / SWIR1)) * (Red / NIR)
NDTI <- (SWIR1 - SWIR2) / (SWIR1 + SWIR2)
SATVI <- (SWIR1 - Red) / (SWIR1 + Red + 0.5) * (1 + 0.5) - (SWIR2 / 2)
NDII7 <- (NIR - SWIR2) / (NIR + SWIR2)
RVI <- (NIR / Red)
EVI <- 2.5 * ((NIR - Red) / (NIR + 6 * Red - 7.5 * Blue + 1))

# Calculate BAI wavelengths
wav_BLUE <- 510 - (510 - 450) / 2
wav_GREEN <- 590 - (590 - 530) / 2
wav_RED <- 670 - (670 - 640) / 2
wav_NIR <- 880 - (880 - 850) / 2
wav_SWIR1 <- 1650 - (1650 - 1570) / 2
wav_SWIR2 <- 2290 - (2290 - 2110) / 2

# BAI_126
bai_126_x1 <- (wav_GREEN - wav_BLUE) / 2500
bai_126_y1 <- (Green * 0.0001) - (Blue * 0.0001)
bai_126_x2 <- (wav_SWIR2 - wav_GREEN) / 2500
bai_126_y2 <- (SWIR2 * 0.0001) - (Green * 0.0001)
bai_126 <- 180 - atan(bai_126_y1 / bai_126_x1) * (180/pi) + atan(bai_126_y2 / bai_126_x2) * (180/pi)

# BAI_136
bai_136_x1 <- (wav_RED - wav_BLUE) / 2500
bai_136_y1 <- (Red * 0.0001) - (Blue * 0.0001)
bai_136_x2 <- (wav_SWIR2 - wav_RED) / 2500
bai_136_y2 <- (SWIR2 * 0.0001) - (Red * 0.0001)
bai_136 <- 180 - atan(bai_136_y1 / bai_136_x1) * (180/pi) + atan(bai_136_y2 / bai_136_x2) * (180/pi)

# BAI_236
bai_236_x1 <- (wav_RED - wav_GREEN) / 2500
bai_236_y1 <- (Red * 0.0001) - (Green * 0.0001)
bai_236_x2 <- (wav_SWIR2 - wav_RED) / 2500
bai_236_y2 <- (SWIR2 * 0.0001) - (Red * 0.0001)
bai_236 <- 180 - atan(bai_236_y1 / bai_236_x1) * (180/pi) + atan(bai_236_y2 / bai_236_x2) * (180/pi)

# BAI_246
bai_246_x1 <- (wav_NIR - wav_GREEN) / 2500
bai_246_y1 <- (NIR * 0.0001) - (Green * 0.0001)
bai_246_x2 <- (wav_SWIR2 - wav_NIR) / 2500
bai_246_y2 <- (SWIR2 * 0.0001) - (NIR * 0.0001)
bai_246 <- 180 - atan(bai_246_y1 / bai_246_x1) * (180/pi) + atan(bai_246_y2 / bai_246_x2) * (180/pi)


#random forest
#replace all NaN, Inf, and -Inf with NA:
NIR[!is.finite(NIR)] <- NA
SWIR1[!is.finite(SWIR1)] <- NA
SWIR2[!is.finite(SWIR2)] <- NA
NDVI[!is.finite(NDVI)] <- NA
DFI[!is.finite(DFI)] <- NA
NDTI[!is.finite(NDTI)] <- NA
SATVI[!is.finite(SATVI)] <- NA
NDII7[!is.finite(NDII7)] <- NA
RVI[!is.finite(RVI)] <- NA
EVI[!is.finite(EVI)] <- NA
bai_126[!is.finite(bai_126)] <- NA
bai_136[!is.finite(bai_136)] <- NA
bai_236[!is.finite(bai_236)] <- NA
bai_246[!is.finite(bai_246)] <- NA

# Stack veg index rasters
vegindex_stack <- raster::stack(NIR, SWIR1, SWIR2, NDVI, DFI, NDTI, SATVI, NDII7, RVI, EVI, bai_126, bai_136, bai_236, bai_246)
names(vegindex_stack) <- c("NIR", "SWIR1", "SWIR2", "NDVI", "DFI", "NDTI", "SATVI", "NDII7", "RVI", "EVI", "BAI_126", "BAI_136", "BAI_236", "BAI_246")


#create predicted raster
pred_dead_1H_raster <- raster::predict(model = RFmodel_dead_1H, object = vegindex_stack, na.rm = TRUE)
earth <- colorRampPalette(c("#0099CC","#FFFF99","#FF8DA1" ))
plot(pred_dead_1H_raster, zlim = c(0, 100),  col = earth(100), xlim = c(-105.6, -104.9), 
     main = "Random forest model \nPredicted dead 1H load ",
     legend.args = list( text = "(g/m2)", line = 1))
range(pred_dead_1H_raster, na.rm = TRUE)
summary(pred_dead_1H_raster)
values(pred_dead_1H_raster)[1:100]
#save the raster
#writeRaster(pred_dead_1H_raster, "output/rasters/predicted_dead1H_load_07102023.tif")
#writeRaster(pred_dead_1H_raster, "output/rasters/predicted_dead1H_load_10132023.tif", overwrite = TRUE)
#writeRaster(pred_dead_1H_raster, "output/rasters/predicted_dead1H_load_07042024.tif", overwrite = TRUE)
#writeRaster(pred_dead_1H_raster, "output/rasters/predicted_dead1H_load_10072024.tif", overwrite = TRUE)
#writeRaster(pred_dead_1H_raster, "output/rasters/predicted_dead1H_load_06212025.tif", overwrite = TRUE)
writeRaster(pred_dead_1H_raster, "output/rasters/predicted_dead1H_load_10172025.tif", overwrite = TRUE)
#############################################
#Random forest model for live herbaceous load
results <- data.frame()

for (ntree in c(100, 300, 500, 1000)) {
  model <- randomForest(mean_live_herb_load ~ ., data = training_data[,c(8, 12:25)], ntree = ntree)
  pred <- predict(model, testing_data[,c(8, 12:25)] )
  rmse <- sqrt(mean((pred - testing_data$mean_live_herb_load)^2))
  
  results <- rbind(results, data.frame(ntree = ntree, rmse = rmse))
}

best_ntree <- results$ntree[which.min(results$rmse)]

#run the random forest model
RFmodel_live_herb <- randomForest(mean_live_herb_load ~ ., data = training_data[,c(8, 12:25)], ntree = 1000)
print(RFmodel_live_herb)
importance(RFmodel_live_herb)#Fig S3
varImpPlot(RFmodel_live_herb)
RFpredictions_live_herb <- predict(RFmodel_live_herb, newdata = testing_data[,c(8, 12:25)]) 

pred_obs_RF_live_herb <- data.frame(RFpredictions_live_herb) %>%
  cbind(., testing_data[, c(1:4, 8, 10)])

rmse_RF_live_herb <- sqrt((mean((pred_obs_RF_live_herb$mean_live_herb_load - pred_obs_RF_live_herb$RFpredictions_live_herb)^2)))

model_pred_obs_RF_live_herb <- lm(RFpredictions_live_herb ~ mean_live_herb_load, pred_obs_RF_live_herb)
summary(model_pred_obs_RF_live_herb)

#Figure 3
ggplot(pred_obs_RF_live_herb, aes(x = mean_live_herb_load, y = RFpredictions_live_herb, col = season)) +
  geom_point()+
  geom_abline(intercept = 0, slope = 1)+
  scale_y_continuous(limits = c(0,500))+
  scale_x_continuous(limits = c(0,500))+
  ylab("Random forest prediction\nLive herbaceous load (g/m2)")+
  xlab("Live herbaceous load (g/m2)")+
  annotate("text", x = 45, y = 150, label = bquote(R^2== 0.8542))+
  annotate("text", x = 45, y = 140, label = " p < 0.001")+
  annotate("text", x = 45, y = 130, label = " RMSE = 13.116")+
  theme_bw()

#create the raster
pred_live_herb_raster <- raster::predict(model = RFmodel_live_herb, object = vegindex_stack, na.rm = TRUE)
earth <- colorRampPalette(c("#0099CC","#FFFF99","#FF8DA1" ))
plot(pred_live_herb_raster, zlim = c(0, 200),  col = earth(100), xlim = c(-105.6, -104.9), 
     main = "Random forest model \nPredicted live herbaceous load ",
     legend.args = list( text = "(g/m2)", line = 1))
range(pred_live_herb_raster, na.rm = TRUE)
summary(pred_live_herb_raster)
values(pred_live_herb_raster)[1:100]
#save the raster
#writeRaster(pred_live_herb_raster, "output/rasters/predicted_liveherb_load_07102023.tif")
#writeRaster(pred_live_herb_raster, "output/rasters/predicted_liveherb_load_10132023.tif", overwrite = TRUE)
#writeRaster(pred_live_herb_raster, "output/rasters/predicted_liveherb_load_07042024.tif", overwrite = TRUE)
#writeRaster(pred_live_herb_raster, "output/rasters/predicted_liveherb_load_10072024.tif", overwrite = TRUE)
#writeRaster(pred_live_herb_raster, "output/rasters/predicted_liveherb_load_06212025.tif", overwrite = TRUE)
writeRaster(pred_live_herb_raster, "output/rasters/predicted_liveherb_load_10172025.tif", overwrite = TRUE)
#############################################
#Random forest model for litter load
results <- data.frame()

for (ntree in c(100, 300, 500, 1000)) {
  model <- randomForest(mean_litter ~ ., data = training_data[,c(6, 12:25)], ntree = ntree)
  pred <- predict(model, testing_data[,c(6, 12:25)] )
  rmse <- sqrt(mean((pred - testing_data$mean_litter)^2))
  
  results <- rbind(results, data.frame(ntree = ntree, rmse = rmse))
}

best_ntree <- results$ntree[which.min(results$rmse)]

#run the random forest model
RFmodel_litter <- randomForest(mean_litter ~ ., data = training_data[,c(6, 12:25)], ntree = 1000)
print(RFmodel_litter)
importance(RFmodel_litter)#Fig S3
varImpPlot(RFmodel_litter)
RFpredictions_litter <- predict(RFmodel_litter, newdata = testing_data[,c(6, 12:25)]) 

pred_obs_RF_litter <- data.frame(RFpredictions_litter) %>%
  cbind(., testing_data[, c(1:4, 6, 10)])

rmse_RF_litter <- sqrt((mean((pred_obs_RF_litter$mean_litter - pred_obs_RF_litter$RFpredictions_litter)^2)))

model_pred_obs_RF_litter <- lm(RFpredictions_litter ~ mean_litter, pred_obs_RF_litter)
summary(model_pred_obs_RF_litter)

#Figure 3
ggplot(pred_obs_RF_litter, aes(x = mean_litter, y = RFpredictions_litter, col = season)) +
  geom_point()+
  geom_abline(intercept = 0, slope = 1)+
  scale_y_continuous(limits = c(0,150))+
  scale_x_continuous(limits = c(0,150))+
  ylab("Random forest prediction\nLitter load (g/m2)")+
  xlab("Litter load (g/m2)")+
  annotate("text", x = 45, y = 140, label = bquote(R^2== 0.672))+
  annotate("text", x = 45, y = 130, label = " p < 0.001")+
  annotate("text", x = 45, y = 120, label = " RMSE = 20.881")+
  theme_bw()

#create a raster
pred_litter_raster <- raster::predict(model = RFmodel_litter, object = vegindex_stack, na.rm = TRUE)
earth <- colorRampPalette(c("#0099CC","#FFFF99","#FF8DA1" ))
plot(pred_litter_raster, zlim = c(0, 200),  col = earth(100), xlim = c(-105.6, -104.9), 
     main = "Random forest model \nPredicted litter load ",
     legend.args = list( text = "(g/m2)", line = 1))
range(pred_litter_raster, na.rm = TRUE)
summary(pred_litter_raster)
values(pred_litter_raster)[1:100]
#save the raster
#writeRaster(pred_litter_raster, "output/rasters/predicted_litter_load_07102023.tif")
#writeRaster(pred_litter_raster, "output/rasters/predicted_litter_load_10132023.tif")
#writeRaster(pred_litter_raster, "output/rasters/predicted_litter_load_07042024.tif")
#writeRaster(pred_litter_raster, "output/rasters/predicted_litter_load_10072024.tif")
#writeRaster(pred_litter_raster, "output/rasters/predicted_litter_load_06212025.tif")
writeRaster(pred_litter_raster, "output/rasters/predicted_litter_load_10172025.tif")
#############################################
#Random forest model for fuel bed height
results <- data.frame()

for (ntree in c(100, 300, 500, 1000)) {
  model <- randomForest(mean_fuelbed_depth ~ ., data = training_data[,c(9, 12:25)], ntree = ntree)
  pred <- predict(model, testing_data[,c(9, 12:25)] )
  rmse <- sqrt(mean((pred - testing_data$mean_fuelbed_depth)^2))
  
  results <- rbind(results, data.frame(ntree = ntree, rmse = rmse))
}

best_ntree <- results$ntree[which.min(results$rmse)]

#run the random forest model
RFmodel_fuelbed <- randomForest(mean_fuelbed_depth ~ ., data = training_data[,c(9, 12:25)], ntree = 500)
print(RFmodel_fuelbed)
importance(RFmodel_fuelbed)#Fig S3
varImpPlot(RFmodel_fuelbed)
RFpredictions_fuelbed <- predict(RFmodel_fuelbed, newdata = testing_data[,c(9, 12:25)]) 

pred_obs_RF_fuelbed <- data.frame(RFpredictions_fuelbed) %>%
  cbind(., testing_data[, c(1:4, 9, 10)])

rmse_RF_fuelbed <- sqrt((mean((pred_obs_RF_fuelbed$mean_fuelbed_depth - pred_obs_RF_fuelbed$RFpredictions_fuelbed)^2)))

model_pred_obs_RF_fuelbed <- lm(RFpredictions_fuelbed ~ mean_fuelbed_depth, pred_obs_RF_fuelbed)
summary(model_pred_obs_RF_fuelbed)

#Figure 3
ggplot(pred_obs_RF_fuelbed, aes(x = mean_fuelbed_depth, y = RFpredictions_fuelbed, col = season)) +
  geom_point()+
  geom_abline(intercept = 0, slope = 1)+
  scale_y_continuous(limits = c(0,120))+
  scale_x_continuous(limits = c(0,120))+
  ylab("Random forest prediction\nFuel bed depth (cm)")+
  xlab("Fuel bed depth (cm)")+
  annotate("text", x = 45, y = 110, label = bquote(R^2== 0.815))+
  annotate("text", x = 45, y = 100, label = " p < 0.001")+
  annotate("text", x = 45, y = 90, label = " RMSE = 7.650")+
  theme_bw()

#create a raster
pred_fuelbed_raster <- raster::predict(model = RFmodel_fuelbed, object = vegindex_stack, na.rm = TRUE)
earth <- colorRampPalette(c("#0099CC","#FFFF99","#FF8DA1" ))
plot(pred_fuelbed_raster, zlim = c(0, 100),  col = earth(100), xlim = c(-105.6, -104.9), 
     main = "Random forest model \nPredicted fuel bed depth",
     legend.args = list( text = "(cm)", line = 1))
range(pred_fuelbed_raster, na.rm = TRUE)
summary(pred_fuelbed_raster)
values(pred_fuelbed_raster)[1:100]
#save the raster
#writeRaster(pred_fuelbed_raster, "output/rasters/predicted_fuelbed_depth_07102023.tif")
#writeRaster(pred_fuelbed_raster, "output/rasters/predicted_fuelbed_depth_10132023.tif")
#writeRaster(pred_fuelbed_raster, "output/rasters/predicted_fuelbed_depth_07042024.tif")
#writeRaster(pred_fuelbed_raster, "output/rasters/predicted_fuelbed_depth_10072024.tif")
#writeRaster(pred_fuelbed_raster, "output/rasters/predicted_fuelbed_depth_06212025.tif")
writeRaster(pred_fuelbed_raster, "output/rasters/predicted_fuelbed_depth_10172025.tif")
#################################################################
#Mask the non-grassland areas
#set working directory to OneDrive Earth Data folder
setwd("C:/Users/........../spatial data/landfire/")
# Load LANDFIRE vegetation type
LF2024_veg_type <- rast("LF2024_EVT_250_CONUS/LC24_EVT_250.tif") 

#check and change the coordinate systems
st_crs(LF2024_veg_type)
st_crs(study_plots)
if(st_crs(LF2024_veg_type) !=st_crs(study_plots)){
  LF2024_veg_type <- project(LF2024_veg_type, crs(study_plots))
}

#plot LANDFIRE vegetation type
plot(LF2024_veg_type)

#define the values NOT to mask
grassland_values <- c(7132, 7145, 7146, 7147, 7148, 7149, 7150, 9307, 9309, 9816, 9828)

#create the mask
# This sets all cells NOT equal to the grass_value to NA
masked_LF2024_veg_type <- app(LF2024_veg_type, function(x) { x[!x %in% grassland_values] <- NA; return(x) })

plot(masked_LF2024_veg_type, col = "#008000")

#Save the new TIFF
writeRaster(masked_LF2024_veg_type, "LC24_EVT_masked_R.tif", overwrite=TRUE)

# Load fuel maps
litter_load <- rast("output/rasters/predicted_litter_load_10172025.tif")      # g/m2
dead_1hr_load <- rast("output/rasters/predicted_dead1H_load_10172025.tif")  # g/m2
herb_load <- rast("output/rasters/predicted_liveherb_load_10172025.tif")          # g/m2
fuel_depth <- rast("output/rasters/predicted_fuelbed_depth_10172025.tif")    # cm

plot(litter_load)
range(litter_load)
range(masked_LF2024_veg_type)

#adjust the LANDFIRE veg type resolution to 10 m x 10 m
masked_LF2024_veg_type_10m <- resample(masked_LF2024_veg_type, litter_load, method = "near")
range(masked_LF2024_veg_type_10m)
plot(masked_LF2024_veg_type_10m)

#apply the mask
masked_litter_load <- mask(litter_load, masked_LF2024_veg_type_10m)
masked_dead_1hr_load <- mask(dead_1hr_load, masked_LF2024_veg_type_10m)
masked_herb_load <- mask(herb_load, masked_LF2024_veg_type_10m)
masked_fuel_depth <- mask(fuel_depth, masked_LF2024_veg_type_10m)

#save the rasters
#writeRaster(masked_litter_load, "output/rasters/masked_pred_litter_07102023.tif")
#writeRaster(masked_dead_1hr_load, "output/rasters/masked_pred_1hr_07102023.tif")
#writeRaster(masked_herb_load, "output/rasters/masked_pred_herb_07102023.tif")
#writeRaster(masked_fuel_depth, "output/rasters/masked_pred_depth_07102023.tif")
# writeRaster(masked_litter_load, "output/rasters/masked_pred_litter_10132023.tif")
# writeRaster(masked_dead_1hr_load, "output/rasters/masked_pred_1hr_10132023.tif")
# writeRaster(masked_herb_load, "output/rasters/masked_pred_herb_10132023.tif")
# writeRaster(masked_fuel_depth, "output/rasters/masked_pred_depth_10132023.tif")
# writeRaster(masked_litter_load, "output/rasters/masked_pred_litter_07042024.tif")
# writeRaster(masked_dead_1hr_load, "output/rasters/masked_pred_1hr_07042024.tif")
# writeRaster(masked_herb_load, "output/rasters/masked_pred_herb_07042024.tif")
# writeRaster(masked_fuel_depth, "output/rasters/masked_pred_depth_07042024.tif")
# writeRaster(masked_litter_load, "output/rasters/masked_pred_litter_10072024.tif")
# writeRaster(masked_dead_1hr_load, "output/rasters/masked_pred_1hr_10072024.tif")
# writeRaster(masked_herb_load, "output/rasters/masked_pred_herb_10072024.tif")
# writeRaster(masked_fuel_depth, "output/rasters/masked_pred_depth_10072024.tif")
# writeRaster(masked_litter_load, "output/rasters/masked_pred_litter_06212025.tif")
# writeRaster(masked_dead_1hr_load, "output/rasters/masked_pred_1hr_06212025.tif")
# writeRaster(masked_herb_load, "output/rasters/masked_pred_herb_06212025.tif")
# writeRaster(masked_fuel_depth, "output/rasters/masked_pred_depth_06212025.tif")
writeRaster(masked_litter_load, "output/rasters/masked_pred_litter_10172025.tif")
writeRaster(masked_dead_1hr_load, "output/rasters/masked_pred_1hr_10172025.tif")
writeRaster(masked_herb_load, "output/rasters/masked_pred_herb_10172025.tif")
writeRaster(masked_fuel_depth, "output/rasters/masked_pred_depth_10172025.tif")

#Map Predicted fuel layers
masked_litter_load_fall <- rast("output/rasters/masked_pred_litter_10172025.tif")      # g/m2
masked_dead_1hr_load_fall <- rast("output/rasters/masked_pred_1hr_10172025.tif")  # g/m2
masked_herb_load_fall <- rast("output/rasters/masked_pred_herb_10172025.tif")          # g/m2
masked_fuel_depth_fall <- rast("output/rasters/masked_pred_depth_10172025.tif")    # cm

masked_litter_load_summer <- rast("output/rasters/masked_pred_litter_06212025.tif")      # g/m2
masked_dead_1hr_load_summer <- rast("output/rasters/masked_pred_1hr_06212025.tif")  # g/m2
masked_herb_load_summer <- rast("output/rasters/masked_pred_herb_06212025.tif")          # g/m2
masked_fuel_depth_summer <- rast("output/rasters/masked_pred_depth_06212025.tif")    # cm

#set working directory to OneDrive Earth Data folder
setwd("C:/Users/.........../spatial data/landfire/")
# Load LANDFIRE vegetation type
LF2024_veg_type <- rast("LF2024_EVT_250_CONUS/LC24_EVT_250.tif") 
LF2024_F40 <- rast("LF2024_FBFM40_250_CONUS/LC24_F40_250.tif")
#check and change the coordinate systems
st_crs(LF2024_veg_type)
st_crs(study_plots)
if(st_crs(LF2024_veg_type) !=st_crs(study_plots)){
  LF2024_veg_type <- project(LF2024_veg_type, crs(study_plots))
}

if(st_crs(LF2024_F40) !=st_crs(study_plots)){
  LF2024_F40 <- project(LF2024_F40, crs(study_plots))
}


#plot LANDFIRE vegetation type
plot(LF2024_veg_type)
plot(LF2024_F40)
#define the DEVELOPED areas
developed_values <- c(7298, 7296, 7297, 7299)

# This sets all cells NOT equal to the developed_values to NA
developed_LF2024 <- app(LF2024_veg_type, function(x) { x[!x %in% developed_values] <- NA; return(x) })

#adjust the LANDFIRE veg type resolution to 10 m x 10 m
developed_LF2024_10m <- resample(developed_LF2024, masked_litter_load_fall, method = "near")

#plot developed area
plot(developed_LF2024_10m, col = "#BEBEBE", legend = FALSE, main = "Rate of Spread \n October 2025",  cex.main = 0.8)

# Figure 4: Plot fuel models fall 2025
plant_col <- viridis(100)
plot(masked_litter_load_fall/100,main = "Predicted litter load", cex.main = 0.9,
     plg = list(title= "(Mg/ha)", line = 0.4), col = plant_col, range = c(0, 1.29), add = TRUE)
plot(masked_dead_1hr_load_fall/100, main = "Predicted dead 1hr load", cex.main = 0.9,
     plg = list(title= "(Mg/ha)", line = 0.4), col = plant_col, range = c(0, 1.02), add = TRUE)
plot(masked_herb_load_fall/100, main = "Predicted live herb load", cex.main = 0.9,
     plg = list( title= "(Mg/ha)", line = 0.4), col = plant_col,  range = c(0, 1.62), add = TRUE)
plot(masked_fuel_depth_fall, main = "Predicted fuelbed depth", cex.main = 0.9,
     plg = list(title= "(cm)", line = 0.4), col = plant_col, range = c(0, 90), add = TRUE)

# Figure S4: Plot fuel models summer 2025
plot(masked_litter_load_summer/100,main = "Predicted litter load \n Summer 2025", cex.main = 0.9,
     plg = list(title= "(Mg/ha)", line = 0.4), col = plant_col, range = c(0, 1.29))
plot(masked_dead_1hr_load_summer/100, main = "Predicted dead 1hr load \n Summer 2025", cex.main = 0.9,
     plg = list(title= "(Mg/ha)", line = 0.4), col = plant_col, range = c(0, 1.02))
plot(masked_herb_load_summer/100, main = "Predicted live herb load \n Summer 2025", cex.main = 0.9,
     plg = list( title= "(Mg/ha)", line = 0.4), col = plant_col,  range = c(0, 1.62))
plot(masked_fuel_depth_summer, main = "Predicted fuelbed depth \n Summer 2025", cex.main = 0.9,
     plg = list(title= "(cm)", line = 0.4), col = plant_col, range = c(0, 90))

