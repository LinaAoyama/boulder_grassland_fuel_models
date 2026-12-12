#checkout firebehavioR R package
library(firebehavioR)
library(terra)
library(raster)
library(sf)
library(ggplot2)
library(tidyverse)

data("coForest")
data("fuelModels", fuelMoisture)

#crown fire probability
ex1 = cfis(fsg = coForest$cbh_m, u10 = 20, effm = 6, sfc = coForest$sfl_kgm2 * 10, 
           cbd = coForest$cbd_kgm3, id = 1)
print(ex1)
#Rothermel
head(fuelModels)
exampSurffuel <- fuelModels[15,]
exampMoisture <- fuelMoisture['D1L2',]
exampCrownFuel = data.frame(
  CBD = 0.01, 
  FMC = 100,
  CBH = 3,
  CFL = 1
)

exampEnviro = data.frame(
  slope = 15,
  windspeed = 50,
  direction = 0,
  waf = 0.3
)
exampSurfFuel <- data.frame(
  fuelModelType = "S",  # 'S' = Static, 'D' = Dynamic; this breaks when it's D
  loadLitter = 0, # 0.59 fall 2025, 0.61 summer 2025
  load1hr = 0.22,         # Your raster - change date here
  load10hr = 0,                          # Set default or add raster
  load100hr = 0,                         # Set default or add raster
  loadLiveHerb = 2.24,      # Your raster - change date here
  loadLiveWoody = 0,                       # Set default or add raster
  savLitter = 6562,                        # Surface-area-to-volume (m2/m3)
  sav1hr = 6561.68,                           # SAV for 1-hr fuels
  sav10hr = 358,                           # SAV for 10-hr fuels
  sav100hr = 98,                           # SAV for 100-hr fuels
  savLiveHerb = 5906,                      # SAV for live herbs
  savLiveWoody = 0,                     # SAV for live woody
  fuelBedDepth = 30,       # Your raster (in cm!) - change date here
  mxDead = 15,                             # Moisture of extinction (%) - when the fuel moisture reaches the Mx value, the model predicts a spread rate of zero.
  heat = 18622                             # Heat content (J/g)
)
exampFuelMoisture = sapply(exampMoisture, rep, 1)
exampEnviro = sapply(exampEnviro,rep,1)
ex5 = rothermel(exampSurfFuel, exampFuelMoisture, exampCrownFuel, exampEnviro)
head(ex5$fireBehavior)

#########################################
#Fire behavior with remote sensing derived fuel layers
#Units matter: Fuel loads in Mg/ha, depth in cm, SAV in m²/m³
#The model processes each row independently, so you can run it pixel-by-pixel

# Load your custom rasters
litter_load <- rast("output/rasters/masked_pred_litter_10172025.tif")      # g/m2
dead_1hr_load <- rast("output/rasters/masked_pred_1hr_10172025.tif")  # g/m2
herb_load <- rast("output/rasters/masked_pred_herb_10172025.tif")          # g/m2
fuel_depth <- rast("output/rasters/masked_pred_depth_10172025.tif")    # cm

# Load unmasked custom rasters
litter_load <- rast("output/rasters/predicted_litter_load_10172025.tif")      # g/m2
dead_1hr_load <- rast("output/rasters/predicted_dead1H_load_10172025.tif")  # g/m2
herb_load <- rast("output/rasters/predicted_liveherb_load_10172025.tif")          # g/m2
fuel_depth <- rast("output/rasters/predicted_fuelbed_depth_10172025.tif")    # cm

# Convert units
litter_load_Mg_ha <- litter_load/100 #Mg/ha
dead_1hr_load_Mg_ha <- dead_1hr_load/100 #Mg/ha
herb_load_Mg_ha <- herb_load/100 #Mg/ha

#combine dead and live for early summer
summer_biomass_Mg_ha <- dead_1hr_load_Mg_ha + herb_load_Mg_ha

# Stack all rasters
fuel_stack <- c(litter_load_Mg_ha, dead_1hr_load_Mg_ha, herb_load_Mg_ha, fuel_depth, summer_biomass_Mg_ha)

# Convert to data frame (each row = one pixel)
fuel_df <- lapply(fuel_stack, function(i) as.data.frame(i, xy = TRUE, na.rm = FALSE))

# Create surfFuel data frame with all required columns
surfFuel <- data.frame(
  fuelModelType = "D",  # 'S' = Static, 'D' = Dynamic
  loadLitter = 0.01, # 0.59 fall 2025, 0.61 summer 2025
  load1hr = fuel_df[[1]]$predicted_litter_load_10172025,         # Your raster - change date here
  load10hr = 0,                          # Set default or add raster
  load100hr = 0,                         # Set default or add raster
  loadLiveHerb = fuel_df[[5]]$predicted_dead1H_load_10172025,      # Your raster - change date here
  loadLiveWoody = 0,                       # Set default or add raster
  savLitter = 6562,                        # Surface-area-to-volume (m2/m3)
  sav1hr = 6561.68,                           # SAV for 1-hr fuels
  sav10hr = 358,                           # SAV for 10-hr fuels
  sav100hr = 98,                           # SAV for 100-hr fuels
  savLiveHerb = 5906,                      # SAV for live herbs
  savLiveWoody = 0,                     # SAV for live woody
  fuelBedDepth = fuel_df[[4]]$predicted_fuelbed_depth_10172025,       # Your raster (in cm!) - change date here
  mxDead = 40,                             # Moisture of extinction (%) - when the fuel moisture reaches the Mx value, the model predicts a spread rate of zero.
  heat = 18622                             # Heat content (J/g)
)

#replace all NAs to zero in entire data frame
surfFuel[is.na(surfFuel)] <- 0

#set fuel moisture conditions
# You can use constant values or calculate from weather data
# June:  D1 (very low moisture) L4 (fully green grass)
# August
# Fall: D1 (very low moisture) L2 (2/3 cured grass) 
# December: D1 (very low moisture) L1 (fully cured grass)
moisture <- data.frame(
  fmLitter = 3,      # Litter moisture % (3 July; 3  October)
  fm1hr = 3,         # 1-hr fuel moisture % (3 July; 3 October)
  fm10hr = 4,        # 10-hr fuel moisture % (4 July; 4 October)
  fm100hr = 5,       # 100-hr fuel moisture % (5 July; 5 October)
  fmLiveHerb = 30,  # Live herbaceous moisture % (120 July; 60 or 30 October)
  fmLiveWoody = 60  # Live woody moisture % (150 July; 90 or 60 October)
)

# Or use firebehavioR's ffm() function with weather data
# moisture <- ffm(method = 'simard', rh = 30, temp = 25)

#set canopy characteristics
crownFuel <- data.frame(
  CBD = 0.01,   # Canopy bulk density (kg/m3) - use Inf for no canopy
  FMC = 100,   # Foliar moisture content (%)
  CBH = 3,   # Canopy base height (m) - use Inf for no canopy
  CFL = 1    # Canopy fuel load (kg/m2) - use Inf for no canopy
)

#set environmental conditions
enviro <- data.frame(
  slope = 15,        # Slope (%)
  windspeed = 50,    # Wind speed at midflame height (km/h)
  direction = 0,     # Wind direction relative to upslope (degrees)
  waf = 0.3          # Wind adjustment factor
)

# Run Rothermel model
results <- rothermel(surfFuel, moisture, crownFuel, enviro)

# Extract fire behavior metrics
fire_behavior <- results$fireBehavior

# Convert back to raster
ros_raster <- litter_load  # Use as template
values(ros_raster) <- NA
values(ros_raster) <- fire_behavior[,3]  # Rate of spread

intensity_raster <- litter_load  
values(intensity_raster) <- NA
values(intensity_raster) <- fire_behavior[,5]  # Fireline intensity

flame_length_raster <- litter_load  
values(flame_length_raster) <- NA
values(flame_length_raster) <- fire_behavior[,6]  # Fireline intensity

# View results
firerisk <- colorRampPalette(c("#FFFF99","#FFB034", "#CE2029" ))
plot(ros_raster, main = "Rate of Spread",
     col = firerisk(100), 
     #range = c(0, 127),  
     plg = list(title= "(m/min)",title.cex = 1), 
     cex.main = 0.8)
plot(intensity_raster, main = "Fireline Intensity",
     col = firerisk(100),  
     range = c(0, 1000), 
     plg = list(title= "(kW/m)", line = 1), 
     cex.main = 0.8)
plot(flame_length_raster, main = "Flame Length",
     col = firerisk(100), 
     range = c(0, 2.5), 
     plg = list(title= "(m)", line = 1), 
     cex.main = 0.8)


#new files wind speed - 50 km/hr
writeRaster(ros_raster, "output/rasters/ROS_06212025_D1L4_all_green.tif", overwrite=TRUE)
writeRaster(intensity_raster, "output/rasters/intensity_06212025_D1L4_all_green.tif", overwrite=TRUE)
writeRaster(flame_length_raster, "output/rasters/flame_length_06212025_D1L4_all_green.tif", overwrite=TRUE)

writeRaster(ros_raster, "output/rasters/ROS_06212025_D1L3_some_green.tif", overwrite=TRUE)
writeRaster(intensity_raster, "output/rasters/intensity_06212025_D1L3_some_green.tif", overwrite=TRUE)
writeRaster(flame_length_raster, "output/rasters/flame_length_06212025_D1L3_some_green.tif", overwrite=TRUE)

writeRaster(ros_raster, "output/rasters/ROS_10172025_D1L1_all_brown.tif", overwrite=TRUE)
writeRaster(intensity_raster, "output/rasters/intensity__10172025_D1L1_all_brown.tif", overwrite=TRUE)
writeRaster(flame_length_raster, "output/rasters/flame_length__10172025_D1L1_all_brown.tif", overwrite=TRUE)

writeRaster(ros_raster, "output/rasters/ROS_10172025_D1L2_some_brown.tif", overwrite=TRUE)
writeRaster(intensity_raster, "output/rasters/intensity__10172025_D1L2_some_brown.tif", overwrite=TRUE)
writeRaster(flame_length_raster, "output/rasters/flame_length__10172025_D1L2_some_brown.tif", overwrite=TRUE)

writeRaster(ros_raster, "output/rasters/ROS_06212025_D1L4_all_green_unmasked.tif", overwrite=TRUE)
writeRaster(intensity_raster, "output/rasters/intensity_06212025_D1L4_all_green_unmasked.tif", overwrite=TRUE)
writeRaster(flame_length_raster, "output/rasters/flame_length_06212025_D1L4_all_green_unmasked.tif", overwrite=TRUE)

writeRaster(ros_raster, "output/rasters/ROS_06212025_D1L3_some_green_unmasked.tif", overwrite=TRUE)
writeRaster(intensity_raster, "output/rasters/intensity_06212025_D1L3_some_green_unmasked.tif", overwrite=TRUE)
writeRaster(flame_length_raster, "output/rasters/flame_length_06212025_D1L3_some_green_unmasked.tif", overwrite=TRUE)

writeRaster(ros_raster, "output/rasters/ROS_10172025_D1L2_some_brown_unmasked.tif", overwrite=TRUE)
writeRaster(intensity_raster, "output/rasters/intensity__10172025_D1L2_some_brown_unmasked.tif", overwrite=TRUE)
writeRaster(flame_length_raster, "output/rasters/flame_length__10172025_D1L2_some_brown_unmasked.tif", overwrite=TRUE)

writeRaster(ros_raster, "output/rasters/ROS_10172025_D1L1_all_brown_unmasked.tif", overwrite=TRUE)
writeRaster(intensity_raster, "output/rasters/intensity__10172025_D1L1_all_brown_unmasked.tif", overwrite=TRUE)
writeRaster(flame_length_raster, "output/rasters/flame_length__10172025_D1L1_all_brown_unmasked.tif", overwrite=TRUE)


