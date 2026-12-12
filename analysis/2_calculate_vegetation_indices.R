###Calculate vegetation indices from Sentinel2 data###

#load packages
library(tidyverse)
library(ggplot2)
library(raster)
library(sf)

#load biomass data
biomass <- read.csv("data/biomass_all.csv")
plot_info <- read.csv("data/plot_info.csv")

####SUMMER 2023
#set working directory to OneDrive Earth Data folder
setwd("C:/Users/...../EarthData/Sentinel2/Summer_2023/")

#start with 7/10/2023
Blue <- raster("2023-07-10-B02.tiff")
Green <- raster("2023-07-10-B03.tiff")
Red <- raster("2023-07-10-B04.tiff")
NIR <- raster("2023-07-10-B08.tiff")
SWIR1 <- raster("2023-07-10-B11.tiff")
SWIR2 <- raster("2023-07-10-B12.tiff")

#load study plots
study_plots <- st_as_sf(plot_info, coords = c("lon", "lat"), crs = st_crs(Blue))

#write the study plots object to a shapefile
st_write(study_plots, "study_plots_all.shp") #this will be saved in OneDrive 

#check the coordinate systems
st_crs(Blue)
st_crs(study_plots)
if(st_crs(study_plots) !=st_crs(Blue)){
  study_plots <- st_transform(study_plots, crs = st_crs(Blue))
}

#plot the rasters
plot(Blue)
plot(Green)
plot(Red)
plot(NIR)
plot(SWIR1)
plot(SWIR2)

#Define the dates you want to process
summer_2023_dates <- c("2023-07-10", "2023-07-15", "2023-08-04", "2023-08-09",
                       "2023-08-14", "2023-08-19", "2023-08-24") #skipping 2023-07-30 because of clouds

#Initialize an empty list to store results
summer_2023_extracted_data <- list()

#Loop through each date
for (date in summer_2023_dates){
  
  # Load raster bands for the current date
  Blue <- raster(paste0(date, "-B02.tiff"))
  Green <- raster(paste0(date, "-B03.tiff"))
  Red <- raster(paste0(date, "-B04.tiff"))
  NIR <- raster(paste0(date, "-B08.tiff"))
  SWIR1 <- raster(paste0(date, "-B11.tiff"))
  SWIR2 <- raster(paste0(date, "-B12.tiff"))
  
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
  
  # Extract values at point locations
  extracted_data <- data.frame(
    plotid = study_plots$plotid,  
    plottype = study_plots$plottype,
    Date = date,
    NIR = raster::extract(NIR, as(study_plots, "Spatial")),
    SWIR1 = raster::extract(SWIR1, as(study_plots, "Spatial")),
    SWIR2 = raster::extract(SWIR2, as(study_plots, "Spatial")),
    NDVI = raster::extract(NDVI, as(study_plots, "Spatial")),
    DFI = raster::extract(DFI, as(study_plots, "Spatial")),
    NDTI = raster::extract(NDTI, as(study_plots, "Spatial")),
    SATVI = raster::extract(SATVI, as(study_plots, "Spatial")),
    NDII7 = raster::extract(NDII7, as(study_plots, "Spatial")),
    RVI = raster::extract(RVI, as(study_plots, "Spatial")),
    EVI = raster::extract(EVI, as(study_plots, "Spatial")),
    BAI_126 = raster::extract(bai_126, as(study_plots, "Spatial")),
    BAI_136 = raster::extract(bai_136, as(study_plots, "Spatial")),
    BAI_236 = raster::extract(bai_236, as(study_plots, "Spatial")),
    BAI_246 = raster::extract(bai_246, as(study_plots, "Spatial"))
  )
  
  # Store in list
  summer_2023_extracted_data[[date]] <- extracted_data
  
  # Print progress
  cat("Processed date:", date, "\n")
}

# Combine all data into one table
summer_2023_table <- do.call(rbind, summer_2023_extracted_data)

# View the result
head(summer_2023_table)

#Reset the working directory to project directory

#Save to CSV
write.csv(summer_2023_table, "output/vegindex_summer_2023.csv", row.names = FALSE)

#Note: #26 plots fell out of the study area defined by the studypoints_reduced

####FALL 2023
#set working directory to OneDrive Earth Data folder
setwd("C:/Users/...../EarthData/Sentinel2/Fall_2023/")

#Define the dates you want to process
fall_2023_dates <- c("2023-09-28", "2023-10-08", "2023-10-13", "2023-10-18", "2023-10-23",
                     "2023-11-07", "2023-11-12", "2023-11-17", "2023-11-22", "2023-11-27")

#Initialize an empty list to store results
fall_2023_extracted_data <- list()

#Loop through each date
for (date in fall_2023_dates){
  
  # Load raster bands for the current date
  Blue <- raster(paste0(date, "-B02.tiff"))
  Green <- raster(paste0(date, "-B03.tiff"))
  Red <- raster(paste0(date, "-B04.tiff"))
  NIR <- raster(paste0(date, "-B08.tiff"))
  SWIR1 <- raster(paste0(date, "-B11.tiff"))
  SWIR2 <- raster(paste0(date, "-B12.tiff"))
  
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
  
  # Extract values at point locations
  extracted_data <- data.frame(
    plotid = study_plots$plotid,  
    plottype = study_plots$plottype,
    Date = date,
    NIR = raster::extract(NIR, as(study_plots, "Spatial")),
    SWIR1 = raster::extract(SWIR1, as(study_plots, "Spatial")),
    SWIR2 = raster::extract(SWIR2, as(study_plots, "Spatial")),
    NDVI = raster::extract(NDVI, as(study_plots, "Spatial")),
    DFI = raster::extract(DFI, as(study_plots, "Spatial")),
    NDTI = raster::extract(NDTI, as(study_plots, "Spatial")),
    SATVI = raster::extract(SATVI, as(study_plots, "Spatial")),
    NDII7 = raster::extract(NDII7, as(study_plots, "Spatial")),
    RVI = raster::extract(RVI, as(study_plots, "Spatial")),
    EVI = raster::extract(EVI, as(study_plots, "Spatial")),
    BAI_126 = raster::extract(bai_126, as(study_plots, "Spatial")),
    BAI_136 = raster::extract(bai_136, as(study_plots, "Spatial")),
    BAI_236 = raster::extract(bai_236, as(study_plots, "Spatial")),
    BAI_246 = raster::extract(bai_246, as(study_plots, "Spatial"))
  )
  
  # Store in list
  fall_2023_extracted_data[[date]] <- extracted_data
  
  # Print progress
  cat("Processed date:", date, "\n")
}

# Combine all data into one table
fall_2023_table <- do.call(rbind, fall_2023_extracted_data)

# View the result
head(fall_2023_table)

#Reset the working directory to project directory

#Save to CSV
write.csv(fall_2023_table, "output/vegindex_fall_2023.csv", row.names = FALSE)

####SUMMER 2024
#set working directory to OneDrive Earth Data folder
setwd("C:/Users/....../EarthData/Sentinel2/Summer_2024/")

#Define the dates you want to process
summer_2024_dates <- c("2024-07-04", "2024-07-24")

#Initialize an empty list to store results
summer_2024_extracted_data <- list()

#Loop through each date
for (date in summer_2024_dates){
  
  # Load raster bands for the current date
  Blue <- raster(paste0(date, "-B02.tiff"))
  Green <- raster(paste0(date, "-B03.tiff"))
  Red <- raster(paste0(date, "-B04.tiff"))
  NIR <- raster(paste0(date, "-B08.tiff"))
  SWIR1 <- raster(paste0(date, "-B11.tiff"))
  SWIR2 <- raster(paste0(date, "-B12.tiff"))
  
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
  
  # Extract values at point locations
  extracted_data <- data.frame(
    plotid = study_plots$plotid,  
    plottype = study_plots$plottype,
    Date = date,
    NIR = raster::extract(NIR, as(study_plots, "Spatial")),
    SWIR1 = raster::extract(SWIR1, as(study_plots, "Spatial")),
    SWIR2 = raster::extract(SWIR2, as(study_plots, "Spatial")),
    NDVI = raster::extract(NDVI, as(study_plots, "Spatial")),
    DFI = raster::extract(DFI, as(study_plots, "Spatial")),
    NDTI = raster::extract(NDTI, as(study_plots, "Spatial")),
    SATVI = raster::extract(SATVI, as(study_plots, "Spatial")),
    NDII7 = raster::extract(NDII7, as(study_plots, "Spatial")),
    RVI = raster::extract(RVI, as(study_plots, "Spatial")),
    EVI = raster::extract(EVI, as(study_plots, "Spatial")),
    BAI_126 = raster::extract(bai_126, as(study_plots, "Spatial")),
    BAI_136 = raster::extract(bai_136, as(study_plots, "Spatial")),
    BAI_236 = raster::extract(bai_236, as(study_plots, "Spatial")),
    BAI_246 = raster::extract(bai_246, as(study_plots, "Spatial"))
  )
  
  # Store in list
  summer_2024_extracted_data[[date]] <- extracted_data
  
  # Print progress
  cat("Processed date:", date, "\n")
}

# Combine all data into one table
summer_2024_table <- do.call(rbind, summer_2024_extracted_data)

# View the result
head(summer_2024_table)

#Reset the working directory to project directory

#Save to CSV
write.csv(summer_2024_table, "output/vegindex_summer_2024.csv", row.names = FALSE)

####FALL 2024
#set working directory to OneDrive Earth Data folder
setwd("C:/Users/......./EarthData/Sentinel2/Fall_2024/")

#Define the dates you want to process
fall_2024_dates <- c("2024-10-12", "2024-10-22", "2024-11-01", "2024-11-11", "2024-11-16")

#Initialize an empty list to store results
fall_2024_extracted_data <- list()

#Loop through each date
for (date in fall_2024_dates){
  
  # Load raster bands for the current date
  Blue <- raster(paste0(date, "-B02.tiff"))
  Green <- raster(paste0(date, "-B03.tiff"))
  Red <- raster(paste0(date, "-B04.tiff"))
  NIR <- raster(paste0(date, "-B08.tiff"))
  SWIR1 <- raster(paste0(date, "-B11.tiff"))
  SWIR2 <- raster(paste0(date, "-B12.tiff"))
  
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
  
  # Extract values at point locations
  extracted_data <- data.frame(
    plotid = study_plots$plotid,  
    plottype = study_plots$plottype,
    Date = date,
    NIR = raster::extract(NIR, as(study_plots, "Spatial")),
    SWIR1 = raster::extract(SWIR1, as(study_plots, "Spatial")),
    SWIR2 = raster::extract(SWIR2, as(study_plots, "Spatial")),
    NDVI = raster::extract(NDVI, as(study_plots, "Spatial")),
    DFI = raster::extract(DFI, as(study_plots, "Spatial")),
    NDTI = raster::extract(NDTI, as(study_plots, "Spatial")),
    SATVI = raster::extract(SATVI, as(study_plots, "Spatial")),
    NDII7 = raster::extract(NDII7, as(study_plots, "Spatial")),
    RVI = raster::extract(RVI, as(study_plots, "Spatial")),
    EVI = raster::extract(EVI, as(study_plots, "Spatial")),
    BAI_126 = raster::extract(bai_126, as(study_plots, "Spatial")),
    BAI_136 = raster::extract(bai_136, as(study_plots, "Spatial")),
    BAI_236 = raster::extract(bai_236, as(study_plots, "Spatial")),
    BAI_246 = raster::extract(bai_246, as(study_plots, "Spatial"))
  )
  
  # Store in list
  fall_2024_extracted_data[[date]] <- extracted_data
  
  # Print progress
  cat("Processed date:", date, "\n")
}

# Combine all data into one table
fall_2024_table <- do.call(rbind, fall_2024_extracted_data)

# View the result
head(fall_2024_table)

#Reset the working directory to project directory

#Save to CSV
write.csv(fall_2024_table, "output/vegindex_fall_2024.csv", row.names = FALSE)

####SUMMER 2025
#set working directory to OneDrive Earth Data folder
setwd("C:/Users/......./EarthData/Sentinel2/Summer_2025/")

#Define the dates you want to process
summer_2025_dates <- c("2025-06-21", "2025-06-29", "2025-07-31")

#Initialize an empty list to store results
summer_2025_extracted_data <- list()

#Loop through each date
for (date in summer_2025_dates){
  
  # Load raster bands for the current date
  Blue <- raster(paste0(date, "-B02.tiff"))
  Green <- raster(paste0(date, "-B03.tiff"))
  Red <- raster(paste0(date, "-B04.tiff"))
  NIR <- raster(paste0(date, "-B08.tiff"))
  SWIR1 <- raster(paste0(date, "-B11.tiff"))
  SWIR2 <- raster(paste0(date, "-B12.tiff"))
  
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
  
  # Extract values at point locations
  extracted_data <- data.frame(
    plotid = study_plots$plotid,  
    plottype = study_plots$plottype,
    Date = date,
    NIR = raster::extract(NIR, as(study_plots, "Spatial")),
    SWIR1 = raster::extract(SWIR1, as(study_plots, "Spatial")),
    SWIR2 = raster::extract(SWIR2, as(study_plots, "Spatial")),
    NDVI = raster::extract(NDVI, as(study_plots, "Spatial")),
    DFI = raster::extract(DFI, as(study_plots, "Spatial")),
    NDTI = raster::extract(NDTI, as(study_plots, "Spatial")),
    SATVI = raster::extract(SATVI, as(study_plots, "Spatial")),
    NDII7 = raster::extract(NDII7, as(study_plots, "Spatial")),
    RVI = raster::extract(RVI, as(study_plots, "Spatial")),
    EVI = raster::extract(EVI, as(study_plots, "Spatial")),
    BAI_126 = raster::extract(bai_126, as(study_plots, "Spatial")),
    BAI_136 = raster::extract(bai_136, as(study_plots, "Spatial")),
    BAI_236 = raster::extract(bai_236, as(study_plots, "Spatial")),
    BAI_246 = raster::extract(bai_246, as(study_plots, "Spatial"))
  )
  
  # Store in list
  summer_2025_extracted_data[[date]] <- extracted_data
  
  # Print progress
  cat("Processed date:", date, "\n")
}

# Combine all data into one table
summer_2025_table <- do.call(rbind, summer_2025_extracted_data)

# View the result
head(summer_2025_table)

#Reset the working directory to project directory

#Save to CSV
write.csv(summer_2025_table, "output/vegindex_summer_2025.csv", row.names = FALSE)

####FALL 2025
#set working directory to OneDrive Earth Data folder
setwd("C:/Users/......./EarthData/Sentinel2/Fall_2025/")

#Define the dates you want to process
fall_2025_dates <- c("2025-10-02", "2025-10-12", "2025-10-17", "2025-10-22", "2025-11-08", "2025-11-16")

#Initialize an empty list to store results
fall_2025_extracted_data <- list()

#Loop through each date
for (date in fall_2025_dates){
  
  # Load raster bands for the current date
  Blue <- raster(paste0(date, "-B02.tiff"))
  Green <- raster(paste0(date, "-B03.tiff"))
  Red <- raster(paste0(date, "-B04.tiff"))
  NIR <- raster(paste0(date, "-B08.tiff"))
  SWIR1 <- raster(paste0(date, "-B11.tiff"))
  SWIR2 <- raster(paste0(date, "-B12.tiff"))
  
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
  
  # Extract values at point locations
  extracted_data <- data.frame(
    plotid = study_plots$plotid,  
    plottype = study_plots$plottype,
    Date = date,
    NIR = raster::extract(NIR, as(study_plots, "Spatial")),
    SWIR1 = raster::extract(SWIR1, as(study_plots, "Spatial")),
    SWIR2 = raster::extract(SWIR2, as(study_plots, "Spatial")),
    NDVI = raster::extract(NDVI, as(study_plots, "Spatial")),
    DFI = raster::extract(DFI, as(study_plots, "Spatial")),
    NDTI = raster::extract(NDTI, as(study_plots, "Spatial")),
    SATVI = raster::extract(SATVI, as(study_plots, "Spatial")),
    NDII7 = raster::extract(NDII7, as(study_plots, "Spatial")),
    RVI = raster::extract(RVI, as(study_plots, "Spatial")),
    EVI = raster::extract(EVI, as(study_plots, "Spatial")),
    BAI_126 = raster::extract(bai_126, as(study_plots, "Spatial")),
    BAI_136 = raster::extract(bai_136, as(study_plots, "Spatial")),
    BAI_236 = raster::extract(bai_236, as(study_plots, "Spatial")),
    BAI_246 = raster::extract(bai_246, as(study_plots, "Spatial"))
  )
  
  # Store in list
  fall_2025_extracted_data[[date]] <- extracted_data
  
  # Print progress
  cat("Processed date:", date, "\n")
}

# Combine all data into one table
fall_2025_table <- do.call(rbind, fall_2025_extracted_data)

# View the result
head(fall_2025_table)

#Reset the working directory to project directory

#Save to CSV
write.csv(fall_2025_table, "output/vegindex_fall_2025.csv", row.names = FALSE)


#################################################################################
###Combine biomass data and veg index data###
#summarize biomass per plot
biomass_summary <- biomass %>%
  mutate(obs_biomass_g_m2 = (standingdry/(75*plotsize))*10000) %>% #calculate observed biomass gram/m2 
  #mutate(log_standingdry = log(obs_biomass_g_m2)) %>% #Log-transform standingdry biomass
  mutate(litter = (litterdry/(75*plotsize))*10000) %>% #g/m2
  #mutate(log_litter = log(litter)) %>% 
  mutate(dead_1H_load = ((standingdry*(100-propgreen)/100))/(75*plotsize)*10000) %>% #g/m2
  #mutate(log_dead_1H_load = log(dead_1H_load)) %>%
  mutate(live_herb_load = ((standingdry*propgreen/100))/(75*plotsize)*10000) %>% #g/m2
  #mutate(log_live_herb_load = (log(live_herb_load))) %>%
  mutate(fuelbed_depth = (standheight1 + standheight2 + standheight3)/3) %>% #cm
  #mutate(log_fuelbed_depth = log(fuelbed_depth)) %>%
  group_by(plotid, season, year, sampledate) %>%
  summarize(mean_obs_biomass_g_m2 = mean(obs_biomass_g_m2),
            #mean_log_standingdry = mean(log_standingdry),
            mean_litter = mean(litter),
            #mean_log_litter = mean(log_litter),
            mean_dead_1H_load = mean(dead_1H_load),
            #mean_log_dead_1H_load = mean(log_dead_1H_load),
            mean_live_herb_load = mean(live_herb_load),
            #mean_log_live_herb_load = mean(log_live_herb_load),
            mean_fuelbed_depth = mean(fuelbed_depth))
#mean_log_fuelbed_depth = mean(log_fuelbed_depth))

#Look at the distribution of biomass
ggplot(biomass_summary, aes(x = mean_obs_biomass_g_m2))+
  geom_density() #raw standing biomass data positively skewed
ggplot(biomass_summary, aes(x = mean_log_standingdry))+
  geom_density() #log-transformed biomass looks more normal
ggplot(biomass_summary, aes(x = mean_litter))+
  geom_density() #raw litter biomass data positively skewed
ggplot(biomass_summary, aes(x = mean_log_litter))+
  geom_density() #log-transformed litter biomass looks more normal
ggplot(biomass_summary, aes(x = mean_dead_1H_load))+
  geom_density() #raw dead 1h load data positively skewed
ggplot(biomass_summary, aes(x = mean_log_dead_1H_load))+
  geom_density() #log-transformed dead h1 load looks more normal
ggplot(biomass_summary, aes(x = mean_live_herb_load))+
  geom_density()
ggplot(biomass_summary, aes(x = mean_log_live_herb_load))+
  geom_density()
ggplot(biomass_summary, aes(x = mean_fuelbed_depth))+
  geom_density()
ggplot(biomass_summary, aes(x = mean_log_fuelbed_depth))+
  geom_density()

#load veg index data
vegindex_summer_2023 <- read.csv("output/vegindex_summer_2023.csv")
vegindex_summer_2024 <- read.csv("output/vegindex_summer_2024.csv")
vegindex_fall_2023 <- read.csv("output/vegindex_fall_2023.csv")
vegindex_fall_2024 <- read.csv("output/vegindex_fall_2024.csv")
vegindex_summer_2025 <- read.csv("output/vegindex_summer_2025.csv")
vegindex_fall_2025 <- read.csv("output/vegindex_fall_2025.csv")

#add a date in which we acquired the satellite date in biomass summary
biomass_summary$plotid <- as.character(biomass_summary$plotid)
biomass_vegindex_summer_2023 <- biomass_summary %>%
  mutate(Date = case_when(
    sampledate == "2023-07-11" | sampledate == "2023-07-12" ~ "2023-07-10",
    sampledate == "2023-07-13" | sampledate == "2023-07-14" ~ "2023-07-15",
    sampledate == "2023-08-01" | sampledate == "2023-08-02"| sampledate == "2023-08-03" | sampledate == "2023-08-04" ~ "2023-08-04",
    sampledate == "2023-08-11" ~ "2023-08-09",
    sampledate == "2023-08-15" | sampledate == "2023-08-16" ~ "2023-08-14",
    sampledate == "2023-08-17" | sampledate == "2023-08-18"| sampledate == "2023-08-21" ~ "2023-08-19",
    sampledate == "2023-08-22" | sampledate == "2023-08-23"| sampledate == "2023-08-24" ~ "2023-08-24",
    TRUE ~ "calc later")) %>%
  left_join(., vegindex_summer_2023, by = c("Date", "plotid")) %>%
  drop_na()

biomass_vegindex_fall_2023 <- biomass_summary %>%
  mutate(Date = case_when(
    sampledate == "2023-09-29" | sampledate == "2023-10-02" ~ "2023-09-28",
    sampledate == "2023-10-04" | sampledate == "2023-10-05" | sampledate == "2023-10-09" ~ "2023-10-08",
    sampledate == "2023-10-11" | sampledate == "2023-10-12" ~ "2023-10-13",
    sampledate == "2023-10-16" | sampledate == "2023-10-18" | sampledate == "2023-10-19" ~ "2023-10-18",
    sampledate == "2023-10-22" | sampledate == "2023-10-23" | sampledate == "2023-10-25" | sampledate == "2023-10-26" | sampledate == "2023-10-27" ~ "2023-10-23",
    sampledate == "2023-11-29" ~ "2023-11-22",
    TRUE ~ "calc later"))%>%
  left_join(., vegindex_fall_2023, by = c("Date", "plotid")) %>%
  drop_na()

biomass_vegindex_summer_2024 <- biomass_summary %>%
  mutate(Date = case_when(
    sampledate == "2024-06-26" | sampledate == "2024-06-27" | sampledate == "2024-07-01" | sampledate == "2024-07-02" 
    | sampledate == "2024-07-08" | sampledate == "2024-07-09" | sampledate == "2024-07-10" ~ "2024-07-04",
    sampledate == "2024-07-15" | sampledate == "2024-07-16" | sampledate == "2024-07-18" | sampledate == "2024-07-22"
    | sampledate == "2024-07-23" ~ "2024-07-24",
    TRUE ~ "calc later"))%>%
  left_join(., vegindex_summer_2024, by = c("Date", "plotid")) %>%
  drop_na()

biomass_vegindex_fall_2024 <- biomass_summary %>%
  mutate(Date = case_when(
    sampledate == "2024-10-10" ~ "2024-10-07",
    sampledate == "2024-10-11" | sampledate == "2024-10-14" | sampledate == "2024-10-15" ~ "2024-10-12",
    sampledate == "2024-10-22" | sampledate == "2024-10-24" | sampledate == "2024-10-25" ~ "2024-10-22",
    sampledate == "2024-10-31" | sampledate == "2024-11-04" | sampledate == "2024-11-05"  ~ "2024-11-01",
    sampledate == "2024-11-12"  ~ "2024-11-11",
    sampledate == "2024-11-14" | sampledate == "2024-11-19" | sampledate == "2024-11-21" | sampledate == "2024-11-22" ~ "2024-11-16",
    TRUE ~ "calc later"))%>%
  left_join(., vegindex_fall_2024, by = c("Date", "plotid")) %>%
  drop_na()

biomass_vegindex_summer_2025 <- biomass_summary %>%
  mutate(Date = case_when(
    sampledate == "2025-06-23" | sampledate == "2025-06-24" | sampledate == "2025-06-25" ~ "2025-06-21",
    sampledate == "2025-06-26" | sampledate == "2025-06-30" | sampledate == "2025-07-01" | sampledate == "2025-07-02"
    | sampledate == "2025-07-03" | sampledate == "2025-07-07" | sampledate == "2025-07-08"| sampledate == "2025-07-10"
    | sampledate == "2025-07-14" | sampledate == "2025-07-15" ~ "2025-06-29",
    sampledate == "2025-07-16" | sampledate == "2025-07-17" | sampledate == "2025-07-23" ~ "2025-07-31",
    TRUE ~ "calc later"))%>%
  left_join(., vegindex_summer_2025, by = c("Date", "plotid")) %>%
  drop_na()

biomass_vegindex_fall_2025 <- biomass_summary %>%
  mutate(Date = case_when(
    sampledate == "2025-10-07" | sampledate == "2025-10-08" | sampledate == "2025-10-20" | 
      sampledate == "2025-10-21" | sampledate == "2025-10-23"  ~ "2025-10-12",
    sampledate == "2025-10-28" | sampledate == "2025-10-29" | sampledate == "2025-10-30" |
      sampledate == "2025-11-03" | sampledate == "2025-11-04" | sampledate == "2025-11-06" | 
      sampledate == "2025-11-07" | sampledate == "2025-11-10" | sampledate == "2025-11-11" ~ "2025-11-08",
    sampledate == "2025-11-13" ~ "2025-11-16",
    TRUE ~ "calc later"))%>%
  left_join(., vegindex_fall_2025, by = c("Date", "plotid")) %>%
  drop_na()

biomass_vegindex <- rbind(biomass_vegindex_summer_2023,
                          biomass_vegindex_fall_2023,
                          biomass_vegindex_summer_2024,
                          biomass_vegindex_fall_2024,
                          biomass_vegindex_summer_2025,
                          biomass_vegindex_fall_2025
) %>%
  filter(!plotid %in% c("125", "107", "92", "85", "106", "83", "84", "124")) #remove cattail plots
write.csv(biomass_vegindex, "output/biomass_vegindex_all_years.csv")
