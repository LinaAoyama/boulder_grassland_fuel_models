#correlation of fuel variables 
library(terra)
library(ggplot2)
library(ggcorrplot)
library(tidyverse)
library(sf)
library(ggpubr)
library(corrplot)
library(patchwork)

# Load your custom rasters
litter_load_fall <- rast("output/rasters/masked_pred_litter_10172025.tif")      # g/m2
dead_1hr_load_fall <- rast("output/rasters/masked_pred_1hr_10172025.tif")  # g/m2
herb_load_fall <- rast("output/rasters/masked_pred_herb_10172025.tif")          # g/m2
fuel_depth_fall <- rast("output/rasters/masked_pred_depth_10172025.tif")    # cm

# Stack all rasters
fuel_stack_fall <- c(litter_load_fall, dead_1hr_load_fall, herb_load_fall, fuel_depth_fall)

# Convert to data frame (each row = one pixel)
fuel_data_fall <- spatSample(fuel_stack_fall, size = 50000, method = "random", na.rm = TRUE)
colnames(fuel_data_fall) <- c("loadLitter", "load1hr", "loadLiveHerb","fuelBedDepth")

#correlation matrix
corr_matrix <- cor(fuel_data_fall[,c(1:4)])
ggcorrplot(corr_matrix)

corrplot(corr_matrix, method="number")

#linear regressions
model1 <- lm(loadLitter ~ load1hr, fuel_data_fall)
summary(model1)

model2 <- lm(loadLiveHerb ~ load1hr, fuel_data_fall)
summary(model2)

model3 <- lm(fuelBedDepth ~ load1hr, fuel_data_fall)
summary(model3)

model4 <- lm(fuelBedDepth ~ loadLiveHerb, fuel_data_fall)
summary(model4)

model5 <- lm(loadLitter ~ loadLiveHerb, fuel_data_fall)
summary(model5)

model6 <- lm(fuelBedDepth ~ loadLitter, fuel_data_fall)
summary(model6)

#Fig S5: plot bivariate correlations of fuel in Oct 2025
f1 <- ggplot(fuel_data_fall, aes(x = load1hr, y = loadLitter))+
  geom_point()+
  theme_bw()+
  geom_smooth(method = "lm")+
  ylab("Litter load \n (g/m2)")+
  xlab("Dead 1hr load (g/m2)")+
  annotate("text", x = 80, y = 120, label = bquote(R^2== 0.035))+
  annotate("text", x = 80, y = 110, label = " p < 0.001")

f2 <- ggplot(fuel_data_fall, aes(x = load1hr, y = loadLiveHerb))+
  geom_point()+
  theme_bw()+
  geom_smooth(method = "lm")+
  ylab("Live herb load \n (g/m2)")+
  xlab("Dead 1hr load (g/m2)")+
  annotate("text", x = 80, y = 155, label = bquote(R^2== 0.054))+
  annotate("text", x = 80, y = 140, label = " p < 0.001")

f3 <- ggplot(fuel_data_fall, aes(x = load1hr, y = fuelBedDepth))+
  geom_point()+
  theme_bw()+
  geom_smooth(method = "lm")+
  ylab("Fuelbed depth \n (cm)")+
  xlab("Dead 1hr load (g/m2)")+
  annotate("text", x = 80, y = 20, label = bquote(R^2== 0.098))+
  annotate("text", x = 80, y = 10, label = " p < 0.001")

f4 <- ggplot(fuel_data_fall, aes(x = loadLiveHerb, y = fuelBedDepth))+
  geom_point()+
  theme_bw()+
  geom_smooth(method = "lm")+
  ylab("Fuelbed depth \n (cm)")+
  xlab("Live herb load (g/m2)")+
  annotate("text", x = 120, y = 25, label = bquote(R^2== 0.577))+
  annotate("text", x = 120, y = 15, label = " p < 0.001")

f5 <- ggplot(fuel_data_fall, aes(x = loadLiveHerb, y = loadLitter))+
  geom_point()+
  theme_bw()+
  geom_smooth(method = "lm")+
  ylab("Litter load \n (g/m2)")+
  xlab("Live herb load (g/m2)")+
  annotate("text", x = 140, y = 30, label = bquote(R^2== 0.330))+
  annotate("text", x = 140, y = 20, label = " p < 0.001")

f6 <- ggplot(fuel_data_fall, aes(x = loadLitter, y = fuelBedDepth))+
  geom_point()+
  theme_bw()+
  geom_smooth(method = "lm")+
  ylab("Fuelbed depth \n (cm)")+
  xlab("Litter load (g/m2)")+
  annotate("text", x = 100, y = 10, label = bquote(R^2== 0.282))+
  annotate("text", x = 100, y = 2, label = " p < 0.001")

ggarrange(f1, f2, f3, f4, f5, f6, ncol = 2, nrow = 3)

#pearson correlations
s <- c(fuel_depth_fall, herb_load_fall)

layer_corr <- layerCor(s, "pearson", na.rm = TRUE)
print(layer_corr)


####SUMMER
# Load your custom rasters
litter_load_summer <- rast("output/rasters/masked_pred_litter_06212025.tif")      # g/m2
dead_1hr_load_summer <- rast("output/rasters/masked_pred_1hr_06212025.tif")  # g/m2
herb_load_summer <- rast("output/rasters/masked_pred_herb_06212025.tif")          # g/m2
fuel_depth_summer <- rast("output/rasters/masked_pred_depth_06212025.tif")    # cm

# Stack all rasters
fuel_stack_summer <- c(litter_load_summer, dead_1hr_load_summer, herb_load_summer, fuel_depth_summer)

# Convert to data frame (each row = one pixel)
fuel_data_summer <- spatSample(fuel_stack_summer, size = 50000, method = "random", na.rm = TRUE)
colnames(fuel_data_summer) <- c("loadLitter", "load1hr", "loadLiveHerb","fuelBedDepth")

#correlation matrix
corr_matrix_2 <- cor(fuel_data_summer[,c(1:4)])
ggcorrplot(corr_matrix_2)

corrplot(corr_matrix_2, method="number")

#linear regressions
model7 <- lm(loadLitter ~ load1hr, fuel_data_summer)
summary(model7)

model8 <- lm(loadLiveHerb ~ load1hr, fuel_data_summer)
summary(model8)

model9 <- lm(fuelBedDepth ~ load1hr, fuel_data_summer)
summary(model9)

model10 <- lm(fuelBedDepth ~ loadLiveHerb, fuel_data_summer)
summary(model10)

model11 <- lm(loadLitter ~ loadLiveHerb, fuel_data_summer)
summary(model11)

model12 <- lm(fuelBedDepth ~ loadLitter, fuel_data_summer)
summary(model12)

#Fig S6: plot bivariate correlations of fuels in Oct 2025
f7 <- ggplot(fuel_data_summer, aes(x = load1hr, y = loadLitter))+
  geom_point()+
  theme_bw()+
  geom_smooth(method = "lm")+
  ylab("Litter load \n (g/m2)")+
  xlab("Dead 1hr load (g/m2)")+
  annotate("text", x = 80, y = 120, label = bquote(R^2== 0.058))+
  annotate("text", x = 80, y = 110, label = " p < 0.001")

f8 <- ggplot(fuel_data_summer, aes(x = load1hr, y = loadLiveHerb))+
  geom_point()+
  theme_bw()+
  geom_smooth(method = "lm")+
  ylab("Live herb load \n (g/m2)")+
  xlab("Dead 1hr load (g/m2)")+
  annotate("text", x = 80, y = 155, label = bquote(R^2== 0.019))+
  annotate("text", x = 80, y = 140, label = " p < 0.001")

f9 <- ggplot(fuel_data_summer, aes(x = load1hr, y = fuelBedDepth))+
  geom_point()+
  theme_bw()+
  geom_smooth(method = "lm")+
  ylab("Fuelbed depth \n (cm)")+
  xlab("Dead 1hr load (g/m2)")+
  annotate("text", x = 80, y = 20, label = bquote(R^2== 0.033))+
  annotate("text", x = 80, y = 10, label = " p < 0.001")

f10 <- ggplot(fuel_data_summer, aes(x = loadLiveHerb, y = fuelBedDepth))+
  geom_point()+
  theme_bw()+
  geom_smooth(method = "lm")+
  ylab("Fuelbed depth \n (cm)")+
  xlab("Live herb load (g/m2)")+
  annotate("text", x = 120, y = 25, label = bquote(R^2== 0.681))+
  annotate("text", x = 120, y = 15, label = " p < 0.001")

f11 <- ggplot(fuel_data_summer, aes(x = loadLiveHerb, y = loadLitter))+
  geom_point()+
  theme_bw()+
  geom_smooth(method = "lm")+
  ylab("Litter load \n (g/m2)")+
  xlab("Live herb load (g/m2)")+
  annotate("text", x = 142, y = 30, label = bquote(R^2== 0.170))+
  annotate("text", x = 142, y = 20, label = " p < 0.001")

f12 <- ggplot(fuel_data_summer, aes(x = loadLitter, y = fuelBedDepth))+
  geom_point()+
  theme_bw()+
  geom_smooth(method = "lm")+
  ylab("Fuelbed depth \n (cm)")+
  xlab("Litter load (g/m2)")+
  annotate("text", x = 110, y = 10, label = bquote(R^2== 0.136))+
  annotate("text", x = 110, y = 2, label = " p < 0.001")

ggarrange(f7, f8, f9, f10, f11, f12, ncol = 2, nrow = 3)

layout <- "
A#
BC
"

f1 + f2 + f3 +  plot_layout(design = layout)
