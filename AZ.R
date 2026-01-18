#*************** Example Codes for Spatial Time Series Analysis ***************#

# Load required libraries
source("sfarima.est.R")
source("acf2d.R")
library(DCSmooth)
library(dplyr)
library(lubridate)
library(zoo)
library(forecast)
library(xts)
library(imputeTS)
library(tidyverse)
library(plotly)


# Read the data: Average Temperature (Cameron Station in Arizona (AZ))
data0 <- read.table("CRNS0101-05-2017-2022-AZ_Tucson_11_W.txt")
head(data0)
summary(data0$V9)  # Column 9: Air temperature measured every 5 minutes

# Identify and replace missing values (-9999)
data0 %>% count(V9 == -9999.00)  # 188 missing values
data0$V9 <- replace(data0$V9, data0$V9 == -9999, NA)

# Convert time format (Local Standard Time in Arizona = UTC - 7 hours)
data0$V5 <- formatC(data0$V5, width = 4, format = "d", flag = "0")  # Ensure 4-digit format
data0$V5 <- sub("(\\d+)(\\d{2})", "\\1:\\2", data0$V5)  # Insert colon

data0$datetime <- ymd_hm(paste(data0$V4, data0$V5))  # Create datetime column

# Select relevant columns
data0_temp <- data0[, c("datetime", "V9")]
head(data0_temp)

# Save file for imputation comparison
write.table(data0, "CRNS0101-05-2017-2022-AZ_Tucson_11_W.csv", sep = ",", quote = FALSE, col.names = FALSE, row.names = FALSE)

# Convert to time series format
Sys.setlocale("LC_TIME", "English")  # Ensure English date format
avg_temp <- xts(data0_temp$V9, order.by = data0_temp$datetime)
names(avg_temp) <- "Air Temperature"
plot(avg_temp)  # Plot time series

# Identify missing values
na_rows <- which(is.na(data0_temp$V9))
corresponding_datetimes <- data0_temp$datetime[na_rows]
print(corresponding_datetimes)

# Data Visualization of Missing Values
par(mfrow = c(1, 1))  # Set up multiple plots

# March 31- April 01, 2017
subset_data1 <- data0_temp[data0_temp$datetime >= "2017-03-30 23:00:00" & data0_temp$datetime <= "2017-04-01 04:00:00", ]
plot(xts(subset_data1$V9, order.by = subset_data1$datetime), type = "l", col = "blue", xlab = "Date", ylab = "Air Temp.", main = "36 Missing Values")

# March 22-23, 2018
subset_data2 <- data0_temp[data0_temp$datetime >= "2018-03-22 05:00:00" & data0_temp$datetime <= "2018-03-23 04:00:00", ]
plot(xts(subset_data2$V9, order.by = subset_data2$datetime), type = "l", col = "blue", xlab = "Date", ylab = "Air Temp.", main = "24 Missing Values")

# March 30-31, 2019
subset_data3 <- data0_temp[data0_temp$datetime >= "2019-03-13 19:00:00" & data0_temp$datetime <= "2019-03-30 23:00:00", ]
plot(xts(subset_data3$V9, order.by = subset_data3$datetime), type = "l", col = "blue", xlab = "Date", ylab = "Air Temp.", main = "38 Missing Values")

# Impute missing values using Kalman filter
data0_temp$V9 <- round(na_kalman(data0_temp$V9, model = "StructTS", smooth = TRUE), 2)

# Alternative imputation methods (commented out)
# data0_temp$V9 <- round(na.approx(data0_temp$V9), 2)
# data0_temp$V9 <- round(na.interp(data0_temp$V9), 2)
# data0_temp$V9 <- round(na_locf(data0_temp$V9), 2)
# data0_temp$V9 <- round(na.aggregate(data0_temp$V9), 2)

# Verify no missing values
any(is.na(data0_temp))

# Data Visualization After Imputation
par(mfrow = c(1, 1))

subset_data1 <- data0_temp[data0_temp$datetime >= "2017-03-30 23:00:00" & data0_temp$datetime <= "2017-04-01 04:00:00", ]
plot(xts(subset_data1$V9, order.by = subset_data1$datetime), type = "l", col = "blue", xlab = "Date", ylab = "Avg. Temp.", main = "After Imputation")

subset_data2 <- data0_temp[data0_temp$datetime >= "2018-03-22 05:00:00" & data0_temp$datetime <= "2018-03-23 04:00:00", ]
plot(xts(subset_data2$V9, order.by = subset_data2$datetime), type = "l", col = "blue", xlab = "Date", ylab = "Avg. Temp.", main = "After Imputation")

subset_data3 <- data0_temp[data0_temp$datetime >= "2019-03-13 19:00:00" & data0_temp$datetime <= "2019-03-31 :00:00", ]
plot(xts(subset_data3$V9, order.by = subset_data3$datetime), type = "l", col = "blue", xlab = "Date", ylab = "Avg. Temp.", main = "After Imputation")

# Create final dataset
data0_temp$date <- as.Date(data0_temp$datetime)
data0_temp$time <- format(data0_temp$datetime, "%H:%M")
data0_temp_final <- data0_temp[, c("date", "time", "V9")]
head(data0_temp_final)

# Convert to wide format
data0_1 <- pivot_wider(data0_temp_final, names_from = time, values_from = V9)
data0_2 <- data0_1[, -1]  # Remove date column

# Save final dataset
write.table(data0_2, "CRNS0101-05-2017-2022-AZ_Tucson_11_W-final.csv", sep = ",", quote = FALSE, col.names = FALSE, row.names = FALSE)



# Convert data to matrix
a0 <- as.matrix(data0_2)

# Generate time points for 5-minute intervals in a day
Time <- seq(0, 23 + 55 / 60, length.out = 288)    # 288 is the total number of intraday observations

# Generate daily dates for 2017-2022
Date0 <- seq(as.Date("2017-01-01"), as.Date("2019-12-31"), by = "day")
Date01 <- seq(as.Date("2020-01-01"), as.Date("2022-12-31"), by = "day")

# Create matrices for dates
Date0_6 <- matrix(rep(Date0, times = 288), ncol = 288)[, 288:1]
Date01_6 <- matrix(rep(Date01, times = 288), ncol = 288)[, 288:1]

# Combine dates
Date2_6 <- rbind(Date0_6, Date01_6)
ndates_6 <- nrow(Date2_6)

# Create time matrix
Time2_6 <- matrix(rep(Time, each = ndates_6), ncol = 288)

# Define axis properties
tick_dates <- as.numeric(as.Date(c("2017-07-01", "2018-07-01", "2019-07-01", "2020-07-01", "2021-07-01", "2022-07-01")))
axx <- list(title = "Time", gridcolor = "lightgray", zerolinecolor = "black", automargin = TRUE)
axy <- list(title = "Date", gridcolor = "lightgray", tickvals = tick_dates, ticktext = c("2017", "2018", "2019", "2020", "2021", "2022"),
            zerolinecolor = "black", autorange = "reversed", automargin = TRUE)
axz <- list(title = "Air temperature", backgroundcolor = "white", gridcolor = "lightgray",
            showbackground = TRUE, zerolinecolor = "black", automargin = TRUE)

color <- c("#444C5C", "#78A5A3", "#E1B16A", "#CE5A57")

scene_6 <- list(xaxis = axx, yaxis = axy, zaxis = axz, 
                camera = list(eye = list(x = -1.8, y = 1.2, z = 1),
                              projection = list(type = "orthographic")),
                autosize = FALSE)

# Plot overall data
fig <- plot_ly(x = Time2_6, y = Date2_6, z = ~a0, showscale = FALSE, width = 600, height = 600) %>%
  add_surface(colors = color) %>%
  layout(scene = scene_6)
fig

# -------------------- Plot observations year by year ------------------------ #

# 2017
data1 <- data0_2[1:365, ]
a1 <- as.matrix(data1)

days_per_month_2017 <- c(0, 31, 28, 31, 30, 31, 30, 31, 31, 30, 31, 30, 31)
tick_positions_2017 <- 2017 + cumsum(days_per_month_2017) / 365

Date_2017 <- seq(2017, 2018, by = 1 / 365)
ndates_2017 <- length(Date_2017)
Date2_2017 <- matrix(rep(Date_2017, times = 288), ncol = 288)[, 288:1]
Time2_2017 <- matrix(rep(Time, each = ndates_2017), ncol = 288)

tick_labels <- c(month.abb, "")
tick_labels[c(2, 4, 6, 7, 9, 11)] <- ""

scene2017 <- list(
  xaxis = list(title = "Time of day"), 
  yaxis = list(title = "Month of year 2017", tickvals = tick_positions_2017, ticktext = tick_labels, autorange = "reversed"),
  zaxis = list(title = "Air temperature"),
  camera = list(eye = list(x = -1.8, y = 1.2, z = 1))
)

fig1 <- plot_ly(x = Time2_2017, y = Date2_2017, z = ~a1, showscale = FALSE, width = 600, height = 600) %>%
  add_surface(colors = color) %>%
  layout(scene = scene2017)
fig1

# 2018
data2 <- data0_2[366:730, ]
a2 <- as.matrix(data2)

tick_positions_2018 <- 2018 + cumsum(days_per_month_2017) / 365
Date_2018 <- seq(2018, 2019, by = 1 / 365)
ndates_2018 <- length(Date_2018)
Date2_2018 <- matrix(rep(Date_2018, times = 288), ncol = 288)[, 288:1]
Time2_2018 <- matrix(rep(Time, each = ndates_2018), ncol = 288)

scene2018 <- list(
  xaxis = list(title = "Time of day"), 
  yaxis = list(title = "Month of year 2018", tickvals = tick_positions_2018, ticktext = tick_labels, autorange = "reversed"),
  zaxis = list(title = "Air temperature"),
  camera = list(eye = list(x = -1.8, y = 1.2, z = 1))
)

fig2 <- plot_ly(x = Time2_2018, y = Date2_2018, z = ~a2, showscale = FALSE, width = 600, height = 600) %>%
  add_surface(colors = color) %>%
  layout(scene = scene2018)
fig2

# 2019
data3 <- data0_2[731:1096, ]
a3 <- as.matrix(data3)

days_per_month_2019 <- c(0, 31, 29, 31, 30, 31, 30, 31, 31, 30, 31, 30, 31)
tick_positions_2019 <- 2019 + cumsum(days_per_month_2019) / 366

Date_2019 <- seq(2019, 2020, by = 1 / 366)
ndates_2019 <- length(Date_2019)
Date2_2019 <- matrix(rep(Date_2019, times = 288), ncol = 288)[, 288:1]
Time2_2019 <- matrix(rep(Time, each = ndates_2019), ncol = 288)

scene2019 <- list(
  xaxis = list(title = "Time of day"), 
  yaxis = list(title = "Month of year 2019", tickvals = tick_positions_2019, ticktext = tick_labels, autorange = "reversed"),
  zaxis = list(title = "Air temperature"),
  camera = list(eye = list(x = -1.8, y = 1.2, z = 1))
)

fig3 <- plot_ly(x = Time2_2019, y = Date2_2019, z = ~a3, showscale = FALSE, width = 600, height = 600) %>%
  add_surface(colors = color) %>%
  layout(scene = scene2019)
fig3

# 2020
data4 <- data0_2[1097:1461, ]
a4 <- as.matrix(data4)

tick_positions_2020 <- 2020 + cumsum(days_per_month_2019) / 365
Date_2020 <- seq(2020, 2021, by = 1 / 365)
ndates_2020 <- length(Date_2020)
Date2_2020 <- matrix(rep(Date_2020, times = 288), ncol = 288)[, 288:1]
Time2_2020 <- matrix(rep(Time, each = ndates_2020), ncol = 288)

scene2020 <- list(
  xaxis = list(title = "Time of day"), 
  yaxis = list(title = "Month of year 2020", tickvals = tick_positions_2020, ticktext = tick_labels, autorange = "reversed"),
  zaxis = list(title = "Air temperature"),
  camera = list(eye = list(x = -1.8, y = 1.2, z = 1))
)

fig4 <- plot_ly(x = Time2_2020, y = Date2_2020, z = ~a4, showscale = FALSE, width = 600, height = 600) %>%
  add_surface(colors = color) %>%
  layout(scene = scene2020)
fig4

# 2021
data5 <- data0_2[1462:1826, ]
a5 <- as.matrix(data5)

days_per_month_2021 <- c(0, 31, 29, 31, 30, 31, 30, 31, 31, 30, 31, 30, 31)
tick_positions_2021 <- 2021 + cumsum(days_per_month_2019) / 366

Date_2021 <- seq(2021, 2022, by = 1 / 366)
ndates_2021 <- length(Date_2021)
Date2_2021 <- matrix(rep(Date_2021, times = 288), ncol = 288)[, 288:1]
Time2_2021 <- matrix(rep(Time, each = ndates_2021), ncol = 288)

scene2021 <- list(
  xaxis = list(title = "Time of day"), 
  yaxis = list(title = "Month of year 2021", tickvals = tick_positions_2021, ticktext = tick_labels, autorange = "reversed"),
  zaxis = list(title = "Air temperature"),
  camera = list(eye = list(x = -1.8, y = 1.2, z = 1))
)

fig5 <- plot_ly(x = Time2_2021, y = Date2_2021, z = ~a3, showscale = FALSE, width = 600, height = 600) %>%
  add_surface(colors = color) %>%
  layout(scene = scene2021)
fig5

# 2022
data6 <- data0_2[1097:1461, ]
a6 <- as.matrix(data6)

tick_positions_2022 <- 2022 + cumsum(days_per_month_2019) / 365
Date_2022 <- seq(2022, 2023, by = 1 / 365)
ndates_2022 <- length(Date_2022)
Date2_2022 <- matrix(rep(Date_2022, times = 288), ncol = 288)[, 288:1]
Time2_2022 <- matrix(rep(Time, each = ndates_2022), ncol = 288)

scene2022 <- list(
  xaxis = list(title = "Time of day"), 
  yaxis = list(title = "Month of year 2022", tickvals = tick_positions_2022, ticktext = tick_labels, autorange = "reversed"),
  zaxis = list(title = "Air temperature"),
  camera = list(eye = list(x = -1.8, y = 1.2, z = 1))
)

fig6 <- plot_ly(x = Time2_2022, y = Date2_2022, z = ~a4, showscale = FALSE, width = 600, height = 600) %>%
  add_surface(colors = color) %>%
  layout(scene = scene2022)
fig6

## Plot smoothed surface & trend-adjusted residuals using DCSmooth with predetermined bandwidths

## 2017

### Semi-SARMA (1, 1) (1, 1) model
opt_sarma <- set.options(var_model = "sarma_RSS")  # Choose var_model = "sarma_RSS" for separable SARMA model
semi_sarma_M1 <- dcs(a1, dcs_options = opt_sarma, h = c(0.143, 0.165))
surface.dcs(semi_sarma_M1, plot_choice = 1)  # plot_choice = 1: original observations (same as in fig1), 2: smoothed surface, 3: residuals
summary(semi_sarma_M1)
summary(semi_sarma_M1$var_est)

# Plot of smoothed surface in original scale
semi_sarma_M1_sv <- semi_sarma_M1$M  # Extract smoothed values matrix
fig_semi_sarma_M1_sv <- plot_ly(x = Time2_2017, y = Date2_2017, z = ~semi_sarma_M1_sv, showscale = FALSE, width = 600, height = 600)
fig_semi_sarma_M1_sv <- add_surface(fig_semi_sarma_M1_sv, colors = color)
fig_semi_sarma_M1_sv <- layout(fig_semi_sarma_M1_sv, scene = scene2017)
fig_semi_sarma_M1_sv 

# Plot of trend-adjusted residuals in original scale
semi_sarma_M1_rv <- semi_sarma_M1$R  # Extract residual values matrix
fig_semi_sarma_M1_rv <- plot_ly(x = Time2_2017, y = Date2_2017, z = ~semi_sarma_M1_rv, showscale = FALSE, width = 600, height = 600)
fig_semi_sarma_M1_rv <- add_surface(fig_semi_sarma_M1_rv, colors = color)
fig_semi_sarma_M1_rv <- layout(fig_semi_sarma_M1_rv, scene = scene2017)
fig_semi_sarma_M1_rv 

### Semi-SFARIMA (1, d, 1) (1, d, 1) model
opt_sfarima <- set.options(var_model = "sfarima_RSS")  # Choose var_model = "sfarima_RSS" for separable SFARIMA model
semi_sfarima_M1 <- dcs(a1, dcs_options = opt_sfarima, h = c(0.143, 0.165))
surface.dcs(semi_sfarima_M1, plot_choice = 1)  # plot_choice = 1: original observations
summary(semi_sfarima_M1)
summary(semi_sfarima_M1$var_est)

# Plot of smoothed surface in original scale
semi_sfarima_M1_sv <- semi_sfarima_M1$M  # Extract smoothed values matrix
fig_semi_sfarima_M1_sv <- plot_ly(x = Time2_2017, y = Date2_2017, z = ~semi_sfarima_M1_sv, showscale = FALSE, width = 600, height = 600)
fig_semi_sfarima_M1_sv <- add_surface(fig_semi_sfarima_M1_sv, colors = color)
fig_semi_sfarima_M1_sv <- layout(fig_semi_sfarima_M1_sv, scene = scene2017)
fig_semi_sfarima_M1_sv 

# Plot of trend-adjusted residuals in original scale
semi_sfarima_M1_rv <- semi_sfarima_M1$R  # Extract residual values matrix
fig_semi_sfarima_M1_rv <- plot_ly(x = Time2_2017, y = Date2_2017, z = ~semi_sfarima_M1_rv, showscale = FALSE, width = 600, height = 600)
fig_semi_sfarima_M1_rv <- add_surface(fig_semi_sfarima_M1_rv, colors = color)
fig_semi_sfarima_M1_rv <- layout(fig_semi_sfarima_M1_rv, scene = scene2017)
fig_semi_sfarima_M1_rv 

## 2018

### Semi-SARMA (1, 1) (1, 1) model
opt_sarma <- set.options(var_model = "sarma_RSS") 
semi_sarma_M2 <- dcs(a2, dcs_options = opt_sarma, h = c(0.196, 0.187))
surface.dcs(semi_sarma_M2, plot_choice = 1)  # Same as in fig2
summary(semi_sarma_M2)
summary(semi_sarma_M2$var_est)

# Plot of smoothed surface in original scale
semi_sarma_M2_sv <- semi_sarma_M2$M  # Extract smoothed values matrix
fig_semi_sarma_M2_sv <- plot_ly(x = Time2_2018, y = Date2_2018, z = ~semi_sarma_M2_sv, showscale = FALSE, width = 600, height = 600)
fig_semi_sarma_M2_sv <- add_surface(fig_semi_sarma_M2_sv, colors = color)
fig_semi_sarma_M2_sv <- layout(fig_semi_sarma_M2_sv, scene = scene2018)
fig_semi_sarma_M2_sv 

# Plot of residuals in original scale
semi_sarma_M2_rv <- semi_sarma_M2$R  # Extract residual values matrix
fig_semi_sarma_M2_rv <- plot_ly(x = Time2_2018, y = Date2_2018, z = ~semi_sarma_M2_rv, showscale = FALSE, width = 600, height = 600)
fig_semi_sarma_M2_rv <- add_surface(fig_semi_sarma_M2_rv, colors = color)
fig_semi_sarma_M2_rv <- layout(fig_semi_sarma_M2_rv, scene = scene2018)
fig_semi_sarma_M2_rv 

### Semi-SFARIMA (1, d, 1) (1, d, 1) model
opt_sfarima <- set.options(var_model = "sfarima_RSS") 
semi_sfarima_M2 <- dcs(a2, dcs_options = opt_sfarima, h = c(0.126, 0.137))
surface.dcs(semi_sfarima_M2, plot_choice = 1)  
summary(semi_sfarima_M2)
summary(semi_sfarima_M2$var_est)

# Plot of smoothed surface in original scale
semi_sfarima_M2_sv <- semi_sfarima_M2$M  # Extract smoothed values matrix
fig_semi_sfarima_M2_sv <- plot_ly(x = Time2_2018, y = Date2_2018, z = ~semi_sfarima_M2_sv, showscale = FALSE, width = 600, height = 600)
fig_semi_sfarima_M2_sv <- add_surface(fig_semi_sfarima_M2_sv, colors = color)
fig_semi_sfarima_M2_sv <- layout(fig_semi_sfarima_M2_sv, scene = scene2018)
fig_semi_sfarima_M2_sv 

# Plot of trend-residuals in original scale
semi_sfarima_M2_rv <- semi_sfarima_M2$R  # Extract residual values matrix
fig_semi_sfarima_M2_rv <- plot_ly(x = Time2_2018, y = Date2_2018, z = ~semi_sfarima_M2_rv, showscale = FALSE, width = 600, height = 600)
fig_semi_sfarima_M2_rv <- add_surface(fig_semi_sfarima_M2_rv, colors = color)
fig_semi_sfarima_M2_rv <- layout(fig_semi_sfarima_M2_rv, scene = scene2018)
fig_semi_sfarima_M2_rv  

## 2019 

### Semi-SARMA (1, 1) (1, 1) model
opt_sarma = set.options(var_model = "sarma_RSS") 
semi_sarma_M3 = dcs(a3, dcs_options = opt_sarma, h = c(0.1039, 0.0943))
surface.dcs(semi_sarma_M3, plot_choice = 1)  # Note that this figure is the same as in fig3
summary(semi_sarma_M3)
summary(semi_sarma_M3$var_est)

# Plot of smoothed surface in original scale
semi_sarma_M3_sv = semi_sarma_M3$M  
fig_semi_sarma_M3_sv = plot_ly(x = Time2_2019, y = Date2_2019, z = ~semi_sarma_M3_sv, showscale = FALSE, width = 600, height = 600 )
fig_semi_sarma_M3_sv = add_surface(fig_semi_sarma_M3_sv, colors = color)
fig_semi_sarma_M3_sv = layout(fig_semi_sarma_M3_sv, scene = scene2019)
fig_semi_sarma_M3_sv 

# Plot of residuals in original scale
semi_sarma_M3_rv = semi_sarma_M3$R  # Extract the matrix of residual values.
fig_semi_sarma_M3_rv = plot_ly(x = Time2_2019, y = Date2_2019, z = ~semi_sarma_M3_rv, showscale = FALSE, width = 600, height = 600 )  
fig_semi_sarma_M3_rv = add_surface(fig_semi_sarma_M3_rv, colors = color)
fig_semi_sarma_M3_rv = layout(fig_semi_sarma_M3_rv, scene = scene2019)
fig_semi_sarma_M3_rv 

### Semi-SFARIMA (1, d, 1) (1, d, 1) model
opt_sfarima = set.options(var_model = "sfarima_RSS")  
semi_sfarima_M3 = dcs(a3, dcs_options = opt_sfarima, h = c(0.1039, 0.0943))
surface.dcs(semi_sfarima_M3, plot_choice = 1)  
summary(semi_sfarima_M3)
summary(semi_sfarima_M3$var_est)

# Plot of smoothed surface in original scale
semi_sfarima_M3_sv = semi_sfarima_M3$M  
fig_semi_sfarima_M3_sv = plot_ly(x = Time2_2019, y = Date2_2019, z = ~semi_sfarima_M3_sv, showscale = FALSE, width = 600, height = 600)
fig_semi_sfarima_M3_sv = add_surface(fig_semi_sfarima_M3_sv, colors = color)
fig_semi_sfarima_M3_sv = layout(fig_semi_sfarima_M3_sv, scene = scene2019)
fig_semi_sfarima_M3_sv 

# Plot of trend-adjusted residuals in original scale
semi_sfarima_M3_rv = semi_sfarima_M3$R  
fig_semi_sfarima_M3_rv = plot_ly(x = Time2_2019, y = Date2_2019, z = ~semi_sfarima_M3_rv, showscale = FALSE, width = 600, height = 600)  
fig_semi_sfarima_M3_rv = add_surface(fig_semi_sfarima_M3_rv, colors = color)
fig_semi_sfarima_M3_rv = layout(fig_semi_sfarima_M3_rv, scene = scene2019)
fig_semi_sfarima_M3_rv 

## 2020

### Semi-SARMA (1, 1) (1, 1) model
opt_sarma = set.options(var_model = "sarma_RSS") 
semi_sarma_M4 = dcs(a4, dcs_options = opt_sarma, h = c(0.149, 0.17))
surface.dcs(semi_sarma_M4, plot_choice = 1)  
summary(semi_sarma_M4)
summary(semi_sarma_M4$var_est)

# Plot of smoothed surface in original scale
semi_sarma_M4_sv = semi_sarma_M4$M  
fig_semi_sarma_M4_sv = plot_ly(x = Time2_2020, y = Date2_2020, z = ~semi_sarma_M4_sv, showscale = FALSE, width = 600, height = 600 )
fig_semi_sarma_M4_sv = add_surface(fig_semi_sarma_M4_sv, colors = color)
fig_semi_sarma_M4_sv = layout(fig_semi_sarma_M4_sv, scene = scene2020)
fig_semi_sarma_M4_sv 

# Plot of trend-adjusted residuals in original scale
semi_sarma_M4_rv = semi_sarma_M4$R  
fig_semi_sarma_M4_rv = plot_ly(x = Time2_2020, y = Date2_2020, z = ~semi_sarma_M4_rv, showscale = FALSE, width = 600, height = 600 )  
fig_semi_sarma_M4_rv = add_surface(fig_semi_sarma_M4_rv, colors = color)
fig_semi_sarma_M4_rv = layout(fig_semi_sarma_M4_rv, scene = scene2020)
fig_semi_sarma_M4_rv 

### Semi-SFARIMA (1, d, 1) (1, d, 1) model
opt_sfarima = set.options(var_model = "sfarima_RSS")  
semi_sfarima_M4 = dcs(a4, dcs_options = opt_sfarima, h = c(0.149, 0.17))
surface.dcs(semi_sfarima_M4, plot_choice = 1)  
summary(semi_sfarima_M4)
summary(semi_sfarima_M4$var_est)

# Plot of smoothed surface in original scale
semi_sfarima_M4_sv = semi_sfarima_M4$M  
fig_semi_sfarima_M4_sv = plot_ly(x = Time2_2020, y = Date2_2020, z = ~semi_sfarima_M4_sv, showscale = FALSE, width = 600, height = 600)
fig_semi_sfarima_M4_sv = add_surface(fig_semi_sfarima_M4_sv, colors = color)
fig_semi_sfarima_M4_sv = layout(fig_semi_sfarima_M4_sv, scene = scene2020)
fig_semi_sfarima_M4_sv 

# Plot of trend-adjusted residuals in original scale
semi_sfarima_M4_rv = semi_sfarima_M4$R  
fig_semi_sfarima_M4_rv = plot_ly(x = Time2_2020, y = Date2_2020, z = ~semi_sfarima_M4_rv, showscale = FALSE, width = 600, height = 600)  
fig_semi_sfarima_M4_rv = add_surface(fig_semi_sfarima_M4_rv, colors = color)
fig_semi_sfarima_M4_rv = layout(fig_semi_sfarima_M4_rv, scene = scene2020)
fig_semi_sfarima_M4_rv 

## 2021 

### Semi-SARMA (1, 1) (1, 1) model
opt_sarma = set.options(var_model = "sarma_RSS") 
semi_sarma_M5 = dcs(a5, dcs_options = opt_sarma, h = c(0.1039, 0.0943))
surface.dcs(semi_sarma_M5, plot_choice = 1)  # Note that this figure is the same as in fig3
summary(semi_sarma_M5)
summary(semi_sarma_M5$var_est)

# Plot of smoothed surface in original scale
semi_sarma_M5_sv = semi_sarma_M3$M  
fig_semi_sarma_M5_sv = plot_ly(x = Time2_2021, y = Date2_2021, z = ~semi_sarma_M3_sv, showscale = FALSE, width = 600, height = 600 )
fig_semi_sarma_M5_sv = add_surface(fig_semi_sarma_M5_sv, colors = color)
fig_semi_sarma_M5_sv = layout(fig_semi_sarma_M5_sv, scene = scene2021)
fig_semi_sarma_M5_sv 

# Plot of residuals in original scale
semi_sarma_M5_rv = semi_sarma_M5$R  # Extract the matrix of residual values.
fig_semi_sarma_M5_rv = plot_ly(x = Time2_2021, y = Date2_2021, z = ~semi_sarma_M5_rv, showscale = FALSE, width = 600, height = 600 )  
fig_semi_sarma_M5_rv = add_surface(fig_semi_sarma_M5_rv, colors = color)
fig_semi_sarma_M5_rv = layout(fig_semi_sarma_M5_rv, scene = scene2021)
fig_semi_sarma_M5_rv 

### Semi-SFARIMA (1, d, 1) (1, d, 1) model
opt_sfarima = set.options(var_model = "sfarima_RSS")  
semi_sfarima_M5 = dcs(a5, dcs_options = opt_sfarima, h = c(0.1039, 0.0943))
surface.dcs(semi_sfarima_M5, plot_choice = 1)  
summary(semi_sfarima_M5)
summary(semi_sfarima_M5$var_est)

# Plot of smoothed surface in original scale
semi_sfarima_M5_sv = semi_sfarima_M5$M  
fig_semi_sfarima_M5_sv = plot_ly(x = Time2_2021, y = Date2_2021, z = ~semi_sfarima_M5_sv, showscale = FALSE, width = 600, height = 600)
fig_semi_sfarima_M5_sv = add_surface(fig_semi_sfarima_M5_sv, colors = color)
fig_semi_sfarima_M5_sv = layout(fig_semi_sfarima_M5_sv, scene = scene2021)
fig_semi_sfarima_M5_sv 

# Plot of trend-adjusted residuals in original scale
semi_sfarima_M5_rv = semi_sfarima_M3$R  
fig_semi_sfarima_M5_rv = plot_ly(x = Time2_2021, y = Date2_2021, z = ~semi_sfarima_M5_rv, showscale = FALSE, width = 600, height = 600)  
fig_semi_sfarima_M5_rv = add_surface(fig_semi_sfarima_M5_rv, colors = color)
fig_semi_sfarima_M5_rv = layout(fig_semi_sfarima_M5_rv, scene = scene2021)
fig_semi_sfarima_M5_rv 

## 2022

### Semi-SARMA (1, 1) (1, 1) model
opt_sarma = set.options(var_model = "sarma_RSS") 
semi_sarma_M6 = dcs(a6, dcs_options = opt_sarma, h = c(0.149, 0.17))
surface.dcs(semi_sarma_M6, plot_choice = 1)  
summary(semi_sarma_M6)
summary(semi_sarma_M6$var_est)

# Plot of smoothed surface in original scale
semi_sarma_M6_sv = semi_sarma_M6$M  
fig_semi_sarma_M6_sv = plot_ly(x = Time2_2022, y = Date2_2022, z = ~semi_sarma_M6_sv, showscale = FALSE, width = 600, height = 600 )
fig_semi_sarma_M6_sv = add_surface(fig_semi_sarma_M6_sv, colors = color)
fig_semi_sarma_M6_sv = layout(fig_semi_sarma_M6_sv, scene = scene2022)
fig_semi_sarma_M6_sv 

# Plot of trend-adjusted residuals in original scale
semi_sarma_M6_rv = semi_sarma_M6$R  
fig_semi_sarma_M6_rv = plot_ly(x = Time2_2022, y = Date2_2022, z = ~semi_sarma_M6_rv, showscale = FALSE, width = 600, height = 600 )  
fig_semi_sarma_M6_rv = add_surface(fig_semi_sarma_M6_rv, colors = color)
fig_semi_sarma_M6_rv = layout(fig_semi_sarma_M6_rv, scene = scene2022)
fig_semi_sarma_M6_rv 

### Semi-SFARIMA (1, d, 1) (1, d, 1) model
opt_sfarima = set.options(var_model = "sfarima_RSS")  
semi_sfarima_M6 = dcs(a6, dcs_options = opt_sfarima, h = c(0.149, 0.17))
surface.dcs(semi_sfarima_M6, plot_choice = 1)  
summary(semi_sfarima_M6)
summary(semi_sfarima_M6$var_est)

# Plot of smoothed surface in original scale
semi_sfarima_M6_sv = semi_sfarima_M6$M  
fig_semi_sfarima_M6_sv = plot_ly(x = Time2_2022, y = Date2_2022, z = ~semi_sfarima_M6_sv, showscale = FALSE, width = 600, height = 600)
fig_semi_sfarima_M6_sv = add_surface(fig_semi_sfarima_M6_sv, colors = color)
fig_semi_sfarima_M6_sv = layout(fig_semi_sfarima_M6_sv, scene = scene2022)
fig_semi_sfarima_M6_sv 

# Plot of trend-adjusted residuals in original scale
semi_sfarima_M6_rv = semi_sfarima_M6$R  
fig_semi_sfarima_M6_rv = plot_ly(x = Time2_2022, y = Date2_2022, z = ~semi_sfarima_M6_rv, showscale = FALSE, width = 600, height = 600)  
fig_semi_sfarima_M6_rv = add_surface(fig_semi_sfarima_M6_rv, colors = color)
fig_semi_sfarima_M6_rv = layout(fig_semi_sfarima_M6_rv, scene = scene2022)
fig_semi_sfarima_M6_rv 

## Plots of all trend-adjusted residuals together

# Combine all trend-adjusted residuals for semi-sarma models (2014-2019)
rv_semi_sarma_all = round(rbind(semi_sarma_M1_rv, semi_sarma_M2_rv, semi_sarma_M3_rv, semi_sarma_M4_rv, semi_sarma_M5_rv, semi_sarma_M6_rv), 2)

# Plot settings
axx1 = list(title = "Time of day", gridcolor = "lightgray", zerolinecolor = "black", automargin = TRUE)
axy1 = list(title = "Date", gridcolor = "lightgray", tickvals = tick_dates, 
            ticktext = c("2014", "2015", "2016", "2017", "2018", "2019"), zerolinecolor = "black", autorange = "reversed", automargin = TRUE)
axz1 = list(title = "Air temperature", backgroundcolor = "white", gridcolor = "lightgray", showbackground = TRUE, 
            zerolinecolor = "black", automargin = TRUE)
color = c("#444C5C", "#78A5A3", "#E1B16A", "#CE5A57")
scene_6_1 = list(xaxis = axx1, yaxis = axy1, zaxis = axz1,
                 camera = list(eye = list(x = -1.8, y = 1.2, z = 1),
                               projection = list(type = "orthographic")),
                 autosize = FALSE)

# Plot of semi-sarma trend-adjusted residuals for 2014-2019
fig_rv_semi_sarma_all = plot_ly(x = Time2_6, y = Date2_6, z = ~rv_semi_sarma_all, showscale = FALSE, width = 600, height = 600)
fig_rv_semi_sarma_all = add_surface(fig_rv_semi_sarma_all, colors = color)
fig_rv_semi_sarma_all = layout(fig_rv_semi_sarma_all, scene = scene_6_1)
fig_rv_semi_sarma_all

# Combine all trend-adjusted residuals for semi-sfarima models (2010-2013)
rv_semi_sfarima_all = round(rbind(semi_sfarima_M1_rv, semi_sfarima_M2_rv, semi_sfarima_M3_rv, semi_sfarima_M4_rv, semi_sarma_M5_rv, semi_sarma_M6_rv), 2)

# Plot of semi-sfarima trend-adjusted residuals for 2014-2019
fig_rv_semi_sfarima_all = plot_ly(x = Time2_6, y = Date2_6, z = ~rv_semi_sfarima_all, showscale = FALSE, width = 600, height = 600)
fig_rv_semi_sfarima_all = add_surface(fig_rv_semi_sfarima_all, colors = color)
fig_rv_semi_sfarima_all = layout(fig_rv_semi_sfarima_all, scene = scene_6_1)
fig_rv_semi_sfarima_all


# Common axis settings for ACF plots
axx2 = list(title = "Time-of-day lag", automargin = TRUE)
axy2 = list(title = "Day lag", automargin = TRUE)
axz2 = list(title = "ACF", automargin = TRUE)
scene2 = list(xaxis = axx2, yaxis = axy2, zaxis = axz2)

# Spatial ACF for the trend-adjusted residuals of the fitted semi-sarma model 
# 2017
acf_semi_sarma_M1 <- acf2d(semi_sarma_M1_rv, k1 = 180, k2 = 144, plot = "surface")
acf_semi_sarma_M1 = layout(acf_semi_sarma_M1, scene = scene2)
acf_semi_sarma_M1

# 2018
acf_semi_sarma_M2 <- acf2d(semi_sarma_M2_rv, k1 = 180, k2 = 144, plot = "surface")
acf_semi_sarma_M2 = layout(acf_semi_sarma_M2, scene = scene2)
acf_semi_sarma_M2

# 2019
acf_semi_sarma_M3 <- acf2d(semi_sarma_M3_rv, k1 = 180, k2 = 144, plot = "surface")
acf_semi_sarma_M3 = layout(acf_semi_sarma_M3, scene = scene2)
acf_semi_sarma_M3

# 2020
acf_semi_sarma_M4 <- acf2d(semi_sarma_M4_rv, k1 = 180, k2 = 144, plot = "surface")
acf_semi_sarma_M4 = layout(acf_semi_sarma_M4, scene = scene2)
acf_semi_sarma_M4

# 2021
acf_semi_sarma_M5 <- acf2d(semi_sarma_M5_rv, k1 = 180, k2 = 144, plot = "surface")
acf_semi_sarma_M5 = layout(acf_semi_sarma_M5, scene = scene2)
acf_semi_sarma_M5

# 2022
acf_semi_sarma_M6 <- acf2d(semi_sarma_M6_rv, k1 = 180, k2 = 144, plot = "surface")
acf_semi_sarma_M6 = layout(acf_semi_sarma_M6, scene = scene2)
acf_semi_sarma_M6

# 2017 - 2022
acf_semi_sarma_all <- acf2d(rv_semi_sarma_all, k1 = 1096, k2 = 144, plot = "surface")
acf_semi_sarma_all = layout(acf_semi_sarma_all, scene = scene2)
acf_semi_sarma_all

# Spatial ACF for the trend-adjusted residuals of the fitted semi-sfarima model 
# 2017
acf_semi_sfarima_M1 <- acf2d(semi_sfarima_M1_rv, k1 = 180, k2 = 144, plot = "surface")
acf_semi_sfarima_M1 = layout(acf_semi_sfarima_M1, scene = scene2)
acf_semi_sfarima_M1

# 2018
acf_semi_sfarima_M2 <- acf2d(semi_sfarima_M2_rv, k1 = 180, k2 = 144, plot = "surface")
acf_semi_sfarima_M2 = layout(acf_semi_sfarima_M2, scene = scene2)
acf_semi_sfarima_M2

# 2019
acf_semi_sfarima_M3 <- acf2d(semi_sfarima_M3_rv, k1 = 180, k2 = 144, plot = "surface")
acf_semi_sfarima_M3 = layout(acf_semi_sfarima_M3, scene = scene2)
acf_semi_sfarima_M3

# 2020
acf_semi_sfarima_M4 <- acf2d(semi_sfarima_M4_rv, k1 = 180, k2 = 144, plot = "surface")
acf_semi_sfarima_M4 = layout(acf_semi_sfarima_M4, scene = scene2)
acf_semi_sfarima_M4

# 2021
acf_semi_sfarima_M5 <- acf2d(semi_sfarima_M5_rv, k1 = 180, k2 = 144, plot = "surface")
acf_semi_sfarima_M5 = layout(acf_semi_sfarima_M5, scene = scene2)
acf_semi_sfarima_M5

# 2022
acf_semi_sfarima_M6 <- acf2d(semi_sfarima_M6_rv, k1 = 180, k2 = 144, plot = "surface")
acf_semi_sfarima_M6 = layout(acf_semi_sfarima_M6, scene = scene2)
acf_semi_sfarima_M6

# 2017 - 2022
acf_semi_sfarima_all <- acf2d(rv_semi_sfarima_all, k1 = 1096, k2 = 144, plot = "surface")
acf_semi_sfarima_all = layout(acf_semi_sfarima_all, scene = scene2)
acf_semi_sfarima_all


#*********************** Spatial Times Series Models **************************#
# Semi-SARMA (1, 1) (1, 1) (thus a sarma fitted to the trend-adjusted residuals)

#2017
model_sarma1 = sarma.est(semi_sarma_M1_rv, method = "RSS", model_order = list(ar = c(1, 1), ma = c(1, 1)))
model_sarma1$model

#2018
model_sarma2 = sarma.est(semi_sarma_M2_rv, method = "RSS", model_order = list(ar = c(1, 1), ma = c(1, 1)))
model_sarma2$model

#2019
model_sarma3 = sarma.est(semi_sarma_M3_rv, method = "RSS", model_order = list(ar = c(1, 1), ma = c(1, 1)))
model_sarma3$model

#2020
model_sarma4 = sarma.est(semi_sarma_M4_rv, method = "RSS", model_order = list(ar = c(1, 1), ma = c(1, 1)))
model_sarma4$model

#2021
model_sarma5 = sarma.est(semi_sarma_M5_rv, method = "RSS", model_order = list(ar = c(1, 1), ma = c(1, 1)))
model_sarma5$model

#2022
model_sarma6 = sarma.est(semi_sarma_M6_rv, method = "RSS", model_order = list(ar = c(1, 1), ma = c(1, 1)))
model_sarma6$model

#2017-2022
model_sarma = sarma.est(rv_semi_sarma_all, method = "RSS", model_order = list(ar = c(1, 1), ma = c(1, 1)))
model_sarma$model
sarma_rv = model_sarma$innov

# Plot of Semi-SARMA Residuals
color1 = c("red", "orange", "white")

scene_6_3 = list(xaxis = axx1, yaxis = axy1, zaxis = axz1,
                 camera = list(eye = list(x = -1.8, y = 1.2, z = 1),
                               projection = list(type = "orthographic")),
                 autosize = FALSE,
                 aspectmode = "manual", aspectratio = list(x = 1, y = 1, z = 1))

fig_sarma_rv = plot_ly(x = Time2_6, y = Date2_6, z = ~sarma_rv, showscale = FALSE, width = 600, height = 600)
fig_sarma_rv = add_surface(fig_sarma_rv, colors = color1)
fig_sarma_rv = layout(fig_sarma_rv, scene = scene_6_3)
fig_sarma_rv

# Semi-SFARIMA 
#2017
sfarima_model1 = sfarima.est(semi_sfarima_M1_rv, model_order = list(ar = c(1, 1), ma = c(1, 1)))
sfarima_model1$model

#2018
sfarima_model2 = sfarima.est(semi_sfarima_M2_rv, model_order = list(ar = c(1, 1), ma = c(1, 1)))
sfarima_model2$model

#2019
sfarima_model3 = sfarima.est(semi_sfarima_M3_rv, model_order = list(ar = c(1, 1), ma = c(1, 1)))
sfarima_model3$model

#2020
sfarima_model4 = sfarima.est(semi_sfarima_M4_rv, model_order = list(ar = c(1, 1), ma = c(1, 1)))
sfarima_model4$model

#2021
sfarima_model5 = sfarima.est(semi_sfarima_M5_rv, model_order = list(ar = c(1, 1), ma = c(1, 1)))
sfarima_model5$model

#2022
sfarima_model6 = sfarima.est(semi_sfarima_M6_rv, model_order = list(ar = c(1, 1), ma = c(1, 1)))
sfarima_model6$model

#2017-2022
sfarima_model = sfarima.est(rv_semi_sfarima_all, model_order = list(ar = c(1, 1), ma = c(1, 1)))
sfarima_model$model
sfarima_rv = sfarima_model$res


# Plot of SFARIMA Residuals
fig_sfarima_rv = plot_ly(x = Time2_6, y = Date2_6, z = ~sfarima_rv, showscale = FALSE, width = 600, height = 600)
fig_sfarima_rv = add_surface(fig_sfarima_rv, colors = color1)
fig_sfarima_rv = layout(fig_sfarima_rv, scene = scene_6_3)
fig_sfarima_rv


#*******************************End of R Script *******************************#
