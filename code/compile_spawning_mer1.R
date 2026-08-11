
# Load past datasets:
larvae_Y5_spawn <- rio::import(file = paste0(larvae_Y5_wd, "2023 larval data - Angus.xlsx"))
larvae_Y4_spawn <- rio::import(file = paste0(larvae_Y4_wd, "2022 larval data - Angus.xlsx"))
larvae_Y3_dataset <- rio::import_list(file = paste0(larvae_Y3_wd, "Spawning_Temp_Q_V_2003-2021.xlsx")) # contains records from 2003-2021

larvae_Y3_spawn <- larvae_Y3_dataset$`Spawning_Temp_Q_V_2003-2021`
larvae_Y3_spawn <- larvae_Y3_spawn[,1:13] # drop NA columns

# formula for velocity:
# =3*10^(-13)*Q^3 - 8*10^(-9)*Q^2 + 9*10^(-5)*Q + 0.0217

names(larvae_Y5_spawn) %in% names(larvae_Y4_spawn)
names(larvae_Y3_spawn)[!names(larvae_Y3_spawn) %in% names(larvae_Y5_spawn)] # "Site"     "Date"     "Comments" in common

# Flow data delivered as megalitres per day (Q_ML_d)
# Update column names to match with Y3:
names(larvae_Y5_spawn)[names(larvae_Y5_spawn) == "Discharge through net (m3)"] <- "Q_ML_d"
names(larvae_Y5_spawn)[names(larvae_Y5_spawn) == "Water temperature (°C)"] <- "Temp"
names(larvae_Y5_spawn)[names(larvae_Y5_spawn) == "number of golden perch eggs/larvae"] <- "Larvae"
names(larvae_Y5_spawn)[names(larvae_Y5_spawn) == "Net #"] <- "Net"

# sync names between Y4 and Y5
names(larvae_Y4_spawn) <- names(larvae_Y5_spawn)

# Put datasets together:
larvae_list <- list(larvae_Y3_spawn, larvae_Y5_spawn, larvae_Y5_spawn)
spawn_data <- Reduce(function(x,y) merge(x,y, all = TRUE), larvae_list)

# Check sitecodes all match
unique(spawn_data$Site) # Several site names need updating for consisntency with previous datasets
spawn_data$Original_Site <- spawn_data$Site
spawn_data$Site[spawn_data$Site == "Loch Garry Gauge"] <- "Loch Garry"
spawn_data$Site[spawn_data$Site == "McCoys Bridge"] <- "McCoys"
spawn_data$Site[spawn_data$Site %in% c("Shepparton causeway", "Darcy's Track")] <- "Pyke Road" # For site effect - should be checked.

# Creat Site_code based on order upstream
spawn_data$Site_Code <- NA
spawn_data$Site_Code[spawn_data$Site == "Pyke Road"] <- 1
spawn_data$Site_Code[spawn_data$Site == "Loch Garry"] <- 2
spawn_data$Site_Code[spawn_data$Site == "McCoys"] <- 3
spawn_data$Site_Code[spawn_data$Site == "Yambuna"] <- 4

# Check for rows with no flow, temp, net no. or year data
spawn_data[which(is.na(spawn_data$Q_ML_d)),] # 289 rows
spawn_data[which(is.na(spawn_data$Temp)),] # 116 rows
spawn_data[which(is.na(spawn_data$Net)),] # 0 rows
spawn_data[which(is.na(spawn_data$Date)),] # 0 rows

# Remove NAs in flow, larvae and temp:
spawn_data <- spawn_data[!apply(spawn_data[, c("Q_ML_d", "Temp")], 1, function(row) any(is.na(row))),]
spawn_data <- spawn_data[which(!spawn_data$Temp == as.character("NA")),]
# Check for data entered as "NA":
#spawn_data[which(spawn_data$Temp == as.character("NA")),]

# check comments
spawn_comments <- unique(spawn_data$Comments[which(!is.na(spawn_data$Comments))])
# Some comments not bad, others suggest bias or invalid samples
invalid_samples <- spawn_comments[c(2, 3, 4, 5, 6, 8, 11, 13, 14, 15, 16, 17, 18)]
spawn_data <- spawn_data[!spawn_data$Comments %in% invalid_samples, ]

# Repair year
spawn_data$Year <- as.numeric(substr(spawn_data$Date, 1, 4)) - min(as.numeric(substr(spawn_data$Date, 1, 4)) - 1)
spawn_data <- spawn_data[order(spawn_data$Year),] # sort by year

# Clean up NAs with imputable values:
spawn_data$Larvae[is.na(spawn_data$Larvae)] <- 0
for (i in 1:nrow(spawn_data)){
  if (spawn_data$Site[i] == "Loch Garry"){
    spawn_data$V[i] <- 
      3*10^(-13)*spawn_data$Q_ML_d[i]^3 - 8*10^(-9)*spawn_data$Q_ML_d[i]^2 + 9*10^(-5)*spawn_data$Q_ML_d[i] + 0.0217
  }
  if (spawn_data$Site[i] == "McCoys"){
    spawn_data$V[i] <- 
      10^(-13)*spawn_data$Q_ML_d[i]^3 - 4*10^(-9)*spawn_data$Q_ML_d[i]^2 + 6*10^(-5)*spawn_data$Q_ML_d[i] + 0.1084
  }
  if (spawn_data$Site[i] == "Pyke Road"){
    spawn_data$V[i] <- 0.1194*log(spawn_data$Q_ML_d[i]) - 0.5546
  }
  if (spawn_data$Site[i] == "Yambuna"){
    spawn_data$V[i] <- 
      10^(-13)*spawn_data$Q_ML_d[i]^3 - 4*10^(-9)*spawn_data$Q_ML_d[i]^2 + 6*10^(-5)*spawn_data$Q_ML_d[i] + 0.1084
  }
}

plot(spawn_data$V, spawn_data$Vel) # Almost perfect - some strange diffs in Yambuna 2010.

# 5 week antecendent flow

# flow_Y5 <- rio::import(paste0(bank_Y5_wd, "Hydrological_Record_2018-2024.xlsx"))
# flow_Y4 <- read.csv(file = paste0(spawning_wd, "Flow_Fish_2010_2023.csv"), header = TRUE)
# flow_Temp_all <- rio::import(paste0(MER1_Y5_wd, "2009_2024_Q_T.xlsx"))
# streamflow <- flow_Temp_all[flow_Temp_all$Parameter == "Streamflow",]

streamflow <- wmis_env[wmis_env$Parameter == "Streamflow",]
streamflow$Datetime <- substr(streamflow$Datetime, 1, 10)
streamflow <- streamflow[year(streamflow$Datetime) > 2008,]
streamflow$Site_Code <- site_lookup$Site_Code[match(streamflow$`Site ID`, site_lookup$station)]

Q_5wk <- rep(NA, length(spawn_data$Site_Code))
# Qdate <- as.Date(strptime(streamflow$Datetime, format = "%Y/%m/%d")) # Get date for flow data

# for (i in 1:nrow(site_lookup)){
#   site_tmp <- streamflow[streamflow$Site_Code == i,]
#   for (j in 1:nrow(site_tmp)){
#     Q_5wk[site_tmp[j]] <- mean(streamflow[which(as.Date(streamflow$Datetime) >= date_tmp[j] - 35 & 
#                                                  Qdate <= date_tmp[j])])
#   }
# }


antecent_avg <- function(prior_value, # values from prior data
                         prior_dates, # dates from prior data
                         target_date, # dates in current data
                         period = 35) { # The antecedence period
  target_value <- sapply(target_date, function(target_date) {
    start_date <- target_date - period
    mean(prior_value[prior_dates >= start_date & prior_dates <= target_date], na.rm = TRUE)
  })
  return(target_value)
}

spawn_data$Q_5wk <- antecent_avg(streamflow$Value, as.Date(streamflow$Datetime), as.Date(spawn_data$Date))

excel_list[[1]] <- spawn_data

# Write data to file for temporary use
saveRDS(spawn_data, file = "data/spawn_data.RData")

# head(Qcont_raw) # Column 3, 4, 5 ,6: LG, MB, YB, PR
# 
# Qdate <- as.Date(strptime(Qcont_raw$Date, format = "%d/%m/%Y")) # Get date for flow data
# Q_5wk <- rep(NA, length(eggs$Site_Code)) 
# 
# for(i in 1:4) { # Site code 1-4: Pyke, Loch, McCoy, Yambuna
#   site_ind <- which(eggs$Site_Code == i) 
#   date_tmp <- as.Date(strptime(eggs$Date[site_ind], format = "%d/%m/%Y")) 
#   flow_tmp <- Qcont_raw[, c(6, 3, 4, 5)[i]] # Get flow data from column 6,3,4,5 (Pyke, Loch, McCoy, Yambuna) in turn
#   
#   for (j in 1:length(site_ind)) {
#     Q_5wk[site_ind[j]] <- mean(flow_tmp[which(Qdate >= date_tmp[j] - 35 & 
#                                                 Qdate <= date_tmp[j])])
# Calculate Q5wk - the average daily discharge for five weeks prior to the sampling day
#   }
# }
