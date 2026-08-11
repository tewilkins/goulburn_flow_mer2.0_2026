### --- Load metabolism data

### Looking at 4 sites only:

# -- Murchison / Day Road (405200)
# -- Loch Garry (405276)
# -- McCoy's Bridge (405232) 
# -- Shepparton Golf Course (405271)

### Other sites:

# -- Broken Creek / Orrvale (404222)
# -- Broken River / Gowangardie (404224)
# -- Arcadia Downs (405246)
# -- Trawool (405201)

sites_table <- data.frame(
  SiteCode = c("AD", "BR", "BC", "LG", "MC", "MU", "SH", "TW"),
  Site = c("Arcadia Downs", "Broken River", "Broken Creek", "Loch Garry", 
           "McCoy's Bridge", "Murchison", "Shepparton GC", "Trawool"),
  ID = c(405246, 404224, 404222, 405276, 405232, 405200, 405271, 405201))


MER1_Y5_wd <- "/Users/tewilkins/Library/CloudStorage/OneDrive-SharedLibraries-TheUniversityofMelbourne/Goulburn Flow MER - Documents/MER 1.0 (2019-24)/Year 5 - 2023-24/2023-24 data/"

# Temporary Y4 directory from Seema's files:
# mbol_Y4_wd <- "/Users/tewilkins/Library/CloudStorage/OneDrive-SharedLibraries-TheUniversityofMelbourne/Goulburn Flow MER - Documents/MER 1.0 (2019-24)/Year 5 - 2023-24/Seema's data files 2022-23/Metabolism/MG - Metabolism data 2022-23/"
# metabolism_Y4 <- read.csv(file = paste0(mbol_Y4_wd, "Metabolism_2016-23_GoulburnLight.csv"), header = T, sep = ",")
# metabolism_Y4$Date <- as.Date(metabolism_Y4$Date_act, format = "%d/%m/%Y")

# Do it right this time
mbol_Y2_wd <- "/Users/tewilkins/Library/CloudStorage/OneDrive-SharedLibraries-TheUniversityofMelbourne/Goulburn Flow MER - Documents/MER 1.0 (2019-24)/Year 2 - 2020-21/Metabolism/Input Files/"
mbol_Y3_wd <- "/Users/tewilkins/Library/CloudStorage/OneDrive-SharedLibraries-TheUniversityofMelbourne/Goulburn Flow MER - Documents/MER 1.0 (2019-24)/Year 3 - 2021-22/Metabolism/Input Files/"
mbol_Y4_wd <- "/Users/tewilkins/Library/CloudStorage/OneDrive-SharedLibraries-TheUniversityofMelbourne/Goulburn Flow MER - Documents/MER 1.0 (2019-24)/Year 4 - 2022-23/2022-23 data/MG - Metabolism data 2022-23/"
mbol_Y5_wd <- "/Users/tewilkins/Library/CloudStorage/OneDrive-SharedLibraries-TheUniversityofMelbourne/Goulburn Flow MER - Documents/MER 1.0 (2019-24)/Year 5 - 2023-24/2023-24 data/MG - Metabolism/"

### Flow-MER 1.0 Year 2 metabolism data:

# Importing metabolism data for Year 2:
mbol_Y2_sheets <- rio::import_list(paste0(mbol_Y2_wd, "Goulburn MER Year 2 BASE Results from all 5 sites.xlsx"))
light_Y2 <- rio::import(paste0(mbol_Y2_wd, "Goulburn MER Year 2 Total Light, Mean Temperature and DO for all sites.xlsx"), sheet = "Total Light")
temp_Y2 <- rio::import(paste0(mbol_Y2_wd, "Goulburn MER Year 2 Total Light, Mean Temperature and DO for all sites.xlsx"), sheet = "Combined Temp")

# Fix site names:
names(mbol_Y2_sheets) <- c("Arcadia Downs", "Loch Garry", "McCoy's Bridge", "Murchison", "Shepparton GC")

for (i in 1:length(mbol_Y2_sheets)){
  mbol_Y2_sheets[[i]] <- mbol_Y2_sheets[[i]][c(
    "Date", "GPP.mean", "GPP.sd", "ER.mean", "ER.sd", "K.mean", "K.sd", "R2", "Acceptable for Analysis")]
  mbol_Y2_sheets[[i]]$Site <- names(mbol_Y2_sheets)[i]
  mbol_Y2_sheets[[i]]$SiteCode <- sites_table$SiteCode[match(mbol_Y2_sheets[[i]]$Site, sites_table$Site)]
  mbol_Y2_sheets[[i]]$Light <- light_Y2$`Total Light`[match(mbol_Y2_sheets[[i]]$Date, light_Y2$Date)]
  mbol_Y2_sheets[[i]]$Temp <- temp_Y2[,names(temp_Y2) == names(mbol_Y2_sheets)[i]][match(mbol_Y2_sheets[[i]]$Date, temp_Y2$Date)]
}

metabolism_Y2 <- do.call(rbind, mbol_Y2_sheets)


### Flow-MER 1.0 Year 3 metabolism data:
mbol_Y3_sheets <- rio::import_list(paste0(mbol_Y3_wd, "BASE_results MER Year 3 All 5 sites May 21 to Apr 22 for Xue June 2022.xlsx"))
light_Y3 <- rio::import(paste0(mbol_Y3_wd, "Year 3 All sites mean daily temp and DO plus total light.xlsx"), sheet = "Total Daily Light")
temp_Y3 <- rio::import(paste0(mbol_Y3_wd, "Year 3 All sites mean daily temp and DO plus total light.xlsx"), sheet = "Mean Daily Temp")

# Fix site names:
names(mbol_Y3_sheets) <- c("Arcadia Downs", "Loch Garry", "McCoy's Bridge", "Murchison", "Shepparton GC")

for (i in 1:length(mbol_Y3_sheets)){
  mbol_Y3_sheets[[i]] <- mbol_Y3_sheets[[i]][c(
    "Date", "GPP.mean", "GPP.sd", "ER.mean", "ER.sd", "K.mean", "K.sd", "R2", "Acceptable for Analysis")]
  mbol_Y3_sheets[[i]]$Site <- names(mbol_Y3_sheets)[i]
  mbol_Y3_sheets[[i]]$SiteCode <- c("AD", "LG", "MC", "MU", "SH")[i]
  mbol_Y3_sheets[[i]]$Light <- light_Y3$`All Sites`[match(mbol_Y3_sheets[[i]]$Date, light_Y3$Date)]
  mbol_Y3_sheets[[i]]$Temp <- temp_Y3[,names(temp_Y3) == names(mbol_Y3_sheets)[i]][match(mbol_Y3_sheets[[i]]$Date, temp_Y3$Date)]
}

metabolism_Y3 <- do.call(rbind, mbol_Y3_sheets)


### Flow-MER 1.0 Year 4 metabolism data:
mbol_Y4_sheets <- rio::import_list(paste0(mbol_Y4_wd, "BASE_results Yr 4 all sites 1 May 2022 to 1 May 2023 for Melb Uni.xlsx"))
light_Y4 <- rio::import(paste0(mbol_Y4_wd, "Year 4 All sites mean daily temp and DO plus total light for Melb Uni.xlsx"), sheet = "Total Daily Light")
temp_Y4 <- rio::import(paste0(mbol_Y4_wd, "Year 4 All sites mean daily temp and DO plus total light for Melb Uni.xlsx"), sheet = "Mean Daily Temp")

names(mbol_Y4_sheets) # "Arcadia Downs" "Loch Garry"    "McCoys Bridge" "Murchison"     "Shepp GC"
names(mbol_Y4_sheets) <- c("Arcadia Downs", "Loch Garry", "McCoy's Bridge", "Murchison", "Shepparton GC")

for (i in 1:length(mbol_Y4_sheets)){
  mbol_Y4_sheets[[i]] <- mbol_Y4_sheets[[i]][c(
    "Date", "GPP.mean", "GPP.sd", "ER.mean", "ER.sd", "K.mean", "K.sd", "R2", "Acceptable Fit")]
  mbol_Y4_sheets[[i]]$Site <- names(mbol_Y4_sheets)[i]
  mbol_Y4_sheets[[i]]$SiteCode <- c("AD", "LG", "MC", "MU", "SH")[i]
  mbol_Y4_sheets[[i]]$Light <- light_Y4$`All Sites`[match(mbol_Y4_sheets[[i]]$Date, light_Y4$Date)]
  mbol_Y4_sheets[[i]]$Temp <- temp_Y4[,names(temp_Y4) == names(mbol_Y4_sheets)[i]][match(mbol_Y4_sheets[[i]]$Date, temp_Y4$Date)]
}

metabolism_Y4 <- do.call(rbind, mbol_Y4_sheets)


### Flow-MER 1.0 Year 5 metabolism data:
mbol_Y5_sheets <- rio::import_list(paste0(mbol_Y5_wd, "BASE Results Year 5 all sites for reporting.xlsx"))
mbol_Y5 <- mbol_Y5_sheets$`BASE_results ALL 010523 to 0101`
mbol_Y5 <- mbol_Y5[c("File", "Date", "GPP.mean", "GPP.sd", "ER.mean", "ER.sd", "K.mean", "K.sd", "R2", "Acceptable Fit")]
mbol_Y5 <- na.omit(mbol_Y5)
light_Y5 <- rio::import(paste0(mbol_Y5_wd, "Year 5 All sites mean daily temp and DO plus total light.xlsx"), sheet = "Total Daily Light")
temp_Y5 <- rio::import(paste0(mbol_Y5_wd, "Year 5 All sites mean daily temp and DO plus total light.xlsx"), sheet = "Mean Daily Temp")

# Fix site names:
mbol_Y5$SiteCode <- NA
mbol_Y5$SiteCode[mbol_Y5$File == "Broken Creek 010523 - 010124.csv"] <- "BC"
mbol_Y5$SiteCode[mbol_Y5$File == "Broken River 010523 - 010124.csv"] <- "BR"
mbol_Y5$SiteCode[mbol_Y5$File == "Loch Garry 010523 - 010124.csv"] <- "LG"
mbol_Y5$SiteCode[mbol_Y5$File == "McCoys Bridge 010523 - 010124.csv"] <- "MC"
mbol_Y5$SiteCode[mbol_Y5$File == "Murchison 010523 - 010124.csv"] <- "MU"
mbol_Y5$SiteCode[mbol_Y5$File == "Shepp GC 010523 - 010124.csv"] <- "SH"
mbol_Y5$SiteCode[mbol_Y5$File == "Trawool 010523 - 010124.csv"] <- "TW"
mbol_Y5$Site <- sites_table$Site[match(mbol_Y5$SiteCode, sites_table$SiteCode)]

mbol_Y5$Light <- light_Y5$`All Sites`[match(mbol_Y5$Date, light_Y5$Date)]
mbol_Y5$Temp <- NA

for (col in colnames(temp_Y5)){
  if (col != "Date"){
    mbol_Y5$Temp[mbol_Y5$Site == col] <- temp_Y5[,col][match(mbol_Y5$Date, temp_Y5$Date)]
  }
}

### Hydrology data (requires read_xslb for binary excel file)
MER2_Y6_wd <- "/Users/tewilkins/Library/CloudStorage/OneDrive-SharedLibraries-TheUniversityofMelbourne/Goulburn Flow MER - Documents/MER 2.0 (2024-29)/Data/Year 6 - 2024-25/2024-25 data/"
full_hydrology_data_v21 <- readxlsb::read_xlsb(path = paste0(MER2_Y6_wd, "Hydrology Data_v21.xlsb"),
                                                     sheet = "Flow Data")

# Selecting columns from excel file:
flow_cols <- c(1, 5, 9, 13, 18, 22, 23, 30, 34)
flow_names <- c("Date", "SH", "MC", "MR", "LG", "MU", "DT", "BC", "BR")

hydrology_data_v21 <- full_hydrology_data_v21[,flow_cols]
names(hydrology_data_v21) <- flow_names

# cleaning:
hydrology_data_v21 <- na.omit(hydrology_data_v21)
hydrology_data_v21 <- hydrology_data_v21[!hydrology_data_v21$Date < as.Date("2015-07-01"),]

# change character data to numeric:
for (col in flow_names){
  if (col != "Date"){
    class(hydrology_data_v21[,col]) <- "numeric"
  }
}
# Introduced some NAs...
hydrology_data_v21 <- na.omit(hydrology_data_v21)

## Checking with metabolism sheet:
# flow_mbol_v20 <- readxlsb::read_xlsb(path = paste0(MER1_Y5_wd, "Hydrology Data_v20.xlsb"),
#                                      sheet = "Metabolism",
#                                      range = "Metabolism!A7:E3568",
#                                      col_names = TRUE)
# 
# colnames(flow_mbol_v20) <- c("Date", "MR", "LG", "MC", "DT")
# 
# murch_comp <- merge(hydrology_data_v21[,c("Date", "SW")], flow_mbol_v20[,c("Date", "MR")], by = "Date")
# DT_comp <- merge(hydrology_data_v21[,c("Date", "DT")], flow_mbol_v20[,c("Date", "DT")], by = "Date")
# Seems okay to proceed

### E-flow data:
# eflows_v21 <- readxlsb::read_xlsb(path = paste0(MER2_Y6_wd, "Hydrology Data_v21.xlsb"),
#                                   sheet = "Environmental Flow series",
#                                   range = "Environmental Flow series!A6:G4755",
#                                   col_names = TRUE)
# 
# colnames(eflows_v21) <- c("Date", "MC", "LG", "DT", "MR", "SH", "MU")
# 
# # change character data to numeric:
# for (col in colnames(eflows_v21)){
#   if (col != "Date"){
#     class(eflows_v21[,col]) <- "numeric"
#   }
# }
# 
# eflows_v21[is.na(eflows_v21)] <- 0
# eflows_v21 <- eflows_v21[eflows_v21$Date %in% hydrology_data_v21$Date, ]

metabolism_Y5 <- mbol_Y5[,c("Date", "SiteCode", "Site", "GPP.mean", "GPP.sd", "ER.mean", "ER.sd", "K.mean", "K.sd", "R2", "Acceptable Fit", "Light", "Temp")]

metabolism_list <- list(
  metabolism_Y2 = metabolism_Y2,
  metabolism_Y3 = metabolism_Y3,
  metabolism_Y4 = metabolism_Y4,
  metabolism_Y5 = metabolism_Y5
)

# Fix acceptable for analysis column (should be called Acceptable Fit):
for (i in 1:length(metabolism_list)){
  colnames(metabolism_list[[i]])[colnames(metabolism_list[[i]]) == "Acceptable for Analysis"] <- "Acceptable Fit"
}

metabolism_mer1 <- do.call(rbind, metabolism_list)

### Daily total W/m2 given by Light_W * 9e-05
metabolism_mer1$Light_W <- metabolism_mer1$Light * 9e-05

# Remove rows with acceptable fit == "No":
metabolism_mer1 <- metabolism_mer1[metabolism_mer1$`Acceptable Fit` == "Yes",]

### Putting metabolism datasets together
# Adding sitecode and selecting only 4 sites:

# Adding flow data:
metabolism_mer1$flow <- NA
# metabolism_mer1$e_flow <- NA
metabolism_mer1$Date <- as.Date(metabolism_mer1$Date)

for (i in 2:ncol(hydrology_data_v21)){
  site_iter <- which(metabolism_mer1$SiteCode %in% colnames(hydrology_data_v21)[i])
  metabolism_mer1$flow[site_iter] <- 
    hydrology_data_v21[,colnames(hydrology_data_v21)[i]][match(metabolism_mer1$Date[site_iter], hydrology_data_v21$Date)]
}

# remove all data objects other than metabolism_mer1:
rm(metabolism_Y2, metabolism_Y3, metabolism_Y4, metabolism_Y5, 
   mbol_Y2_sheets, mbol_Y3_sheets, mbol_Y4_sheets, mbol_Y5_sheets, 
   light_Y2, light_Y3, light_Y4, light_Y5, temp_Y2, temp_Y3, temp_Y4, temp_Y5,
   full_hydrology_data_v21, hydrology_data_v21, metabolism_list, mbol_Y5, site_iter, flow_cols, flow_names, col)

# Remove row names:
rownames(metabolism_mer1) <- NULL

metabolism_mer1 <- metabolism_mer1[,c("Date", "Site", "SiteCode", 
                                      "GPP.mean", "GPP.sd", "ER.mean", "ER.sd", "K.mean", "K.sd", 
                                      "Acceptable Fit", "R2",
                                      "Light", "Light_W", "Temp", "flow")]

# Save the final dataset:
# saveRDS(metabolism_mer1, file = ("data/metabolism_mer1.rds"))


