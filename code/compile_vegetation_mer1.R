### --- Loads Flow MER 1.0 vegetation data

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

source("code/filepaths_mer1.R")


# Load datasets:
veg_Y5_data <- rio::import_list(file = paste0(veg_Y5_wd, "GOULB_Groundlayer_Veg_Data_Summary_2014-24_UoM_km.xlsx"))

UoM_AllSpecies <- veg_Y5_data$UoM_AllSpecies
names(UoM_AllSpecies)

# Check columns with duplicate names

duped_cols <- names(UoM_AllSpecies)[grep("...*[0-9]", names(UoM_AllSpecies))]
duped_colnames <- gsub("*[\\.0-9]", "", duped_cols)
duped_colnos <- as.numeric(gsub("*[^0-9]", "", duped_cols))
dupe_check <- rep(0, times = length(unique(duped_colnames)))

for (i in 1:length(dupe_check)){
  cols <- duped_colnos[duped_colnames == unique(duped_colnames)[i]]
  
  if (all(na.omit(UoM_AllSpecies[,cols[1]]) == na.omit(UoM_AllSpecies[,cols[2]]))){
    dupe_check[i] <- 1
  }
}

# Data is duplicate in these columns, so no further cleaning required!

### Preparing environmental data
# Check elevation data:

UoM_AllSpecies[which(UoM_AllSpecies$Elevation_lookup != UoM_AllSpecies$Elevation_Updated),c("sampleDate...3","Elevation_lookup", "Elevation_Updated")]

which(is.na(UoM_AllSpecies$Elevation_lookup))
which(is.na(UoM_AllSpecies$Elevation_Updated))
UoM_AllSpecies <- UoM_AllSpecies[-which(is.na(UoM_AllSpecies$Elevation_Updated)),]

# Check for any character entries in elevation data:
UoM_AllSpecies$Elevation_Updated[grep("*[^0-9\\.]", UoM_AllSpecies$Elevation_Updated)]
# [1] ">95.5"   ">95.5"   "≥98.291" "102.??"  ">95.5"   ">95.5"   "102.??"  "102.??"  ">95.5"   ">95.5"   "102.??"
# Can't verify the accuracy of these readings - remove for now.
UoM_AllSpecies <- UoM_AllSpecies[-grep("*[^0-9\\.]", UoM_AllSpecies$Elevation_Updated),]


### Cleaning environmental data ###

# create subset of the environmental data columns:
veg_datablock <- UoM_AllSpecies[,c(1:12, 213, 214)] # These are columns that contain only non-biota data and aren't duplicated
names(veg_datablock) <- gsub("*[\\.0-9]", "", names(veg_datablock))

# Rename site names
veg_datablock$samplePointName[veg_datablock$samplePointName == "Loch Garry Gauge"] <- "Loch Garry"
veg_datablock$samplePointName[veg_datablock$samplePointName == "McCoys Bridge"] <- "McCoys"
veg_datablock$samplePointName[veg_datablock$samplePointName %in% c("Darcys Track", "Darcys' Track")] <- "Pyke Road"

# Add columns with site, date and inundation information
veg_datablock$Site_Code <- site_lookup$Site_Code[match(veg_datablock$samplePointName, site_lookup$Site)]
veg_datablock$station <- site_lookup$station[match(veg_datablock$Site_Code, site_lookup$Site_Code)]
veg_datablock$days_inund <- NA
veg_datablock$sampleDate <- as.Date(veg_datablock$sampleDate)

### Inundation period calculation
SWL <- wmis_env[wmis_env$Parameter == "Stream Water Level",]
SWL$Datetime <- as.Date(substr(SWL$Datetime, 1, 10)) # consistent date format to vegetation dataset
SWL <- SWL[year(SWL$Datetime) > 2008,] # Subset large historical dataset
SWL$Site_Code <- site_lookup$Site_Code[match(SWL$`Site ID`, site_lookup$station)] # Add sitecodes to SWL dataset
SWL$Elevation <- SWL$Value + site_lookup$zero_gauge[match(SWL$`Site ID`, site_lookup$station)] # Correct the elevation based on each station zero gauge

# Calculate inundation days:
for (i in 1:nrow(veg_datablock)){
  SWLind <- which(SWL$Datetime >= veg_datablock$sampleDate[i] - 365 & # Get days in the year preceding
                    SWL$Datetime < veg_datablock$sampleDate[i] &      # Get days up to the observed date
                    SWL$Site_Code == veg_datablock$Site_Code[i])      # Check that the site matches the SWL gauge
  
  # 0.25 = 25cm threshold
  veg_datablock$days_inund[i] <- sum((SWL$Elevation[SWLind] - 
                                        as.numeric(veg_datablock$Elevation_Updated[i])) > 0.25)
}

# Remove observations with >250 days inundated:
veg_250_i <- which(veg_datablock$days_inund < 250)

veg_datablock <- veg_datablock[veg_250_i,]

### Intervalley water transfer period
SWL_IVT <- SWL[month(SWL$Datetime) %in% c(12,1,2),] # Subset SWL dataset to December, January and Febuary
veg_IVT_i <- which(month(veg_datablock$sampleDate) %in% c(3,4))
veg_IVT_datablock <- veg_datablock[veg_IVT_i,]

# Calculate IVT inundation days:
for (i in 1:nrow(veg_IVT_datablock)){
  SWLind <- which(SWL_IVT$Datetime >= veg_IVT_datablock$sampleDate[i] - 365 & # Get days in the year preceding
                    SWL_IVT$Datetime < veg_IVT_datablock$sampleDate[i] &      # Get days up to the observed date
                    SWL_IVT$Site_Code == veg_IVT_datablock$Site_Code[i])      # Check that the site matches the SWL gauge
  
  # 0.25 = 25cm threshold
  veg_IVT_datablock$days_inund[i] <- sum((SWL_IVT$Elevation[SWLind] - 
                                            as.numeric(veg_IVT_datablock$Elevation_Updated[i])) > 0.25)
}

### Cleaning biota dataset ###

# Subset columns with vegetation abundance cover:
veg_biota <- UoM_AllSpecies[veg_250_i, 13:202]
species_presence <- apply(veg_biota, 2, FUN = sum) # Find which plants aren't in the study
veg_present <- names(species_presence[species_presence > 0]) # drop plants not in study
veg_present <- veg_present[!veg_present %in% c("NO PLANTS", "Unknown")] # drop the NO PLANTS column, maybe others later
veg_biota_present <- veg_biota[, names(veg_biota) %in% veg_present]
veg_biota_present_IVT <- veg_biota_present[veg_IVT_i,]

# Create a lookup table for species traits:
GroundlayerVegALL <- veg_Y5_data$GroundlayerVegALL

# Check for consistency between species names and lookup names:
# veg_present[!veg_present %in% GroundlayerVegALL$Trim_speciesName] # all accounted for in this column
veg_lookup <- unique(GroundlayerVegALL[,c("Trim_speciesName", "LifeForm", "InundType", "ORIGIN_FULL")])
veg_lookup$sp_no <- match(veg_lookup$Trim_speciesName, veg_present)
veg_lookup <- na.omit(veg_lookup)

### Assembling the final clean datasets:
veg_data <- cbind(veg_datablock, veg_biota_present) # 365 day indunantion
veg_IVT_data <- cbind(veg_IVT_datablock, veg_biota_present_IVT) # IVT inundantion

# Write data to file for temporary use
saveRDS(veg_data, file = "data/veg_data.RData")
saveRDS(veg_IVT_data, file = "data/veg_IVT_data.RData")
saveRDS(veg_lookup, file = "data/veg_lookup.RData")