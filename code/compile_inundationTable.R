### This function prepares inundation period data as a lookup table, given a set of the following inputs:


## Dataframe 1 (survey dataset):

#   sampleUnitID: A vector of unique identifiers for sample units.
#   samplePointName: A vector of names for sample points.
#   SampleDate: A vector of start dates for inundation periods.
#   Elevation_mAHD: A vector of elevation values corresponding to each sample unit ID.

## Dataframe 2 (elevation dataset):

#   samplePointName: A vector of unique identifiers for sample units (matching those in Dataframe 1).
#   Elevation_mAHD: A vector of elevation values corresponding to each sample unit ID.
#   SampleDate: A vector of end dates for inundation periods.

inundationDurationTable <- function(surveyData, elevationData,
                                    
                                    ## Stratum for vegetation data:
                                    stratum = "Soil Cover",
                                    stratum_col = "Stratum",
                                    
                                    ## Survey data arguments:
                                    obsID = "ID",
                                    surveySampleUnitID = "SampleLocUnitID",
                                    surveyTripNumber = "tripNumber",
                                    surveySamplePointName = "samplePointName",
                                    surveySampleDate = "sampleDate",
                                    surveyElevation_mAHD = "Elevation_mAHD",
                                    surveyElevationRecorded = "Elevation",
                                    
                                    ## Elevation data arguments:
                                    elevationSamplePointName = "samplePointName",
                                    elevationElevation_mAHD = "Elevation_mAHD",
                                    elevationSampleDate = "Date"
                                    ){

  # Initialize dataframe to store results:
  # inundationTable <- unique(surveyData[surveyData[[stratum_col]] == stratum, c(surveySampleUnitID, surveySampleDate)])
  inundationTable <- unique(surveyData[, c(surveySampleUnitID, surveySampleDate)])
  
  # Match surveyTripNumber, surveySamplePointName, surveyElevation_mAHD and surveyElevationRecorded columns from surveyData to inundationTable:
  inundationTable <- merge(inundationTable,
                           surveyData[, c(surveySampleUnitID, surveySampleDate, obsID, surveyTripNumber, surveySamplePointName, surveyElevationRecorded, surveyElevation_mAHD)],
                           by = c(surveySampleUnitID, surveySampleDate),
                           all.x = TRUE)
  
  
  # inundationTable <- data.frame(sampleUnitID = unique(surveyData[[surveySampleUnitID]]),
  #                               obsID = surveyData[[obsID]][match(unique(surveyData[[surveySampleUnitID]]), surveyData[[surveySampleUnitID]])],
  #                               TripID = surveyData[[surveyTripNumber]][match(unique(surveyData[[surveySampleUnitID]]), surveyData[[surveySampleUnitID]])],
  #                               samplePointName = surveyData[[surveySamplePointName]][match(unique(surveyData[[surveySampleUnitID]]), surveyData[[surveySampleUnitID]])],
  #                               sampleDate = surveyData[[surveySampleDate]][match(unique(surveyData[[surveySampleUnitID]]), surveyData[[surveySampleUnitID]])],
  #                               surveyElevationRecorded = surveyData[[surveyElevationRecorded]][match(unique(surveyData[[surveySampleUnitID]]), surveyData[[surveySampleUnitID]])],
  #                               Elevation_mAHD = surveyData[[surveyElevation_mAHD]][match(unique(surveyData[[surveySampleUnitID]]), surveyData[[surveySampleUnitID]])]
  #                               )
  
  # inundationTable <- na.omit(inundationTable)
  
  # Check for duplicates in sampleUnitID and sampleDate, and choose the most recent occurrence (highest obsID):
  dup_check <- inundationTable[duplicated(inundationTable[,c(surveySampleUnitID, surveySampleDate)]) | duplicated(inundationTable[,c(surveySampleUnitID, surveySampleDate)], fromLast = TRUE), ]
  if (nrow(dup_check) > 0){
    warning(paste0("Duplicates found in sampleUnitID and sampleDate combination. Keeping most recent occurrence based on obsID. Number of duplicates: ", nrow(dup_check)))
    inundationTable <- inundationTable[order(inundationTable[[obsID]], decreasing = TRUE), ] # Order by obsID descending
    inundationTable <- inundationTable[!duplicated(inundationTable[,c(surveySampleUnitID, surveySampleDate)]), ] # Keep first occurrence (highest obsID)
  }
  
  # Rename columns for easier reference:
  colnames(inundationTable)[colnames(inundationTable) == surveySampleUnitID] <- "sampleUnitID"
  colnames(inundationTable)[colnames(inundationTable) == surveySamplePointName] <- "samplePointName"
  colnames(inundationTable)[colnames(inundationTable) == surveySampleDate] <- "sampleDate"
  colnames(inundationTable)[colnames(inundationTable) == surveyElevation_mAHD] <- "Elevation_mAHD"
  colnames(inundationTable)[colnames(inundationTable) == surveyElevationRecorded] <- "surveyElevationRecorded"
  colnames(inundationTable)[colnames(inundationTable) == surveyTripNumber] <- "TripID"
  colnames(inundationTable)[colnames(inundationTable) == obsID] <- "obsID"
  
  
  # Determine if the survey point was inundated at the time of survey:
  inundationTable$Inundated <- inundationTable$surveyElevationRecorded - inundationTable$Elevation_mAHD >= 0.25
  inundationTable$DurationDry <- NA
  inundationTable$QualityDurationDry <- NA
  inundationTable$WaterDepth <- inundationTable$surveyElevationRecorded - inundationTable$Elevation_mAHD
  inundationTable$WaterDepth[inundationTable$WaterDepth < 0] <- 0
  inundationTable$QualityDepth <- 2
  # Currently buggy - will fix later
  # inundationTable$MaxDepthPrev <- NA
  # inundationTable$QualityMaxDepthPrev <- NA
  
  # Loop through each unique sampleUnitID in the survey dataset to calculate period since last inundation (i.e., when):
  # Also determine the maximum depth during this period too:
  for (i in 1:nrow(inundationTable)){
    if (inundationTable$Inundated[i] == TRUE | is.na(inundationTable$Inundated[i])){
      inundationTable$DurationDry[i] <- 0
    } else {
      # Subset elevation data for the current sample point:
      elevationSubset <- elevationData[elevationData[[elevationSamplePointName]] == inundationTable$samplePointName[i] &
                                       elevationData[[elevationSampleDate]] <= inundationTable$sampleDate[i], ]

      # Order by date descending to find the most recent inundation:
      elevationSubset <- elevationSubset[order(elevationSubset[[elevationSampleDate]], decreasing = TRUE), ]

      # Find the most recent date where elevation indicates inundation:
      inundationDates <- elevationSubset[[elevationSampleDate]][(elevationSubset[[elevationElevation_mAHD]] - inundationTable$Elevation_mAHD[i]) >= 0.25]

      if (length(inundationDates) == 0){
        inundationTable$DurationDry[i] <- NA # No prior inundation found
      } else {
        lastInundationDate <- inundationDates[1]
        inundationTable$DurationDry[i] <- abs(as.numeric(difftime(inundationTable$sampleDate[i], lastInundationDate, units = "days")))
        inundationTable$QualityDurationDry[i] <- 2 # High quality
      }
      
      # Max WaterDepth during the previous inundation period (MaxDepthPrev):
      
      # # Find all inundation dates prior to the last inundation date:
      # if (length(inundationDates) == 0){ # No prior inundation found
      #   inundationTable$MaxDepthPrev[i] <- NA
      #   inundationTable$QualityMaxDepthPrev[i] <- 0
      # } else {
      #   # Subset elevation data between last inundation date and survey date:
      #   maxDepths <- elevationSubset[[elevationElevation_mAHD]] - inundationTable$Elevation_mAHD[i] # Calculate depths
      #   maxDepths <- maxDepths[(elevationSubset[[elevationSampleDate]] < inundationTable$sampleDate[i]) & # Before survey date
      #                          (elevationSubset[[elevationSampleDate]] >= lastInundationDate)] # After last inundation date
      #   inundationTable$MaxDepthPrev[i] <- max(maxDepths, na.rm = TRUE) # Get maximum depth
      #   inundationTable$QualityMaxDepthPrev[i] <- 2 # High quality
      # }
    }
    # Max WaterDepth during the previous inundation period (MaxDepthPrev) if the current period IS inundated:
  #   if (inundationTable$Inundated[i] == TRUE){
  #     # Find all inundation dates prior to the survey date:
  #     elevationSubset_all <- elevationData[elevationData[[elevationSamplePointName]] == inundationTable$samplePointName[i] &
  #                                          elevationData[[elevationSampleDate]] < inundationTable$sampleDate[i], ]
  #     maxDepths_all <- elevationSubset_all[[elevationElevation_mAHD]] - inundationTable$Elevation_mAHD[i] # Calculate depths
  #     maxDepths_all <- maxDepths_all[(elevationSubset_all[[elevationSampleDate]] < inundationTable$sampleDate[i])] # Before survey date
  #     inundationTable$MaxDepthPrev[i] <- max(maxDepths_all, na.rm = TRUE) # Get maximum depth
  #     inundationTable$QualityMaxDepthPrev[i] <- 2 # High quality
  # }
  }
  return(inundationTable)
}


### Arrange Vegetation variables:


# The following function extracts the vegetation community cover data for a specific stratum (e.g., "Soil Cover") from a larger dataset, and arranges it from long to wide format
getVegCommunityCoverData <- function(data,
                                     sampleDate = "sampleDate", 
                                     stratum_col = "Stratum", 
                                     stratum_group = "SpeciesName", 
                                     SoilCover = "Soil Cover", 
                                     SoilMoisture = "Moisture",
                                     CanopyCover = "Overstorey",
                                     cover = "PercentCover", 
                                     SampleUnitID = "SampleLocUnitID"){
  
  # Subset data for soil cover stratum
  veg_cover_data <- data[data[[stratum_col]] == SoilCover, c(sampleDate, SampleUnitID, stratum_group, cover)]
  veg_cover_data <- tidyr::pivot_wider(veg_cover_data,
                                       names_from = stratum_group,
                                       values_from = cover,
                                       values_fill = NA)
  
  # Subset data for overstorey stratum:
  veg_canopy_data <- data[data[[stratum_col]] == CanopyCover, c(sampleDate, SampleUnitID, stratum_group, cover)]
  veg_canopy_data <- tidyr::pivot_wider(veg_canopy_data,
                                       names_from = stratum_group,
                                       values_from = cover,
                                       values_fill = NA)

  # Collapse overstorey data into a single column (CanopyCover) by summing across all species:
  veg_canopy_data$CanopyCover <- rowSums(veg_canopy_data[, !(colnames(veg_canopy_data) %in% c(SampleUnitID, sampleDate))], na.rm = TRUE)
  veg_canopy_data <- veg_canopy_data[, c(SampleUnitID, sampleDate, "CanopyCover")]
  colnames(veg_canopy_data) <- c(SampleUnitID, sampleDate, "CanopyCover")
  
  # Prepare soil moisture column
  veg_soil_moisture <- data[data[[stratum_col]] == SoilMoisture, c(SampleUnitID, sampleDate, stratum_group)]
  colnames(veg_soil_moisture) <- c(SampleUnitID, sampleDate, "SoilMoisture")
  
  # Merge soil moisture data into veg cover data
  veg_cover_data <- merge(veg_cover_data, veg_soil_moisture, 
                          by = c(SampleUnitID, sampleDate), 
                          all.x = TRUE)
  
  # Merge canopy cover data into veg cover data
  veg_cover_data <- merge(veg_cover_data, veg_canopy_data, 
                          by = c(SampleUnitID, sampleDate), 
                          all.x = TRUE)
  
  return(veg_cover_data)
  
}

# For species abundance data, the function extracts species abundance data from the 'Groundlayer' stratum and arranges it from long to wide format
getVegSpeciesAbundanceData <- function(data, 
                                       sampleDate = "sampleDate", 
                                       stratum = "Stratum",
                                       target_stratum = "Groundlayer",
                                       speciesName = "SpeciesName", 
                                       abundance = "PercentCover", 
                                       SampleUnitID = "SampleLocUnitID"){
  
  veg_abundance_data <- data[data[[stratum]] == target_stratum, c(SampleUnitID, sampleDate, stratum, speciesName, abundance)]
  return(veg_abundance_data)
}
