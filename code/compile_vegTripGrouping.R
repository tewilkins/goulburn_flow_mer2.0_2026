### This function groups vegetable trips by trip number and summarizes the total weight of vegetables per trip.

#   TripID: Unique identifier for each vegetation survey trip
#   startDate: Date: 01-Jan-1900 or after
#   endDate: Date: 01-Jan-1900 or after
#   totalPlotsSampled: Whole number: 0 or greater
#   totalTransectsSampled: Whole number: 0 or greater

getVegTripGrouping <- function(data, TripID = "tripNumber", 
                            sampleDate = "sampleDate",
                            SampleID = "SampleLocUnitID", 
                            TransectID = "TransectID") {
  
  # We're only interested in these columns for grouping
  data_unique <- unique(data[, c(TripID, sampleDate, SampleID, TransectID)]) # remove duplicate rows
  print(paste0("Number of rows for trip grouping: ", nrow(data_unique)))
        
  # Get unique samples and transects
  samples <- unique(data_unique[,c(TripID, SampleID)])
  print(paste0("Number of samples: ", nrow(samples)))
  transects <- unique(data_unique[,c(TripID, TransectID)])
  print(paste0("Number of transects: ", nrow(transects)))
  
  # Get unique trip numbers
  TripID_list <- unique(data_unique[[TripID]])
  print(paste0("Number of trips: ", length(TripID_list)))
  
  # Create an empty lists frame to store grouped data
  startDate_list <- rep(NA, times = length(TripID_list))
  endDate_list <- rep(NA, times = length(TripID_list))
  
  print("Calculating start and end dates for each trip...")
  for (i in 1:length(TripID_list)) {
    trip_data <- data_unique[data_unique[[TripID]] == TripID_list[i], ]
    startDate_list[i] <- as.Date(min(trip_data[[sampleDate]]))
    endDate_list[i] <- as.Date(max(trip_data[[sampleDate]]))
  }
  
  SampleID_tab <- table(samples[[TripID]], samples[[SampleID]])
  TransectID_tab <- table(transects[[TripID]], transects[[TransectID]])
  
  grouped_data <- data.frame(
    TripID = TripID_list,
    startDate = as.Date(startDate_list, origin = "1970-01-01"),
    endDate = as.Date(endDate_list, origin = "1970-01-01"),
    totalPlotsSampled = rowSums(SampleID_tab),
    totalTransectsSampled = rowSums(TransectID_tab)
  )
  
  return(grouped_data)
}
