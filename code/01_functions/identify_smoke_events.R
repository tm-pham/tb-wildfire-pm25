# ============================================================================ #
# Project: TB air pollution
# Author: Thi Mui Pham
# Date: Dec 2025
# FUNCTION
# Title: Identify Smoke Events
# ---------------------------------------------------------------------------- #
# Description: Identifies discrete smoke or pollution events from daily PM2.5 
# time series data. An event is defined as a period where PM2.5 concentrations 
# exceed a specified threshold for a minimum number of days, with optional 
# tolerance for brief gaps below the threshold.

# The function processes each municipality independently. When gap_tolerance > 0, 
# brief dips below the threshold are bridged using a rolling maximum, allowing 
# events interrupted by one or a few clean days to be treated as continuous. 
# This metric helps distinguish solid events from those with intermittent 
# exceedances.
# ============================================================================ #

identify_smoke_events <- function(dt, 
                                  pm_col = "pm25",
                                  date_col = "date",
                                  municip_col = "municipality_code",
                                  threshold = 35,
                                  min_duration = 2,
                                  gap_tolerance = 0) {
  library(data.table)
  if (!is.data.table(dt)) dt <- as.data.table(dt)
  
  dt <- copy(dt)
  setnames(dt, c(pm_col, date_col, municip_col), c("pm25", "date", "muni"))
  setorder(dt, muni, date)
  
  dt[, above := pm25 > threshold]
  
  if (gap_tolerance > 0) {
    dt[, above := frollmax(above, n = gap_tolerance + 1, align = "center", fill = 0) > 0, 
       by = muni]
  }
  
  dt[, event_start := above & !shift(above, fill = FALSE), by = muni]
  dt[, event_id := cumsum(event_start), by = muni]
  
  events <- dt[above == TRUE, .(
    start_date = min(date),
    end_date = max(date),
    duration_days = .N,  # Changed: actual observed days above threshold
    peak_pm25 = max(pm25, na.rm = TRUE),
    mean_pm25 = mean(pm25, na.rm = TRUE)
  ), by = .(muni, event_id)]
  
  events[, calendar_span := as.integer(end_date - start_date) + 1L]
  events[, completeness := duration_days / calendar_span]
  
  events <- events[duration_days >= min_duration]
  events[, event_id := NULL]
  setnames(events, "muni", municip_col)
  
  return(events)
}