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
# runs of exceedance days separated by at most gap_tolerance clean days are
# merged into one event. duration_days counts the exceedance days in the event
# (bridged clean days are not counted); calendar_span counts all days from
# first to last exceedance day, and completeness = duration_days / calendar_span.
#
# Fixed 2026-12-12: the earlier version bridged gaps with a centred rolling max
# (frollmax, n = gap_tolerance + 1), which also flagged the clean day before
# every run as "above". Every event was dilated by one day (a single exceedance
# day was reported as a 2-day event) and gaps were not bridged as intended.
# Events are now built from the exceedance days directly.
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
  
  dt <- dt[!is.na(pm25) & pm25 > threshold]

  # New event when the gap to the previous exceedance day in the same
  # municipality exceeds gap_tolerance clean days (gap in dates > tol + 1).
  dt[, gap := as.integer(date - shift(date)), by = muni]
  dt[, event_id := cumsum(is.na(gap) | gap > gap_tolerance + 1L), by = muni]

  events <- dt[, .(
    start_date = min(date),
    end_date = max(date),
    duration_days = .N,  # exceedance days in the event (bridged days excluded)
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