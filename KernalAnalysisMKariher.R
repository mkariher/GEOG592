# Set working directory (so all file paths are relative to this folder)
setwd("C:/Users/mkari/OneDrive/Documents/UNC GIS Certificate Program/GEOG/GEOG592/FinalProject")

# Check for required packages
if (!requireNamespace("sf", quietly = TRUE)) stop("Package 'sf' is required but not installed.")
if (!requireNamespace("spatstat.geom", quietly = TRUE)) stop("Package 'spatstat.geom' is required but not installed.")
if (!requireNamespace("spatstat.explore", quietly = TRUE)) stop("Package 'spatstat.explore' is required but not installed.")
if (!requireNamespace("terra", quietly = TRUE)) stop("Package 'terra' is required but not installed.")

library(sf)
library(spatstat.geom)
library(spatstat.explore)
library(terra)

kernel_analysis_police <- function(
    csv_path      = "filtered_crash_data.csv",
    chapelhill_shp = "Corporate_Limits.shp",
    x_col         = "Longitude",
    y_col         = "Latitude",
    bandwidth     = 300,  # meters -- try small to get more hotspots
    cell_size     = 100,  # meters -- finer grid gives more detail
    crs_longlat   = 4326,
    crs_projected = 2264
) {
  # Load the crash data
  df <- read.csv(csv_path)
  # Remove rows where Street is exactly "XX"
  df <- df[df$Street != "XX", ]
  # Remove rows with missing coordinates
  df <- df[!is.na(df[[x_col]]) & !is.na(df[[y_col]]), ]
  # Turn crash data into spatial points
  pts_sf <- st_as_sf(df, coords = c(x_col, y_col), crs = crs_longlat)
  # Read Chapel Hill boundary
  chapelhill <- st_read(chapelhill_shp, quiet = TRUE)
  if (is.na(st_crs(chapelhill))) stop("Corporate_Limits shapefile has no CRS.")
  chapelhill <- st_make_valid(chapelhill)
  # Match CRS if needed
  chapelhill_ll <- if (!is.na(st_crs(chapelhill)$epsg) && st_crs(chapelhill)$epsg != crs_longlat) {
    st_transform(chapelhill, crs_longlat)
  } else {
    chapelhill
  }
  # Keep only crashes inside the boundary
  pts_sf_clip <- st_intersection(pts_sf, chapelhill_ll)
  if (nrow(pts_sf_clip) == 0) stop("No crash points fall inside the boundary after clipping.")
  # Switch everything to meters
  pts_proj        <- st_transform(pts_sf_clip, crs_projected)
  chapelhill_proj <- st_transform(chapelhill_ll, crs_projected)
  # Use the town outline as the KDE "window"
  chapelhill_win <- as.owin(st_union(chapelhill_proj))
  # Point pattern for spatstat
  coords  <- st_coordinates(pts_proj)
  ppp_obj <- spatstat.geom::ppp(x = coords[, 1], y = coords[, 2], window = chapelhill_win)
  # Run the kernel density estimate
  kde <- spatstat.explore::density.ppp(
    ppp_obj,
    sigma = bandwidth,
    eps   = cell_size,
    at    = "pixels",
    edge  = TRUE
  )
  # Convert to raster
  r <- terra::rast(kde)
  terra::crs(r) <- terra::crs(pts_proj)
  r
}

# Run the analysis and write output
r_kde <- kernel_analysis_police()
terra::writeRaster(r_kde, "chapel_hill_crash_kde.tif", overwrite = TRUE)