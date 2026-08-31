# =============================================================================
# PROJECT: Spatial Risk Mapping of Foot-and-Mouth Disease (FMD) in Livestock
#          Punjab & Sindh Provinces, Pakistan

# =============================================================================
# ANALYSES COVERED:
#   1. Spatial Interpolation  — IDW on district-level incidence rates
#   2. Hot-Spot Analysis      — Getis-Ord Gi* on livestock density clusters
#   3. Buffer Mapping         — 30 km buffers around outbreak points vs.
#                               veterinary facility coverage gaps
# =============================================================================


# ── 0. INSTALL & LOAD PACKAGES ───────────────────────────────────────────────


# required_packages <- c(
#   "sf",        # vector spatial data (read, manipulate, write shapefiles)
#   "terra",     # raster data & IDW interpolation surface
#   "spdep",     # spatial weights, Moran's I, Getis-Ord Gi*
#   "gstat",     # geostatistical interpolation (IDW, Kriging)
#   "tmap",      # publication-quality thematic maps
#   "dplyr",     # data wrangling
#   "ggplot2",   # supplementary plots
#   "viridis",   # color palettes (colorblind-safe)
#   "sp",        # legacy spatial class (required by gstat)
#   "geodata",   # download GADM data directly in R
#   "tmaptools", # tmap helper utilities
#   "RColorBrewer"
# )
# 
# # # Uncomment to install:
# install.packages(required_packages)

lapply(required_packages, library, character.only = TRUE)

# Set tmap to plot mode (use "view" for interactive leaflet maps)
tmap_mode("plot")


# ── 1. LOAD GADM DISTRICT BOUNDARIES ─────────────────────────────────────────
# geodata::gadm() downloads directly from GADM and caches locally.
# level = 2 → district level for Pakistan
# If geodata is unavailable, manually download gadm41_PAK_2.shp from
# https://gadm.org/download_country.html and use sf::st_read() instead.

message("Downloading Pakistan GADM district boundaries (level 2)...")

pak_districts <- geodata::gadm(
  country = "PAK",
  level   = 2,           # 0=country, 1=province, 2=district
  path    = tempdir()    # cache in temp folder; change to your working dir
) |>
  sf::st_as_sf()         # convert SpatVector → sf object

# Keep only Punjab and Sindh provinces for focused analysis
target_provinces <- c("Punjab", "Sindh")

study_area <- pak_districts |>
  dplyr::filter(NAME_1 %in% target_provinces)

message(paste("Districts loaded:", nrow(study_area)))

# Quick sanity check plot
plot(sf::st_geometry(study_area), main = "Study Area: Punjab & Sindh Districts")


# ── 2. SIMULATE FMD OUTBREAK DATA ────────────────────────────────────────────
# In a real project, replace this section with data from:
#   - WAHIS portal: https://wahis.woah.org
#   - FAO EMPRES-i: https://empres-i.apps.fao.org
#   - Pakistan DLS (Department of Livestock Services) reports
#
# Here we simulate realistic outbreak scenarios based on known FMD
# epidemiology in Pakistan (higher burden in central Punjab & northern Sindh).

set.seed(42)  # reproducibility

# ── 2a. District-level incidence rate (outbreaks per 1000 livestock units) ──
n_districts <- nrow(study_area)

# Simulate incidence: Punjab districts get moderate-high rates,
# Sindh districts get low-moderate (reflecting literature patterns)
study_area <- study_area |>
  dplyr::mutate(
    province        = NAME_1,
    district_name   = NAME_2,

    # Livestock population (thousands of heads) — simulated from PBS ranges
    livestock_pop   = dplyr::case_when(
      NAME_1 == "Punjab" ~ round(runif(n_districts, 800,  3500)),
      NAME_1 == "Sindh"  ~ round(runif(n_districts, 400,  2000)),
      TRUE               ~ round(runif(n_districts, 200,  1000))
    ),

    # FMD outbreak count per district (2018–2023 period)
    outbreak_count  = dplyr::case_when(
      NAME_1 == "Punjab" ~ rpois(n_districts, lambda = 6),
      NAME_1 == "Sindh"  ~ rpois(n_districts, lambda = 3),
      TRUE               ~ rpois(n_districts, lambda = 2)
    ),

    # Incidence rate = outbreaks per 1000 livestock units
    incidence_rate  = round((outbreak_count / livestock_pop) * 1000, 4),

    # Vaccination coverage (%) — inverse proxy to risk
    vacc_coverage   = dplyr::case_when(
      NAME_1 == "Punjab" ~ round(runif(n_districts, 40, 85)),
      NAME_1 == "Sindh"  ~ round(runif(n_districts, 20, 65)),
      TRUE               ~ round(runif(n_districts, 15, 55))
    )
  )

# ── 2b. Point-level outbreak locations (georeferenced events) ────────────────
# Simulate 80 individual outbreak point events within the study area bounding box

study_bbox  <- sf::st_bbox(study_area)

outbreak_pts <- data.frame(
  outbreak_id   = 1:80,
  longitude     = runif(80, study_bbox["xmin"], study_bbox["xmax"]),
  latitude      = runif(80, study_bbox["ymin"], study_bbox["ymax"]),
  year          = sample(2018:2023, 80, replace = TRUE),
  fmd_serotype  = sample(c("O", "A", "Asia-1"), 80,
                          replace = TRUE, prob = c(0.6, 0.25, 0.15)),
  animal_losses = rpois(80, lambda = 35)
) |>
  sf::st_as_sf(coords = c("longitude", "latitude"), crs = 4326)

# Clip outbreak points to study area boundary only
outbreak_pts <- outbreak_pts[
  sf::st_within(outbreak_pts, sf::st_union(study_area), sparse = FALSE)[, 1], ]

message(paste("Outbreak points within study area:", nrow(outbreak_pts)))

# ── 2c. Simulated veterinary facility locations ──────────────────────────────
vet_facilities <- data.frame(
  facility_id   = 1:40,
  name          = paste("Vet Facility", 1:40),
  longitude     = runif(40, study_bbox["xmin"], study_bbox["xmax"]),
  latitude      = runif(40, study_bbox["ymin"], study_bbox["ymax"]),
  facility_type = sample(c("District Hospital", "Tehsil Clinic", "Mobile Unit"),
                          40, replace = TRUE, prob = c(0.2, 0.5, 0.3))
) |>
  sf::st_as_sf(coords = c("longitude", "latitude"), crs = 4326)

vet_facilities <- vet_facilities[
  sf::st_within(vet_facilities, sf::st_union(study_area), sparse = FALSE)[, 1], ]


# ── 3. SPATIAL INTERPOLATION (IDW) ───────────────────────────────────────────
# Inverse Distance Weighting on district centroid incidence rates
# Produces a continuous risk surface across the study area

message("Running IDW spatial interpolation...")

# Extract district centroids as interpolation input points
centroids <- sf::st_centroid(study_area)
centroids_sp <- sf::as_Spatial(centroids)   # sp class required by gstat

# Create prediction grid over the study area
study_area_sp <- sf::as_Spatial(sf::st_union(study_area))

# Build a regular grid of prediction points (500 x 500 resolution)
bbox_coords <- sf::st_bbox(study_area)
grid_points <- expand.grid(
  x = seq(bbox_coords["xmin"], bbox_coords["xmax"], length.out = 150),
  y = seq(bbox_coords["ymin"], bbox_coords["ymax"], length.out = 150)
)

sp::coordinates(grid_points) <- ~x + y
sp::proj4string(grid_points) <- sp::CRS("+proj=longlat +datum=WGS84")
sp::gridded(grid_points) <- TRUE

# Run IDW interpolation (idp = inverse distance power; 2 is standard)
idw_result <- gstat::idw(
  formula  = incidence_rate ~ 1,
  locations = centroids_sp,
  newdata  = grid_points,
  idp      = 2             # power parameter; higher = more local influence
)

# Convert to raster and mask to study area
idw_raster <- terra::rast(idw_result["var1.pred"])
terra::crs(idw_raster) <- "EPSG:4326"

study_vect  <- terra::vect(sf::st_union(study_area))
idw_masked  <- terra::mask(idw_raster, study_vect)

message("IDW interpolation complete.")


# ── 4. HOT-SPOT ANALYSIS (GETIS-ORD Gi*) ────────────────────────────────────
# Identifies statistically significant spatial clusters of HIGH and LOW
# incidence rates at the district level.
# Gi* > +1.96 (p<0.05) = hot spot (high-value cluster)
# Gi* < -1.96 (p<0.05) = cold spot (low-value cluster)

message("Running Getis-Ord Gi* hot-spot analysis...")

# Build spatial weights matrix using Queen contiguity
# (districts sharing a border or vertex are neighbours)
nb_queen    <- spdep::poly2nb(study_area, queen = TRUE)
nb_weights  <- spdep::nb2listw(nb_queen,
                                style    = "W",       # row-standardised
                                zero.policy = TRUE)   # handle islands

# Compute local Gi* statistic
gi_star <- spdep::localG(
  x        = study_area$incidence_rate,
  listw    = nb_weights,
  zero.policy = TRUE
)

# Append Gi* scores and significance classification to district data
study_area <- study_area |>
  dplyr::mutate(
    gi_star_score = as.numeric(gi_star),
    hotspot_class = dplyr::case_when(
      gi_star_score >  2.58 ~ "Hot Spot (99%)",
      gi_star_score >  1.96 ~ "Hot Spot (95%)",
      gi_star_score >  1.65 ~ "Hot Spot (90%)",
      gi_star_score < -2.58 ~ "Cold Spot (99%)",
      gi_star_score < -1.96 ~ "Cold Spot (95%)",
      gi_star_score < -1.65 ~ "Cold Spot (90%)",
      TRUE                  ~ "Not Significant"
    ),
    hotspot_class = factor(hotspot_class, levels = c(
      "Hot Spot (99%)", "Hot Spot (95%)", "Hot Spot (90%)",
      "Not Significant",
      "Cold Spot (90%)", "Cold Spot (95%)", "Cold Spot (99%)"
    ))
  )

# Global Moran's I — overall spatial autocorrelation test
moran_test <- spdep::moran.test(
  study_area$incidence_rate,
  nb_weights,
  zero.policy = TRUE
)
message(paste0(
  "Global Moran's I = ", round(moran_test$estimate["Moran I statistic"], 4),
  " | p-value = ",       round(moran_test$p.value, 4)
))


# ── 5. BUFFER MAPPING ────────────────────────────────────────────────────────
# Create 30 km service buffers around veterinary facilities
# Overlay with outbreak points to identify underserved outbreak locations

message("Creating buffer maps...")

# Project to UTM Zone 42N (EPSG:32642) for accurate metre-based buffering
crs_utm <- 32642

study_area_utm    <- sf::st_transform(study_area,    crs_utm)
outbreak_pts_utm  <- sf::st_transform(outbreak_pts,  crs_utm)
vet_facilities_utm <- sf::st_transform(vet_facilities, crs_utm)

# Create 30 km buffers around each veterinary facility
vet_buffers <- sf::st_buffer(vet_facilities_utm, dist = 30000)  # 30,000 metres

# Union all buffers into one coverage polygon
vet_coverage <- sf::st_union(vet_buffers)

# Identify outbreak points OUTSIDE veterinary coverage (gap points)
covered    <- sf::st_within(outbreak_pts_utm, vet_coverage, sparse = FALSE)[, 1]
gap_points <- outbreak_pts_utm[!covered, ]
covered_points <- outbreak_pts_utm[covered, ]

message(paste0(
  nrow(gap_points), " of ", nrow(outbreak_pts_utm),
  " outbreak points fall outside 30km veterinary coverage."
))

# Transform back to WGS84 for mapping
vet_buffers_wgs    <- sf::st_transform(vet_buffers,    4326)
vet_coverage_wgs   <- sf::st_transform(vet_coverage,   4326)
gap_points_wgs     <- sf::st_transform(gap_points,     4326)
covered_pts_wgs    <- sf::st_transform(covered_points, 4326)

# ── 6. MAP OUTPUTS ───────────────────────────────────────────────────────────
# All three maps saved as high-resolution PNG files

# ── Map 1: IDW Interpolation Surface ────────────────────────────────────────
message("Rendering Map 1: IDW Interpolation Surface...")

# Convert masked raster to stars object for tmap compatibility
idw_stars <- stars::st_as_stars(idw_masked)

map1 <- tm_shape(idw_stars) +
  tm_raster(
    col         = "var1.pred",
    palette     = "-RdYlGn",       # red = high risk, green = low risk
    title       = "FMD Incidence Rate\n(per 1,000 LU)",
    style       = "quantile",
    n           = 7
  ) +
  tm_shape(study_area) +
  tm_borders(col = "grey40", lwd = 0.5) +
  tm_shape(outbreak_pts) +
  tm_dots(col = "black", size = 0.08, alpha = 0.6,
          title = "Outbreak Points") +
  tm_layout(
    main.title          = "FMD Spatial Interpolation — Punjab & Sindh (2018–2023)",
    main.title.size     = 0.95,
    main.title.fontface = "bold",
    legend.outside      = TRUE,
    frame               = TRUE
  ) +
  tm_compass(position = c("left", "bottom"), size = 1.5) +
  # tm_scale_bar(position = c("left", "bottom"), text.size = 0.6) +
  tm_credits("Data: GADM | Outbreaks: Simulated\nIDW Power = 2",
             position = c("right", "bottom"), size = 0.55)

tmap::tmap_save(map1, "map1_idw_interpolation.png",
                width = 3000, height = 2400, dpi = 300)
message("Map 1 saved.")


# ── Map 2: Hot-Spot Analysis (Getis-Ord Gi*) ────────────────────────────────
message("Rendering Map 2: Hot-Spot Analysis...")

hotspot_palette <- c(
  "Hot Spot (99%)"  = "#d73027",
  "Hot Spot (95%)"  = "#f46d43",
  "Hot Spot (90%)"  = "#fdae61",
  "Not Significant" = "#ffffbf",
  "Cold Spot (90%)" = "#abd9e9",
  "Cold Spot (95%)" = "#74add1",
  "Cold Spot (99%)" = "#313695"
)

map2 <- tm_shape(study_area) +
  tm_fill(
    col     = "hotspot_class",
    palette = hotspot_palette,
    title   = "Gi* Classification"
  ) +
  tm_borders(col = "white", lwd = 0.4) +
  tm_shape(outbreak_pts) +
  tm_dots(col = "black", size = 0.07, alpha = 0.5) +
  tm_layout(
    main.title          = "FMD Hot-Spot Analysis — Getis-Ord Gi* (Punjab & Sindh)",
    main.title.size     = 0.95,
    main.title.fontface = "bold",
    legend.outside      = TRUE,
    frame               = TRUE
  ) +
  tm_compass(position = c("left", "bottom"), size = 1.5) +
  # tm_scale_bar(position = c("left", "bottom"), text.size = 0.6) +
  tm_credits(
    paste0("Global Moran's I = ",
           round(moran_test$estimate["Moran I statistic"], 3),
           " (p = ", round(moran_test$p.value, 3), ")"),
    position = c("right", "bottom"), size = 0.55
  )

tmap::tmap_save(map2, "map2_hotspot_analysis.png",
                width = 3000, height = 2400, dpi = 300)
message("Map 2 saved.")


# ── Map 3: Buffer Mapping — Veterinary Coverage Gaps ─────────────────────────
message("Rendering Map 3: Buffer / Coverage Gap Map...")

map3 <- tm_shape(study_area) +
  tm_fill(col = "#f5f0e8", alpha = 0.8) +
  tm_borders(col = "grey50", lwd = 0.5) +

  # Vet facility 30km service buffers (semi-transparent)
  tm_shape(vet_buffers_wgs) +
  tm_fill(col = "#2ca25f", alpha = 0.20) +
  tm_borders(col = "#2ca25f", lwd = 0.6) +

  # Outbreak points: covered vs gap
  tm_shape(covered_pts_wgs) +
  tm_dots(col = "#2166ac", size = 0.12, alpha = 0.8,
          title = "Outbreaks (Covered)") +
  tm_shape(gap_points_wgs) +
  tm_dots(col = "#d6604d", size = 0.18, shape = 24, alpha = 0.9,
          title = "Outbreaks (Gap — No Vet Coverage)") +

  # Vet facility locations
  tm_shape(vet_facilities) +
  tm_dots(col = "#1a9641", size = 0.15, shape = 17,
          title = "Veterinary Facilities") +

  tm_add_legend(
    type    = "fill",
    labels  = c("30km Service Buffer"),
    col     = c("#2ca25f"),
    alpha   = 0.3
  ) +
  tm_layout(
    main.title          = "Veterinary Service Coverage Gaps — FMD Outbreak Points",
    main.title.size     = 0.90,
    main.title.fontface = "bold",
    legend.outside      = TRUE,
    frame               = TRUE
  ) +
  tm_compass(position = c("left", "bottom"), size = 1.5) +
  # tm_scale_bar(position = c("left", "bottom"), text.size = 0.6) +
  tm_credits(
    paste0(nrow(gap_points_wgs), " outbreak events outside 30km vet coverage"),
    position = c("right", "bottom"), size = 0.6
  )

tmap::tmap_save(map3, "map3_buffer_coverage_gaps.png",
                width = 3000, height = 2400, dpi = 300)
message("Map 3 saved.")


# ── 7. SUMMARY STATISTICS TABLE ──────────────────────────────────────────────

summary_stats <- study_area |>
  sf::st_drop_geometry() |>
  dplyr::group_by(province) |>
  dplyr::summarise(
    n_districts        = dplyr::n(),
    total_livestock    = sum(livestock_pop, na.rm = TRUE),
    total_outbreaks    = sum(outbreak_count, na.rm = TRUE),
    mean_incidence     = round(mean(incidence_rate, na.rm = TRUE), 4),
    max_incidence      = round(max(incidence_rate, na.rm = TRUE), 4),
    mean_vacc_coverage = round(mean(vacc_coverage, na.rm = TRUE), 1),
    hotspots_99pct     = sum(hotspot_class == "Hot Spot (99%)", na.rm = TRUE),
    hotspots_95pct     = sum(hotspot_class == "Hot Spot (95%)", na.rm = TRUE)
  )

print(summary_stats)

# Export summary as CSV
write.csv(summary_stats, "fmd_summary_statistics.csv", row.names = FALSE)

coverage_summary <- data.frame(
  total_outbreaks          = nrow(outbreak_pts_utm),
  outbreaks_covered        = sum(covered),
  outbreaks_in_gap         = nrow(gap_points),
  coverage_pct             = round(sum(covered) / nrow(outbreak_pts_utm) * 100, 1),
  vet_facilities_total     = nrow(vet_facilities_utm)
)

print(coverage_summary)
write.csv(coverage_summary, "fmd_coverage_summary.csv", row.names = FALSE)


# ── 8. EXPORT SPATIAL DATA (OPTIONAL) ────────────────────────────────────────
# Uncomment to export shapefiles for use in QGIS or ArcGIS

# sf::st_write(study_area,        "output_districts_with_stats.shp", append = FALSE)
# sf::st_write(outbreak_pts,      "output_outbreak_points.shp",      append = FALSE)
# sf::st_write(vet_facilities,    "output_vet_facilities.shp",       append = FALSE)
# sf::st_write(vet_buffers_wgs,   "output_vet_buffers_30km.shp",     append = FALSE)
# terra::writeRaster(idw_masked,  "output_idw_surface.tif",          overwrite = TRUE)


# ── END OF SCRIPT ─────────────────────────────────────────────────────────────
message("
=== ANALYSIS COMPLETE ===
Outputs generated:
  map1_idw_interpolation.png
  map2_hotspot_analysis.png
  map3_buffer_coverage_gaps.png
  fmd_summary_statistics.csv
  fmd_coverage_summary.csv
=========================")

