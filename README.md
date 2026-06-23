# Spatial Risk Mapping of Foot-and-Mouth Disease (FMD) in Livestock
## Punjab & Sindh Provinces, Pakistan

---

## Overview

This project implements a spatial epidemiology workflow for **Foot-and-Mouth Disease (FMD)** risk mapping across the **Punjab and Sindh provinces of Pakistan**. It integrates three complementary spatial analysis techniques — **Inverse Distance Weighting (IDW) interpolation**, **Getis-Ord Gi\* hot-spot analysis**, and **veterinary service buffer mapping** — to identify geographic concentrations of disease risk and locate underserved outbreak areas lacking nearby veterinary coverage.

The analysis is built entirely in **R** and produces high-resolution thematic maps suitable for policy briefs, academic publications, and livestock disease control planning.

---

## Background

Foot-and-Mouth Disease is one of the most economically devastating transboundary animal diseases, affecting cloven-hoofed livestock (cattle, buffalo, sheep, goats, pigs). Pakistan ranks among the countries with the highest FMD endemicity in South Asia. Understanding **where** outbreaks cluster, how risk propagates across districts, and whether affected livestock are within reach of veterinary services is critical for targeted vaccination and containment strategies.

This project focuses on **Punjab** (high livestock density, moderate-high reporting) and **Sindh** (lower coverage, higher vulnerability gaps) to generate actionable spatial intelligence for provincial livestock departments.

---

## Objectives

1. **Interpolate district-level FMD incidence rates** into a continuous spatial risk surface.
2. **Detect statistically significant hot-spots and cold-spots** of FMD outbreaks using spatial autocorrelation statistics.
3. **Map veterinary service coverage gaps** by buffering facility locations and overlaying outbreak events to identify underserved areas.

---

## Methodology

### 1. Study Area & Data Preparation

- Administrative boundaries are sourced from **GADM** (Global Administrative Areas) at **level 2 (district level)** for Pakistan, filtered to Punjab and Sindh.
- District centroids are extracted for use as interpolation input points.
- Coordinate Reference System (CRS): **WGS84 (EPSG:4326)** for mapping; **UTM Zone 42N (EPSG:32642)** for metric buffer operations.

### 2. Simulated FMD Outbreak Data

Because real-time outbreak data is not publicly available in a ready-to-use geospatial format, this project includes a **realistic simulation module** based on published FMD epidemiology in Pakistan:

- **District-level attributes**: livestock population (thousands of heads), outbreak count (2018–2023), incidence rate (outbreaks per 1,000 livestock units), and vaccination coverage (%).
- **Point-level outbreak events**: 80 simulated georeferenced outbreak events with serotype (O, A, Asia-1), year, and estimated animal losses.
- **Veterinary facilities**: 40 simulated facility locations (District Hospitals, Tehsil Clinics, Mobile Units).

**To use real data**, replace Section 2 of the script with data from:
- [WAHIS (WOAH)](https://wahis.woah.org)
- [FAO EMPRES-i](https://empres-i.apps.fao.org)
- [Pakistan Department of Livestock Services](https://dls.gop.pk)

### 3. Spatial Interpolation — IDW

**Inverse Distance Weighting (IDW)** is applied to district centroids, using incidence rate as the target variable and a power parameter (`idp = 2`) to estimate values at unsampled grid locations. The resulting continuous risk surface reveals finer-scale patterns of FMD burden between administrative boundaries.

### 4. Hot-Spot Analysis — Getis-Ord Gi\*

A **Queen-contiguity spatial weights matrix** is constructed, and the **local Getis-Ord Gi\*** statistic is computed for each district. Classifications at the 90%, 95%, and 99% confidence levels distinguish hot-spots (clusters of high incidence), cold-spots (clusters of low incidence), and non-significant areas.

**Global Moran's I** is reported as a companion statistic to quantify overall spatial autocorrelation in the dataset.

### 5. Buffer Mapping — Veterinary Coverage Gaps

Veterinary facilities are buffered by **30 km** (a typical maximum travel distance for emergency livestock vaccination response in rural Pakistan) in a projected UTM coordinate system. Outbreak points falling outside these buffers are flagged as **coverage gaps** — locations where rapid response is least likely.

---

## Installation

### Prerequisites

- **R 4.3 or later**
- **RStudio** (optional but recommended)

### R Packages

Install the required packages by uncommenting the installation block in the script (Section 0), or run the following in the R console:

```r
required_packages <- c(
  "sf",
  "terra",
  "spdep",
  "gstat",
  "tmap",
  "dplyr",
  "ggplot2",
  "viridis",
  "sp",
  "geodata",
  "tmaptools",
  "RColorBrewer",
  "stars"
)

install.packages(required_packages)
```

---

## Usage

1. **Clone or download** this repository.
2. **Open** `fmd spatial analysis.R` in RStudio.
3. **Uncomment** the package installation block (Section 0) on first run, then re-comment it.
4. **Review** the simulated data in Section 2. To substitute real outbreak records, replace the data frames `study_area`, `outbreak_pts`, and `vet_facilities` with your own `sf` objects.
5. **Run the script** from top to bottom (or source the file).
6. **Outputs** are saved to the working directory.

```r
# Run entire script
source("fmd spatial analysis.R")
```

### Interactive Maps

To generate interactive **Leaflet** maps instead of static PNGs, change the tmap mode:

```r
tmap_mode("view")
```

---

## Outputs

| File | Description |
|------|-------------|
| `map1_idw_interpolation.png` | IDW risk surface with district boundaries and outbreak points |
| `map2_hotspot_analysis.png` | Getis-Ord Gi\* classification map |
| `map3_buffer_coverage_gaps.png` | 30 km vet buffers with covered vs. gap outbreak points |
| `fmd_summary_statistics.csv` | Province-level and district-level summary statistics |
| `fmd_coverage_summary.csv` | Veterinary coverage gap metrics |

### Optional Shapefile Exports

Uncomment Section 8 to export spatial layers for use in **QGIS**, **ArcGIS**, or other GIS software:

- `output_districts_with_stats.shp`
- `output_outbreak_points.shp`
- `output_vet_facilities.shp`
- `output_vet_buffers_30km.shp`
- `output_idw_surface.tif`

---

## Project Structure

```
fmd spatial analysis/
├── fmd spatial analysis.R   # Main analysis script (sections 0–8)
└── README.md                # This file
```

---

## Analytical Decisions & Parameters

| Parameter | Value | Rationale |
|-----------|-------|-----------|
| IDW power (`idp`) | 2 | Standard inverse-square weighting |
| Prediction grid | 150 × 150 | Balance between resolution and computation time |
| Buffer distance | 30 km | Maximum reasonable emergency response travel time |
| Hot-spot confidence | 90%, 95%, 99% | Standard tiers for exploratory spatial analysis |
| WCS | EPSG:4326 | Global compatibility for web maps and publication |
| UTM Zone | EPSG:32642 | Accurate metre-based buffering for Pakistan |

---

## Data Sources

- **GADM**: [gadm.org](https://gadm.org) — District boundaries for Pakistan
- **WAHIS**: [wahis.woah.org](https://wahis.woah.org) — WOAH disease event reports
- **FAO EMPRES-i**: [empres-i.apps.fao.org](https://empres-i.apps.fao.org) — FAO animal disease surveillance
- **Pakistan DLS**: [dls.gop.pk](https://dls.gop.pk) — National livestock statistics and FMD reports

---

## Extending the Project

- **Replace simulated data** with real WAHIS / EMPRES-i records for actual disease surveillance.
- **Add temporal analysis** (e.g., space-time K-function or emerging hot-spot analysis) using the `spacetime` package.
- **Incorporate covariates** (livestock density, road networks, wildlife corridors) into a **Geographically Weighted Regression (GWR)** or **MaxEnt** species distribution model.
- **Integrate vaccination coverage** as a risk-modifying layer to model spatio-temporal FMD dynamics.


---



*Generated with R 4.3+, sf, terra, spdep, gstat, and tmap.*
