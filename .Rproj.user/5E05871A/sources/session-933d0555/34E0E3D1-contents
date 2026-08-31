# =============================================================================
# Livestock Disease Surveillance Dashboard
# -----------------------------------------------------------------------------
# Wraps spatial epidemiology methods (IDW interpolation, Getis-Ord Gi* hotspot
# detection, Global Moran's I) into an interactive Shiny dashboard for
# livestock department disease surveillance and case monitoring.
#
# methodology (IDW, Getis-Ord Gi*, Global Moran's I) into a live tool.
#
# HOW TO USE WITH YOUR OWN DATA:
#   Replace `generate_sample_data()` with a loader for your CSV/shapefile.
#   Required columns: id, lon, lat, species, disease, date, status
#   (status = "Confirmed" / "Suspected" / "Recovered")
# =============================================================================

library(shiny)
library(shinydashboard)
library(leaflet)
library(leaflet.extras)
library(sf)
library(sp)
library(gstat)
library(spdep)
library(dplyr)
library(DT)
library(plotly)
library(scales)

# -----------------------------------------------------------------------------
# 1. SAMPLE DATA GENERATOR
#    Replace this with read.csv() / st_read() against your real case data.
#    Coordinates roughly span Punjab, Pakistan for demo purposes.
# -----------------------------------------------------------------------------
generate_sample_data <- function(n = 250, seed = 42) {
  set.seed(seed)
  
  # Simulate 3 outbreak clusters + background noise, similar to FMD spread
  cluster_centers <- data.frame(
    lon = c(73.05, 74.35, 72.40),
    lat = c(31.55, 31.42, 30.95)
  )
  
  pts <- do.call(rbind, lapply(seq_len(nrow(cluster_centers)), function(i) {
    n_cluster <- round(n * 0.25)
    data.frame(
      lon = rnorm(n_cluster, cluster_centers$lon[i], 0.18),
      lat = rnorm(n_cluster, cluster_centers$lat[i], 0.18)
    )
  }))
  
  n_bg <- n - nrow(pts)
  bg <- data.frame(
    lon = runif(n_bg, 71.0, 75.5),
    lat = runif(n_bg, 29.5, 33.0)
  )
  
  coords <- rbind(pts, bg)
  n_total <- nrow(coords)
  
  species <- sample(c("Cattle", "Buffalo", "Sheep", "Goat"), n_total,
                    replace = TRUE, prob = c(0.40, 0.35, 0.15, 0.10))
  status <- sample(c("Confirmed", "Suspected", "Recovered"), n_total,
                   replace = TRUE, prob = c(0.5, 0.3, 0.2))
  dates <- seq(as.Date("2026-06-01"), as.Date("2026-08-30"), by = "day")
  case_date <- sample(dates, n_total, replace = TRUE)
  
  data.frame(
    id = seq_len(n_total),
    lon = coords$lon,
    lat = coords$lat,
    species = species,
    disease = "FMD",
    status = status,
    date = case_date
  )
}

raw_data <- generate_sample_data()

# -----------------------------------------------------------------------------
# 2. SPATIAL ANALYSIS HELPERS
# -----------------------------------------------------------------------------

# IDW interpolation surface over a case-density grid
run_idw <- function(df, resolution = 40) {
  sp_pts <- st_as_sf(df, coords = c("lon", "lat"), crs = 4326)
  
  bbox <- st_bbox(sp_pts)
  grd <- expand.grid(
    lon = seq(bbox["xmin"], bbox["xmax"], length.out = resolution),
    lat = seq(bbox["ymin"], bbox["ymax"], length.out = resolution)
  )
  coordinates(grd) <- ~lon + lat
  gridded(grd) <- TRUE
  proj4string(grd) <- CRS("+proj=longlat +datum=WGS84")
  
  sp_df <- as(sp_pts, "Spatial")
  sp_df$weight <- 1  # each case = weight 1; swap for severity/count field if available
  
  idw_result <- idw(weight ~ 1, sp_df, grd, idp = 2.0)
  idw_sf <- st_as_sf(idw_result)
  idw_sf
}

# -----------------------------------------------------------------------------
# Shared helper: aggregate case points to a regular grid and count cases
# per cell. Moran's I needs a variable that actually varies across space --
# a constant value of 1 per raw point has zero variance, which makes its
# internal standard-deviation term divide by zero and return NaN.
# -----------------------------------------------------------------------------
aggregate_to_grid <- function(df, n_grid = 8) {
  sp_pts <- st_as_sf(df, coords = c("lon", "lat"), crs = 4326)
  
  grid <- st_make_grid(sp_pts, n = c(n_grid, n_grid)) %>% st_as_sf()
  grid$cell_id <- seq_len(nrow(grid))
  
  joined <- st_join(sp_pts, grid)
  counts <- joined %>%
    st_drop_geometry() %>%
    count(cell_id, name = "case_count")
  
  grid %>%
    left_join(counts, by = "cell_id") %>%
    mutate(case_count = replace(case_count, is.na(case_count), 0))
}

# Getis-Ord Gi* hotspot detection at the point level.
# Rather than testing a constant value (which has zero variance and
# produces NaN everywhere), each point's attribute here is its LOCAL
# DENSITY -- the number of other case points within a search radius
# scaled to the data's extent. Points in tight clusters get a high
# density value; isolated points get a low one. Running Gi* on that
# density value identifies which specific points sit inside a
# statistically significant cluster of cases, vs. background noise.
run_getis_ord <- function(df, n_classes = 5) {
  sp_pts <- st_as_sf(df, coords = c("lon", "lat"), crs = 4326)
  coords <- st_coordinates(sp_pts)
  n <- nrow(sp_pts)
  
  bbox <- st_bbox(sp_pts)
  diag <- sqrt((bbox["xmax"] - bbox["xmin"])^2 + (bbox["ymax"] - bbox["ymin"])^2)
  radius <- as.numeric(diag) * 0.15  # search radius as a fraction of data extent
  
  nb <- dnearneigh(coords, 0, radius)
  
  # Any point with zero neighbors within that radius falls back to its
  # nearest few neighbors, so every point still gets a usable density value
  isolated <- which(card(nb) == 0)
  if (length(isolated) > 0) {
    k_fallback <- min(6, n - 1)
    knn_nb <- knn2nb(knearneigh(coords, k = k_fallback))
    for (i in isolated) nb[[i]] <- knn_nb[[i]]
  }
  
  sp_pts$neighbor_count <- card(nb)
  
  if (length(unique(sp_pts$neighbor_count)) <= 1) {
    stop("Every point has the same local density -- cannot compute Gi* hotspots for this filter. Try widening the date range or including more cases.")
  }
  
  lw <- nb2listw(nb, style = "B", zero.policy = TRUE)
  gi <- localG(sp_pts$neighbor_count, lw, zero.policy = TRUE)
  sp_pts$gi_star <- as.numeric(gi)
  
  if (n_classes == 3) {
    sp_pts$hotspot <- cut(
      sp_pts$gi_star,
      breaks = c(-Inf, -1.96, 1.96, Inf),
      labels = c("Cold Spot", "Not Significant", "Hot Spot")
    )
  } else {
    sp_pts$hotspot <- cut(
      sp_pts$gi_star,
      breaks = c(-Inf, -1.96, -1.65, 1.65, 1.96, Inf),
      labels = c("Cold Spot (99%)", "Cold Spot (90%)", "Not Significant",
                 "Hot Spot (90%)", "Hot Spot (99%)")
    )
  }
  sp_pts
}

# Global Moran's I on grid-cell case counts (kept on a grid, since a
# global clustering test is about the overall pattern, not individual points)
run_morans_i <- function(df, n_grid = 8) {
  grid <- aggregate_to_grid(df, n_grid)
  
  if (length(unique(grid$case_count)) <= 1) {
    stop("All grid cells have identical case counts -- cannot compute Moran's I on a constant field. Try a finer grid or check your filters.")
  }
  
  nb <- poly2nb(grid, queen = TRUE)
  lw <- nb2listw(nb, style = "W", zero.policy = TRUE)
  
  moran.test(grid$case_count, lw, zero.policy = TRUE)
}

# -----------------------------------------------------------------------------
# 3. UI
# -----------------------------------------------------------------------------
ui <- dashboardPage(
  dashboardHeader(title = "Livestock Disease Surveillance"),
  
  dashboardSidebar(
    sidebarMenu(
      menuItem("Overview", tabName = "overview", icon = icon("chart-line")),
      menuItem("Outbreak Map", tabName = "map", icon = icon("map-marked-alt")),
      menuItem("Hotspot Analysis (Gi*)", tabName = "hotspot", icon = icon("fire")),
      menuItem("Clustering (Moran's I)", tabName = "moran", icon = icon("project-diagram")),
      menuItem("Case Records", tabName = "records", icon = icon("table"))
    ),
    br(),
    selectInput("filter_species", "Filter by species:",
                choices = c("All", "Cattle", "Buffalo", "Sheep", "Goat"),
                selected = "All"),
    selectInput("filter_status", "Filter by status:",
                choices = c("All", "Confirmed", "Suspected", "Recovered"),
                selected = "All"),
    dateRangeInput("filter_dates", "Date range:",
                   start = min(raw_data$date), end = max(raw_data$date))
  ),
  
  dashboardBody(
    tags$head(tags$style(HTML("
      .content-wrapper { background-color: #f4f6f9; }
      .small-box h3 { font-weight: 700; }
    "))),
    
    tabItems(
      # --- Overview tab ---
      tabItem(tabName = "overview",
              fluidRow(
                valueBoxOutput("box_total"),
                valueBoxOutput("box_confirmed"),
                valueBoxOutput("box_species")
              ),
              fluidRow(
                box(title = "Cases Over Time", width = 8, status = "primary",
                    solidHeader = TRUE, plotlyOutput("trend_plot", height = 320)),
                box(title = "Cases by Species", width = 4, status = "primary",
                    solidHeader = TRUE, plotlyOutput("species_plot", height = 320))
              )
      ),
      
      # --- Map tab ---
      tabItem(tabName = "map",
              box(title = "Case Locations & IDW Interpolated Risk Surface",
                  width = 12, status = "primary", solidHeader = TRUE,
                  leafletOutput("outbreak_map", height = 600))
      ),
      
      # --- Hotspot tab ---
      tabItem(tabName = "hotspot",
              fluidRow(
                column(6,
                       radioButtons("gi_classes", "Significance classes:",
                                    choices = c("3 classes (Cold / Not Sig. / Hot)" = "3",
                                                "5 classes (90% / 99% confidence)" = "5"),
                                    selected = "5", inline = TRUE)
                )
              ),
              box(title = "Getis-Ord Gi* Hotspot Analysis",
                  width = 12, status = "warning", solidHeader = TRUE,
                  leafletOutput("hotspot_map", height = 600))
      ),
      
      # --- Moran's I tab ---
      tabItem(tabName = "moran",
              box(title = "Global Moran's I — Spatial Autocorrelation Test",
                  width = 6, status = "info", solidHeader = TRUE,
                  verbatimTextOutput("moran_output")),
              box(title = "Interpretation", width = 6, status = "info",
                  solidHeader = TRUE,
                  htmlOutput("moran_interpretation"))
      ),
      
      # --- Records tab ---
      tabItem(tabName = "records",
              box(title = "Case Records", width = 12, status = "primary",
                  solidHeader = TRUE, DTOutput("records_table"))
      )
    )
  )
)

# -----------------------------------------------------------------------------
# 4. SERVER
# -----------------------------------------------------------------------------
server <- function(input, output, session) {
  
  filtered_data <- reactive({
    df <- raw_data
    if (input$filter_species != "All") df <- df %>% filter(species == input$filter_species)
    if (input$filter_status != "All") df <- df %>% filter(status == input$filter_status)
    df <- df %>% filter(date >= input$filter_dates[1], date <= input$filter_dates[2])
    validate(need(nrow(df) > 3, "Not enough cases in this filter to run spatial analysis."))
    df
  })
  
  # --- Value boxes ---
  output$box_total <- renderValueBox({
    valueBox(nrow(filtered_data()), "Total Cases", icon = icon("paw"), color = "blue")
  })
  output$box_confirmed <- renderValueBox({
    n_conf <- sum(filtered_data()$status == "Confirmed")
    valueBox(n_conf, "Confirmed Cases", icon = icon("exclamation-triangle"), color = "red")
  })
  output$box_species <- renderValueBox({
    n_sp <- n_distinct(filtered_data()$species)
    valueBox(n_sp, "Species Affected", icon = icon("dna"), color = "green")
  })
  
  # --- Trend plot ---
  output$trend_plot <- renderPlotly({
    df <- filtered_data() %>% count(date, status)
    plot_ly(df, x = ~date, y = ~n, color = ~status, type = "scatter", mode = "lines+markers") %>%
      layout(xaxis = list(title = ""), yaxis = list(title = "Cases"),
             legend = list(orientation = "h"))
  })
  
  # --- Species breakdown ---
  output$species_plot <- renderPlotly({
    df <- filtered_data() %>% count(species)
    plot_ly(df, x = ~species, y = ~n, type = "bar",
            marker = list(color = "#3c8dbc")) %>%
      layout(xaxis = list(title = ""), yaxis = list(title = "Cases"))
  })
  
  # --- Outbreak map with IDW surface ---
  output$outbreak_map <- renderLeaflet({
    df <- filtered_data()
    idw_sf <- run_idw(df)
    
    pal <- colorNumeric("YlOrRd", idw_sf$var1.pred)
    
    leaflet() %>%
      addProviderTiles(providers$Esri.WorldImagery, group = "Satellite") %>%
      addProviderTiles(providers$Esri.WorldGrayCanvas, group = "Light") %>%
      addPolygons(
        data = st_as_sf(st_make_grid(idw_sf, n = c(40, 40))),
        fillColor = pal(idw_sf$var1.pred),
        fillOpacity = 0.45, stroke = FALSE
      ) %>%
      addCircleMarkers(
        data = df, lng = ~lon, lat = ~lat,
        radius = 5, color = "white", weight = 1.5,
        fillColor = ~case_when(
          status == "Confirmed" ~ "red",
          status == "Suspected" ~ "orange",
          TRUE ~ "limegreen"
        ),
        stroke = TRUE, fillOpacity = 0.9,
        popup = ~paste0("<b>", species, "</b><br>Status: ", status,
                        "<br>Date: ", date)
      ) %>%
      addLegend("bottomright", pal = pal, values = idw_sf$var1.pred,
                title = "Interpolated<br>Risk Intensity") %>%
      addLayersControl(baseGroups = c("Satellite", "Light"),
                       options = layersControlOptions(collapsed = FALSE))
  })
  
  # --- Hotspot map (Gi*) ---
  output$hotspot_map <- renderLeaflet({
    df <- filtered_data()
    n_classes <- as.numeric(input$gi_classes)
    gi_pts <- tryCatch(run_getis_ord(df, n_classes = n_classes), error = function(e) e)
    
    if (inherits(gi_pts, "error")) {
      validate(conditionMessage(gi_pts))
    }
    
    if (n_classes == 3) {
      pal <- colorFactor(
        palette = c("#2166ac", "#d9d9d9", "#b2182b"),
        levels = c("Cold Spot", "Not Significant", "Hot Spot")
      )
    } else {
      pal <- colorFactor(
        palette = c("#2166ac", "#67a9cf", "#d9d9d9", "#f4a582", "#b2182b"),
        levels = c("Cold Spot (99%)", "Cold Spot (90%)", "Not Significant",
                   "Hot Spot (90%)", "Hot Spot (99%)")
      )
    }
    
    coords <- st_coordinates(gi_pts)
    
    leaflet() %>%
      addProviderTiles(providers$Esri.WorldImagery, group = "Satellite") %>%
      addProviderTiles(providers$Esri.WorldGrayCanvas, group = "Light") %>%
      addCircleMarkers(
        lng = coords[, 1], lat = coords[, 2],
        radius = 6, color = "white", weight = 1.2,
        fillColor = pal(gi_pts$hotspot), stroke = TRUE, fillOpacity = 0.9,
        popup = paste0("Local density (neighbors): ", gi_pts$neighbor_count,
                       "<br>Gi* z-score: ", round(gi_pts$gi_star, 2),
                       "<br>", gi_pts$hotspot)
      ) %>%
      addLegend("bottomright", pal = pal, values = gi_pts$hotspot,
                title = "Gi* Classification") %>%
      addLayersControl(baseGroups = c("Satellite", "Light"),
                       options = layersControlOptions(collapsed = FALSE))
  })
  
  # --- Moran's I ---
  moran_result <- reactive({
    tryCatch(
      run_morans_i(filtered_data()),
      error = function(e) e
    )
  })
  
  output$moran_output <- renderPrint({
    res <- moran_result()
    if (inherits(res, "error")) cat("Could not compute Moran's I:\n", conditionMessage(res))
    else print(res)
  })
  
  output$moran_interpretation <- renderUI({
    res <- moran_result()
    
    if (inherits(res, "error")) {
      return(HTML(paste0("<p><b>Could not compute Moran's I:</b> ",
                         conditionMessage(res), "</p>")))
    }
    
    p_val <- res$p.value
    stat <- res$estimate[["Moran I statistic"]]
    
    if (is.na(p_val) || is.na(stat)) {
      return(HTML("<p><b>Moran's I returned an undefined result for this filter.</b> Try a wider date range or fewer filters.</p>"))
    }
    
    verdict <- if (p_val < 0.05 && stat > 0) {
      "Cases show <b>statistically significant spatial clustering</b> (positive autocorrelation) — outbreaks are not randomly distributed. This supports targeted, geography-based intervention rather than uniform coverage."
    } else if (p_val < 0.05 && stat < 0) {
      "Cases show significant <b>spatial dispersion</b> — cases are more spread out than random chance would suggest."
    } else {
      "No statistically significant spatial pattern detected — case distribution does not differ meaningfully from random at this filter setting."
    }
    HTML(paste0("<p><b>Moran's I statistic:</b> ", round(stat, 4), "</p>",
                "<p><b>p-value:</b> ", signif(p_val, 4), "</p>",
                "<p>", verdict, "</p>"))
  })
  
  # --- Records table ---
  output$records_table <- renderDT({
    datatable(filtered_data(), options = list(pageLength = 10), rownames = FALSE)
  })
}

shinyApp(ui, server)