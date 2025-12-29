## ================================================================
## Suitable Cities – population vs lagged suitability, 1550–2000
## Version with 25 km radius, using exactextractr, 11-year averaged suitability EVERYWHERE
##          - For cities/regressions: lag window (t-50..t-40), base=t-45
##          - For section 4 maps: 11-year average around target years:
##              1500–1510 (base 1505), 1700–1710 (base 1705), 1950–1960 (base 1955)
## ================================================================

# Set the working directory  (adjust if needed)
setwd("~/Dropbox/Mac/Desktop/Development Economics/AA_Research Proposal")

# Clear Workspace and memory
rm(list = ls())
gc()

# Install packages and load libraries
if (!require("pacman")) install.packages("pacman")
pacman::p_load(
  sf, tmap, terra, dplyr, exactextractr, nngeo, raster, ggplot2,
  foreign, psych, fixest, pdftools, haven, paletteer, ggthemes, spData,
  rnaturalearth, rnaturalearthdata, broom
)
sf::sf_use_s2(FALSE)

## ------------------------------------------------
## 1. Load city data
## ------------------------------------------------

cities <- read.csv("./Suitable_Cities_data/Cities/buringh_data.csv")

str(cities)
#summary(cities$year)
#summary(cities$population)

## (Optional) quick look at some years
cities_2000 <- cities %>%
  filter(year == 2000) %>%
  filter(population > 43)

cities_1550 <- cities %>%
  filter(year == 1550) %>%
  filter(population > 3)

cities_1750 <- cities %>%
  filter(year == 1750) %>%
  filter(population > 5)

## ------------------------------------------------
## 2. Convert cities to sf & load suitability raster stack
## ------------------------------------------------

cities_sf <- st_as_sf(cities, coords = c("lon", "lat"), crs = "EPSG:4326")

cities__2000_sf <- st_as_sf(cities_2000, coords = c("lon", "lat"), crs = "EPSG:4326")
cities__1750_sf <- st_as_sf(cities_1750, coords = c("lon", "lat"), crs = "EPSG:4326")
cities__1550_sf <- st_as_sf(cities_1550, coords = c("lon", "lat"), crs = "EPSG:4326")

# full multi-layer suitability raster (all years)
suit_all <- terra::rast("./Suitable_Cities_data/Suitability/suit.tif")
suit_first_year <- 1500
max_year_all <- suit_first_year + terra::nlyr(suit_all) - 1

layer_index_year <- function(y, suit_first_year = 1500) (y - suit_first_year) + 1

## ------------------------------------------------
## 3. Better borders + masking outside Europe
## ------------------------------------------------

world_ne <- rnaturalearth::ne_countries(scale = "medium", returnclass = "sf")
world_ne <- st_transform(world_ne, crs = st_crs(cities_sf))

europe <- world_ne %>%
  dplyr::filter(region_un == "Europe" | name %in% c("Turkey", "Cyprus", "Iceland"))

europe_v <- terra::vect(europe)

## ------------------------------------------------
## 4. Example maps (Europe only) — BASED ON 11-year AVERAGE SUITABILITY
##     Windows: 1500–1510 (base 1505), 1700–1710 (base 1705), 1950–1960 (base 1955)
##     FIX: enforce suitability range [0,1] and legend capped at 1.0
## ------------------------------------------------

# helper: compute mean raster over [y_start, y_end] inclusive (bounded to raster)
get_suit_mean_raster_window <- function(y_start, y_end,
                                        suit_all,
                                        suit_first_year = 1500,
                                        max_year_all = NULL) {
  if (is.null(max_year_all)) {
    max_year_all <- suit_first_year + terra::nlyr(suit_all) - 1
  }
  
  y_start_adj <- max(y_start, suit_first_year)
  y_end_adj   <- min(y_end, max_year_all)
  
  if (y_end_adj < y_start_adj) return(NULL)
  
  yrs <- seq(y_start_adj, y_end_adj, by = 1)
  idx <- layer_index_year(yrs, suit_first_year = suit_first_year)
  idx <- idx[idx >= 1 & idx <= terra::nlyr(suit_all)]
  
  if (length(idx) == 0) return(NULL)
  
  terra::mean(suit_all[[idx]], na.rm = TRUE)
}

# Build averaged map layers
suit_1505_avg <- get_suit_mean_raster_window(1500, 1510, suit_all, suit_first_year, max_year_all)
suit_1705_avg <- get_suit_mean_raster_window(1700, 1710, suit_all, suit_first_year, max_year_all)
suit_1955_avg <- get_suit_mean_raster_window(1950, 1960, suit_all, suit_first_year, max_year_all)

if (is.null(suit_1505_avg) || is.null(suit_1705_avg) || is.null(suit_1955_avg)) {
  stop("One of the requested 11-year map windows is out of range for your suitability raster.")
}

# Crop & mask to Europe
suit_1505_eu <- terra::mask(terra::crop(suit_1505_avg, europe_v), europe_v)
suit_1705_eu <- terra::mask(terra::crop(suit_1705_avg, europe_v), europe_v)
suit_1955_eu <- terra::mask(terra::crop(suit_1955_avg, europe_v), europe_v)
eu_frame_ext <- terra::ext(suit_1955_eu) # store the exact plotting frame

# FIX 1: Clamp rasters to theoretical support [0,1]
suit_1505_eu <- terra::clamp(suit_1505_eu, lower = 0, upper = 1, values = TRUE)
suit_1705_eu <- terra::clamp(suit_1705_eu, lower = 0, upper = 1, values = TRUE)
suit_1955_eu <- terra::clamp(suit_1955_eu, lower = 0, upper = 1, values = TRUE)

# FIX 2: Force legend bins capped at 1.0 (consistent across maps)
suit_breaks  <- c(0, 0.1, 0.3, 0.5, 0.7, 0.9, 1.0)
suit_labels  <- c("0.0–0.1", "0.1–0.3", "0.3–0.5", "0.5–0.7", "0.7–0.9", "0.9–1.0")

tmap_mode("plot")

## ---- Map: 1505 (cities in 1550) ----
map_1505 <-
  tm_shape(suit_1505_eu) +
  tm_raster(
    palette = "RdYlGn",
    title   = "Suitability (index)",
    showNA  = FALSE,
    style   = "fixed",
    breaks  = suit_breaks,
    labels  = suit_labels
  ) +
  tm_shape(europe) +
  tm_borders(col = "black", lwd = 1) +
  tm_shape(cities__1550_sf) +
  tm_dots(
    col         = "black",
    size        = 0.2,
    legend.show = FALSE
  ) +
  tm_add_legend(
    type   = "symbol",
    labels = "Cities (pop > 3,000 in 1550)",
    col    = "black",
    shape  = 16,
    size   = 0.5,
    title  = ""
  ) +
  tm_layout(
    legend.outside    = TRUE,
    legend.outside.position = "right",
    legend.outside.size = 0.30,
    legend.position   = c("left","bottom"),
    legend.title.size = 0.55,
    legend.text.size  = 0.45
  )

map_1505
tmap_save(map_1505, "Suitability_avg_1500_1510_base1505.png", width = 2400, height = 1800, dpi = 300)

## ---- Map: 1705 (cities in 1750) ----
#map_1705 <-
#  tm_shape(suit_1705_eu) +
#  tm_raster(
#    palette = "RdYlGn",
#    title   = "Suitability (index)",
#    showNA  = FALSE,
#    style   = "fixed",
#    breaks  = suit_breaks,
#    labels  = suit_labels
#  ) +
#  tm_shape(europe) +
# tm_borders(col = "black", lwd = 1) +
#  tm_shape(cities__1750_sf) +
#  tm_dots(
#    col         = "black",
#    size        = 0.2,
#    legend.show = FALSE
#  ) +
#  tm_add_legend(
#    type   = "symbol",
#    labels = "Cities (pop > 5,000 in 1750)",
#    col    = "black",
#    shape  = 16,
#    size   = 0.5,
#    title  = ""
#  ) +
#  tm_layout(
#    main.title        = "Agricultural Suitability (avg 1700–1710; base 1705) and Cities (Europe)",
#    main.title.size   = 1.2,
#    legend.outside    = TRUE,
#    legend.outside.position = "right",
#    legend.outside.size = 0.30,
#    legend.position   = c("left","bottom"),
#    legend.title.size = 0.55,
#    legend.text.size  = 0.45
#  )

#map_1705
#tmap_save(map_1705, "Suitability_avg_1700_1710_base1705.png", width = 2400, height = 1800, dpi = 300)

## ---- Map: 1955 (cities in 2000) ----
map_2000 <-
  tm_shape(suit_1955_eu) +
  tm_raster(
    palette = "RdYlGn",
    title   = "Suitability (index)",
    showNA  = FALSE,
    style   = "fixed",
    breaks  = suit_breaks,
    labels  = suit_labels
  ) +
  tm_shape(europe) +
  tm_borders(col = "black", lwd = 1) +
  tm_shape(cities__2000_sf) +
  tm_dots(
    col         = "black",
    size        = 0.2,
    legend.show = FALSE
  ) +
  tm_add_legend(
    type   = "symbol",
    labels = "Cities (pop > 43,000 in 2000)",
    col    = "black",
    shape  = 16,
    size   = 0.5,
    title  = ""
  ) +
  tm_layout(
    legend.outside    = TRUE,
    legend.outside.position = "right",
    legend.outside.size = 0.30,
    legend.position   = c("left","bottom"),
    legend.title.size = 0.55,
    legend.text.size  = 0.45
  )

map_2000
tmap_save(map_2000, "Suitability_avg_1950_1960_base1955.png", width = 2400, height = 1800, dpi = 300)


rm(suit_1505_avg, suit_1705_avg, suit_1955_avg,
   suit_1505_eu, suit_1705_eu, suit_1955_eu,
   map_1505, map_1705, map_2000,
   cities__1550_sf, cities__1750_sf,
   cities_1550, cities_1750, cities_2000, suit_breaks, suit_labels)

## ------------------------------------------------
##Nightlights map (Europe only) 
## ------------------------------------------------

ntl_all <- terra::rast("./Suitable_Cities_data/Nightlights/Harmonized_DN_NTL_2024_simVIIRS.tif")

# Project nightlights to Europe CRS if needed
if (!terra::same.crs(ntl_all, europe_v)) {
  ntl_all <- terra::project(ntl_all, terra::crs(europe_v))
}

# 1) Crop to the EXACT SAME extent used for the suitability map
#    (requires eu_frame_ext saved earlier from suit_1955_eu)
ntl_crop_sameframe <- terra::crop(ntl_all, eu_frame_ext)

# 2) Mask with Europe polygon (keeps only land in your Europe definition)
ntl_eu <- terra::mask(ntl_crop_sameframe, europe_v)

# Optional: log-transform for visualization (recommended for skewness)
ntl_eu_log <- log1p(ntl_eu)

rm(ntl_all, ntl_crop_sameframe)

tmap_mode("plot")

map_ntl <-
  tm_shape(ntl_eu_log) +
  tm_raster(
    title       = "Nightlight-Density",
    palette     = "viridis",
    style       = "cont",       # avoids the non-unique breaks issue
  ) +
  tm_shape(europe, bbox = sf::st_bbox(c(
    xmin = eu_frame_ext[1], xmax = eu_frame_ext[2],
    ymin = eu_frame_ext[3], ymax = eu_frame_ext[4]
  ), crs = sf::st_crs(europe))) +
  tm_borders(col = "black", lwd = 1) +
  tm_shape(cities__2000_sf) +
  tm_symbols(
    col        = "white",   # fill
    border.col = "black",
    border.lwd = 1.2,
    size       = 0.30,
    shape      = 21,
    alpha      = 0.95,
    legend.show = FALSE
  ) +
  tm_add_legend(
    type   = "symbol",
    labels = "Cities (pop > 43,000 in 2000)",
    col    = "white",
    border.col = "black",
    shape  = 21,
    size   = 0.6,
    title  = ""
  ) +
  tm_layout(
    legend.outside  = TRUE,
    legend.outside.position = "right",
    legend.outside.size = 0.30,
    legend.position   = c("left","bottom"),
    legend.title.size = 0.55,
    legend.text.size  = 0.45
  )

map_ntl
tmap_save(map_ntl, "Nightlights_2024.png", width = 2400, height = 1800, dpi = 300)

rm(ntl_eu, ntl_eu_log, map_ntl)


## ------------------------------------------------
## 5. Helper: mean suitability in 25 km radius (exactextractr)
## ------------------------------------------------

add_mean_suit_25km_exact <- function(cities_sf, suit_rast,
                                     crs_proj = "EPSG:3035",
                                     buffer_km = 25) {
  
  suit_proj   <- terra::project(suit_rast, crs_proj)
  cities_proj <- sf::st_transform(cities_sf, crs_proj)
  
  buffer_m   <- buffer_km * 1000
  buffers_sf <- sf::st_buffer(cities_proj, dist = buffer_m)
  
  mean_vals <- exactextractr::exact_extract(suit_proj, buffers_sf, 'mean')
  
  cities_out <- sf::st_transform(cities_proj, crs = "EPSG:4326")
  cities_out$avg_suit_25km <- mean_vals
  
  cities_out
}

## ------------------------------------------------
## 6. 11-year averaged lagged suitability rasters for city-year analysis
##    Window: (city_year-50 ... city_year-40), base year = (city_year-45)
## ------------------------------------------------

get_suit_11yr_mean_raster <- function(city_year,
                                      suit_all,
                                      suit_first_year = 1500,
                                      max_year_all = NULL) {
  
  if (is.null(max_year_all)) {
    max_year_all <- suit_first_year + terra::nlyr(suit_all) - 1
  }
  
  y_start  <- city_year - 50
  y_end    <- city_year - 40
  y_center <- city_year - 45
  
  y_start_adj <- max(y_start, suit_first_year)
  y_end_adj   <- min(y_end, max_year_all)
  
  if (y_end_adj < y_start_adj) return(NULL)
  
  yrs <- seq(y_start_adj, y_end_adj, by = 1)
  idx <- layer_index_year(yrs, suit_first_year = suit_first_year)
  idx <- idx[idx >= 1 & idx <= terra::nlyr(suit_all)]
  
  if (length(idx) == 0) return(NULL)
  
  r_mean <- terra::mean(suit_all[[idx]], na.rm = TRUE)
  
  list(
    raster   = r_mean,
    y_start  = y_start_adj,
    y_end    = y_end_adj,
    y_center = y_center
  )
}

## ------------------------------------------------
## 7. Generalize to all years, every 50 years (1550–2000)
##    using 11-year averaged lagged suitability, 25 km radius
## ------------------------------------------------

get_cities_with_suit <- function(city_year,
                                 min_pop = 0,
                                 buffer_km = 25,
                                 crs_proj = "EPSG:3035") {
  
  df <- dplyr::filter(cities, year == city_year, population > min_pop)
  
  if (nrow(df) == 0) {
    message("No cities for year ", city_year, " – skipping.")
    return(NULL)
  }
  
  cities_sf <- sf::st_as_sf(df, coords = c("lon", "lat"), crs = "EPSG:4326")
  
  suit_pack <- get_suit_11yr_mean_raster(
    city_year       = city_year,
    suit_all        = suit_all,
    suit_first_year = suit_first_year,
    max_year_all    = max_year_all
  )
  
  if (is.null(suit_pack)) {
    message("11-year suitability window out of range for city_year = ", city_year, " – skipping.")
    return(NULL)
  }
  
  cities_sf_suit <- add_mean_suit_25km_exact(
    cities_sf,
    suit_pack$raster,
    crs_proj  = crs_proj,
    buffer_km = buffer_km
  )
  
  cities_sf_suit$city_year     <- city_year
  cities_sf_suit$suit_y_start  <- suit_pack$y_start
  cities_sf_suit$suit_y_end    <- suit_pack$y_end
  cities_sf_suit$suit_y_center <- suit_pack$y_center
  
  cities_sf_suit$period <- paste0(
    city_year, " / avg(", suit_pack$y_start, "–", suit_pack$y_end, "), base=", suit_pack$y_center
  )
  
  cities_sf_suit
}

city_years <- seq(1550, 2000, by = 50)

cities_list <- lapply(city_years, get_cities_with_suit)
cities_list <- cities_list[!sapply(cities_list, is.null)]
cities_all <- dplyr::bind_rows(cities_list)

summary(cities_all)
unique(cities_all[is.na(cities_all$avg_suit_25km), ]$city)

cities_all_df <- sf::st_drop_geometry(cities_all)

## ------------------------------------------------
## NA Cities
## ------------------------------------------------

cities_na  <- cities_all[is.na(cities_all$avg_suit_25km), ]
summary(cities_na)
unique(cities_na$city)
table(cities_na$city_year)

suit_proj <- terra::project(suit_all[[1]], "EPSG:3035")
terra::ext(suit_proj)

cities_na_3035 <- sf::st_transform(cities_na, "EPSG:3035")
coords_na <- sf::st_coordinates(cities_na_3035)
head(coords_na)

plot(suit_proj)
plot(sf::st_geometry(cities_na_3035), add = TRUE, col = "red", pch = 16)

## ------------------------------------------------
## 8. Multi-period scatterplot with regression lines (25 km)
## ------------------------------------------------

ggplot(cities_all_df,
       aes(x = population,
           y = avg_suit_25km,
           colour = factor(city_year))) +
  geom_point(alpha = 0.25) +
  geom_smooth(method = "lm", se = FALSE) +
  labs(
    x = "Population",
    y = "Average suitability within 25 km (avg(t-50..t-40), base=t-45)",
    colour = "City year",
    title = "Population–suitability relationship over time (25 km radius, 11-year averaged lag)"
  ) +
  theme_minimal() +
  scale_x_log10()

## ------------------------------------------------
## 9. Regressions per period & dotplot of slope over time
## ------------------------------------------------

nrow(cities_all_df)

years <- sort(unique(cities_all_df$city_year))
years

beta_list <- numeric(length(years))

for (i in seq_along(years)) {
  y <- years[i]
  d <- subset(cities_all_df, city_year == y)
  
  d <- d[!is.na(d$avg_suit_25km) & !is.na(d$population), ]
  
  if (nrow(d) < 3 || var(d$population, na.rm = TRUE) == 0) {
    beta_list[i] <- NA_real_
  } else {
    m <- lm(avg_suit_25km ~ population, data = d)
    beta_list[i] <- coef(m)[["population"]]
  }
}

slope_df <- data.frame(
  city_year = years,
  beta_pop  = beta_list
)

print(slope_df)
slope_df <- slope_df[!is.na(slope_df$beta_pop), ]


## ------------------------------------------------
## 10. Dotplot (p1) of how the parameter changes over time
## ------------------------------------------------

p1 <- ggplot(slope_df,
             aes(x = city_year, y = beta_pop)) +
  geom_line() +
  geom_point(size = 2) +
  labs(
    x = "City census year",
    y = "Slope of population (β)",
  ) +
  theme_minimal() +
  theme(
    plot.title = element_text(hjust = 0.5, size = 12, margin = margin(b = 5))
  )

p1

ggsave("Change_population–suitability.png", p1,
       width = 7, height = 5, dpi = 300)


## ------------------------------------------------
## 11. Suitability change between consecutive 50-year periods
##     + time-varying (50-year-step) impact on population growth
##     (ABSOLUTE slopes per 50-year step) + visualization
## ------------------------------------------------
# Requires (from earlier sections):
# - cities_all_df  (sf::st_drop_geometry(cities_all))
# - cities (raw city panel from Buringh)
# - avg_suit_25km in cities_all_df
# Packages already loaded above; we (re)load what we need here.

## ------------------------------------------------
## 11.1 Build city-level 50-year differences:
##     Δlog(pop) and Δsuitability (both based on your 11-year lag window)
## ------------------------------------------------

cities_panel <- cities_all_df %>%
  dplyr::select(city, city_year, population, avg_suit_25km) %>%
  dplyr::filter(!is.na(city), !is.na(city_year), !is.na(population), !is.na(avg_suit_25km)) %>%
  dplyr::arrange(city, city_year) %>%
  dplyr::group_by(city) %>%
  dplyr::mutate(
    log_pop   = log(population),
    d_log_pop = log_pop - dplyr::lag(log_pop),
    d_suit    = avg_suit_25km - dplyr::lag(avg_suit_25km),
    lag_year  = dplyr::lag(city_year)
  ) %>%
  dplyr::ungroup()

# Keep only consecutive 50-year steps (robustness to missing observations)
cities_panel_50 <- cities_panel %>%
  dplyr::filter(!is.na(d_log_pop), !is.na(d_suit), !is.na(lag_year)) %>%
  dplyr::filter(city_year - lag_year == 50)

# Quick sanity checks
cat("N (city-year transitions): ", nrow(cities_panel_50), "\n")
cat("Years in transitions: ", paste(sort(unique(cities_panel_50$city_year)), collapse = ", "), "\n")

## ------------------------------------------------
## 11.2 Main hypothesis test:
##     Estimate an ABSOLUTE slope β_t for each 50-year step t
##     Δlog(pop) = β_t * Δsuit + (time FE) + error
##
##     Using: 0 + i(city_year, d_suit) gives one coefficient per city_year.
##     We include | city_year to absorb average growth differences per period.
## ------------------------------------------------

m_fd_50yr_abs <- feols(
  d_log_pop ~ 0 + i(city_year, d_suit) | city_year,
  data = cities_panel_50
)

summary(m_fd_50yr_abs)
m_fd_50yr_abs

# Build a dictionary for clean coefficient names
yrs <- sort(unique(cities_panel_50$city_year))

dict_coef <- setNames(
  paste0("$\\Delta$ Suitability $\\times$ ", yrs),
  paste0("city_year::", yrs, ":d_suit")
)

etable(
  m_fd_50yr_abs,
  dict = dict_coef,                 # rename coefficients
  title = "City Population Growth and Changes in Agricultural Suitability (50-year differences)",
  headers = c("Outcome: $\\Delta \\ln(\\text{Population})$"),
  se = "iid",                        
  fitstat = ~ n + r2 + ar2 + rmse,    # keep it simple and interpretable
  tex = TRUE
)



## ------------------------------------------------
## 11.3 Extract β_t and visualize over time (with confidence intervals)
## ------------------------------------------------

coef_df <- broom::tidy(m_fd_50yr_abs, conf.int = TRUE) %>%
  dplyr::filter(grepl("^city_year::", term)) %>%
  dplyr::mutate(
    # Extract the 4-digit year right after "city_year::"
    city_year = as.numeric(sub("^city_year::([0-9]{4}).*$", "\\1", term))
  ) %>%
  dplyr::filter(!is.na(city_year)) %>%
  dplyr::arrange(city_year)

print(coef_df)

p_beta_over_time <- ggplot(coef_df, aes(x = city_year, y = estimate)) +
  geom_line() +
  geom_point(size = 2) +
  geom_ribbon(aes(ymin = conf.low, ymax = conf.high), alpha = 0.2) +
  geom_hline(yintercept = 0, linetype = "dashed") +
  labs(
    x = "City census year",
    y = expression(beta[t]~": effect of "~Delta~"suitability on "~Delta~"log(population)"),
  ) +
  theme_minimal()

p_beta_over_time
ggsave("Beta_dSuit_by_50yr_step.png", p_beta_over_time,
       width = 7, height = 5, dpi = 300)

