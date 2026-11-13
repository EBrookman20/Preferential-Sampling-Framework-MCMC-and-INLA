##-------------------------------- Info ----------------------------------------
## Emma Glackin
## Preferential Sampling Workflow - Region Data
## 10/27/2026
## R-version: 4.5.3

##-------------------------------- Constants -----------------------------------

##-------------------------------- Data Gathering ------------------------------
base::load("Output/pref_samp_region.RData")
base::load("clean_air_data_2011-2021.RData")

##-------------------------------- Data Manipulation ---------------------------
# establish rectangular region of interest around state
state_abbrv <- state.abb[match(state, state.name)]
state_boundary <- states(cb = TRUE, year = 2024) %>%
  filter(STUSPS == state_abbrv) %>%
  st_transform(4326)

county_boundaries <- counties(cb = TRUE, year = 2024, state = state_abbrv) %>%
  st_transform(4326)

state_coords <- st_coordinates(state_boundary$geometry)

# bump out to reduce boundary effects
lon_min <- min(state_coords[,1]) - 0.5
lon_max <- max(state_coords[,1]) + 0.5
lat_min <- min(state_coords[,2]) - 0.5
lat_max <- max(state_coords[,2]) + 0.5

# convert to rectangular polygon
rect_coords <- matrix(
  c(lon_min, lat_min,
    lon_min, lat_max,
    lon_max, lat_max,
    lon_max, lat_min,
    lon_min, lat_min),
  ncol = 2, byrow = TRUE
)

# convert to sf polygon
rect_poly <- st_polygon(list(rect_coords)) %>%
  st_sfc(crs = 4326) %>%
  st_sf()

suppressWarnings(Study_Region_Air_Pollution <- Raw_Air_Pollution %>%
                   filter(year(Date.Local) %in% c(start_year:end_year)) %>%
                   st_intersection(rect_poly), class = "warning")

start_date <- min(Study_Region_Air_Pollution$Date.Local)
end_date <- max(Study_Region_Air_Pollution$Date.Local)
all_time <- as.numeric(end_date - start_date + 1)

temp <- toupper(pollutant)
if(temp == "OZONE"){
  pollutant <- tolower(pollutant)
}

var_name <- paste0(pollutant, ".Arithmetic.Mean")

# filter data
temp <- Study_Region_Air_Pollution %>%
  dplyr::select(all_of(var_name), Date.Local, geometry) %>%
  filter(!is.na(.data[[var_name]])) %>%
  group_by(geometry) %>%
  summarize(p = n()/all_time) %>% # proportion of days recorded in time frame
  filter(p > temporal_density) %>% # keep sites that have observations for more than 20% 
  ungroup() %>%
  group_by(geometry) %>%
  slice_head() %>%
  ungroup()

# observed sites
P1 <- st_join(Study_Region_Air_Pollution, 
              temp, join = st_equals) %>%
  filter(!is.na(p)) %>%
  dplyr::select(var_name, Date.Local, geometry) %>%
  filter(!is.na(.data[[var_name]])) %>%
  arrange(Date.Local, geometry)

sites <- st_sfc(unique(st_as_sf(P1)$geometry))
time <- P1 %>%
  group_by(geometry) %>%
  mutate(site_num = cur_group_id()) %>%
  ungroup() %>%
  mutate(time = as.numeric(as.Date(Date.Local) - as.Date("2011-01-01"))+1) %>%
  dplyr::select(time, site_num) %>%
  arrange(time, site_num) %>%
  st_drop_geometry()

a <- ggplot() + 
  geom_sf(data = rect_poly) + 
  geom_sf(data = state_boundary) + 
  geom_sf(data = sites) +
  ggtitle("Region of Considered Ambient Sites")

print(a)

num_sites <- length(sites)

if(num_sites < 50){
  cat("There are", num_sites, "sites retained for model fitting. We recommend using the GMH method.\n")
} else{
  cat("There are", num_sites, "sites retained for model fitting. We recommend using INLA.\n")
}

##-------------------------------- Output --------------------------------------
save(Study_Region_Air_Pollution, P1, num_sites, sites, time, county_boundaries,
     rect_poly,
     file = "Output/pref_samp_data.RData")
cat("\nSaved objects in Output/pref_samp_data.RData\n")