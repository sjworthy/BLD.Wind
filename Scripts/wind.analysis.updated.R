# Code to evaluate the influence of wind patterns on LCM dispersal

# load libraries
#devtools::install_github("matthewkling/windscape")
#install.packages("windscape")
library(windscape)
library(ncdf4)
library(ggplot2)
#library(tidyverse)

# https://matthewkling.github.io/windscape/articles/wind-data.html

# windscape models the average behavior of the wind over the time series and hourly data from many months
# or years captures its variability much better. Downsampled or averaged winds (e.g. monthly means) give poor
# results b/c averaging cancels out winds blowing in opposite directions. 

#### Get the wind data ####
# LCM detected starting in August according to David B. data
# winds are strongly autocorrelated from hour to hour so every 
# third hour sampling loses little information.

# downloads wind data from NCAR's Geoscience Data Exchange.
# ERA data source: (ECMWF) 1940-present, 0.25 degrees (about 28 km), heights of 10m and 100m

wind_10 <- download_wind_data("era5", xlim = c(-87, -66), ylim = c(35, 48),
                           years = 2011:2025, months = 8:11, hours = seq(0, 21, 3), dir = "./wind_data_10m")
wind_100 <- download_wind_data("era5", level = "100m", xlim = c(-87, -66), ylim = c(35, 48),
                              years = 2011:2025, months = 8:11, hours = seq(0, 21, 3), dir = "./wind_data_100m")

#### Convert to wind_series ####
# convert data into a formal wind field time series object
# wind_series is a sequence of wind fields stored as a single SpatRaster: all the u layers (eastward) followed
# by all the v layers (northward)
series_10 = wind_series(wind_10, order = "uuvv")
series_100 = wind_series(wind_100, order = "uuvv")

world = map_data("world")
north_america = subset(world, region %in% c("USA", "Canada"))

ggplot(mean(series_10), aes(x,y))+
  geom_raster(aes(fill = speed))+
  geom_path(data = north_america, aes(long, lat, group = group), color = "white", linewidth = 0.2)+
  geom_wind_trail(color = "white",hours = 24)+
  scale_fill_viridis_c(name = "mean wind\n(m/s)")+
  coord_quickmap(xlim = c(-87, -66), ylim = c(35, 48), expand = FALSE)+
  theme_void()

ggplot(mean(series_100), aes(x,y))+
  geom_raster(aes(fill = speed))+
  geom_path(data = north_america, aes(long, lat, group = group), color = "white", linewidth = 0.2)+
  geom_wind_trail(color = "white",hours = 24)+
  scale_fill_viridis_c(name = "mean wind\n(m/s)")+
  coord_quickmap(xlim = c(-87, -66), ylim = c(35, 48), expand = FALSE)+
  theme_void()
  
#### Convert to wind rose object #####

# In order to estimate wind flows among sites of interest, first convert
# wind time series into a directed connectivity graph representing
# the mean conductance of wind from each cell toward each of its 8 neighbors: the rate at which wind
# moves material from the cell to that neighbor, in units of 1/hour when wind speeds are in m/s

# creating wind_rose object
# trans argument: defines the transformation that turns wind speed into conductance strength.
# default = 1, make conductance proportional to wind speed
# larger powers emphasize strong winds, for example to model seeds that are only released in strong winds
# alternatively, conductance can be made proportional to aerodynamic drag (speed^2)
# or to wind force (speed^3), it can account for threshold speeds above which seed
# abscission is likely to occur, or can ignore speed entirely and consider only direction

# If input speeds are in m/s and trans = 1, then the wind rose conductance values are in units of 1/hours.
# The result is the mean conductance of wind from each cell toward each of its eight neighbors: the rate at which wind
# moves material from the cell to that neighbor.
rose_10 = wind_rose(series_10, trans = 1, filename = "rose.10.tif")

# rose_10 can be read it as
rose_10 = wind_rose("rose.tif")

# maps a wind rose as a field of glyphs, each showing the distribution of flow toward the 8 neighbors
# in a block of grid cells, colored by the direction of net flow
ggplot(rose_10, aes(x, y)) +
  geom_path(data = north_america, aes(long, lat, group = group), color = "gray70", linewidth = 0.2)+
  geom_wind_rose(res = 12) +
  coord_quickmap(xlim = c(-87, -66), ylim = c(35, 48), expand = FALSE)+
  theme_void()

# net_flow: reduces a wind rose to a single vector per cell, the net direction and rate at which the 
# rose moves material, on balance. 
ggplot(net_flow(rose_10), aes(x, y)) +
  geom_raster(aes(fill = speed)) +
  geom_path(data = north_america, aes(long, lat, group = group), color = "white", linewidth = 0.2)+
  geom_wind_trail(color = "white", hours = 24) +
  scale_fill_viridis_c(name = "net flow\n(km/h)") +
  coord_quickmap(xlim = c(-87, -66), ylim = c(35, 48), expand = FALSE)+
  theme_void()

rose_100 = wind_rose(series_100, trans = 1)
ggplot(rose_100, aes(x, y)) +
  geom_path(data = north_america, aes(long, lat, group = group), color = "gray70", linewidth = 0.2)+
  geom_wind_rose(res = 12) +
  coord_quickmap(xlim = c(-87, -66), ylim = c(35, 48), expand = FALSE)+
  theme_void()

ggplot(net_flow(rose_100), aes(x, y)) +
  geom_raster(aes(fill = speed)) +
  geom_path(data = north_america, aes(long, lat, group = group), color = "white", linewidth = 0.2)+
  geom_wind_trail(color = "white", hours = 24) +
  scale_fill_viridis_c(name = "net flow\n(km/h)") +
  coord_quickmap(xlim = c(-87, -66), ylim = c(35, 48), expand = FALSE)+
  theme_void()

#### Adjusting Wind Rose ####
# two optional steps can adjust a wind rose before modeling.
# (1) weight_conductance() scales conductance by a raster of weights between 0 and 1, for example to reduce connectivity
# across open water for terrestrial organisms (download_land_mask() downloads a matching land-water layer).
# (2) downscale() interpolates the wind rose onto a finer grid. It rarely changes least-cost results, but does change
# random walk results, because a random walk's spread depends on cell size.

# downloads a land water layer ont he same grid as the wind data, for use with weight_conductance().
land = download_land_mask("era5", xlim = c(-87, -66), ylim = c(35, 48))
rose_10_land = weight_conductance(rose_10, land)
rose_100_land = weight_conductance(rose_100, land)

#### Least-Cost Path Connectivity ####
# original BLD observation site
BLD.site = cbind(-81.17671003653118,41.711114641962325)

# A least-cost model treats the wind rose as a network of grid cells, where the cost of moving from
# a cell to a neighbor is the inverse of the conductance between them. The least-cost route between two 
# places is the one with the lowest total cost, and its cost is a travel time, in hours if the rose was built
# with trans = 1 from wind speeds in m/s.

# Travel times are best understood as a measure of accessibility by wind. Each step's cost is the time to cross 
# it at the long-run average wind speed in that direction, which includes zeros for all the time the wind spends
# blowing in other directions. A travel time is therefore the time to follow the best route, including time waiting
# at a standstill for the wind direction to align roughly with the direction of travel.

# Travel times are comparable across places and directions, but they don't predict when real particles arrive.

# wind_graph() builds the network, in one of two directions. A "downwind" graph measures travel from the site to
# other places, and an "upwind" graph measures travel from other places to the site. least_cost() maps travel times
# between a site and every grid cell across the landscape. 

down_10 = least_cost(rose_10, BLD.site, "downwind")
paths_10 = least_cost_paths(rose_10, BLD.site, direction = "downwind", n = 500)
up_10 = least_cost(rose_10, BLD.site, "upwind")

d_10 = rbind(data.frame(as.data.frame(down_10, xy = TRUE), direction = "downwind_10: travel time from BLD site"),
             data.frame(as.data.frame(up_10, xy = TRUE), direction = "upwind_10: travel time to BLD site"))

ggplot(d_10, aes(x,y))+
  geom_raster(aes(fill = pmax(hours,10))) + # floor at 10 hours for the log scale
  geom_path(data = north_america, aes(long, lat, group = group), color = "white", linewidth = 0.15)+
  geom_contour(aes(z = hours), color = "black", breaks = c(100,200,500,1000), linewidth = 0.15)+
  annotate("point", BLD.site[1],BLD.site[2], color = "black", size = 1.5)+
  facet_wrap(~direction)+
  scale_fill_gradientn(name = "hours", trans = "log10", values = c(0,.5,.7,.85,1), 
                      colors = c("cyan","dodgerblue","purple","red","orange"))+
  coord_quickmap(xlim = c(-87, -66), ylim = c(35, 48), expand = FALSE)+
  theme_void()+
  theme(strip.text = element_text(margin = margin(4,0,4,0)))

ggplot(as.data.frame(d_10, xy = TRUE), aes(x,y))+
  geom_raster(aes(fill = pmax(d_10,10)))+ # floor at 10 hours for the log scale
  geom_path(data = north.america, aes(long,lat,group = group),color = "black", linewidth = 0.2)+
  geom_wind_path(data = paths_10, alpha = .5, color = "white")+
  annotate("point", BLD.site[1],BLD.site[2], color = "black", size = 3)+
  scale_fill_gradientn(name = "hours", trans = "log10", values = c(0,.5,.7,.85,1), 
                       colors = c("cyan","dodgerblue","purple","red","orange"))+
  coord_quickmap(xlim = c(-87, -66), ylim = c(35, 48), expand = FALSE)+
  theme_void()

# a least-cost windshed maps the fastest wind route between a site and every place in the landscape.
# least_cost() returns the travel time along that route, in hours (for rose built with trans = 1) from winds
# in m/s: downwind, from the site to each cell, and upwind, from each cell to the site. 

down_100 = least_cost(rose_100, BLD.site, "downwind")
up_100 = least_cost(rose_100, BLD.site, "upwind")

d_100 = rbind(data.frame(as.data.frame(down_100, xy = TRUE), direction = "downwind_100: travel time from BLD site"),
             data.frame(as.data.frame(up_100, xy = TRUE), direction = "upwind_100: travel time to BLD site"))

ggplot(d_100, aes(x,y))+
  geom_raster(aes(fill = pmax(hours,10))) + # floor at 10 hours for the log scale
  geom_path(data = north_america, aes(long, lat, group = group), color = "white", linewidth = 0.15)+
  geom_contour(aes(z = hours), color = "black", breaks = c(100,200,500,1000), linewidth = 0.15)+
  annotate("point", BLD.site[1],BLD.site[2], color = "black", size = 1.5)+
  facet_wrap(~direction)+
  scale_fill_gradientn(name = "hours", trans = "log10", values = c(0,.5,.7,.85,1), 
                       colors = c("cyan","dodgerblue","purple","red","orange"))+
  coord_quickmap(xlim = c(-87, -66), ylim = c(35, 48), expand = FALSE)+
  theme_void()+
  theme(strip.text = element_text(margin = margin(4,0,4,0)))

# travel times are a measure of accessibility, not a prediction of when particles arrive: each step's cost is
# the time to cross it at the long-run average wind speed in that direction, including the time the wind spends
# blowing other ways. Small values mean strong connectivity. rate = TRUE returns the inverse, a flow rate, for
# analyses where large values should mean strong connectivity, as they do for random walks. 

# Given several sites, least_cost() maps the travel time to or from the nearest one, for example the windshed
# of a whole population or species range, represented by a set of occurrence points. 

down_range_10 = least_cost(rose_10, locals, direction = "downwind")
down_range_100 = least_cost(rose_100, locals, direction = "downwind")

ggplot(as.data.frame(down_range_10, xy = TRUE), aes(x,y))+
  geom_raster(aes(fill = pmax(hours_10,10)))+
  geom_path(data = north_america, aes(long, lat, group = group), color = "white", linewidth = 0.15)+
  annotate("point",locals[,1],locals[,2], size = 1)+
  scale_fill_viridis_c(name = "hours", trans = "log10", direction = -1)+
  coord_quickmap(xlim = c(-87, -66), ylim = c(35, 48), expand = FALSE)+
  theme_void()

# least_cost_paths() returns the routes behind travel times, as path data that geom_wind_path() draws. By default
# it traces paths between the site and a regular grid of about n points across the domain, which shows the network
# of fastest routes. 

paths_10 = rbind(data.frame(least_cost_paths(rose_10, BLD.site, n = 300, direction = "downwind_10"), windshed = "downwind"),
             data.frame(least_cost_paths(rose_10, BLD.site, n = 300, direction = "upwind_10"), windshed = "upwind"))

head(paths)

# travel time between each vertex and the site: elapsed time on downwind paths, and the time remaining on upwind paths
paths_10$from_site = ifelse(paths_10$windshed == "downwind", paths_10$hours, ave(paths_10$hours,
                                                                                 paths_10$windshed,
                                                                                 paths_10$to, FUN = max) - paths_10$hours)

ggplot(paths_10, aes(x,y))+
  geom_path(data = north_america, aes(long, lat, group = group), color = "gray70", linewidth = 0.15, inherit.aes = FALSE)+
  geom_wind_path(aes(color = pmax(from_site,10)), linewidth = 0.4, arrow = NULL)+
  annotate("point", BLD.site[1],BLD.site[2], color = "red", size = 1.5)+
  facet_wrap(~windshed)+
  scale_fill_viridis_c(name = "hours", trans = "log10", direction = -1, values = c(0,.5,.7,.85,1))+
  coord_quickmap(xlim = c(-87, -66), ylim = c(35, 48), expand = FALSE)+
  theme_void()+
  theme(strip.text = element_text(margin = margin(4,0,4,0)))

# each row is a vertex of a path, ordered in the direction of travel: downwind paths start at the site, and
# upwind paths end there. hours accumulate along each path, and its final value is the travel time between the
# pair. Paths move between neighboring cell centers, in eight directions, so they are built from horizontal,
# vertical, and diagonal segments. 

# The paths from one site form a tree: once two paths meet, they share the rest of their route to or from the site.
# Heavily shared branches are the main corridors of wind transport. (Where two diagonal steps cross between cell
# centers, two branches can appear to cross without meeting).

# Paths can also run to or from chosen points, with to. pairs = "nearest" traces one path for each site, to or
# from the point in to with the shorest travel time, and pairs = "matched" pairs sites and to row by row.
  
#### Random Walks Connectivity #####
# A random walk model instead simulates particles moving through the wind rose. At each step, particles move from
# each cell to its neighbors at rates set by the conductances, so they spread along all routes in proportion to how
# much wind flows along them, rather than only along the fastest one. Particles are removed from the air at a constant
# rate, set by a half-life in hours, and the particles removed from each cell make up its deposition.

# random_walk() has two modes. (1) "pulse" mode, particles are released once and tracked over time, which shows
# how a release spreads and drifts. Here are the airborne particles from a single release after 1, 3, and 7 days,
# with a half-life of three days, each shown releative to its peak density (total airborne mass declines as particles are deposited)

pulse_10 = random_walk(rose_10, BLD.site, mode = "pulse", half_life = 72, iter = 168, record = c(24,72,168))

d_10 = as.data.frame(pulse_10$airborne, xy = TRUE)
d_10 = data.frame(d_10[c("x","y")], hours = rep(c(24,72,168), each = nrow(d_10)), density = unlist(d_10[-(1:2)]))
d_10$hours = factor(paste(d_10$hours, "hours"), levels = paste(c(24,72,168), "hours"))
d_10$density = d_10$density/ave(d_10$density, d_10$hours, FUN = max) # relative to each panel's peak
d_10$density = pmax(d_10$density, 1e-3) # cells the particles haven't reaches are exactly zero

ggplot(d_10, aes(x,y))+
  geom_raster(aes(fill = density))+
  geom_path(data = north_america, aes(long,lat,group = group), color = "white",linewidth = 0.15)+
  annotate("point", BLD.site[1],BLD.site[2],color = "red",size = 1)+
  facet_wrap(~hours)+
  scale_fill_viridis_c(name = "relative\ndensity",trans = "log10",limits = c(1e-3,NA),oob = scales::squish)+
  coord_quickmap(xlim = c(-87, -66), ylim = c(35, 48), expand = FALSE)+
  theme_void()+
  theme(strip.text = element_text(margin = margin(4,0,4,0)))

pulse_100 = random_walk(rose_100, BLD.site, mode = "pulse", half_life = 72, iter = 168, record = c(24,72,168))

d_100 = as.data.frame(pulse_100$airborne, xy = TRUE)
d_100 = data.frame(d_100[c("x","y")], hours = rep(c(24,72,168), each = nrow(d_100)), density = unlist(d_100[-(1:2)]))
d_100$hours = factor(paste(d_100$hours, "hours"), levels = paste(c(24,72,168), "hours"))
d_100$density = d_100$density/ave(d_100$density, d_100$hours, FUN = max) # relative to each panel's peak
d_100$density = pmax(d_100$density, 1e-3) # cells the particles haven't reaches are exactly zero

ggplot(d_100, aes(x,y))+
  geom_raster(aes(fill = density))+
  geom_path(data = north_america, aes(long,lat,group = group), color = "white",linewidth = 0.15)+
  annotate("point", BLD.site[1],BLD.site[2],color = "red",size = 1)+
  facet_wrap(~hours)+
  scale_fill_viridis_c(name = "relative\ndensity",trans = "log10",limits = c(1e-3,NA),oob = scales::squish)+
  coord_quickmap(xlim = c(-87, -66), ylim = c(35, 48), expand = FALSE)+
  theme_void()+
  theme(strip.text = element_text(margin = margin(4,0,4,0)))

# (2) "stream" mode: particles are released continuously, and the model returns the long-run steady state: the share
# of particles airborne over each cell (residence) and the share deposited in each cell (deposition). This suits
# processes that integreate over many releases, such as seed rain or gene flow. Like least-cost models, random walk
# can run in either direction. A downwind walk shows where particles released at the site end up, while an upwind
# walk shows where particles depositied at the site came from (its origin layer).

# The half-life controls how far particles travel: short half-lives keep them close to the source, while long half-lives let them
# spread across the landscape, as they would for long-lived propagules or for gene flow over many generations.
# With trans = 1 and winds in m/s, it is in hours.

down_10 = random_walk(rose_10, BLD.site, mode = "stream", direction = "downwind", half_life = 48)
up_10 = random_walk(rose_10, BLD.site, mode = "stream", direction = "upwind", half_life = 48)

down_100 = random_walk(rose_100, BLD.site, mode = "stream", direction = "downwind", half_life = 48)
up_100 = random_walk(rose_100, BLD.site, mode = "stream", direction = "upwind", half_life = 48)

#### Windsheds #####
# The least cost maps above are windsheds: by analogy to a watershed, the area a site's propagules can reach
# (its downwind windshed), or the area its arriving propagules come from (its upwind windshed). The two windsheds
# for a site are usually very different. Under prevailing westerlies, a site's downwind stretches to the east and
# its upwind windshed to the west, so the places a population can colonize are not the places its immigrants come from

# A random walk windshed instead follows particles diffusing through the wind rose along all routes, in proportion
# to how much wind flows along each, and depositing as they go. In stream mode, random_walk() returns the long
# run result of continuous release from the site. Its deposition layer is the downwind windshed: the probability
# density (per km^2) that a particle released at the site lands in each cell.

down_10 = random_walk(rose_10, BLD.site, mode = "stream", direction = "downwind", half_life = 48)
names(down_10)
up_10 = random_walk(rose_10, BLD.site, mode = "stream", direction = "upwind", half_life = 48)

# Upwind walks with a finite half-life have two layers that describe the upwind windshed, and they answer different
# questions. deposition: how likely a particle released in each cell is to be depositied at the site (by default,
# as a density per km^2 of the site's cell). This asks, "if particles were released here, would they reach the site?"
# origin: the share of the particles deposited at the site that come from each cell (by default, per km^2).
# This asks, "of the particles reaching the site, what share came from here?"

# origin is deposition weighted by how much each cell releases, and normalized. By default, every cell releases the
# same amount per km^2, so the two maps have the same shape. They differ when release varies given as a raster via
# the source argument, such as the abundance of a species that produces the particles: then origin shows where
# the site's immigrants actually come from. 

# Here are the site's random walk windsheds:
d_10 = rbind(data.frame(fortify(down_10)[c("x","y")], value = fortify(down_10)$deposition,
                        windshed = "downwind: where particles released here land"),
             data.frame(fortify(up_10)[c("x","y")], value = fortify(up_10)$origin,
                        windshed = "upwind: where particles landing here come from"))
d_10$value = d_10$values/ave(d_10$value, d_10$windshed, FUN = max) # relative to each windshed's peak

ggplot(d_10, aes(x,y))+
  geom_raster(aes(fill = values))+
  geom_path(data = north_america, aes(long,lat, group = group), color = "white", linewidth = 0.15)+
  annotate("point", BLD.site[1], BLD.site[2], color = "red", size = 1.5)+
  facet_wrap(~windshed)+
  scale_fill_viridis_c(name = "relative\ndensity",trans = "log10",limits = c(1e-4,NA),oob = scales::squish)+
  coord_quickmap(xlim = c(-87, -66), ylim = c(35, 48), expand = FALSE)+
  theme_void()+
  theme(strip.text = element_text(margin = margin(4,0,4,0)))

d_100 = rbind(data.frame(fortify(down_100)[c("x","y")], value = fortify(down_100)$deposition,
                         windshed = "downwind: where particles released here land"),
              data.frame(fortify(up_100)[c("x","y")], value = fortify(up_100)$origin,
                         windshed = "upwind: where particles landing here come from"))
d_100$value = d_100$values/ave(d_100$value, d_100$windshed, FUN = max) # relative to each windshed's peak

ggplot(d_100, aes(x,y))+
  geom_raster(aes(fill = values))+
  geom_path(data = north_america, aes(long,lat, group = group), color = "white", linewidth = 0.15)+
  annotate("point", BLD.site[1], BLD.site[2], color = "red", size = 1.5)+
  facet_wrap(~windshed)+
  scale_fill_viridis_c(name = "relative\ndensity",trans = "log10",limits = c(1e-4,NA),oob = scales::squish)+
  coord_quickmap(xlim = c(-87, -66), ylim = c(35, 48), expand = FALSE)+
  theme_void()+
  theme(strip.text = element_text(margin = margin(4,0,4,0)))

# These windsheds point the same ways at the least-cost ones, but they measure something different. A least-cost
# map gives every place a travel time, however remote. A random walk map gives the share of the site's material
# that actually gets there, which falls off steeply with distance as particles are deposited along the way (note
# the log scale). The half-life sets the windshed's reach: short half-lives keep it close tot he site, and long
# ones extend it across the landscape

# Like least_cost(), random_walk() accepts several sites, releasing one unit from each grid cell that contains a
# site. For uneven release, such as from a population whose abundance varies across its range, give init as a
# raster of release amounts on the rose's grid:

abundance = rose[[1]]*0 # a raster on the rose's grid
abundance[terra::cellFromXY(abundance, locals)] = c(5,1,2,1,3)
range_windshed = random_walk(rose_10, abundance, mode = "stream", half_life = 48)

# random_walk_paths() is the random walk counterpart to least_cost_paths(), and returns path data in a similar
# layout (trail,path, step, x and y), for drawing with geom_wide_path(). Despite its name, it involves no randomness.
# It doesn't simulate the zigzagging paths of individual particles. It traces streamlines of the walk's net flux
# of material: the average routes along which material moves. Running it twice gives identical results.

# Without to, random_walk_paths() places the ends of n paths in proportion to where material is deposited (or
# leaves the domain), so each path carries an equal share of the released material. The density of paths shows
# where material goes, and a dot at the end of each pth shows where its share lands.

rw_paths = rbind(data.frame(random_walk_paths(rose_10, BLD.site, n = 150, half_life = 48), windshed = "downwind"),
                 data.frame(random_walk_paths(rose_10, BLD.site, n = 150, half_life = 48, direction = "upwind"),
                            windshed = "upwind"))
# where each path's material lands (downwind) or originates (upwind)
id = paste(rw_paths$windshed, rw_paths$path)
ends = rw_paths[ifelse(rw_paths$windshed == "downwind", !duplicated(id, fromLast = TRUE), !duplicated(id)),]

ggplot(rw_paths, aes(x,y))+
  geom_path(data = north_america, aes(long, lat, group = group), color = "gray70", linewidth = 0.15, inherit.aes = FALSE)+
  geom_wind_path(alpha = 0.5, linewidth = 0.3, arrow = NULL)+
  geom_point(data = ends, size = 0.3, color = "dodgerblue")+
  annotate("point", BLD.site[1], BLD.site[2], color = "red", size = 1.5)+
  facet_wrap(~windshed)+
  coord_quickmap(xlim = c(-87, -66), ylim = c(35, 48), expand = FALSE)+
  theme_void()+
  theme(strip.text = element_text(margin = margin(4,0,4,0)))

# The two models answer different questions about the route between two places. A least-cost path is the single
# fastest route. A random walk path is the average route of the material that actually makes the trip, which spreads
# across all routes. Given the same destination with to, the differences is easy to see. Least-cost paths are built
# from grid steps and can zigzag where the fastest route lies between two neighbor directions. Random walk paths
# are smooth, and can depart widely from the fastest route. Paths to chosen points no longer carry equal shares
# of material, so with to, the density of random walk paths has no meaning. Points the material doesn't reach
# can't be traced and are dropped with a warning. 

# Paths sample the flow of material at a few places. To map it everywhere, random_walk() returns the net flux 
# with flux = TRUE: the direction and rate at which material moves through each cell. It's a wind_field, so the
# wind field layers draw it. Flux spans orders of magnitude, from near the site to the windshed's fringes, so its
# clearer to show its magnitude as line width (heere on a square-root scale) and draw all trails the same length.
# Arrowheads don't shrink with line width, so they're left off here; material flows outward from the site.

down_10 = random_walk(rose_10, BLD.site, mode = "stream", half_life = 48, flux = TRUE)

ggplot(down_10$flux, aes(x,y))+
  geom_path(data = north_america, aes(long, lat, group = group), color = "gray70",linewidth = 0.15, inherit.aes = FALSE)+
  geom_wind_trail(aes(linewidth = after_stat(speed)), fixed_length = TRUE, res = 25, arrow = NULL, lineend = "round")+
  annotate("point", BLD.site[1],BLD.site[2], color = "red", size = 1.5)+
  scale_linewidth(trans = "sqrt", range = c(0,2), guide = "none")+
  coord_quickmap(xlim = c(-87, -66), ylim = c(35, 48), expand = FALSE)+
  theme_void()

# Flux shows the transport that produces a windshed, which its shape alone doesn't: across the flanks of a plume,
# for example, material moves mostly downwind rather than sideways toward lower density. For an upwind walk (which
# requires a finite half_life), flux is the transport of a material that ends up at the site, showing the routes
# by which it arrives.

# To compare windsheds across many sites, ws_summarize() reduces a windshed to summary statistics including the 
# distance and bearing from the site to its centroid, and the windshed's mean bearing and spread of bearings.
# It expects large values to mean strong connectivity, so use rate = TRUE for least-cost windsheds:

ws_summarize(least_cost(rose_10, BLD.site, rate = TRUE), BLD.site)[c("centroid_distance","centroid_bearing")]
ws_summarize(down_10$deposition, BLD.site)[c("centroid_distance","centroid_bearing")]

#### Pairwise Connectivity #####
# Many ecological questions about wind concern a set of sites rather than a single one. Does wind explain gene
# flow or genetic differentiation among populations? Do pathogens or pests spread along the routes wind favors?
# Are communities more similar where wind links them strongly? Each of these compares a pairwise matrix of wind
# connectivity among sites with a pairwise matrix of ecological data.

# For a set of sites, such as sampled populations, pairwise_least_cost() and pairwise_random_walk() estimate
# wind connectivity between every pair, as matrices in which element [i,j] describes flow from site i to site j.
# Because wind connectivity is directional, these matrices are asymmetric([j,i] can differ strongly from [i,j]).
# Element [i,j] is the travel time from site i to site j, so row i describes travel downwind from site i, and 
# column j describes travel upwind to site j. That's why, unlike least_cost(), this funciton has no direction
# argument: the matrix covers both.

# read in site data
locals = read.csv("Formatted.Data/unique.FIA.FAGR.locals.csv", row.names = 1)

# The two models place sites on the wind grid differently. pairwise_least_cost() uses each site's actual location:
# it adds the sites to the wind graph as a node of its own, linked to the centers of nearby grid cells, and to other sites
# close by, by travel times computed exactly for the local wind. It therefore distinguishes sites that are close
# together, even within the same grid cell. With snap = TRUE, sites are instead moved to the centers of their cells,
# as in other least-cost tools. 

# pairwise_least_cost() returns a matrix of least-cost wind travel times between every pair of sties, in hours
# (for a rose built with trans = 1 from wind in m/s)

# least-cost travel times, in hours:
hours_10 = pairwise_least_cost(wind_graph(rose_10), locals)
round(hours_10[1:5,1:5])

hours_10 = pairwise_least_cost(rose_10, locals)
round(hours_10[1:5,1:5])

hours_10 = pairwise_least_cost(rose_10, locals, snap = TRUE)
round(hours_10[1:5,1:5])

# Snapped, the first two sites are zero hours apart, with identical travel times to and from the third site.
# Placed at their actual locations, they get distinct travel times, which change smoothly as sites move.

hours_100 = pairwise_least_cost(wind_graph(rose_100), locals)
round(hours_100[1:5,1:5])

routes = rbind(data.frame(least_cost_paths(rose_10, locals[1, , drop = FALSE],
                                           locals[2, , drop = FALSE]), route = "site 1 to site 2"),
               data.frame(least_cost_paths(rose_10, locals[2, , drop = FALSE],
                                           locals[1, , drop = FALSE]), route = "site 2 to site 1"))

routes$trail = as.integer(factor(routes$route))

ggplot(routes, aes(x,y))+
  geom_path(data = north_america, aes(long,lat,group = group), color = "white",linewidth = 0.15)+
  geom_wind_path(aes(color = route),linewidth = 0.8)+
  annotate("point", locals[,1],locals[,2],color = "gray40",size = 0.8)+
  annotate("text", locals[1:2,1], locals[1:2,2], label = 1:2, vjust = -0.8)+
  scale_color_manual(values = c("darkorange","dodgerblue"))+
  coord_quickmap(xlim = c(-87, -66), ylim = c(35, 48), expand = FALSE)+
  theme_void()

# Travel times are a measure of accessbility, small for well connected pairs. rate = TRUE returns the inverse,
# a flow rate, which is large for well connected pairs, matching the orientation of random walk connectivity.

# A random walk moves particles from cell to cell, so pairwise_random_walk() treats each site as the grid cell 
# it falls in. For sites only a few cells apart, the distances and directions between cell centers can differ 
# noticeably from those between the sites themselves, and sites in the same cell get identical rows and columns.
# Distances and directions among sites a few cells apart are distorted
# check_cell_distance() reports how much the grid distorts distances among a set of sites:

check_cell_distance(rose_10, locals)
check_cell_distance(rose_100, locals)

# If most distance discrepancies are under 2.5%, then the grid works. When many pairs are affected, a finer grid,
# from finer wind data or from downscale(), separates nearby sites. But a random walk's spread depends on cell size,
# so changing the resolution changes the model as well as the grid.

# Random walk deposition, the density of particles released at each site that are deposited at each other site.
# The diagonal of the deposition matrix is each site's self-retention: the density of its own release depositied
# in its own grid cell. It is usually much larger than the other values, but the tests below ignore diagonals.
# By default, element [i,j] is the probability density (per km^2) that a particle released at site i is deposited at site j.

deposition_10 = pairwise_random_walk(rose_10, locals, half_life = 48)
signif(deposition_10[1:5,1:5],2)
deposition_100 = pairwise_random_walk(rose_100, locals, half_life = 48)
signif(deposition_100[1:5,1:5],2)

# A half-life is required under the default value = "deposition", since without it nothing is deposited.
# value = "residence" instead gives the time particles from site i spend airborne over site j, which works without
# a half-life. Values are per km^2 of the destination's grid cell (density = TRUE), because a larger cell catches
# more of the particles passing over it; on a longitude/latitude grid, cell area shrinks toward the poles, so 
# per-cell values would favor low-latitude destinations. Deposition spans many orders of magnitude, from relatively
# large values for close downwind neighbors to vanishingly small ones for distant upwind neighbors, so its usually
# analyzed on a log scale.

# The two models measure different things: the speed of the best route, versus the share of material that arrives
# along all routes, net of deposition on the way. Plotting one against the other shows how they related for sites.
# The models largey agree on which paris are well connected, but not on how connectivity scales. Among poorly
# connected pairs, ranodm walk connectivity falls off far faster that flow rate, so it concentrates on near,
# downwind neighbors. Reaching a distant upwind site requires material to spread against or across the prevailing
# wind, which becomes exponentially unlikely with distance, which a least-cost route can always wait out the wind.
# Deposition along the way adds to this, but only modestly: a longer half-life flattens the curve only slightly.
# The models also diverge where the fastest route is narrow or roundabout, so that little material actually follows it.

# Least-cost connectivity suits questions about accessibility, and handles sites taht are close together.
# Random walk connectivity suits questions about how much material is exchanged, such as dispersal or
# gene flow, especially when deposiiton along the way matters. Where the choice isn't clear, testing both is informative.

#### Testing Hypotheses ####
# Pairwise wind connectivity can be compared with pairwise ecological data, such as genetic differentiation or
# gene flow, to test whether wind shaped ecological patterns. windscape provides tools for testing several kinds
# of hypotheses. (1) flow: is directional wind connectivity related to directional ecological flow, 
# such as gene flow or the spread of a pathogen? Compare the asymmetric matrices directly. 
# (2) isolation: are pairs of sites poorly connected by wind in both directions more
# differentiated, for example genetically? pairwise_means() converts an asymmetric matrix into a symmetric one
# by averaging the two directions, isolating the effects strength. (3) asymmetry: are directional imbalances 
# in wind connectivity related to imbalances in ecological flow? pairwise_ratios() converts a matrix into 
# log ratios of the two directions, log(x[i,j]/x[j,i]), isolating the effects of direction.

# pairwise_ratios() also accepts a vector of site attributes, returning the log ratio of each pair's values.
# This supports site-level hypotheses such as whether sites that receive more wind than they send, being downwind
# of the others, have higher genetic diversity.

# The values in a pairwise matrix aren't independent, since each site contributes to many pairs, so ordinary
# correlation tests overstate significance. mantel_test() tests assess significance by permutating sites,
# rearranging the rows and columns of one matrix together. Unlike most Mantel implementations, it handles
# asymmetric matrices and partial tests with several control matrices (z), such as geographic distance or
# environmental distance. Diagonals are ignored. 

# Here, we run each test against simulated random data, using geographic distance as
# a control variable for the flow and isolation tests.

set.seed(1)
distance_10 = point_distance(locals)
gene_flow_10 = matrix(runif(100),10) # simulated gene flow
gene_diff_10 = pairwise_means(matrix(runif(100),10)) # simulated genetic differentiation

flow_10 = mantel_test(deposition_10, gene_flow_10, z = list(distance_10))
isolation_10 = mantel_test(pairwise_means(hours_10),gene_diff_10, z = list(distance_10))
asymmetry_10 = mantel_test(pairwise_ratios(hours_10), pairwise_ratios(gene_flow_10))

sapply(list(flow = flow_10, isolation = isolation_10, asymmetry = asymmetry_10), 
       function(x), round(c(stat = x$stat, p.value = x$p.value), 3))

# To demonstrate, we'll simulate gene flow that partly reflects wind connectivity, and genetic differentiation
# that is low where gene flow is high

set.seed(1)
n = nrow(locals)
log_flow = log(deposition_10) + rnorm(n^2, sd = 8) # wind signal plus noise
gene_flow = exp(log_flow)
gene_diff = pairwise_means(matrix(rnorm(n^2, sd = 4), n)) - pairwise_means(log_flow)
distance = point_distance(locals) # km

# now we test each hypothesis, controlling for geogrpahic distance in the flow and isolation tests, since
# nearby sites tend to be both well connected by wind and ecological similarity. (Distance control is unneeded
# for the asymmetry test, since pairwise_ratios() gnerates reciprocally symmetrical matrices that, by 
# construction are uncorrelated with symmetric covariates like distance.)

test = list(flow = mantel_test(log(deposition_10), log(gene_flow), z = list(distance)),
            isolation = mantel_test(log(pairwise_means(hours_10)), gene_diff, z = list(distance)),
            asymmetry = mantel_test(pairwise_ratios(deposition_10), pairwise_ratios(gene_flow)))

sapply(tests, function(x) round(c(stat = x$stat, p.value = x$p.value), 3))

# A few points matter for real analyses:
# (1) Orientation: Travel times are small for well-connected pairs, and deposition and flow rates are large.
# The isolation test above expects a positive correlation, because pairs that take longer to reach each other
# should be more differentiated; with deposition it would be negative. Using rate = TRUE for least-cost
# matrices puts both models in the same orientation.
# (2) Transofmrations: Connectivity values are strongly skewed, and deposition spans many orders of magnitude,
# so log transformations usually make relationships closer to linear. Mantel tests use Pearson correlation by
# default; method = "spearman" tests rank correlation instead.
# (3) Power: Mantel tests have limited power with few sites. The number of permutations (nperm, default 999)
# sets the resolution of p-values: a p-value of 0, as above means no permutation matched the observed correlation,
# and is better reported as p < 0.0001
# (4) Model settings: Results can depend on the model and its settings, such as half_life and trans. Choose these
# from the biology of the system where possible, and report how sensitve results are to them, rather than 
# searching for the setting that fit best.

#### Connectivity Models in Depth #####
# Both models start from the same quantity: the wind_rose's conductance from each grid cell toward each of its
# eight neighbors, giving the average rate at which wind moves material from the cell to that neighbor. With the
# default trans = 1 in wind_rose() and wind in m/s, conductance is in units of 1/hour, and the models' times
# are in hours. With other choices of trans, they are in relative units, which still compare across places and directions.

# The least cost functions build the graph from a rose automatically. wind_graph() builds it explicitly, which can
# save time when making many calls on a large grid; pass the graph in place the rose. 

# Least cost travel times are a measure of accessbility by wind, not a prediction of how long particles take to
# arrive. Each link's conductance is a long-run average, including zero for all the time the wind spends blowing
# other ways. A travel time is therefore the time to fllow the best route, including the time spend waiting, in 
# effect, for the wind to blow int he direction of travel. Real particles riding a single favorable wind event
# can arrive much faster, but most particles never arrive at all.

# What travel times do capture well is the relative ease of wind transport between places, in consistent units
# that compare across places and directions. This makes them well suited to mapping windsheds and to comparing
# connectivity among pairs of sites.

# The air is always turbulent, but windscape models only the resolved wind: the mean flow within each grid cell and time
# step of the wind data, summarized over time in the wind rose. The two models use it differently.
# A least-cost model is purely advective. It traces the single most favorable route through the wind rose, with
# no dispersion at all, so turbulence has no natural place in it.
# Veritcal turbulence isn't represented either. Updrafts that lift particles high into the atmostphere drive
# much long-distance dispersal, and the chance of uplift depends on a particle's settling velocity relative to
# the strength of turbulence. Choosing wind data from a height that matches where dispersal happens is the main
# way to accoutn for the vertical dimension.





#### Check site distances ####

# read in site data
locals = read.csv("Formatted.Data/unique.FIA.FAGR.locals.csv", row.names = 1)

# need locals within the bounds of the rose data which differs from the wind data
locals.2 = locals %>% 
  filter(LON >= -89.84413, LON <= -66.09416,
         LAT >=37.15325, LAT <= 45.89519)

# this is too many sites and needs 60.4 Gb to run
# randomly selecting 1 plot from each state, unit, county, combo
set.seed(13)

sampled.locals = locals.2 %>%
  group_by(STATECD, UNITCD, COUNTYCD) %>%
  slice_sample(n = 1) %>%
  ungroup()
# gives 536 sites compared to 87,955

# subset for just the LON/LAT columns as a two column matrix of site coordinates
sites = cbind(x = sampled.locals$LON, y = sampled.locals$LAT)

# check if any sites are not found in rose
cells <- terra::cellFromXY(rose, sites)
table(is.na(cells))

# check how the wind rose resolution will work for these sites
check_cell_distance(rose, sites)

# Total point pairs: 143380
# Point pairs in the same grid cell: 107 (0.0746%)
# Distribution of cell-point distance discrepancies:
#0--1%: 46605 (32.5%)
#1--2.5%: 45552 (31.8%)
#2.5--5%: 29055 (20.3%)
#5--10%: 14756 (10.3%)
#10--25%: 5927 (4.13%)
#25--Inf%: 1485 (1.04%)

# try to see which cells have multiple sites
cells <- terra::cellFromXY(rose, sites)
sort(table(cells))

sampled.locals$cells = cells

# filter out sites in the same cell, choose first locations
sampled.locals.2 = sampled.locals %>%
  group_by(cells) %>% 
  slice(1) %>% 
  ungroup()

# 442 sites

# subset for just the LON/LAT columns as a two column matrix of site coordinates
sites.2 = cbind(x = sampled.locals.2$LON, y = sampled.locals.2$LAT)

# check if any sites are not found in rose
cells <- terra::cellFromXY(rose, sites.2)
table(is.na(cells))

# check how the wind rose resolution will work for these sites
check_cell_distance(rose, sites.2)

#Total point pairs: 97461
#Point pairs in the same grid cell: 0 (0%)
#Distribution of cell-point distance discrepancies:
#0--1%: 32536 (33.4%)
#1--2.5%: 31424 (32.2%)
#2.5--5%: 19213 (19.7%)
#5--10%: 9579 (9.83%)
#10--25%: 3851 (3.95%)
#25--Inf%: 858 (0.88%)

# downscale the rose data and try check_cell_distance again
rose.2 = downscale(rose, 5)
check_cell_distance(rose.2, sites.2)

# still have some pairs with high distance error, but 96.7% of site pairs have distance discrepancy of < 2.5%
# choosing this as a compromise resolution so computation is still possible on a local computer
#Total point pairs: 97461
#Point pairs in the same grid cell: 0 (0%)
#Distribution of cell-point distance discrepancies:
#0--1%: 83081 (85.2%)
#1--2.5%: 11247 (11.5%)
#2.5--5%: 2308 (2.37%)
#5--10%: 659 (0.676%)
#10--25%: 154 (0.158%)
#25--Inf%: 12 (0.0123%)

#### Building a Wind Graph ####
# A wind graph is a transitionLayer as defined in the gdistance package.
# Need to choose between downwind and upwind connectivity model. There are
# inversions of the same idea: the outbound wind (downwind) conductance from 
# site A to site B is the same thing as the inbound (upwind) conductance arriving
# to site B and site A. 

downwind = wind_graph(rose.2, direction = "downwind")
#saveRDS(downwind, "downwind.rds")
upwind = wind_graph(rose.2, direction = "upwind")
#saveRDS(upwind, "upwind.rds")

#### Estimating Wind Connectivity ####
# The wind_graph created above is the final wind connectivity model and can be
# used to estimate rates of wind transport among sites. This package supports two
# algorithms: least cost path (LCP) and random walk (RW). Because wind involves
# directional flow, wind connectivity has to be represented by a "directed cyclic"
# graph, which makes it impossible to use circuit theory-based algorithms that are
# commonly used in other landscape connectivity applications

# The LCP algorithm finds the fastest wind travel route across a landscape, 
# based on the local connectivity between each cell and its neighbors. It is
# computationally efficient, and represents the speed at which the first air
# particles would arrive at site after diffusing across the landscape from a 
# given origin location, given certain assumptions.

# The RW method instead runs a stepwise simulation. It is computationally much slower
# but it captures the full distribution of particles diffusing in different
# directions rather than simply the speed of the first, fastest particles to reach a site.

# least_cost_surface() and least_cost_distance() both calculate wind LCP but for
# different data structures. For wind models constructed with trans = 1, they
# produce results in units of travel time between grid cells

# going to use a downwind model that will calculate travel times from the 
# focal site to cells across the landscape. least_cost_surface() calculates the
# least cost distance between a set of user-defined sites (one or more point locations)
# and every grid cell across the region, producing a wall-to-wall raster of wind cost-distance.

# The user defined site is Hemlock Ridge Park, a Lake County Ohio Metropark
# Probable location of where BLD was first found.

BLD.site = matrix(c(-81.17671003653118,41.711114641962325),ncol = 2)
downwind_hrs = least_cost_surface(downwind,BLD.site)

# restructure the data and plot
d = downwind_hrs %>% 
  setNames("downwind") %>% 
  as.data.frame(xy=T) %>% 
  gather(direction, wind_hours, -x, -y)

range(d$wind_hours)
# 0.0000 814.8005

ggplot(d)+
  geom_raster(aes(x,y,fill = wind_hours))+
  geom_contour(aes(x,y,z = wind_hours), bins = 20, color = "white", linewidth = .25)+
  geom_point(data = as.data.frame(BLD.site), aes(V1,V2))+
  coord_fixed(ratio = 1.2)+
  scale_fill_gradientn(colors = c("yellow", "red", "blue", "black"))+
  theme_classic()

# least_cost_distance() calculates wind travel times between every pair of sites
# in a user-specified set of locations. It returns an asymmetric matrix in 
# which element [i,j] represents the cost-distance from the ith to the jth site.
# values represent hours of travel time.

wind_time = least_cost_distance(downwind, sites.2)
range(wind_time, na.rm = TRUE)
# 2.067288 1288.772689

# RW is implemented via the windscape function random_walk(). It involves an
# iterative computation, with "particle mass" diffusing from cells to their
# neighbors at each iteration, in proportion to local directional wind conductance.

# We need to specify the initial conditions (the starting distribution of the
# particle mass), the number of iterations, and the simulation mode. As an example,
# let's start with one unit of particle mass in a single central site and run a 
# random walk for 600 iterations, recording the distribution of particle mass every
# 100 iterations. Default mode = "pulse", which models the fleeting
# diffusion of the particle mass that is initially present. Mode = "ratchet" runs
# a propagating simulation in which local particle mass never declines in any cell
# with every location continuing to transmit mass at the cumulative maximum rate;
# this is more akin to a biological process in which dispersing particles reproduce
# locally after establishment, or in which a continuous stream of particles is 
# released from the original source at every time step. 

# run the RW computation
walk = random_walk(rose.2, init = BLD.site, iter = 600, record = seq(100,600,100))

# plot the results

walk %>%
  as.data.frame(xy = T) %>%
  gather(layer, value, -x, -y) %>%
  mutate(layer = paste0(layer, " (", round(as.integer(str_remove(layer, "iter")) * iter_length(walk)), " hours", ")"),
         layer = factor(layer, levels = unique(layer))) %>%
  ggplot(aes(x, y, fill = value)) +
  geom_raster() +
  annotate(geom = "point", x = BLD.site[1], y = BLD.site[2], color = "red", size = .5) +
  facet_wrap(~layer, nrow = 2) +
  scale_fill_viridis_c(trans = "sqrt") +
  theme_minimal() +
  labs(fill = "mass", x = NULL, y = NULL)

# run the RW computation
walk.ratchet = random_walk(rose.2, init = BLD.site, mode = "ratchet", iter = 600, record = seq(100,600,100))

# plot the results

walk.ratchet %>%
  as.data.frame(xy = T) %>%
  gather(layer, value, -x, -y) %>%
  mutate(layer = paste0(layer, " (", round(as.integer(str_remove(layer, "iter")) * iter_length(walk)), " hours", ")"),
         layer = factor(layer, levels = unique(layer))) %>%
  ggplot(aes(x, y, fill = value)) +
  geom_raster() +
  annotate(geom = "point", x = BLD.site[1], y = BLD.site[2], color = "red", size = .5) +
  facet_wrap(~layer, nrow = 2) +
  scale_fill_viridis_c(trans = "sqrt") +
  theme_minimal() +
  labs(fill = "mass", x = NULL, y = NULL)

#### Focus on least_cost_distance ####

# Need to add the original site as one of the sites for BLD
sampled.locals.3 = sampled.locals.2
sampled.locals.3[443,] = list(39,NA,85,NA,NA,41.711114641962325,-81.17671003653118,NA)
# 443 sites

write.csv(sampled.locals.3, file = "./Formatted.Data/sampled.locals.3.csv")

# manually added infection year column to sampled.locals.3 to make sampled.locals.4
sampled.locals.4 = read.csv("Formatted.Data/sampled.locals.4")

# subset for just the LON/LAT columns as a two column matrix of site coordinates
sites.3 = cbind(x = sampled.locals.3$LON, y = sampled.locals.3$LAT)

# check if any sites are not found in rose
cells <- terra::cellFromXY(rose, sites.3)
table(is.na(cells))

# check how the wind rose resolution will work for these sites
check_cell_distance(rose, sites.3)

#Total point pairs: 97903
#Point pairs in the same grid cell: 0 (0%)
#Distribution of cell-point distance discrepancies:
#0--1%: 32689 (33.4%)
#1--2.5%: 31567 (32.2%)
#2.5--5%: 19308 (19.7%)
#5--10%: 9614 (9.82%)
#10--25%: 3863 (3.95%)
#25--Inf%: 862 (0.88%)

# downscale the rose data and try check_cell_distance again
check_cell_distance(rose.2, sites.3)

# still have some pairs with high distance error, but 96.8% of site pairs have distance discrepancy of < 2.5%
# choosing this as a compromise resolution so computation is still possible on a local computer
#Total point pairs: 97903
#Point pairs in the same grid cell: 0 (0%)
#Distribution of cell-point distance discrepancies:
#0--1%: 83443 (85.2%)
#1--2.5%: 11312 (11.6%)
#2.5--5%: 2320 (2.37%)
#5--10%: 662 (0.676%)
#10--25%: 154 (0.158%)
#25--Inf%: 12 (0.0123%)

# least_cost_distance() calculates wind travel times between every pair of sites
# in a user-specified set of locations. It returns an asymmetric matrix in 
# which element [i,j] represents the cost-distance from the ith to the jth site.
# values represent hours of travel time.

wind_time.2 = least_cost_distance(downwind, sites.3)
range(wind_time.2, na.rm = TRUE)
# 2.067288 1288.772689



# extract out the wind_time from first observation site to all other sites





#### Testing Statistical Relationships ####

# Does wind connectivity predict order of invasion/symptom observation?



# time distance in hours like the wind and how it relates to wind flow, wind speed, wind asymmetry

# steps
# 1. nematodes disperse in fall of year 1
# 2. symptoms observed in spring of year 2

# Does wind connectivity predict order of invasion?
# for each site calculate wind_time from the original outbreak to the site and
# year disease was first observed. 

# If wind contributes to spread, sites with lower wind_time should generally become
# infected earlier than sites with higher wind time. 

# Year ~ Geographic Distance
# Year ~ Wind_Time
# Year ~ Geographic Distance + Wind Time 


# BLD is likely to appear at sites that are most accessible by fall wind dispersal
# from sites that were already infected that same fall. Comparing whether a site
# was connected by wind before it became infected.

# For every site detected in year Y:
# Potential source sites are those detected in years < Y
# compute the wind travel time from each of those previously infected sites
# Ask whether the site had strong wind connectivity to the infected network before  it became infected

# Dataframe would be Site, Detection Year, minimum wind_time from infected sites the previous fall
# minimum wind_time, mean wind_time to infected sites,
# number of infected sites reachable within 12 h
# number reachable within 24 h

# This becomes a discrete-time survival model. Each site contributed one record per year until infection

# would need to control geographic distance since probably correlated with wind_time

# For each site, calculate minimum wind_time from any previously infected site


