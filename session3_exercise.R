# =====================================================================
# Session 3: Testing Bergmann's rule, step by step
# Macroecology, Macroevolution and Conservation workshop, CES, IISc
#
# This script does the whole hands-on exercise in plain R, without
# hidden functions. Run it line by line in RStudio and read the
# comments as you go.
#
# Before you start: put this script in a folder that also contains a
# "data" folder with these four files (download them from the
# Session 3 page):
#   grid_summary.csv, species_traits.csv, local_assemblages.csv,
#   land_cells.csv
# Then, in RStudio: Session > Set Working Directory > To Source File
# Location.
#
# Data: TetrapodTraits database (Moura et al. 2024, PLOS Biology,
# doi:10.1371/journal.pbio.3002658), CC BY 4.0.
# =====================================================================


# ---- Setup -------------------------------------------------------------
# Packages for Steps 6 and 7 (installed only if missing)
for (pkg in c("spdep", "spatialreg")) {
  if (!requireNamespace(pkg, quietly = TRUE)) install.packages(pkg)
}

grid_data    <- read.csv("data/grid_summary.csv")
species_data <- read.csv("data/species_traits.csv")
local_data   <- read.csv("data/local_assemblages.csv")

# Keep grid cells with at least 5 species, so medians are stable
grid_data <- grid_data[grid_data$n_species >= 5, ]

# Body mass is on a log10 scale: 1 = 10 g, 2 = 100 g, 3 = 1 kg


# ---- Step 1: choose your animals ---------------------------------------
# "Amphibians", "Birds", "Mammals" or "Squamates" (lizards and snakes)
my_group <- "Birds"

# Write down your prediction before going on!


# ---- Why an equal-area grid? -------------------------------------------
# Area of a 1 x 1 degree cell at different latitudes
latitude <- c(0, 15, 30, 45, 60, 75)
data.frame(latitude, area_km2 = round(111.32^2 * cos(latitude * pi / 180)))
# The data use an equal-area grid instead, so every cell is comparable.


# ---- Step 2: one place versus the whole world --------------------------
unique(local_data$place)          # the places you can choose from
my_place <- "Bengaluru"

world_mass <- species_data$log_mass[species_data$group == my_group &
                                    species_data$marine_only == 0]
here_mass  <- local_data$log_mass[local_data$group == my_group &
                                  local_data$place == my_place]
length(here_mass)                 # how many species live there?

breaks <- seq(-2, 9, by = 0.5)
world_pct <- 100 * table(cut(world_mass, breaks)) / length(world_mass)
here_pct  <- 100 * table(cut(here_mass,  breaks)) / length(here_mass)
barplot(rbind(world_pct, here_pct), beside = TRUE,
        col = c("grey80", "steelblue"), las = 2, cex.names = 0.6,
        legend.text = c("World", my_place), ylab = "Percentage of species")


# ---- Step 3: map body size ----------------------------------------------
d <- grid_data[grid_data$group == my_group & grid_data$grain_km == 110, ]
head(d)   # one row per cell: location, number of species, median mass

colours <- hcl.colors(10, "RdYlBu", rev = TRUE)
cell_class <- cut(d$median_log_mass, breaks = 10, labels = FALSE)
plot(d$lon, d$lat, col = colours[cell_class], pch = 15, cex = 0.3, asp = 1,
     xlab = "Longitude", ylab = "Latitude",
     main = paste(my_group, "- median body mass per cell"))


# ---- Step 4: test Bergmann's rule ---------------------------------------
d$abs_lat <- abs(d$lat)           # distance from the equator

cor(d$abs_lat, d$median_log_mass) # the correlation, r

model <- lm(median_log_mass ~ abs_lat, data = d)
summary(model)                    # slope and p-value

plot(d$abs_lat, d$median_log_mass, pch = 16, cex = 0.3,
     col = adjustcolor("steelblue", 0.3),
     xlab = "Distance from the equator (degrees)",
     ylab = "Median body mass (log10 g)")
abline(model, col = "red", lwd = 2)


# ---- Step 5: change the grid size ---------------------------------------
for (grain in c(110, 220, 440, 880)) {
  dg <- grid_data[grid_data$group == my_group & grid_data$grain_km == grain, ]
  r  <- cor(abs(dg$lat), dg$median_log_mass)
  cat(grain, "km:", nrow(dg), "cells, r =", round(r, 2), "\n")
}


# ---- Step 6: are neighbouring cells independent? ------------------------
library(spdep)

# Neighbours: the grid is a regular lattice, so each cell's neighbours
# are the (up to) 8 cells around it. Each block ID is "column row".
grid_neighbours <- function(d) {
  rc  <- do.call(rbind, strsplit(d$block, " "))
  col <- as.integer(rc[, 1]); row <- as.integer(rc[, 2])
  key <- paste(col, row)
  nb  <- vector("list", nrow(d))
  for (dc in -1:1) for (dr in -1:1) {
    if (dc == 0 && dr == 0) next
    j  <- match(paste(col + dc, row + dr), key)   # the neighbouring cell
    ok <- which(!is.na(j))
    nb[ok] <- Map(c, nb[ok], j[ok])
  }
  nb <- lapply(nb, function(x) if (length(x)) sort(as.integer(x)) else 0L)
  class(nb) <- "nb"
  attr(nb, "region.id") <- as.character(seq_len(nrow(d)))
  attr(nb, "sym") <- TRUE
  nb
}

nb <- grid_neighbours(d)
summary(card(nb))                 # how many neighbours do cells have?
# A few island cells have no neighbours; zero.policy = TRUE allows this
weights <- nb2listw(nb, style = "W", zero.policy = TRUE)

# Moran's I on the residuals: what latitude doesn't explain
moran.test(residuals(model), weights, zero.policy = TRUE)

# Map the residuals: purple = smaller, green = larger than predicted
res_colours <- hcl.colors(10, "PRGn")
res_class   <- cut(residuals(model), breaks = 10, labels = FALSE)
plot(d$lon, d$lat, col = res_colours[res_class], pch = 15, cex = 0.3,
     asp = 1, xlab = "Longitude", ylab = "Latitude", main = "Residuals")


# ---- Step 7: account for spatial autocorrelation ------------------------
library(spatialreg)

# Ordinary regression: treats every cell as independent
summary(model)

# Spatial error model: neighbouring cells can share unexplained variation
spatial <- errorsarlm(median_log_mass ~ abs_lat, data = d, listw = weights,
                      method = "Matrix", zero.policy = TRUE)
summary(spatial)

# Autocorrelation left in the residuals of each model
moran.test(residuals(model),   weights, zero.policy = TRUE)$estimate[1]
moran.test(residuals(spatial), weights, zero.policy = TRUE)$estimate[1]

# Try it with a coarser grid: change 110 to 440 in Step 3 and rerun.


# ---- Step 8: where are the data weakest? --------------------------------
# Share of species with estimated (not measured) body mass, by group
tapply(species_data$mass_estimated, species_data$group, mean)

# Average share of estimated values per cell, by biogeographic realm
round(sort(tapply(d$prop_estimated, d$realm, mean)), 2)


# ---- Step 9: compare species instead of places --------------------------
sp <- species_data[species_data$group == my_group &
                   species_data$marine_only == 0 & !is.na(species_data$temp_c), ]

cor(sp$temp_c, sp$log_mass)       # Bergmann's rule predicts a negative r
sp_model <- lm(log_mass ~ temp_c, data = sp)
summary(sp_model)

plot(sp$temp_c, sp$log_mass, pch = 16, cex = 0.3,
     col = adjustcolor("darkorange", 0.3),
     xlab = "Mean temperature across the range (degrees C)",
     ylab = "Body mass (log10 g)")
abline(sp_model, col = "red", lwd = 2)

# Species are not independent either: related species share ancestry.
# We return to this in Session 4, using a phylogeny.
