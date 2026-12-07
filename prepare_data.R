# =====================================================================
# Session 3: prepare data for the hands-on exercise
# Macroecology, Macroevolution and Conservation workshop, CES, IISc
#
# Input files (from the TetrapodTraits database, Moura et al. 2024,
# PLOS Biology, doi:10.1371/journal.pbio.3002658):
#   - TetrapodTraits_1.0.0.csv   species traits
#   - Tetrapod_360.csv           species present in each 110 km grid cell
#   - gridcells_110km.dbf        grid cell attributes (from GridCellShapefile.zip)
#
# Output files (small enough to load in the browser with webR):
#   - species_traits.csv   one row per species
#   - grid_summary.csv     one row per grid cell, class and grid size
#
# Run this once in RStudio before the workshop. It needs the data.table
# package; the foreign package comes with R.
# =====================================================================

library(data.table)
library(foreign)

# ---- 1. File locations: edit these to match your computer ------------
traits_file <- "data_raw/TetrapodTraits_1.0.0.csv"
occ_file    <- "data_raw/Tetrapod_360.csv"
grid_file   <- "data_raw/Shapefiles/gridcells_110km.dbf"
out_dir     <- "data"

dir.create(out_dir, showWarnings = FALSE)

# ---- 2. Species traits -----------------------------------------------
traits <- fread(traits_file, select = c(
  "Scientific.Name", "Class", "Order", "Family",
  "BodyMass_g", "ImputedMass",
  "AnnuMeanTemp", "RangeSize", "Latitude", "Longitude",
  "AssessedStatus", "EcoTer", "EcoFresh", "EcoMar"
))

# Leave out extinct and domestic species, and humans. In TetrapodTraits
# their names use an underscore instead of a space (e.g. Homo_sapiens).
traits <- traits[!grepl("_", Scientific.Name)]

# Readable class names
class_names <- c(Amphibia = "Amphibians", Aves = "Birds",
                 Mammalia = "Mammals", Reptilia = "Reptiles")
traits[, Group := class_names[Class]]

# Body mass is highly skewed, so we work with log10(mass)
traits[, log_mass := log10(BodyMass_g)]

species_out <- traits[, .(
  species        = Scientific.Name,
  group          = Group,
  order          = Order,
  family         = Family,
  body_mass_g    = signif(BodyMass_g, 4),
  log_mass       = round(log_mass, 3),
  mass_estimated = ImputedMass,          # 1 = estimated, 0 = measured
  # AnnuMeanTemp is stored as degrees C x 10 (WorldClim convention)
  temp_c         = round(AnnuMeanTemp / 10, 2), # mean temperature across range
  range_cells    = RangeSize,   # range size as number of 110 km grid cells
  range_lat      = round(Latitude, 2),
  range_lon      = round(Longitude, 2),
  iucn_status    = AssessedStatus,
  marine_only    = as.integer(EcoMar == 1 & EcoTer == 0 & EcoFresh == 0)
)]
fwrite(species_out, file.path(out_dir, "species_traits.csv"))

# ---- 3. Grid cells ---------------------------------------------------
grid <- as.data.table(read.dbf(grid_file))
setnames(grid,
         c("Cl_I110", "Long", "Lat", "WWF_Rlm", "PrpLndA"),
         c("Cell_Id110", "Long", "Lat", "WWF_Realm", "PropLandArea"))

# The grid is regular: 360 columns x 113 rows, numbered row by row.
# Column and row numbers let us merge cells into coarser blocks.
grid[, col := (Cell_Id110 - 1) %% 360]
grid[, row := (Cell_Id110 - 1) %/% 360]

# ---- 4. Species in each grid cell ------------------------------------
# The CSV is 136 MB, too big for GitHub. The first run saves a compressed
# copy (about 1.3 MB); later runs read that copy instead.
occ_rds <- "data_raw/Tetrapod_360.rds"
if (file.exists(occ_rds)) {
  occ <- readRDS(occ_rds)
} else {
  occ <- fread(occ_file)   # columns: Scientific.Name, Cell_Id110
  occ[, Scientific.Name := factor(Scientific.Name)]
  saveRDS(occ, occ_rds, compress = "xz")
}
occ <- as.data.table(occ)
occ[, Scientific.Name := as.character(Scientific.Name)]
occ <- merge(occ, traits[, .(Scientific.Name, Group, log_mass, ImputedMass,
                             EcoTer, EcoFresh, EcoMar)],
             by = "Scientific.Name")

# Leave out marine-only species (whales, seals, sea snakes, sea turtles...)
occ <- occ[!(EcoMar == 1 & EcoTer == 0 & EcoFresh == 0)]
occ <- merge(occ, grid[, .(Cell_Id110, col, row)], by = "Cell_Id110")

# ---- 5. Summarise at four grid sizes ---------------------------------
# A block of k x k cells: k = 1 (110 km), 2 (220 km), 4 (440 km), 8 (880 km)
most_common <- function(x) names(sort(table(x), decreasing = TRUE))[1]

summarise_grain <- function(k) {
  occ[, block := paste(col %/% k, row %/% k)]
  grid[, block := paste(col %/% k, row %/% k)]

  # A species counts once per block, even if it occurs in several cells
  sp <- unique(occ[, .(Group, block, Scientific.Name, log_mass, ImputedMass)])

  assemblages <- sp[, .(
    n_species       = .N,
    mean_log_mass   = round(mean(log_mass), 3),
    prop_estimated  = round(mean(ImputedMass), 3)
  ), by = .(Group, block)]

  blocks <- grid[, .(
    lat        = round(mean(Lat), 2),
    lon        = round(mean(Long), 2),
    prop_land  = round(mean(PropLandArea), 3),
    realm      = most_common(WWF_Realm)
  ), by = block]

  out <- merge(assemblages, blocks, by = "block")
  out[, grain_km := 110 * k]
  out
}

grid_summary <- rbindlist(lapply(c(1, 2, 4, 8), summarise_grain))

# Keep blocks that are mostly land
grid_summary <- grid_summary[prop_land >= 0.5]
setnames(grid_summary, "Group", "group")
setcolorder(grid_summary, c("grain_km", "group", "block", "lat", "lon",
                            "realm", "prop_land", "n_species",
                            "mean_log_mass", "prop_estimated"))
fwrite(grid_summary, file.path(out_dir, "grid_summary.csv"))

# ---- 6. Local species lists for a few places --------------------------
# Used in the warm-up to compare one 110 km cell with the whole world.
places <- data.table(
  place = c("Bengaluru", "Manaus (Amazon)", "London"),
  lat   = c(12.97, -3.12, 51.51),
  lon   = c(77.59, -60.02, -0.13)
)
nearest_cell <- function(la, lo) {
  grid[which.min((Lat - la)^2 + (Long - lo)^2), Cell_Id110]
}
places[, Cell_Id110 := mapply(nearest_cell, lat, lon)]

local <- merge(occ[Cell_Id110 %in% places$Cell_Id110,
                   .(Cell_Id110, Scientific.Name, Group, log_mass)],
               places[, .(Cell_Id110, place)], by = "Cell_Id110")
local <- local[, .(place, group = Group, species = Scientific.Name,
                   log_mass = round(log_mass, 3))]
fwrite(local, file.path(out_dir, "local_assemblages.csv"))

# ---- 7. Quick check --------------------------------------------------
check <- grid_summary[n_species >= 5,
                      .(cells = .N,
                        r_abs_lat = round(cor(abs(lat), mean_log_mass), 2)),
                      by = .(grain_km, group)]
print(check[order(group, grain_km)])

cat("\nFile sizes (MB):\n")
print(round(file.size(list.files(out_dir, full.names = TRUE)) / 1e6, 2))
