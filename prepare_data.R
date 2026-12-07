# =====================================================================
# Session 3: prepare data for the hands-on exercise
# Macroecology, Macroevolution and Conservation workshop, CES, IISc
#
# Input files (from the TetrapodTraits database, Moura et al. 2024,
# PLOS Biology, doi:10.1371/journal.pbio.3002658, CC BY 4.0):
#   - TetrapodTraits_1.0.0.csv   species traits
#   - Tetrapod_360.csv           species present in each 110 km grid cell
#   - gridcells_110km.dbf        grid cell attributes (from GridCellShapefile.zip)
#
# Output files (small enough to load in the browser with webR):
#   - species_traits.csv      one row per species
#   - grid_summary.csv        one row per grid cell, group and grid size
#   - land_cells.csv          all land cells at each grid size (for maps)
#   - local_assemblages.csv   species lists for 16 places (warm-up)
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

# Four groups: amphibians, birds, mammals and squamates (lizards and
# snakes). Turtles, crocodilians and the tuatara are left out, so that
# squamate results can be compared with the literature.
traits[, Group := fcase(
  Class == "Amphibia", "Amphibians",
  Class == "Aves",     "Birds",
  Class == "Mammalia", "Mammals",
  Class == "Reptilia" & Order == "Squamata", "Squamates",
  default = NA_character_
)]
traits <- traits[!is.na(Group)]

# Body mass is highly skewed, so we work with log10(mass)
traits[, log_mass := log10(BodyMass_g)]

# Species that live only in the sea (whales, seals, sea snakes...)
traits[, marine_only := as.integer(EcoMar %in% 1 & EcoTer %in% 0 &
                                   EcoFresh %in% 0)]

species_out <- traits[, .(
  species        = Scientific.Name,
  group          = Group,
  order          = Order,
  family         = Family,
  body_mass_g    = signif(BodyMass_g, 4),
  log_mass       = round(log_mass, 3),
  mass_estimated = ImputedMass,                 # 1 = estimated, 0 = measured
  # AnnuMeanTemp is stored as degrees C x 10 (WorldClim convention)
  temp_c         = round(AnnuMeanTemp / 10, 2), # mean temperature across range
  range_cells    = RangeSize,   # range size as number of 110 km grid cells
  range_lat      = round(Latitude, 2),
  range_lon      = round(Longitude, 2),
  iucn_status    = AssessedStatus,
  marine_only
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
occ <- merge(occ, traits[marine_only == 0,
                         .(Scientific.Name, Group, log_mass, ImputedMass)],
             by = "Scientific.Name")
occ <- merge(occ, grid[, .(Cell_Id110, col, row)], by = "Cell_Id110")

# ---- 5. Summarise at four grid sizes ---------------------------------
# A block of k x k cells: k = 1 (110 km), 2 (220 km), 4 (440 km), 8 (880 km)
most_common <- function(x) names(sort(table(x), decreasing = TRUE))[1]

summarise_grain <- function(k) {
  occ[, block := paste(col %/% k, row %/% k)]
  grid[, block := paste(col %/% k, row %/% k)]

  # A species counts once per block, even if it occurs in several cells
  sp <- unique(occ[, .(Group, block, Scientific.Name, log_mass, ImputedMass)])

  # We use the median, so a few very large species don't dominate a cell
  assemblages <- sp[, .(
    n_species       = .N,
    median_log_mass = round(median(log_mass), 3),
    prop_estimated  = round(mean(ImputedMass), 3)
  ), by = .(Group, block)]

  blocks <- grid[, .(
    lat        = round(mean(Lat), 2),
    lon        = round(mean(Long), 2),
    prop_land  = round(mean(PropLandArea), 3),
    realm      = most_common(WWF_Realm)
  ), by = block]

  list(
    summary = merge(assemblages, blocks, by = "block")[, grain_km := 110 * k],
    land    = blocks[prop_land >= 0.5, .(block, lat)][, grain_km := 110 * k]
  )
}

results <- lapply(c(1, 2, 4, 8), summarise_grain)

# Keep blocks that are mostly land
grid_summary <- rbindlist(lapply(results, `[[`, "summary"))[prop_land >= 0.5]
setnames(grid_summary, "Group", "group")
setcolorder(grid_summary, c("grain_km", "group", "block", "lat", "lon",
                            "realm", "prop_land", "n_species",
                            "median_log_mass", "prop_estimated"))
fwrite(grid_summary, file.path(out_dir, "grid_summary.csv"))

# All land blocks, including those with no species (e.g. Antarctica),
# so maps can show them in grey
land_cells <- rbindlist(lapply(results, `[[`, "land"))
fwrite(land_cells[, .(grain_km, block)], file.path(out_dir, "land_cells.csv"))

# ---- 6. Local species lists for 16 places -----------------------------
# Used in the warm-up to compare one 110 km cell with the whole world.
places <- data.table(
  place = c("Fairbanks, Alaska", "Yakutsk, Siberia", "Moscow", "London",
            "Minneapolis, USA", "Leh, Ladakh", "Delhi", "Miami, USA",
            "Bengaluru", "Kuching, Borneo", "Nairobi", "Manaus (Amazon)",
            "Alice Springs, Australia", "Sydney", "Cape Town",
            "Buenos Aires"),
  lat = c(64.84, 62.03, 55.76, 51.51, 44.98, 34.15, 28.61, 25.76,
          12.97, 1.55, -1.29, -3.12, -23.70, -33.87, -33.92, -34.60),
  lon = c(-147.72, 129.73, 37.62, -0.13, -93.27, 77.58, 77.21, -80.19,
          77.59, 110.36, 36.82, -60.02, 133.88, 151.21, 18.42, -58.38)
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
check <- grid_summary[n_species >= 5 & lat > -60,
                      .(cells = .N,
                        r_abs_lat = round(cor(abs(lat), median_log_mass), 2)),
                      by = .(grain_km, group)]
print(check[order(group, grain_km)])

cat("\nSpecies per place and group:\n")
print(dcast(local[, .N, by = .(place, group)], place ~ group,
            value.var = "N", fill = 0))

cat("\nFile sizes (MB):\n")
print(round(sapply(list.files(out_dir, full.names = TRUE), file.size) / 1e6, 2))
