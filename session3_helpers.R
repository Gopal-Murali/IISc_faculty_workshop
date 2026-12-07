# =====================================================================
# Session 3 helper functions
# These run behind the scenes on the Session 3 page. You can also run
# them in RStudio: put this file next to the "data" folder and source it.
# Uses base R only, plus spdep for spatial autocorrelation.
# =====================================================================

grid_data    <- read.csv("data/grid_summary.csv")
species_data <- read.csv("data/species_traits.csv")
species_data$marine_only[is.na(species_data$marine_only)] <- 0
local_data   <- read.csv("data/local_assemblages.csv")

# Only use grid cells with at least 5 species, so averages are stable,
# and leave out Antarctica, which has only a handful of seabirds
grid_data <- grid_data[grid_data$n_species >= 5 & grid_data$lat > -60, ]

pick <- function(group, grain) {
  d <- grid_data[grid_data$group == group & grid_data$grain_km == grain, ]
  d$abs_lat <- abs(d$lat)
  d
}

# ---- Colours ---------------------------------------------------------
# Maps: blue (low) through cream to red (high), in 9 classes
map_palette <- colorRampPalette(c("#3288BD", "#66C2A5", "#ABDDA4", "#E6F598",
                                  "#FFFFBF", "#FEE08B", "#FDAE61", "#F46D43",
                                  "#D53E4F"))
# Residuals: purple (negative) through beige (zero) to green (positive)
resid_palette <- colorRampPalette(c("#40004B", "#762A83", "#9970AB", "#C2A5CF",
                                    "#EEDFC6", "#A6DBA0", "#5AAE61", "#1B7837",
                                    "#00441B"))
land_grey <- "#CCCCCC"

# ---- Warm-up: body-size distribution, world versus one place ---------
plot_distribution <- function(group, place) {
  world <- species_data$log_mass[species_data$group == group &
                                 species_data$marine_only == 0]
  here  <- local_data$log_mass[local_data$group == group &
                               local_data$place == place]
  breaks <- seq(floor(min(world)), ceiling(max(world)), by = 0.25)
  op <- par(mfrow = c(1, 2), mar = c(4.5, 4.5, 3, 1))
  hist(world, breaks = breaks, col = "grey70", border = "white",
       main = paste("World:", length(world), "species"),
       xlab = "Body mass (log10 grams)", ylab = "Number of species")
  hist(here, breaks = breaks, col = "#3288BD", border = "white",
       main = paste0(place, ": ", length(here), " species"),
       xlab = "Body mass (log10 grams)", ylab = "Number of species")
  par(op)
}

# ---- Map of average body size per grid cell -------------------------
# The grid is equal-area (Behrmann projection), so we draw it in that
# projection: every cell has the same area on the map.
behrmann_x <- function(lon) 6378.137 * lon * pi / 180 * cos(pi / 6)
behrmann_y <- function(lat) 6378.137 * sin(lat * pi / 180) / cos(pi / 6)

draw_cells <- function(d, values, grain, title, legend_title,
                       diverging = FALSE, n_classes = 9) {
  k <- grain / 110
  # Class breaks: equal numbers of cells per colour, or symmetric around 0
  if (diverging) {
    # Cap the scale at the 98th percentile so a few extreme cells
    # don't wash out the rest of the map
    lim <- quantile(abs(values), 0.98)
    values <- pmax(pmin(values, lim), -lim)
    breaks <- seq(-lim, lim, length.out = n_classes + 1)
    cols <- resid_palette(n_classes)
  } else {
    breaks <- unique(quantile(values, probs = seq(0, 1, length.out = n_classes + 1)))
    cols <- map_palette(length(breaks) - 1)
  }
  fill <- cols[cut(values, breaks, include.lowest = TRUE, labels = FALSE)]

  # Build the map as an image: one pixel per grid cell (or block of cells).
  # Drawing it as an image avoids thin gaps between neighbouring cells.
  n_col <- ceiling(360 / k); n_row <- ceiling(113 / k)
  img <- matrix(NA_character_, nrow = n_row, ncol = n_col)
  place <- function(blocks, colours) {
    rc <- do.call(rbind, strsplit(blocks, " "))
    img[cbind(as.integer(rc[, 2]) + 1, as.integer(rc[, 1]) + 1)] <<- colours
  }
  land <- unique(grid_data$block[grid_data$grain_km == grain])
  place(setdiff(land, d$block), land_grey)
  place(d$block, fill)
  img[is.na(img)] <- "white"

  op <- par(no.readonly = TRUE)
  layout(matrix(1:2), heights = c(5, 1))
  par(mar = c(0.5, 3, 3, 0.5))
  x_lim <- c(-17367.53, 17367.53)                 # map extent in km
  y_top <- 7265.75; y_bottom <- y_top - n_row * k * 128.13
  plot(NA, xlim = x_lim, ylim = c(-7213, y_top), asp = 1, axes = FALSE,
       xlab = "", ylab = "", main = title)
  rasterImage(as.raster(img), x_lim[1], y_bottom, x_lim[1] + n_col * k * 96.486,
              y_top, interpolate = FALSE)
  axis(2, at = behrmann_y(c(-60, -30, 0, 30, 60)),
       labels = c("60S", "30S", "0", "30N", "60N"), las = 1, cex.axis = 0.8)
  box()

  # Colour bar
  par(mar = c(2.5, 12, 1.5, 12))
  nb <- length(cols)
  plot(NA, xlim = c(0, nb), ylim = c(0, 1), axes = FALSE, xlab = "", ylab = "",
       main = legend_title, cex.main = 0.9, font.main = 1)
  rect(0:(nb - 1), 0, 1:nb, 1, col = cols, border = NA)
  axis(1, at = 0:nb, labels = round(breaks, 2), tick = FALSE,
       cex.axis = 0.75, line = -0.8)
  par(op)
}

plot_map <- function(group, grain, variable = "mean_log_mass",
                     title = NULL) {
  d <- pick(group, grain)
  if (is.null(title)) {
    title <- paste0(group, ": average body mass per ", grain, " km cell")
  }
  legend_title <- if (variable == "mean_log_mass") {
    "Average body mass (log10 grams)"
  } else if (variable == "prop_estimated") {
    "Share of body masses estimated"
  } else variable
  draw_cells(d, d[[variable]], grain, title, legend_title)
}

# ---- Bergmann's rule at the grid level ------------------------------
test_bergmann <- function(group, grain, show_plot = TRUE) {
  d <- pick(group, grain)
  r <- cor(d$abs_lat, d$mean_log_mass)
  if (show_plot) {
    # With thousands of cells, points pile on top of each other. A hexbin
    # plot counts how many cells fall in each hexagon instead.
    if (!requireNamespace("hexbin", quietly = TRUE)) {
      if (requireNamespace("webr", quietly = TRUE)) webr::install("hexbin")
      else install.packages("hexbin")
    }
    h <- hexbin::hexbin(d$abs_lat, d$mean_log_mass, xbins = 40,
                        xlab = "Distance from the equator (degrees latitude)",
                        ylab = "Average body mass (log10 grams)")
    p <- hexbin::plot(h, colramp = function(n) hcl.colors(n, "YlGnBu", rev = TRUE),
                      main = paste0(group, ", ", grain, " km cells:  r = ", round(r, 2)),
                      legend = 1)
    hexbin::hexVP.abline(p$plot.vp, lm(mean_log_mass ~ abs_lat, data = d),
                         col = "#D53E4F", lwd = 2)
  }
  invisible(r)
}

# ---- Does grain change the answer? -----------------------------------
compare_grains <- function(group) {
  grains <- c(110, 220, 440, 880)
  out <- data.frame(
    grain_km = grains,
    cells    = sapply(grains, function(g) nrow(pick(group, g))),
    r        = sapply(grains, function(g) round(test_bergmann(group, g, FALSE), 2))
  )
  plot(out$grain_km, out$r, type = "b", pch = 16, log = "x",
       xlab = "Grid cell size (km)", ylab = "Correlation (r)",
       main = paste(group, ": does grain change the answer?"),
       ylim = c(min(0, out$r) - 0.05, 1))
  abline(h = 0, lty = 2, col = "grey50")
  out
}

# ---- Species level instead of grid level -----------------------------
test_species <- function(group) {
  d <- species_data[species_data$group == group &
                    species_data$marine_only == 0 & !is.na(species_data$temp_c), ]
  r <- cor(d$temp_c, d$log_mass)
  plot(d$temp_c, d$log_mass, pch = 16, cex = 0.4,
       col = adjustcolor("#F46D43", 0.3),
       xlab = "Average temperature across the range (°C)",
       ylab = "Body mass (log10 grams)",
       main = paste0(group, ", ", nrow(d), " species:  r = ", round(r, 2)))
  abline(lm(log_mass ~ temp_c, data = d), col = "#D53E4F", lwd = 2)
  invisible(r)
}

# ---- Spatial autocorrelation in the residuals ------------------------
check_autocorrelation <- function(group, grain = 440, neighbours = 8) {
  if (!requireNamespace("spdep", quietly = TRUE)) {
    if (requireNamespace("webr", quietly = TRUE)) webr::install("spdep")
    else install.packages("spdep")
  }
  library(spdep)
  d <- pick(group, grain)
  model <- lm(mean_log_mass ~ abs_lat, data = d)
  coords <- cbind(d$lon, d$lat)
  nb <- knn2nb(knearneigh(coords, k = neighbours, longlat = TRUE))
  test <- moran.test(residuals(model), nb2listw(nb))
  d$resid <- residuals(model)
  draw_cells(d, d$resid, grain,
             paste0("What latitude doesn't explain: Moran's I = ",
                    round(test$estimate[1], 2)),
             "Residual (log10 grams)", diverging = TRUE)
  test
}

# ---- Accounting for spatial autocorrelation --------------------------
# Compares an ordinary regression with a spatial error model, which
# lets neighbouring cells share variation that latitude doesn't explain.
account_autocorrelation <- function(group, grain = 440, neighbours = 8) {
  for (pkg in c("spdep", "spatialreg")) {
    if (!requireNamespace(pkg, quietly = TRUE)) {
      if (requireNamespace("webr", quietly = TRUE)) webr::install(pkg)
      else install.packages(pkg)
    }
  }
  d <- pick(group, grain)
  lw <- spdep::nb2listw(spdep::knn2nb(
    spdep::knearneigh(cbind(d$lon, d$lat), k = neighbours, longlat = TRUE)))

  ordinary <- lm(mean_log_mass ~ abs_lat, data = d)
  spatial  <- spatialreg::errorsarlm(mean_log_mass ~ abs_lat, data = d,
                                     listw = lw)

  out <- data.frame(
    model      = c("Ordinary regression", "Spatial error model"),
    slope      = round(c(coef(ordinary)[2], coef(spatial)[3]), 4),
    p_value    = signif(c(summary(ordinary)$coefficients[2, 4],
                          summary(spatial)$Coef[2, 4]), 2),
    morans_I_in_residuals = round(c(
      spdep::moran.test(residuals(ordinary), lw)$estimate[1],
      spdep::moran.test(residuals(spatial),  lw)$estimate[1]), 2)
  )
  rownames(out) <- NULL
  out
}
