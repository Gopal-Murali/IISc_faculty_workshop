# =====================================================================
# Session 3 helper functions
# These run behind the scenes on the Session 3 page. You can also run
# them in RStudio: put this file next to the "data" folder and source it.
# Uses base R, plus hexbin, spdep and spatialreg for some steps.
# =====================================================================

grid_data    <- read.csv("data/grid_summary.csv")
species_data <- read.csv("data/species_traits.csv")
local_data   <- read.csv("data/local_assemblages.csv")
land_data    <- read.csv("data/land_cells.csv")

# Only use grid cells with at least 5 species, so medians are stable
grid_data <- grid_data[grid_data$n_species >= 5, ]

pick <- function(group, grain) {
  d <- grid_data[grid_data$group == group & grid_data$grain_km == grain, ]
  d$abs_lat <- abs(d$lat)
  d
}

# Install a package if needed, in the browser (webR) or in RStudio
need <- function(pkg) {
  if (!requireNamespace(pkg, quietly = TRUE)) {
    if (requireNamespace("webr", quietly = TRUE)) webr::install(pkg)
    else install.packages(pkg)
  }
}

# Show p-values as plain numbers
format_p <- function(p) {
  ifelse(p < 0.0001, "< 0.0001", format(round(p, 4), nsmall = 4,
                                        scientific = FALSE))
}

# ---- Colours ---------------------------------------------------------
# Maps: blue (low) through cream to red (high)
map_palette <- colorRampPalette(c("#4575B4", "#74ADD1", "#ABD9E9", "#E0F3F8",
                                  "#FFFFBF", "#FEE090", "#FDAE61", "#F46D43",
                                  "#D73027"))
# Residuals: purple (negative) through beige (zero) to green (positive)
resid_palette <- colorRampPalette(c("#40004B", "#762A83", "#9970AB", "#C2A5CF",
                                    "#EEDFC6", "#A6DBA0", "#5AAE61", "#1B7837",
                                    "#00441B"))
land_grey  <- "#9E9E9E"
world_grey <- "#D0D0D0"
local_blue <- "#2166AC"

# ---- Warm-up: body-size distribution, world versus one place ---------
plot_distribution <- function(group, place) {
  world <- species_data$log_mass[species_data$group == group &
                                 species_data$marine_only == 0]
  here  <- local_data$log_mass[local_data$group == group &
                               local_data$place == place]
  if (length(here) < 15) {
    singular <- c(Amphibians = "amphibian", Birds = "bird", Mammals = "mammal",
                  Squamates = "squamate")[group]
    message("Only ", length(here), " ", singular, " species in ", place,
            ": too few to show a distribution.\n",
            "That is itself a pattern! Try a place closer to the equator.")
    return(invisible(NULL))
  }
  breaks <- seq(floor(min(world)), ceiling(max(world)), by = 0.5)
  w <- hist(world, breaks = breaks, plot = FALSE)
  h <- hist(here,  breaks = breaks, plot = FALSE)
  w_pct <- 100 * w$counts / sum(w$counts)
  h_pct <- 100 * h$counts / sum(h$counts)

  op <- par(mar = c(4.5, 4.5, 4, 1))
  plot(NA, xlim = range(breaks), ylim = c(0, max(w_pct, h_pct) * 1.1),
       xlab = "Body mass (log10 grams)", ylab = "Percentage of species",
       main = paste0(group, ": the world versus ", place), cex.main = 1)
  rect(breaks[-length(breaks)], 0, breaks[-1], w_pct,
       col = world_grey, border = "white")
  rect(breaks[-length(breaks)], 0, breaks[-1], h_pct,
       col = NA, border = local_blue, lwd = 2.5)
  legend("topright", bty = "n",
         fill = c(world_grey, NA), border = c("white", local_blue),
         legend = c(paste0("World (", length(world), " species)"),
                    paste0(place, " (", length(here), " species)")))
  par(op)
}

# ---- Maps -------------------------------------------------------------
# The grid is equal-area (Behrmann projection), so we draw it in that
# projection: every cell has the same area on the map.
behrmann_y <- function(lat) 6378.137 * sin(lat * pi / 180) / cos(pi / 6)

draw_cells <- function(d, values, grain, title, legend_title,
                       type = c("median", "diverging", "fixed"),
                       limits = NULL, labels = NULL) {
  type <- match.arg(type)
  k <- grain / 110
  low_ramp  <- colorRampPalette(c("#4575B4", "#74ADD1", "#ABD9E9", "#E0F3F8",
                                  "#FFFFBF"))(50)
  high_ramp <- colorRampPalette(c("#FFFFBF", "#FEE090", "#FDAE61", "#F46D43",
                                  "#D73027"))(50)

  # Each value gets a position from 0 to 1 on the colour bar.
  # median:    cream = the median cell; blue below it, red above it.
  #            Capped at the 2nd and 98th percentiles.
  # diverging: symmetric around zero, capped at the 98th percentile.
  # fixed:     given limits, the same for every group.
  if (type == "median") {
    lo <- quantile(values, 0.02); hi <- quantile(values, 0.98)
    m <- median(values)
    v <- pmin(pmax(values, lo), hi)
    pos <- ifelse(v <= m, 0.5 * (v - lo) / max(m - lo, 1e-9),
                  0.5 + 0.5 * (v - m) / max(hi - m, 1e-9))
    cols <- c(low_ramp, high_ramp)
    tick_pos <- c(0, 0.25, 0.5, 0.75, 1)
    tick_val <- c(lo, (lo + m) / 2, m, (m + hi) / 2, hi)
    tick_lab <- format(round(tick_val, 2), nsmall = 2)
    tick_lab[3] <- paste0(tick_lab[3], "\n(median)")
  } else if (type == "diverging") {
    lim <- quantile(abs(values), 0.98)
    v <- pmin(pmax(values, -lim), lim)
    pos <- (v + lim) / (2 * lim)
    cols <- resid_palette(100)
    tick_pos <- c(0, 0.25, 0.5, 0.75, 1)
    tick_lab <- format(round(c(-lim, -lim / 2, 0, lim / 2, lim), 2), nsmall = 2)
  } else {
    v <- pmin(pmax(values, limits[1]), limits[2])
    pos <- (v - limits[1]) / diff(limits)
    cols <- c(low_ramp, high_ramp)
    tick_pos <- (labels$at - limits[1]) / diff(limits)
    tick_lab <- labels$text
  }
  fill <- cols[pmin(100, pmax(1, ceiling(pos * 100)))]

  # Build the map as an image: one pixel per grid cell (or block of
  # cells). This avoids thin gaps between neighbouring cells.
  n_col <- ceiling(360 / k); n_row <- ceiling(113 / k)
  img <- matrix("white", nrow = n_row, ncol = n_col)
  place <- function(blocks, colours) {
    rc <- do.call(rbind, strsplit(blocks, " "))
    img[cbind(as.integer(rc[, 2]) + 1, as.integer(rc[, 1]) + 1)] <<- colours
  }
  place(land_data$block[land_data$grain_km == grain], land_grey)
  place(d$block, fill)

  op <- par(no.readonly = TRUE)
  layout(matrix(1:2), heights = c(5, 1.2))
  par(mar = c(0.2, 3, 2.5, 0.5))
  x_left <- -17367.53                              # map extent in km
  x_right <- x_left + n_col * k * 96.486
  y_top <- 7265.75; y_bottom <- y_top - n_row * k * 128.13
  plot(NA, xlim = c(x_left, x_right), ylim = c(y_bottom, y_top), asp = 1,
       axes = FALSE, xlab = "", ylab = "", main = title, xaxs = "i", yaxs = "i")
  rasterImage(as.raster(img), x_left, y_bottom, x_right, y_top,
              interpolate = FALSE)
  axis(2, at = behrmann_y(c(-60, -30, 0, 30, 60)),
       labels = c("60S", "30S", "0", "30N", "60N"), las = 1, cex.axis = 0.8,
       lwd = 0, line = -0.8)

  # Colour bar
  par(mar = c(3, 8, 1.8, 8))
  plot(NA, xlim = c(0, 1), ylim = c(0, 1), axes = FALSE, xlab = "", ylab = "",
       main = legend_title, cex.main = 0.9, font.main = 1,
       xaxs = "i", yaxs = "i")
  edges <- seq(0, 1, length.out = length(cols) + 1)
  rect(edges[-length(edges)], 0, edges[-1], 1, col = cols, border = NA)
  axis(1, at = tick_pos, labels = tick_lab, cex.axis = 0.8, lwd = 0,
       lwd.ticks = 1, padj = 0.5)
  par(op)
}

plot_map <- function(group, grain, variable = "median_log_mass",
                     title = NULL) {
  d <- pick(group, grain)
  if (variable == "prop_estimated") {
    if (is.null(title)) title <- paste0(group, ", estimated body masses")
    draw_cells(d, d$prop_estimated, grain, title,
               "Share of species with estimated body mass",
               type = "fixed", limits = c(0, 1),
               labels = list(at = c(0, 0.25, 0.5, 0.75, 1),
                             text = c("0%", "25%", "50%", "75%", "100%")))
  } else {
    if (is.null(title)) title <- paste0(group, ", ", grain, " km cells")
    draw_cells(d, d[[variable]], grain, title,
               "Median body mass per cell (log10 grams)")
  }
}

# ---- Bergmann's rule at the grid level ------------------------------
test_bergmann <- function(group, grain, show_plot = TRUE) {
  d <- pick(group, grain)
  r <- cor(d$abs_lat, d$median_log_mass)
  if (show_plot) {
    # With thousands of cells, points pile on top of each other. A hexbin
    # plot counts how many cells fall in each hexagon instead.
    need("hexbin")
    h <- hexbin::hexbin(d$abs_lat, d$median_log_mass, xbins = 40,
                        xlab = "Distance from the equator (degrees latitude)",
                        ylab = "Median body mass (log10 grams)")
    p <- hexbin::plot(h, colramp = function(n) hcl.colors(n, "YlGnBu", rev = TRUE),
                      main = paste0(group, ", ", grain, " km cells:  r = ",
                                    round(r, 2)),
                      legend = 1)
    hexbin::hexVP.abline(p$plot.vp, lm(median_log_mass ~ abs_lat, data = d),
                         col = "#D73027", lwd = 2)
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
  op <- par(mar = c(4.5, 4.5, 3, 1))
  plot(out$grain_km, out$r, type = "b", pch = 16, log = "x", col = local_blue,
       lwd = 2, xaxt = "n", xlab = "Grid cell size (km)",
       ylab = "Correlation (r)", ylim = c(min(0, out$r) - 0.05, 1),
       main = paste0(group, ": does grain change the answer?"))
  axis(1, at = grains)
  abline(h = 0, lty = 2, col = "grey50")
  par(op)
  out
}

# ---- Spatial autocorrelation -----------------------------------------
# Neighbours: the grid is a regular lattice, so each cell's neighbours
# are the (up to) 8 cells around it: up, down, left, right and the four
# diagonals. A few isolated island cells have no neighbours; the
# "zero.policy = TRUE" option below lets the tests handle them.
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

neighbour_weights <- function(d) {
  need("spdep")
  spdep::nb2listw(grid_neighbours(d), style = "W", zero.policy = TRUE)
}

check_autocorrelation <- function(group, grain = 110) {
  d <- pick(group, grain)
  model <- lm(median_log_mass ~ abs_lat, data = d)
  lw <- neighbour_weights(d)
  test <- spdep::moran.test(residuals(model), lw, zero.policy = TRUE)
  draw_cells(d, residuals(model), grain,
             paste0(group, ", residuals at ", grain, " km"),
             "Residual (log10 g): purple = smaller, green = larger than predicted",
             type = "diverging")
  data.frame(grain_km = grain, cells = nrow(d),
             morans_I = round(unname(test$estimate[1]), 2),
             p_value  = format_p(test$p.value))
}

# Optional: how does autocorrelation change with grid size?
compare_autocorrelation <- function(group, grains = c(110, 220, 440, 880)) {
  do.call(rbind, lapply(grains, function(g) {
    d <- pick(group, g)
    model <- lm(median_log_mass ~ abs_lat, data = d)
    test <- spdep::moran.test(residuals(model), neighbour_weights(d),
                              zero.policy = TRUE)
    data.frame(grain_km = g, cells = nrow(d),
               morans_I = round(unname(test$estimate[1]), 2))
  }))
}

# Compares an ordinary regression with a spatial error model, which
# lets neighbouring cells share variation that latitude doesn't explain.
account_autocorrelation <- function(group, grain = 110) {
  need("spatialreg")
  d <- pick(group, grain)
  lw <- neighbour_weights(d)
  ordinary <- lm(median_log_mass ~ abs_lat, data = d)
  spatial  <- suppressWarnings(spatialreg::errorsarlm(
    median_log_mass ~ abs_lat, data = d, listw = lw, method = "Matrix",
    zero.policy = TRUE))
  moran_of <- function(res) {
    round(unname(spdep::moran.test(res, lw, zero.policy = TRUE)$estimate[1]), 2)
  }
  data.frame(
    model    = c("Ordinary regression", "Spatial error model"),
    slope    = format(round(c(coef(ordinary)[2], coef(spatial)[3]), 4),
                      scientific = FALSE),
    p_value  = format_p(c(summary(ordinary)$coefficients[2, 4],
                          summary(spatial)$Coef[2, 4])),
    morans_I_in_residuals = c(moran_of(residuals(ordinary)),
                              moran_of(residuals(spatial)))
  )
}

# ---- Species level instead of grid level -----------------------------
test_species <- function(group) {
  d <- species_data[species_data$group == group &
                    species_data$marine_only == 0 & !is.na(species_data$temp_c), ]
  r <- cor(d$temp_c, d$log_mass)
  op <- par(mar = c(4.5, 4.5, 3, 1))
  plot(d$temp_c, d$log_mass, pch = 16, cex = 0.4,
       col = adjustcolor("#F46D43", 0.3),
       xlab = "Average temperature across the range (degrees C)",
       ylab = "Body mass (log10 grams)",
       main = paste0(group, ", ", nrow(d), " species:  r = ", round(r, 2)))
  abline(lm(log_mass ~ temp_c, data = d), col = "#D73027", lwd = 2)
  par(op)
  invisible(r)
}
