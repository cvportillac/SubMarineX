# =============================================================================
# Exploratory exercise 1 (presentation only): surface interpolation of the
# 1997 (strong El Niño) annual-mean GLORYS12V1 potential temperature in the
# Colombian Pacific EEZ, from a systematic regular sample of points.
#   - Validation cross: one east-west band and one north-south band (BAND_KM wide)
#     crossing the EEZ. Sample points inside the cross are held out; IDW and
#     ordinary kriging are trained with all the remaining points.
#   - Error = prediction - GLORYS (truth), measured on every cell of the cross
#     (main metric) and, for reference, on the whole map
#
# Input : 03_Data/05_Exploratory_ElNino1997/GLORYS_annualmean_1997_Colombia_thetao_so.nc
#         03_Data/03_EEZ/eez_southeast_pacific.gpkg
# Output: 05_Results/08_Exploratory_ElNino1997/01_surface/
# Run from the repository root:  Rscript 02_Scripts/08_Exploratory_ElNino1997/01_surface_interpolation_1997.R
# =============================================================================
suppressPackageStartupMessages({
  library(terra); library(sf); library(gstat)
  library(ggplot2); library(patchwork); library(jsonlite)
})
sf_use_s2(FALSE)

# ---------------------------------------------------------------- settings
NC     <- "03_Data/05_Exploratory_ElNino1997/GLORYS_annualmean_1997_Colombia_thetao_so.nc"
EEZ    <- "03_Data/03_EEZ/eez_southeast_pacific.gpkg"
OUT    <- "05_Results/08_Exploratory_ElNino1997/01_surface"
BOX    <- c(xmin = -85, xmax = -76.5, ymin = 1.25, ymax = 7.5)   # Pacific side only
STRIDE <- 6         # systematic sample: one GLORYS cell every 6 cells (0.5 deg, ~55 km)
IDW_P  <- 2         # IDW power (standard value); all points used as neighbours
CRS_KM <- "+proj=aeqd +lat_0=4.4 +lon_0=-80.8 +units=km +datum=WGS84"   # distances in km
BAND_KM <- 100      # width of each validation band (km)
CROSS   <- c(lon = -81.5, lat = 3.3)   # centre of the cross (NA = centre of the EEZ cells)
HOLDOUT <- TRUE     # TRUE: points inside the cross are not used for training
dir.create(OUT, recursive = TRUE, showWarnings = FALSE)

# ---------------------------------------------------------------- data
th  <- rast(NC, subds = "thetao")
r0  <- th[[1]]                                                   # first level (0.49 m)
z0  <- round(as.numeric(sub(".*depth=", "", names(th)[1])), 2)

lay <- st_layers(EEZ)$name
eez <- do.call(rbind, lapply(lay, function(l) st_read(EEZ, layer = l, quiet = TRUE)[, "country"]))
eez <- st_union(st_make_valid(eez[eez$country == "Colombia", ]))
eez <- st_crop(eez, st_bbox(BOX, crs = st_crs(4326)))

r    <- mask(r0, vect(st_sf(geometry = eez)))                    # EEZ cells
land <- is.na(r0)

cells <- data.frame(cell = which(!is.na(values(r)[, 1])))
cells[c("lon", "lat")] <- xyFromCell(r, cells$cell)
cells$temp <- values(r)[cells$cell, 1]
rc  <- rowColFromCell(r, cells$cell)
off <- STRIDE %/% 2
smp <- cells[(rc[, 1] - off) %% STRIDE == 0 & (rc[, 2] - off) %% STRIDE == 0, ]
cat("EEZ cells:", nrow(cells), " sample points:", nrow(smp), "\n")

to_km <- function(d) st_transform(st_as_sf(d, coords = c("lon", "lat"), crs = 4326), CRS_KM)
grid <- to_km(cells)

# ---------------------------------------------------------------- validation cross (bands in km)
xy <- st_coordinates(grid)
if (any(is.na(CROSS))) {
  ctr <- c(median(xy[, 1]), median(xy[, 2]))
} else {
  ctr <- st_coordinates(st_transform(st_sfc(st_point(CROSS), crs = 4326), CRS_KM))[1, ]
}
in_cross <- function(x, y) abs(y - ctr[2]) <= BAND_KM / 2 | abs(x - ctr[1]) <= BAND_KM / 2
cells$band <- in_cross(xy[, 1], xy[, 2])
sxy <- st_coordinates(to_km(smp))
smp$train <- if (HOLDOUT) !in_cross(sxy[, 1], sxy[, 2]) else TRUE
pts <- to_km(smp[smp$train, ])
big <- 5000
bands_km <- st_sfc(st_polygon(list(rbind(c(-big, ctr[2] - BAND_KM / 2), c(big, ctr[2] - BAND_KM / 2),
                                         c(big, ctr[2] + BAND_KM / 2), c(-big, ctr[2] + BAND_KM / 2),
                                         c(-big, ctr[2] - BAND_KM / 2)))),
                   st_polygon(list(rbind(c(ctr[1] - BAND_KM / 2, -big), c(ctr[1] + BAND_KM / 2, -big),
                                         c(ctr[1] + BAND_KM / 2, big), c(ctr[1] - BAND_KM / 2, big),
                                         c(ctr[1] - BAND_KM / 2, -big)))), crs = CRS_KM)
cross <- st_intersection(st_union(st_transform(st_segmentize(bands_km, 20), 4326)), eez)
cat(sprintf("Cross: %d km bands · %d test cells · %d training points (%d held out)\n",
            BAND_KM, sum(cells$band), sum(smp$train), sum(!smp$train)))

# ---------------------------------------------------------------- interpolation (training points)
cells$idw <- idw(temp ~ 1, pts, grid, idp = IDW_P, debug.level = 0)$var1.pred

v_emp <- variogram(temp ~ 1, pts)
v_fit <- fit.variogram(v_emp, vgm(c("Sph", "Exp", "Gau")))         # best of the three (lowest SSE)
v_cand <- lapply(c(Sph = "Sph", Exp = "Exp", Gau = "Gau"),
                 function(m) suppressWarnings(fit.variogram(v_emp, vgm(m))))
mod   <- as.character(v_fit$model[2])
cells$ok <- krige(temp ~ 1, pts, grid, model = v_fit, debug.level = 0)$var1.pred

# ---------------------------------------------------------------- error vs GLORYS
cells$err_idw <- cells$idw - cells$temp
cells$err_ok  <- cells$ok  - cells$temp
met <- function(e, t) c(rmse = sqrt(mean(e^2)), mae = mean(abs(e)), bias = mean(e),
                        r2 = 1 - sum(e^2) / sum((t - mean(t))^2))   # coefficient of determination vs GLORYS
b <- cells$band
metrics <- rbind(IDW = met(cells$err_idw[b], cells$temp[b]), OK = met(cells$err_ok[b], cells$temp[b]))
metrics_all <- rbind(IDW = met(cells$err_idw, cells$temp), OK = met(cells$err_ok, cells$temp))
cat("Error in the validation cross:\n"); print(round(metrics, 3))
cat("Error on the whole map (reference):\n"); print(round(metrics_all, 3))

rng <- v_fit$range[2]
params <- list(
  year = 1997, depth_m = z0, n_points = nrow(smp), n_cells = nrow(cells),
  validation = list(design = "cross of two bands (east-west and north-south)", band_km = BAND_KM,
                    holdout = HOLDOUT, centre_lonlat = round(unname(st_coordinates(st_transform(
                      st_sfc(st_point(ctr), crs = CRS_KM), 4326))[1, ]), 2),
                    n_train = sum(smp$train), n_heldout = sum(!smp$train), n_test_cells = sum(cells$band)),
  sampling = sprintf("systematic regular grid, 1 of every %d GLORYS cells (%.2f deg)", STRIDE, STRIDE / 12),
  idw = list(power = IDW_P, neighbours = "all training points"),
  ok  = list(model = mod, nugget = round(v_fit$psill[1], 4), partial_sill = round(v_fit$psill[2], 4),
             range_km = round(rng, 1),
             effective_range_km = round(switch(mod, Exp = 3 * rng, Gau = sqrt(3) * rng, rng), 1),
             neighbours = "all training points",
             candidates_sse = lapply(v_cand, function(f) signif(attr(f, "SSErr"), 3))),
  error_test_cross = as.data.frame(round(metrics, 4)),
  error_whole_map  = as.data.frame(round(metrics_all, 4)))
write_json(params, file.path(OUT, "surface_interpolation_params.json"), pretty = TRUE, auto_unbox = TRUE)
write.csv(rbind(cross = data.frame(method = rownames(metrics), round(metrics, 4)),
                whole = data.frame(method = rownames(metrics_all), round(metrics_all, 4))),
          file.path(OUT, "surface_interpolation_metrics.csv"))
write.csv(smp[, c("lon", "lat", "temp", "train")], file.path(OUT, "surface_sample_points.csv"), row.names = FALSE)
png(file.path(OUT, "surface_variogram_OK.png"), 1400, 1000, res = 200)
print(plot(v_emp, v_fit, main = sprintf("OK variogram (%s)", mod), xlab = "distance (km)"))
invisible(dev.off())

for (v in c("idw", "ok", "err_idw", "err_ok")) {                   # rasters of the results
  rr <- rast(r); rr[cells$cell] <- cells[[v]]
  writeRaster(rr, file.path(OUT, sprintf("surface_%s_1997.tif", v)), overwrite = TRUE)
}

# ---------------------------------------------------------------- figure
# top: IDW | GLORYS | OK (one temperature scale) · bottom: error of each method (one scale)
land_df <- as.data.frame(land, xy = TRUE); names(land_df)[3] <- "land"
land_df <- land_df[land_df$land == 1, ]
eez_sf  <- st_sf(geometry = eez)
ext     <- st_bbox(eez)
lim_t   <- range(c(cells$temp, cells$idw, cells$ok))
lim_e   <- c(-1, 1) * max(abs(c(cells$err_idw, cells$err_ok)))

base_map <- function(var, fill_scale, title, show_pts = TRUE) {
  g <- ggplot() +
    geom_raster(data = cells, aes(lon, lat, fill = .data[[var]])) +
    geom_tile(data = land_df, aes(x, y), fill = "grey80") +
    geom_sf(data = eez_sf, fill = NA, colour = "grey25", linewidth = 0.25)
  g <- g + geom_sf(data = st_sf(geometry = cross), fill = NA, colour = "black", linewidth = 0.3, linetype = 2)
  if (show_pts) g <- g + geom_point(data = smp[smp$train, ], aes(lon, lat), shape = 21, fill = "black",
                                    colour = "white", size = 0.7, stroke = 0.25)
  g + fill_scale +
    coord_sf(xlim = c(ext["xmin"], ext["xmax"]), ylim = c(ext["ymin"], ext["ymax"]), expand = FALSE) +
    scale_x_continuous(breaks = seq(-84, -78, 3)) + scale_y_continuous(breaks = seq(2, 7, 1)) +
    labs(title = title, x = NULL, y = NULL) +
    theme_bw(base_size = 7) +
    theme(plot.title = element_text(face = "bold", size = 7.5, hjust = 0.5),
          panel.grid = element_blank(), legend.key.width = unit(0.25, "cm"),
          legend.key.height = unit(0.55, "cm"), legend.title = element_text(size = 6.5))
}
sc_t <- scale_fill_distiller(palette = "RdYlBu", direction = -1, limits = lim_t, name = "°C")
sc_e <- scale_fill_distiller(palette = "RdBu", direction = -1, limits = lim_e, name = "°C")
ttl_e <- function(m, k) sprintf("Error %s · RMSE cruz %.3f °C", m, metrics[k, "rmse"])

p1 <- base_map("idw",  sc_t, sprintf("IDW (p = %s)", IDW_P))
p2 <- base_map("temp", sc_t, "GLORYS12V1 (verdad)", show_pts = FALSE)
p3 <- base_map("ok",   sc_t, sprintf("Kriging ordinario (%s)", mod))
p4 <- base_map("err_idw", sc_e, ttl_e("IDW", "IDW"))
p6 <- base_map("err_ok",  sc_e, ttl_e("kriging", "OK"))
fig <- wrap_plots(p1, p2, p3, p4, plot_spacer(), p6, ncol = 3) + plot_layout(guides = "collect")
ggsave(file.path(OUT, "Fig_Exp1_surface_IDW_vs_OK_1997.png"), fig, width = 9, height = 3.9, dpi = 300)
ggsave(file.path(OUT, "Fig_Exp1_surface_IDW_vs_OK_1997.pdf"), fig, width = 9, height = 3.9)

# everything the slide panels need (02_surface_slide_panels_1997.R)
saveRDS(list(cells = cells, smp = smp, land_df = land_df, eez = eez, cross = cross, band_km = BAND_KM,
             v_emp = v_emp, v_fit = v_fit, v_cand = v_cand, metrics = metrics, metrics_all = metrics_all,
             idw_p = IDW_P, mod = mod),
        file.path(OUT, "surface_interpolation_results.rds"))
cat("Done:", OUT, "\n")
