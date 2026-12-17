# =============================================================================
# Exploratory exercise 1 (presentation only): individual panels for the two
# surface-interpolation slides, built from the results of
# 01_surface_interpolation_1997.R (surface_interpolation_results.rds).
#   Slide A (configuration): sample points, IDW weight vs distance, OK semivariogram
#   Slide B (results)      : IDW | GLORYS | OK maps, error maps, colour bars
# Output: 05_Results/08_Exploratory_ElNino1997/01_surface/slide_panels/
# Run from the repository root:  Rscript 02_Scripts/08_Exploratory_ElNino1997/02_surface_slide_panels_1997.R
# =============================================================================
suppressPackageStartupMessages({ library(sf); library(gstat); library(ggplot2) })
sf_use_s2(FALSE)

IN  <- "05_Results/08_Exploratory_ElNino1997/01_surface/surface_interpolation_results.rds"
OUT <- "05_Results/08_Exploratory_ElNino1997/01_surface/slide_panels"
dir.create(OUT, recursive = TRUE, showWarnings = FALSE)
x <- readRDS(IN)
cells <- x$cells; smp <- x$smp; land_df <- x$land_df; eez_sf <- st_sf(geometry = x$eez)
cross_sf <- st_sf(geometry = x$cross); trn <- smp[smp$train, ]; hold <- smp[!smp$train, ]

COL_IDW <- "#C8641E"; COL_OK <- "#481F63"; COL_TXT <- "#3C4043"
ext   <- st_bbox(x$eez)
asp   <- unname((ext["ymax"] - ext["ymin"]) / (ext["xmax"] - ext["xmin"]))
lim_t <- range(c(cells$temp, cells$idw, cells$ok))
bc    <- cells[cells$band, ]                                                    # test cells (cross)
# one symmetric scale for both methods; the 98th percentile of |error| in the cross, so a few coastal
# cells do not wash out the rest (larger errors are drawn with the end colour)
E_LIM <- ceiling(20 * quantile(abs(c(bc$err_idw, bc$err_ok)), 0.98)) / 20
pal_t <- rev(RColorBrewer::brewer.pal(11, "RdYlBu"))
pal_e <- rev(RColorBrewer::brewer.pal(11, "RdBu"))

save_map <- function(p, name, w = 2.15) {
  h <- (w - 0.38) * asp + 0.22                     # keeps the map aspect (axis space included)
  ggsave(file.path(OUT, name), p, width = w, height = h, dpi = 400, bg = "white")
}

# ---------------------------------------------------------------- map panels (no legend)
map <- function(var, pal, lim, pts = TRUE, squish = FALSE, only_cross = FALSE) {
  d <- if (only_cross) bc else cells
  g <- ggplot()
  if (only_cross) g <- g + geom_raster(data = cells, aes(lon, lat), fill = "grey95")
  g <- g +
    geom_raster(data = d, aes(lon, lat, fill = .data[[var]])) +
    geom_tile(data = land_df, aes(x, y), fill = "grey82") +
    geom_sf(data = eez_sf, fill = NA, colour = "grey20", linewidth = 0.25) +
    geom_sf(data = cross_sf, fill = NA, colour = "grey10", linewidth = 0.3, linetype = "22")
  if (pts) g <- g + geom_point(data = trn, aes(lon, lat), shape = 21, fill = "black",
                               colour = "white", size = 0.55, stroke = 0.2)
  g + scale_fill_gradientn(colours = pal, limits = lim, guide = "none",
                           oob = if (squish) scales::squish else scales::censor) +
    coord_sf(xlim = c(ext["xmin"], ext["xmax"]), ylim = c(ext["ymin"], ext["ymax"]), expand = FALSE) +
    scale_x_continuous(breaks = seq(-84, -78, 3)) + scale_y_continuous(breaks = seq(2, 7, 2)) +
    labs(x = NULL, y = NULL) + theme_bw(base_size = 6) +
    theme(panel.grid = element_blank(), axis.text = element_text(size = 5.5, colour = COL_TXT),
          plot.margin = margin(1, 2, 1, 1))
}
save_map(map("idw",  pal_t, lim_t),               "B_map_IDW.png")
save_map(map("temp", pal_t, lim_t, pts = FALSE),  "B_map_GLORYS.png")
save_map(map("ok",   pal_t, lim_t),               "B_map_OK.png")
save_map(map("err_idw", pal_e, c(-1, 1) * E_LIM, squish = TRUE, only_cross = TRUE), "B_err_IDW.png")
save_map(map("err_ok",  pal_e, c(-1, 1) * E_LIM, squish = TRUE, only_cross = TRUE), "B_err_OK.png")

# ---------------------------------------------------------------- colour bars
cbar <- function(pal, lim, name, lab, ends = FALSE) {
  d  <- data.frame(y = seq(lim[1], lim[2], length.out = 200))
  br <- pretty(lim, 4); br <- br[br >= lim[1] & br <= lim[2]]
  lb <- format(br, nsmall = if (diff(lim) < 2) 1 else 1, trim = TRUE)
  if (ends) { br <- c(lim[1], br, lim[2]); lb <- c(paste0("≤", -E_LIM), lb, paste0("≥", E_LIM))
              k <- !duplicated(br); br <- br[k]; lb <- lb[k] }
  p <- ggplot(d, aes(1, y, fill = y)) + geom_raster() +
    scale_fill_gradientn(colours = pal, limits = lim, guide = "none") +
    scale_y_continuous(breaks = br, labels = lb, position = "right", expand = c(0, 0)) +
    scale_x_continuous(expand = c(0, 0)) + labs(title = lab, x = NULL, y = NULL) +
    theme_minimal(base_size = 6) +
    theme(axis.text.x = element_blank(), panel.grid = element_blank(),
          axis.text.y = element_text(size = 6, colour = COL_TXT),
          plot.title = element_text(size = 6.5, colour = COL_TXT, hjust = 0))
  ggsave(file.path(OUT, name), p, width = 0.55, height = 1.45, dpi = 400, bg = "white")
}
cbar(pal_t, lim_t, "B_cbar_temp.png", "°C")
cbar(pal_e, c(-1, 1) * E_LIM, "B_cbar_err.png", "°C")

# ---------------------------------------------------------------- slide A: sample points
pA <- ggplot() +
  geom_tile(data = land_df, aes(x, y), fill = "grey82") +
  geom_sf(data = eez_sf, fill = "#F7F5FA", colour = "grey20", linewidth = 0.3) +
  geom_sf(data = cross_sf, fill = "#1F7A80", alpha = 0.18, colour = "#1F7A80", linewidth = 0.35, linetype = "22") +
  geom_point(data = hold, aes(lon, lat), shape = 4, colour = "grey45", size = 1.1, stroke = 0.4) +
  geom_point(data = trn, aes(lon, lat, fill = temp), shape = 21, colour = "grey15",
             size = 1.9, stroke = 0.25) +
  scale_fill_gradientn(colours = pal_t, limits = lim_t, name = "°C") +
  coord_sf(xlim = c(ext["xmin"], ext["xmax"]), ylim = c(ext["ymin"], ext["ymax"]), expand = FALSE) +
  scale_x_continuous(breaks = seq(-84, -78, 2)) + scale_y_continuous(breaks = seq(2, 7, 1)) +
  labs(x = NULL, y = NULL) + theme_bw(base_size = 7) +
  theme(panel.grid = element_blank(), axis.text = element_text(size = 6.5, colour = COL_TXT),
        legend.key.width = unit(0.22, "cm"), legend.key.height = unit(0.75, "cm"),
        legend.title = element_text(size = 7), legend.text = element_text(size = 6.5),
        plot.margin = margin(1, 1, 1, 1))
ggsave(file.path(OUT, "A_sample_points.png"), pA, width = 3.35, height = 2.25 * asp / 0.75 * 0.75 + 0.3,
       dpi = 400, bg = "white")

# ---------------------------------------------------------------- slide A: IDW weight vs distance (p = 2)
wdf <- data.frame(d = seq(20, 300, 1)); wdf$w <- (wdf$d / 55)^(-x$idw_p)
pW <- ggplot(wdf, aes(d, w)) + geom_line(colour = COL_IDW, linewidth = 1.1) +
  annotate("text", x = 75, y = 2.4, label = "cerca: pesa mucho", hjust = 0, size = 2.5, colour = COL_IDW) +
  annotate("text", x = 300, y = 0.45, label = "lejos: casi nada", hjust = 1, size = 2.5, colour = COL_IDW) +
  coord_cartesian(ylim = c(0, 3)) +
  labs(x = "distancia al punto (km)", y = "peso") + theme_classic(base_size = 7) +
  theme(axis.text.y = element_blank(), axis.ticks.y = element_blank(), axis.text = element_text(colour = COL_TXT))
ggsave(file.path(OUT, "A_IDW_weights.png"), pW, width = 2.75, height = 1.45, dpi = 400, bg = "white")

# ---------------------------------------------------------------- slide A: OK semivariogram (selected model)
hh  <- seq(0, 650, 2)
fit <- data.frame(h = hh, g = variogramLine(x$v_fit, dist_vector = hh)$gamma)
sill  <- sum(x$v_fit$psill)
r_eff <- switch(x$mod, Exp = 3, Gau = sqrt(3), 1) * x$v_fit$range[2]
pV <- ggplot() +
  geom_line(data = fit, aes(h, g), colour = COL_OK, linewidth = 1.1) +
  geom_point(data = as.data.frame(x$v_emp), aes(dist, gamma), shape = 21, fill = "white",
             colour = "black", size = 1.3, stroke = 0.4) +
  geom_vline(xintercept = r_eff, linetype = 3, colour = COL_OK, linewidth = 0.3) +
  annotate("text", x = 15, y = 0.85 * sill, label = "puntos cercanos:\nparecidos", hjust = 0, size = 2.4,
           colour = COL_OK, lineheight = 0.9) +
  annotate("text", x = r_eff - 10, y = 0.30 * sill, label = sprintf("desde ~%.0f km\nya no se parecen", r_eff),
           hjust = 1, size = 2.4, colour = COL_OK, lineheight = 0.9) +
  coord_cartesian(xlim = c(0, 650), ylim = c(0, 1.1 * sill)) +
  labs(x = "distancia entre puntos (km)", y = "diferencia (semivarianza)") +
  theme_classic(base_size = 7) +
  theme(axis.text.y = element_blank(), axis.ticks.y = element_blank(), axis.text = element_text(colour = COL_TXT))
ggsave(file.path(OUT, "A_OK_variogram.png"), pV, width = 2.75, height = 1.45, dpi = 400, bg = "white")

# ---------------------------------------------------------------- slide A: where the study area comes from
EEZ  <- "03_Data/03_EEZ/eez_southeast_pacific.gpkg"
all_ <- do.call(rbind, lapply(st_layers(EEZ)$name, function(l) st_read(EEZ, layer = l, quiet = TRUE)[, "country"]))
all_ <- st_make_valid(all_)
pL <- ggplot() +
  geom_sf(data = all_, fill = "grey93", colour = "grey55", linewidth = 0.2) +
  geom_sf(data = eez_sf, fill = COL_OK, colour = COL_OK, linewidth = 0.2) +
  annotate("text", x = -94, y = 10, label = "ZEE Colombia\n(Pac\u00edfico)", hjust = 0, size = 2.2,
           colour = COL_OK, fontface = "bold", lineheight = 0.9) +
  coord_sf(xlim = c(-95, -62), ylim = c(-58, 12), expand = FALSE) +
  theme_void(base_size = 6) + theme(panel.border = element_rect(fill = NA, colour = "grey70", linewidth = 0.3))
ggsave(file.path(OUT, "A_locator.png"), pL, width = 1.05, height = 2.25, dpi = 400, bg = "white")

cat("Error colour limit (98th percentile of |error| in the cross):", E_LIM, "°C\nPanels in", OUT, "\n")
cat("Error in the validation cross:\n"); print(round(x$metrics, 3))
