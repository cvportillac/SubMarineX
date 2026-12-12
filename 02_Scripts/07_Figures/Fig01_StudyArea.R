# =============================================================================
# SubMarineX · Fig01_StudyArea - Study area: Exclusive Economic Zones (EEZ) of the Southeast Pacific
#
#   a    Overview: EEZs of Colombia, Ecuador, Peru and Chile, the GLORYS12V1 analysis domain (85-65.5 W, 60 S-9.1 N)
#        and the zoom frames. Solid outline: EEZ inside the domain (the area analysed); dashed: EEZ outside the domain.
#   b-e  Zoom on each analysed zone (Colombia, Ecuador, Peru, Chile).
# Each panel has a scale bar; in this geographic projection the scale is valid at the latitude of the bar (caption note).
# Dashed black rectangle in a: GLORYS12 domain; grey frames: extent of panels b-e.
# Background: ETOPO 2022 bathymetry at 1 arc-min (deepest class closed at the deepest value of the area) (NOAA, via marmap; cached in 03_Data/06_Bathymetry) in discrete
# depth classes, and Natural Earth land and borders.
# Zone colours are the same as in Fig03-Fig05.
#
# Inputs   03_Data/03_EEZ/eez_southeast_pacific.gpkg         (01_Data_prep/02_build_eez_geopackage.py)
#          03_Data/03_EEZ/pixel_zona_hex_GLORYS12.csv.gz       (01_Data_prep/03_pixel_zone.R): analysed pixels per zone
#          03_Data/06_Bathymetry/ (downloaded on the first run; needs internet once)
# Outputs  05_Results/07_Figures/Fig01_StudyArea.{pdf,tiff}, Fig01_StudyArea_data.csv (analysed pixels and area per zone)
# Run      Rscript 02_Scripts/07_Figures/Fig01_StudyArea.R   (from the repository root)
# =============================================================================
source(file.path(dirname(sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)[1])), "00_common.R"))
suppressPackageStartupMessages({ library(sf); library(rnaturalearth); library(ggspatial) })
suppressMessages(sf_use_s2(FALSE))

EEZ_GPKG <- file.path(ROOT, "03_Data/03_EEZ/eez_southeast_pacific.gpkg")
PIX      <- file.path(ROOT, "03_Data/03_EEZ/pixel_zona_hex_GLORYS12.csv.gz")
BATHY    <- file.path(ROOT, "03_Data/06_Bathymetry"); dir.create(BATHY, FALSE, TRUE)
DOM <- c(xmin = -85, xmax = -65.5, ymin = -60, ymax = 9.0833)          # GLORYS12 grid used for detection
LAYER <- c(Colombia = "eez_colombia", Ecuador = "eez_ecuador", Peru = "eez_peru", Chile = "eez_chile")

# ------------------------------------------------------------------ data --
eez <- do.call(rbind, lapply(names(LAYER), function(z) {
  g <- st_make_valid(st_transform(st_read(EEZ_GPKG, layer = LAYER[[z]], quiet = TRUE), 4326))
  st_sf(zone = z, geometry = st_union(st_geometry(g)))
}))
eez$zone <- factor(eez$zone, ZONES)
dom <- st_as_sfc(st_bbox(DOM, crs = st_crs(4326)))
eez_in <- suppressWarnings(st_intersection(eez, dom))                   # area analysed
eez_in <- eez_in[!st_is_empty(eez_in), ]

P <- fread(PIX)[zona %in% ZONES]                                       # analysed pixels (zone of each GLORYS cell)
P[, area_km2 := (111.32 / 12)^2 * cos(lat * pi / 180)]
TAB <- P[, .(pixels = .N, area_km2 = round(sum(area_km2)), lon_min = min(lon), lon_max = max(lon),
             lat_min = min(lat), lat_max = max(lat)), by = .(zone = zona)][match(ZONES, zone)]
fwrite(TAB, file.path(OUT, "Fig01_StudyArea_data.csv")); print(TAB)

land <- ne_countries(scale = "medium", returnclass = "sf")
land <- st_make_valid(st_transform(land, 4326))

# ETOPO 2022 bathymetry at 1 arc-min (~1.8 km, full resolution of the source), downloaded once and cached as .rds
BATHY_RDS <- file.path(BATHY, "etopo2022_1min_95W-62W_62S-14N_ocean.rds")
bathy <- tryCatch({
  if (!file.exists(BATHY_RDS)) {
    b <- marmap::getNOAA.bathy(lon1 = -95, lon2 = -62, lat1 = -62, lat2 = 14, resolution = 1, keep = FALSE)
    d <- as.data.table(marmap::fortify.bathy(b))[z < 0][, z := -z]          # full depth, no cap
    saveRDS(d, BATHY_RDS, compress = "xz")
  }
  readRDS(BATHY_RDS)[, `:=`(x = round(x * 60) / 60, y = round(y * 60) / 60)]   # x, y on the exact 1 arc-min grid; z = depth (m)
}, error = function(e) { message("No bathymetry (", conditionMessage(e), "): background left plain"); NULL })

# ------------------------------------------------------------------ panels --
COL_LAND <- "grey42"; COL_BORDER <- "grey65"
# Discrete depth classes (Ocean Data View style): shelf in sand tones, slope in teal, deep ocean in blue-violet
ZMAX <- if (is.null(bathy)) 6000 else ceiling(max(bathy$z))          # deepest value in the mapped area (Peru-Chile Trench)
DEPTH_BRK <- c(0, 5, 10, 30, 50, 70, 90, 150, 250, 400, 750, 1250, 1750, 2250, 2750, 3250, 3750, 4250, 4750, ZMAX)
DEPTH_COL <- c("#D9C4B1", "#DDCFC0", "#DCD6C9", "#D5DCD2", "#CBDED8", "#BEDCDA", "#B0D7DC", "#A5CEDF", "#A0C3E2",
               "#9CB8E6", "#97ADE9", "#929FEC", "#8E95EE", "#8B8BEF", "#8A83EE", "#8B7DEC", "#8E78E9", "#9173E5", "#946FE1")
DEPTH_LAB <- sprintf("%s-%s", head(DEPTH_BRK, -1), tail(DEPTH_BRK, -1))   # last class closed at the deepest value
names(DEPTH_COL) <- DEPTH_LAB
if (!is.null(bathy)) bathy[, cls := factor(DEPTH_LAB[findInterval(z, DEPTH_BRK, rightmost.closed = TRUE, all.inside = TRUE)], DEPTH_LAB)]

bathy_layer <- function(xl, yl, step = 1) {
  if (is.null(bathy)) return(NULL)
  d <- bathy[x >= xl[1] - 0.5 & x <= xl[2] + 0.5 & y >= yl[1] - 0.5 & y <= yl[2] + 0.5]
  if (step > 1) d <- d[round((x + 95) * 60) %% step == 0 & round((y + 62) * 60) %% step == 0]
  list(geom_raster(data = d, aes(x, y, fill = cls)),
       scale_fill_manual(values = DEPTH_COL, drop = FALSE, name = "Depth (m)",
                         guide = guide_legend(ncol = 1, reverse = FALSE, keyheight = unit(2.6, "mm"), keywidth = unit(3, "mm"),
                                              order = 2)))
}
# Every panel: coordinates every `bx` / `by` degrees, scale bar (valid at the latitude of the bar), panel title
panel <- function(xl, yl, title, bx, by, step = 1, scale_w = 0.3, scale_pad_y = 1.5) {
  ggplot() + bathy_layer(xl, yl, step) +
    geom_sf(data = land, fill = COL_LAND, colour = COL_BORDER, linewidth = 0.12) +
    annotation_scale(location = "bl", width_hint = scale_w, text_cex = 0.45, height = unit(1, "mm"), line_width = 0.25,
                     pad_x = unit(1.5, "mm"), pad_y = unit(scale_pad_y, "mm"), bar_cols = c("black", "white"),
                     text_col = "black", unit_category = "metric") +
    scale_x_continuous(breaks = seq(-180, 180, bx)) + scale_y_continuous(breaks = seq(-90, 90, by)) +
    labs(x = NULL, y = NULL, title = title) +
    theme_pub() + theme(panel.border = element_rect(fill = NA, colour = "black", linewidth = 0.3),
                        axis.text = element_text(size = 5.5), panel.grid = element_blank(),
                        plot.title = element_text(size = 7, face = "bold", hjust = 0, margin = margin(0, 0, 1, 0)),
                        plot.title.position = "panel", plot.margin = margin(1, 1.5, 1, 1, "mm"))
}
zone_box <- function(z, pad) {                                        # extent of the analysed area of a zone
  t <- TAB[zone == z]; c(t$lon_min - pad, t$lon_max + pad, t$lat_min - pad, t$lat_max + pad)
}
EXT <- list(Colombia = zone_box("Colombia", 0.8), Ecuador = zone_box("Ecuador", 0.8),
            Peru = zone_box("Peru", 0.8), Chile = zone_box("Chile", 1.2))
LET <- c(Colombia = "b", Ecuador = "c", Peru = "d", Chile = "e")
frames <- st_sf(zone = factor(names(EXT), ZONES), geometry = st_sfc(lapply(EXT, function(e)
  st_polygon(list(matrix(c(e[1], e[3], e[2], e[3], e[2], e[4], e[1], e[4], e[1], e[3]), ncol = 2, byrow = TRUE)))), crs = 4326))

# a: overview (zone legend shown here only)
XA <- c(-95, -63); YA <- c(-60.5, 13)
ga <- panel(XA, YA, "a  Southeast Pacific", bx = 10, by = 10, step = 2, scale_w = 0.22, scale_pad_y = 6) +
  geom_sf(data = eez, aes(colour = zone), fill = NA, linewidth = 0.25, linetype = "22", show.legend = FALSE) +
  geom_sf(data = eez_in, aes(colour = zone), fill = NA, linewidth = 0.55) +
  geom_sf(data = dom, fill = NA, colour = "black", linewidth = 0.35, linetype = "longdash") +
  geom_sf(data = frames, fill = NA, colour = "grey15", linewidth = 0.25) +
  geom_text(data = data.frame(x = sapply(EXT, `[`, 1), y = sapply(EXT, `[`, 4), lab = LET),
            aes(x, y, label = lab), hjust = 1.4, vjust = 0.9, size = 2.3, fontface = "bold") +
  annotation_north_arrow(location = "tl", height = unit(5.5, "mm"), width = unit(4.5, "mm"),
                         pad_x = unit(1.5, "mm"), pad_y = unit(1.5, "mm"), style = north_arrow_orienteering(text_size = 5)) +
  scale_colour_manual(values = COL_ZONE, name = "EEZ (analysed)", drop = FALSE,
                      guide = guide_legend(ncol = 1, order = 1, override.aes = list(linewidth = 0.8))) +
  coord_sf(xlim = XA, ylim = YA, expand = FALSE, crs = 4326)

# b-e: zooms on the analysed area of each zone
zoom <- function(z, bx, by, scale_w = 0.35) {
  e <- EXT[[z]]; xl <- e[1:2]; yl <- e[3:4]
  panel(xl, yl, sprintf("%s  %s", LET[[z]], z), bx, by, scale_w = scale_w) +
    geom_sf(data = eez_in[eez_in$zone == z, ], fill = NA, colour = COL_ZONE[[z]], linewidth = 0.6) +
    coord_sf(xlim = xl, ylim = yl, expand = FALSE, crs = 4326)
}
gb <- zoom("Colombia", 2, 2); gc <- zoom("Ecuador", 2, 2); gd <- zoom("Peru", 4, 4); ge <- zoom("Chile", 5, 10)

# layout: column widths proportional to each column's map width at a common height (removes blank space)
asp <- function(e) (e[4] - e[3]) / ((e[2] - e[1]) * cos(mean(e[3:4]) * pi / 180))     # height / width of a panel
wa <- 1 / asp(c(XA, YA)); we <- 1 / asp(EXT$Chile)
wm <- 1 / (asp(EXT$Colombia) + asp(EXT$Ecuador) + asp(EXT$Peru))
mid <- (gb / gc / gd) + plot_layout(heights = c(asp(EXT$Colombia), asp(EXT$Ecuador), asp(EXT$Peru)))
g1 <- (ga | mid | ge | guide_area()) + plot_layout(widths = c(wa, wm, we, 0.16), guides = "collect") &
  theme(legend.title = element_text(size = 6.5, face = "bold"), legend.text = element_text(size = 5.5),
        legend.spacing.y = unit(3, "mm"), legend.box.just = "left")
suppressMessages(save_fig(g1, "Fig01_StudyArea", 183, 135))
