# =============================================================================
# Presentation figures for the "Operaciones geoespaciales" slide:
#   1) Raster stack: daily GLORYS12V1 thetao for one day at four depths,
#      drawn as stacked layers (Colombian Pacific box)
#   2) Hexagon grid: 200 km hexagons over the four EEZs (study area)
# Inputs : 03_Data/01_Thetao/thetao_GLORYS12_P1D_PacCol_zNN_*_1993-2022.nc
#          03_Data/03_EEZ/eez_southeast_pacific.gpkg, 03_Data/03_EEZ/hex_200km.gpkg
# Output : 05_Results/09_Presentation_figures/
# Run from the repository root:  Rscript 02_Scripts/09_Presentation/01_stack_and_hex_figures.R
# =============================================================================
suppressPackageStartupMessages({ library(terra); library(sf); library(ggplot2) })
sf_use_s2(FALSE)

DAY    <- as.Date("1997-12-15")                 # strong El Niño 1997-98
LEVELS <- c(z01 = "0.5 m", z18 = "47 m", z27 = "222 m", z36 = "1062 m")
BOX    <- ext(-85, -76.5, 1.25, 7.5)                # Colombian Pacific (files cover the whole SE Pacific)
OUT    <- "05_Results/09_Presentation_figures"
dir.create(OUT, recursive = TRUE, showWarnings = FALSE)
COL_TXT <- "#3C4043"; COL_P <- "#481F63"

# ---------------------------------------------------------------- 1) raster stack
cells <- do.call(rbind, lapply(seq_along(LEVELS), function(k) {
  f <- list.files("03_Data/01_Thetao", pattern = sprintf("_%s_.*\\.nc$", names(LEVELS)[k]), full.names = TRUE)[1]
  r <- rast(f)
  i <- which(as.Date(time(r)) == DAY)
  if (!length(i)) stop("Day not found in ", f)
  r <- crop(r[[i]], BOX)
  d <- as.data.frame(r, xy = TRUE, na.rm = TRUE); names(d)[3] <- "t"
  d$t_n <- (d$t - min(d$t)) / diff(range(d$t))             # each layer with its own colour range
  d$k <- k; d$lab <- sprintf("%s  (%.1f\u2013%.1f \u00b0C)", LEVELS[k], min(d$t), max(d$t))
  d$res <- res(r)[1]; d
}))
y0 <- min(cells$y); x0 <- min(cells$x)
SH <- 0.55; SQ <- 0.42; GAP <- 2.6                          # shear, vertical squash, layer spacing
tf <- function(x, y, k) data.frame(X = (x - x0) + SH * (y - y0), Y = SQ * (y - y0) - (k - 1) * GAP)
h  <- cells$res[1] / 2
poly <- do.call(rbind, lapply(1:4, function(j) {
  dx <- c(-h, h, h, -h)[j]; dy <- c(-h, -h, h, h)[j]
  p <- tf(cells$x + dx, cells$y + dy, cells$k); p$id <- seq_len(nrow(cells)); p$o <- j; p$t_n <- cells$t_n; p
}))
poly <- poly[order(poly$id, poly$o), ]
labs_ <- unique(cells[, c("k", "lab")])
lab_xy <- cbind(labs_, tf(max(cells$x) + 0.4, y0 + 0.5 * (max(cells$y) - y0), labs_$k))
p <- ggplot(poly, aes(X, Y, group = id, fill = t_n)) + geom_polygon(colour = NA) +
  geom_text(data = lab_xy, aes(X, Y, label = lab), inherit.aes = FALSE, hjust = 0, size = 3, colour = COL_TXT) +
  scale_fill_distiller(palette = "RdYlBu", direction = -1, guide = "none") +
  coord_fixed(clip = "off") + theme_void() + theme(plot.margin = margin(5, 120, 5, 5)) +
  labs(caption = sprintf("thetao GLORYS12V1 \u00b7 %s \u00b7 Pac\u00edfico colombiano (cada capa con su propia escala)", format(DAY, "%d-%m-%Y"))) +
  theme(plot.caption = element_text(size = 7, colour = COL_TXT, hjust = 0))
ggsave(file.path(OUT, "Fig_stack_thetao_depths.png"), p, width = 4.2, height = 3.0, dpi = 300, bg = "white")

# ---------------------------------------------------------------- 2) hexagon grid over the EEZs
EEZ <- "03_Data/03_EEZ/eez_southeast_pacific.gpkg"
eez <- do.call(rbind, lapply(st_layers(EEZ)$name, function(l) st_read(EEZ, layer = l, quiet = TRUE)[, "country"]))
hex <- st_read("03_Data/03_EEZ/hex_200km.gpkg", quiet = TRUE)
hex <- st_transform(hex, st_crs(eez))
g <- ggplot()
if (requireNamespace("rnaturalearth", quietly = TRUE))
  g <- g + geom_sf(data = rnaturalearth::ne_countries(scale = 50, returnclass = "sf"), fill = "grey88", colour = "white", linewidth = 0.2)
g <- g + geom_sf(data = eez, aes(fill = country), colour = NA, alpha = 0.35) +
  geom_sf(data = hex, fill = NA, colour = COL_P, linewidth = 0.25) +
  scale_fill_manual(values = c(Colombia = "#009E73", Ecuador = "#E69F00", Peru = "#CC79A7", Chile = "#0072B2"), name = NULL) +
  coord_sf(xlim = c(-95, -66), ylim = c(-58, 13), expand = FALSE) +
  theme_minimal(base_size = 7) + theme(legend.position = c(0.22, 0.10), legend.key.size = unit(0.28, "cm"),
                                       legend.background = element_rect(fill = "white", colour = NA),
                                       panel.grid = element_line(colour = "grey92"))
ggsave(file.path(OUT, "Fig_hex_200km_study_area.png"), g, width = 2.2, height = 4.0, dpi = 300, bg = "white")
cat("Figures in", OUT, "\n")
