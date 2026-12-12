# =============================================================================
# SubMarineX · OE1 · paso 0 (Mac): zona de pesca y hexágono de 200 km de cada píxel GLORYS12
#
# Malla de thetao de GLORYS12 (1/12°): lon −85 … −65.5 (235), lat −60 … 9.083 (830), la misma de
# heatwave3. A cada centro de píxel se le asigna:
#   zona  Colombia / Ecuador / Peru / Chile (polígonos de las zonas de pesca) o vacío
#   hex   hexágono de 200 km (Albers de área igual) de una malla FIJA sobre las zonas de pesca
#         (+250 km), la misma que usarán la ventana OE1 y la de validación.
#
# Uso (Terminal del Mac, desde la raíz del repositorio SubMarineX):
#   Rscript 02_Scripts/01_Data_prep/03_pixel_zone.R 03_Data/03_EEZ/eez_southeast_pacific.gpkg 03_Data/03_EEZ
# Salida: pixel_zona_hex_GLORYS12.csv.gz (i_lon, i_lat, lon, lat, zona, hex) y hex_200km.gpkg
# =============================================================================
suppressPackageStartupMessages({ library(sf); library(data.table) })
sf_use_s2(FALSE)
args <- commandArgs(trailingOnly = TRUE)
EEZ <- if (length(args) >= 1) args[1] else "03_Data/03_EEZ/eez_southeast_pacific.gpkg"
OUT <- if (length(args) >= 2) args[2] else dirname(EEZ)
HEX_KM <- 200
CRS_EA <- "+proj=aea +lat_0=-25 +lon_0=-80 +lat_1=-5 +lat_2=-45 +datum=WGS84 +units=m +no_defs"

zone_from_text <- function(x) {
  x <- tolower(iconv(as.character(x), to = "ASCII//TRANSLIT"))
  fcase(grepl("colomb", x), "Colombia", grepl("ecuad|galap", x), "Ecuador", grepl("peru", x), "Peru",
        grepl("chile|easter|pascua|juan fern|san felix|desventurad", x), "Chile", default = NA_character_)
}
parts <- lapply(st_layers(EEZ)$name, function(l) {
  e <- st_transform(st_read(EEZ, layer = l, quiet = TRUE), 4326)
  att <- st_drop_geometry(e)
  cols <- names(att)[vapply(att, function(v) is.character(v) || is.factor(v), logical(1))]
  hits <- vapply(cols, function(cn) sum(!is.na(zone_from_text(att[[cn]]))), numeric(1))
  z <- if (length(hits) && max(hits) > 0) zone_from_text(att[[cols[which.max(hits)]]]) else rep(zone_from_text(l), nrow(e))
  st_sf(zone = z, geometry = st_geometry(e))
})
Z <- do.call(rbind, parts); Z <- st_make_valid(Z[!is.na(Z$zone), ])
cat("Zonas:", paste(sort(unique(Z$zone)), collapse = ", "), "\n")

# malla de GLORYS12 (centros de píxel)
lon <- round(seq(-85, -65.5, by = 1 / 12), 4); lat <- round(seq(-60, 9.0834, by = 1 / 12), 4)
stopifnot(length(lon) == 235, length(lat) == 830)
P <- CJ(i_lat = seq_along(lat) - 1L, i_lon = seq_along(lon) - 1L)[, `:=`(lon = lon[i_lon + 1], lat = lat[i_lat + 1])]
pts <- st_as_sf(P, coords = c("lon", "lat"), crs = 4326, remove = FALSE)

iz <- suppressMessages(st_intersects(pts, Z))
P[, zona := vapply(iz, function(i) if (length(i)) Z$zone[i[1]] else "", character(1))]

ZE  <- st_transform(Z, CRS_EA)
grid <- st_make_grid(st_buffer(st_as_sfc(st_bbox(ZE)), 250e3), cellsize = HEX_KM * 1e3, square = FALSE)
ih <- suppressMessages(st_intersects(st_transform(pts, CRS_EA), grid))
P[, hex := vapply(ih, function(i) if (length(i)) i[1] else NA_integer_, integer(1))]

# hexágonos que tocan alguna zona de pesca, con la zona de la mayoría de sus píxeles
hz <- P[zona != "" & !is.na(hex), .N, by = .(hex, zona)][order(hex, -N)][, .SD[1], by = hex]
H  <- st_sf(hex = hz$hex, zona = hz$zona, n_pix_zona = hz$N, geometry = st_transform(grid[hz$hex], 4326))
P[!hex %in% hz$hex, hex := NA_integer_]

f1 <- file.path(OUT, "pixel_zona_hex_GLORYS12.csv.gz"); f2 <- file.path(OUT, "hex_200km.gpkg")
fwrite(P, f1); st_write(H, f2, delete_dsn = TRUE, quiet = TRUE)
cat(sprintf("Píxeles: %d · en zonas de pesca: %d · hexágonos: %d\n", nrow(P), sum(P$zona != ""), nrow(H)))
print(P[zona != "", .(pixeles = .N), by = zona])
cat("Salidas:", f1, "y", f2, "\n")
