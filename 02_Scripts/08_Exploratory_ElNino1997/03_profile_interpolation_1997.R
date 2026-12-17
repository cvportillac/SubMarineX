# =============================================================================
# Exploratory exercise 2 (presentation only): estimate potential temperature
# along depth in two water-column profiles of the 1997 (El Niño) annual-mean
# GLORYS12V1 field, Colombian Pacific EEZ.
#   - Realistic test: only 8 "measured" levels (nearest GLORYS levels to the
#     standard depths 0.5, 10, 30, 50, 100, 200, 500, 1000 m) are used to
#     reconstruct the other 28 levels, which are compared with GLORYS
#   - Methods: linear interpolation between measured levels (baseline);
#     ordinary kriging (OK, thetao only); universal kriging (UK, thetao with
#     salinity as external drift). Kriging distance = log10(depth), the scale
#     on which GLORYS levels are spaced
#   - Profiles: coastal = EEZ cell with all 36 levels closest to COAST_TARGET
#               (northern Nariño, off the Patía–Sanquianga river mouths);
#               open ocean = EEZ cell with all 36 levels that is farthest from land
#
# Input : 03_Data/05_Exploratory_ElNino1997/GLORYS_annualmean_1997_Colombia_thetao_so.nc
#         03_Data/03_EEZ/eez_southeast_pacific.gpkg
# Output: 05_Results/08_Exploratory_ElNino1997/02_profiles/
# Run from the repository root:  Rscript 02_Scripts/08_Exploratory_ElNino1997/03_profile_interpolation_1997.R
# =============================================================================
suppressPackageStartupMessages({
  library(terra); library(sf); library(gstat); library(ggplot2); library(patchwork); library(jsonlite)
})
sf_use_s2(FALSE)

NC  <- "03_Data/05_Exploratory_ElNino1997/GLORYS_annualmean_1997_Colombia_thetao_so.nc"
EEZ <- "03_Data/03_EEZ/eez_southeast_pacific.gpkg"
OUT <- "05_Results/08_Exploratory_ElNino1997/02_profiles"
BOX <- c(xmin = -85, xmax = -76.5, ymin = 1.25, ymax = 7.5)
COL_OK <- "#481F63"; COL_UK <- "#1F7A80"; COL_LIN <- "#9AA0A6"; COL_TXT <- "#3C4043"
STD_Z  <- c(0.5, 50, 200, 1000)                            # "measured" depths (few, so the gaps matter)
COAST_TARGET <- c(lon = -78.45, lat = 2.60)   # northern Nariño: Patía–Sanquianga deltas (river discharge)
COAST_MIN_BOTTOM <- 200    # coastal cell must reach this depth (m); lower it (e.g. 200) to move closer to the river mouths
dir.create(OUT, recursive = TRUE, showWarnings = FALSE)

# ---------------------------------------------------------------- data
th <- rast(NC, subds = "thetao"); so <- rast(NC, subds = "so")
z  <- as.numeric(sub(".*depth=", "", names(th)))

lay <- st_layers(EEZ)$name
eez <- do.call(rbind, lapply(lay, function(l) st_read(EEZ, layer = l, quiet = TRUE)[, "country"]))
eez <- st_union(st_make_valid(eez[eez$country == "Colombia", ]))
eez <- st_crop(eez, st_bbox(BOX, crs = st_crs(4326)))

nval  <- sum(!is.na(th))                                       # number of levels with water
bott  <- app(nval, function(n) ifelse(n > 0, z[pmax(n, 1)], NA))  # deepest level of each cell (m)
eezv  <- vect(st_sf(geometry = eez))
full  <- mask(classify(nval == nlyr(th), cbind(0, NA)), eezv)  # water column reaches 1062 m
land  <- is.na(th[[1]])
dland <- distance(classify(land, cbind(0, NA)))               # m to nearest land cell
cc    <- which(!is.na(values(full)[, 1]))                      # open-ocean candidates
dd    <- values(dland)[cc, 1]
cst   <- which(!is.na(values(mask(bott, eezv))[, 1]) & values(bott)[, 1] >= COAST_MIN_BOTTOM - 1e-6)
xy_c  <- xyFromCell(th, cst)
d_tgt <- sqrt(((xy_c[, 1] - COAST_TARGET["lon"]) * cos(COAST_TARGET["lat"] * pi / 180))^2 +
              (xy_c[, 2] - COAST_TARGET["lat"])^2) * 111.2             # km to the river-mouth target
pick  <- c(coastal = cst[which.min(d_tgt)], ocean = cc[which.max(dd)])
cat(sprintf("Coastal profile: %.2f W, %.2f N · %.0f km from the target · %.0f km from land · bottom %.0f m · surface salinity %.2f\n",
            -xFromCell(th, pick["coastal"]), yFromCell(th, pick["coastal"]), min(d_tgt),
            values(dland)[pick["coastal"], 1] / 1000, values(bott)[pick["coastal"], 1],
            values(so[[1]])[pick["coastal"], 1]))

prof <- do.call(rbind, lapply(names(pick), function(k) {
  data.frame(profile = k, lon = unname(xFromCell(th, pick[k])), lat = unname(yFromCell(th, pick[k])),
             dist_km = unname(values(dland)[pick[k], 1]) / 1000, depth = z,
             thetao = as.numeric(th[pick[k]]), so = as.numeric(so[pick[k]]))
}))
prof <- prof[!is.na(prof$thetao) & !is.na(prof$so), ]

# ---------------------------------------------------------------- reconstruction from 8 levels
# levels nearest to STD_Z that exist in the profile, plus the deepest one (bottom), so the
# reconstruction never extrapolates below the last measurement
train_of <- function(zz) sort(unique(c(sapply(STD_Z[STD_Z <= max(zz) + 1], function(t) which.min(abs(zz - t))),
                                       length(zz))))
train_idx <- train_of(z)
fit_vg <- function(f, d) {
  # with very few measured levels there are not enough pairs to fit a semivariogram:
  # fix it (exponential, sill = residual variance, range = one decade of depth)
  if (nrow(d) < 6) return(vgm(var(residuals(lm(f, data = st_drop_geometry(d)))), "Exp", 1))
  v <- variogram(f, d, cutoff = 3.5, width = 0.35)                # log10-depth units
  m <- suppressWarnings(tryCatch(fit.variogram(v, vgm(c("Sph", "Exp"))), error = function(e) NULL))
  if (is.null(m) || any(m$range < 0) || attr(m, "singular"))
    m <- vgm(var(d[[all.vars(f)[1]]]), "Exp", 1)                  # fallback: sill = variance, range = 1 decade
  m
}
run_profile <- function(d) {
  d$x <- log10(d$depth); d$y <- 0
  d$set <- ifelse(seq_len(nrow(d)) %in% train_of(d$depth), "train", "test")
  sfd <- st_as_sf(d, coords = c("x", "y"))                         # no CRS: 1-D distance
  tr_ <- sfd[sfd$set == "train", ]; te <- sfd[sfd$set == "test", ]
  m_ok <- fit_vg(thetao ~ 1, tr_); m_uk <- fit_vg(thetao ~ so, tr_)
  out <- st_drop_geometry(sfd)[, c("profile", "depth", "thetao", "so", "set")]
  out$lin <- approx(d$depth[d$set == "train"], d$thetao[d$set == "train"], xout = d$depth)$y
  out$ok  <- out$uk <- out$thetao                                   # measured levels: known
  out$ok[out$set == "test"] <- krige(thetao ~ 1,  tr_, te, model = m_ok, debug.level = 0)$var1.pred
  out$uk[out$set == "test"] <- krige(thetao ~ so, tr_, te, model = m_uk, debug.level = 0)$var1.pred
  list(pred = out, m_ok = m_ok, m_uk = m_uk)
}
res  <- lapply(split(prof, prof$profile), run_profile)
pred <- do.call(rbind, lapply(res, `[[`, "pred"))

met <- function(d, v) { e <- d[[v]] - d$thetao; k <- which.max(abs(e))
  c(rmse = sqrt(mean(e^2)), bias = mean(e), max_abs = abs(e[k]), depth_max = d$depth[k]) }
metrics <- do.call(rbind, lapply(split(pred[pred$set == "test", ], pred$profile[pred$set == "test"]), function(d)
  data.frame(profile = d$profile[1], method = c("linear", "OK", "UK_salinity"),
             rbind(met(d, "lin"), met(d, "ok"), met(d, "uk")))))
metrics$vs_linear_pct <- ave(metrics$rmse, metrics$profile, FUN = function(r) 100 * (1 - r / r[1]))
print(transform(metrics, rmse = round(rmse, 3), bias = round(bias, 3), max_abs = round(max_abs, 2),
                depth_max = round(depth_max), vs_linear_pct = round(vs_linear_pct)), row.names = FALSE)

vg_info <- function(m) list(model = as.character(m$model[nrow(m)]), nugget = if (nrow(m) > 1) round(m$psill[1], 4) else 0,
                            partial_sill = round(m$psill[nrow(m)], 4), range_log10_depth = round(m$range[nrow(m)], 3))
params <- list(
  year = 1997, levels = length(z), measured_levels_m = round(z[train_idx], 1), test_levels = length(z) - length(train_idx),
  kriging_distance = "log10(depth)",
  profiles = lapply(split(prof, prof$profile), function(d)
    list(lon = round(d$lon[1], 3), lat = round(d$lat[1], 3), dist_to_land_km = round(d$dist_km[1], 1))),
  variograms = lapply(res, function(r) list(OK = vg_info(r$m_ok), UK_salinity = vg_info(r$m_uk))),
  metrics_test_levels = metrics)
write_json(params, file.path(OUT, "profile_interpolation_params.json"), pretty = TRUE, auto_unbox = TRUE, digits = 4)
write.csv(pred, file.path(OUT, "profile_reconstruction.csv"), row.names = FALSE)

# ---------------------------------------------------------------- slide panels
tr <- scales::trans_new("rev_log", function(x) -log10(x), function(x) 10^(-x))
MCOL <- c(lin = COL_LIN, uk = COL_UK)                     # figure: linear baseline vs universal kriging (salinity)
elim <- max(abs(c(pred$lin, pred$uk) - c(pred$thetao, pred$thetao)), na.rm = TRUE)
for (k in names(pick)) {
  d <- pred[pred$profile == k, ]
  long <- do.call(rbind, lapply(names(MCOL), function(m)
    data.frame(depth = d$depth, t = d[[m]], e = d[[m]] - d$thetao, m = m)))
  th_ <- theme_classic(base_size = 8) +
    theme(legend.position = "none", axis.text = element_text(colour = COL_TXT),
          plot.title = element_text(size = 8, face = "bold", colour = COL_TXT, hjust = 0.5))
  ysc <- scale_y_continuous(trans = tr, breaks = c(1, 10, 50, 100, 200, 500, 1000))
  hl  <- list(annotate("rect", xmin = -Inf, xmax = Inf, ymin = 30, ymax = 200, fill = "#FDF3DC", alpha = 0.8),
              annotate("text", x = Inf, y = 32, label = "termoclina", hjust = 1.05, vjust = 1.3, size = 2.1,
                       colour = "#9C6B00"))
  p1 <- ggplot() + hl +
    geom_path(data = d, aes(thetao, depth), colour = "grey15", linewidth = 1.0) +
    geom_path(data = long, aes(t, depth, colour = m), linewidth = 0.55) +
    geom_point(data = d[d$set == "train", ], aes(thetao, depth), shape = 22, fill = "black", size = 1.7) +
    scale_colour_manual(values = MCOL) + ysc +
    labs(x = "thetao (\u00b0C)", y = "Profundidad (m)", title = "Perfil") + th_
  p2 <- ggplot(long, aes(e, depth, colour = m)) + hl +
    geom_vline(xintercept = 0, colour = "grey60", linewidth = 0.3) +
    geom_path(linewidth = 0.6) + geom_point(data = long[long$depth %in% d$depth[d$set == "test"], ], size = 0.9) +
    scale_colour_manual(values = MCOL) + ysc + coord_cartesian(xlim = c(-1, 1) * elim) +
    labs(x = "Error (\u00b0C)", y = NULL, title = "Error = estimado \u2212 verdad") + th_ +
    theme(axis.text.y = element_blank())
  ggsave(file.path(OUT, sprintf("P_profile_%s.png", k)), p1 + p2 + plot_layout(widths = c(1, 1)),
         width = 3.3, height = 2.45, dpi = 400, bg = "white")
}
# legend strip
lv <- c("GLORYS (verdad)", "niveles medidos", "Interpolaci\u00f3n lineal", "Kriging universal (+ salinidad)")
lg <- ggplot(data.frame(x = 1:4, y = 1, m = factor(lv, levels = lv))) +
  geom_point(aes(x, y, colour = m, shape = m), size = 0, alpha = 0) +
  scale_colour_manual(values = c("grey15", "black", COL_LIN, COL_UK), name = NULL) +
  scale_shape_manual(values = c(95, 15, 95, 95), name = NULL) +
  guides(colour = guide_legend(override.aes = list(size = c(5, 2.2, 5, 5), alpha = 1))) +
  theme_void(base_size = 8) + theme(legend.position = "top", legend.text = element_text(size = 8))
ggsave(file.path(OUT, "P_legend.png"), lg, width = 6.0, height = 0.35, dpi = 400, bg = "white")

# location map of the two profiles on the surface field
r1  <- mask(th[[1]], vect(st_sf(geometry = eez)))
df1 <- as.data.frame(r1, xy = TRUE); names(df1)[3] <- "t"
lnd <- as.data.frame(land, xy = TRUE); names(lnd)[3] <- "l"; lnd <- lnd[lnd$l == 1, ]
pts <- unique(prof[, c("profile", "lon", "lat")]); pts$lab <- c(coastal = "C", ocean = "O")[pts$profile]
ext <- st_bbox(eez)
pm <- ggplot() + geom_raster(data = df1, aes(x, y, fill = t)) +
  geom_tile(data = lnd, aes(x, y), fill = "grey82") +
  geom_sf(data = st_sf(geometry = eez), fill = NA, colour = "grey20", linewidth = 0.25) +
  geom_point(data = pts, aes(lon, lat), shape = 21, fill = "white", colour = "black", size = 3.2, stroke = 0.6) +
  geom_text(data = pts, aes(lon, lat, label = lab), size = 2.1, fontface = "bold") +
  scale_fill_distiller(palette = "RdYlBu", direction = -1, guide = "none") +
  coord_sf(xlim = c(ext["xmin"], ext["xmax"]), ylim = c(ext["ymin"], ext["ymax"]), expand = FALSE) +
  scale_x_continuous(breaks = seq(-84, -78, 3)) + scale_y_continuous(breaks = seq(2, 7, 2)) +
  labs(x = NULL, y = NULL) + theme_bw(base_size = 6) +
  theme(panel.grid = element_blank(), axis.text = element_text(size = 5.5, colour = COL_TXT))
ggsave(file.path(OUT, "P_location_map.png"), pm, width = 2.3, height = 1.85, dpi = 400, bg = "white")
cat("Done:", OUT, "\n")
