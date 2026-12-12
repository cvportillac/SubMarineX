# =============================================================================
# SubMarineX · Fig02_Validation - GLORYS12V1 thetao vs in situ profiles (Argo + CTD, EasyCORA, 1993-2022), by EEZ
#
#   a-d  Bias by depth, GLORYS12 - observed (deg C): median of the individual differences (line) and interquartile
#        range P25-P75 (shading), on the 36 GLORYS12 levels; n = profiles per level (fewest at depth).
#   e-h  Correlation between observed and GLORYS12 temperature anomalies relative to the detection climatology
#        (heatwave3 'seas', 1993-2022), i.e. the quantity used to detect MHW and MCS.
# Argo and CTD are pooled (one homogeneous set, as in the whole validation). Each profile is assigned to an EEZ by its
# GLORYS12 pixel (same pixel-zone table as the rest of the analysis). Levels with fewer than MIN_PROF profiles: no value.
# The number of profiles per level (min-max) is shown in the zone header.
#
# Inputs   05_Results/02_Validation/02_Matchups/matchups_ArgoCTD_1993-2022_clim.csv.gz   (02_Validation/04_add_glorys_clim.py)
#          03_Data/03_EEZ/pixel_zona_hex_GLORYS12.csv.gz                                   (01_Data_prep/03_pixel_zone.R)
# Outputs  05_Results/07_Figures/Fig02_Validation.{pdf,tiff},
#          Fig02_Validation_data.csv          (zone x level: n, median, P25, P75, mean, SD, RMSE, anomaly r)
#          Fig02_Validation_data_source.csv   (zone x source x layer: profiles, median, P25, P75; Argo vs CTD)
# Run      Rscript 02_Scripts/07_Figures/Fig02_Validation.R   (from the repository root)
# =============================================================================
source(file.path(dirname(sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)[1])), "00_common.R"))
MATCH <- file.path(ROOT, "05_Results/02_Validation/02_Matchups/matchups_ArgoCTD_1993-2022_clim.csv.gz")
PIX   <- file.path(ROOT, "03_Data/03_EEZ/pixel_zona_hex_GLORYS12.csv.gz")
MIN_PROF <- 30

# ------------------------------------------------------------------ data --
M <- fread(MATCH, select = c("profile_id", "category", "lat", "lon", "depth", "obs", "glorys", "seas"))
P <- fread(PIX, select = c("i_lat", "i_lon", "zona"))
M[, `:=`(i_lat = as.integer(round((lat + 60) * 12)), i_lon = as.integer(round((lon + 85) * 12)))]   # GLORYS12 pixel
M <- P[M, on = .(i_lat, i_lon)][zona %in% ZONES & is.finite(obs) & is.finite(glorys) & is.finite(seas)]
M[, `:=`(e = glorys - obs, ao = obs - seas, ag = glorys - seas, src = fifelse(category == "PR_PF", "Argo", "CTD"))]
cat("Profiles per zone:\n"); print(M[, .(profiles = uniqueN(profile_id)), by = .(zone = zona)])

S <- M[, .(n_prof = uniqueN(profile_id), median = median(e), p25 = quantile(e, 0.25), p75 = quantile(e, 0.75),
           mean = mean(e), sd = sd(e), rmse = sqrt(mean(e^2)),
           r_anom = if (.N >= MIN_PROF) cor(ao, ag) else NA_real_), by = .(zone = zona, depth)]
S[n_prof < MIN_PROF, c("median", "p25", "p75", "r_anom") := NA_real_]
setorder(S, zone, depth); fwrite(S, file.path(OUT, "Fig02_Validation_data.csv"))
M[, layer := cut(depth, c(0, 50, 200, 1100), labels = c("0-50 m", "50-200 m", "200-1062 m"))]
SS <- M[, .(profiles = uniqueN(profile_id), median = median(e), p25 = quantile(e, 0.25), p75 = quantile(e, 0.75)),
        by = .(zone = zona, source = src, layer)][order(zone, source, layer)]
fwrite(SS, file.path(OUT, "Fig02_Validation_data_source.csv"))

S[, zone := factor(zone, ZONES)]
# number of profiles per level (min-max, fewest at depth) goes in the zone header, never over the data
NL <- S[, .(lab = sprintf("%s\nn = %s-%s profiles", as.character(zone[1]), format(min(n_prof), big.mark = ","),
                          format(max(n_prof), big.mark = ","))), by = zone]
STRIP <- setNames(NL$lab, as.character(NL$zone))

# ------------------------------------------------------------------ figure --
LAB_LINE <- "a-d: median bias (GLORYS12 - observed)"; LAB_BAND <- "a-d: interquartile range of the bias (P25-P75)"
gb <- ggplot(S, aes(y = depth)) +
  geom_vline(xintercept = 0, linewidth = 0.25, colour = "grey40") +
  geom_ribbon(aes(xmin = p25, xmax = p75, fill = zone, alpha = LAB_BAND), orientation = "y") +
  geom_path(aes(x = median, colour = zone, linetype = LAB_LINE), linewidth = 0.6) +
  facet_grid(. ~ zone, labeller = as_labeller(STRIP)) + ylog() + coord_cartesian(xlim = c(-1.5, 1.5)) +
  scale_colour_manual(values = COL_ZONE, guide = "none") + scale_fill_manual(values = COL_ZONE, guide = "none") +
  scale_alpha_manual(values = setNames(0.3, LAB_BAND), name = NULL,
                     guide = guide_legend(order = 2, override.aes = list(fill = "grey55"))) +
  scale_linetype_manual(values = setNames("solid", LAB_LINE), name = NULL, guide = guide_legend(order = 1)) +
  labs(x = "Bias, GLORYS12 - observed (\u00b0C)", y = "Depth (m)") +
  theme_pub() + theme(legend.position = "top", legend.justification = "left", panel.spacing.x = unit(3, "mm"),
                      strip.text = element_text(size = 6.5, face = "bold", lineheight = 0.95))
gr <- ggplot(S, aes(r_anom, depth, colour = zone)) + geom_path(linewidth = 0.6) +
  facet_grid(. ~ zone) + ylog() + scale_x_continuous(limits = c(0, 1), breaks = seq(0, 1, 0.25), labels = c("0", "0.25", "0.5", "0.75", "1")) +
  scale_colour_manual(values = COL_ZONE, guide = "none") +
  labs(x = "Anomaly correlation r (observed vs GLORYS12)", y = "Depth (m)") +
  theme_pub() + theme(strip.text = element_blank(), panel.spacing.x = unit(3, "mm"))
# panel letters a-d / e-h inside the facets
LT <- function(p, l) p + geom_text(data = data.frame(zone = factor(ZONES, ZONES), lab = l), aes(x = -Inf, y = min(ZBRK), label = lab),
                                    inherit.aes = FALSE, hjust = -0.5, vjust = 0.6, fontface = "bold", size = 2.8)
g2 <- LT(gb, letters[1:4]) / LT(gr, letters[5:8])
save_fig(g2, "Fig02_Validation", 183, 120)
print(S[depth %in% range(depth), .(zone, depth, n_prof, median = round(median, 2), p25 = round(p25, 2), p75 = round(p75, 2), r_anom = round(r_anom, 2))])
