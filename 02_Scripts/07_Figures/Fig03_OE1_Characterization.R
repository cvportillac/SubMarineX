# =============================================================================
# SubMarineX · Fig03_OE1_Characterization (specific objective 1) - Characterization of MHW and MCS by depth level and fishing zone
#
# 1993-2022 mean of the annual properties (Hobday et al. 2016; Oliver et al. 2018) for each of the 36 GLORYS12V1
# levels, one line per zone: frequency, duration, mean and maximum intensity, and share of the event area in the
# strong-or-higher categories (Hobday et al. 2018). Rows: MHW, MCS.
# "Event days" is not shown: with a fixed-percentile threshold it is ~10 % of the year by construction and carries
# no information beyond frequency x duration. Zone-levels with fewer than MIN_PIX ocean pixels are hidden.
#
# Inputs   05_Results/04_OE1/oe1_<level>.nc                     (OE1 detection, heatwave3)
#          05_Results/06_OE3/01_Observed/oe2_vc_<level>.nc          (npix only)
# Outputs  05_Results/07_Figures/Fig03_OE1_Characterization.{pdf,tiff}, Fig03_OE1_Characterization_data.csv
# Run      Rscript 02_Scripts/07_Figures/Fig03_OE1_Characterization.R   (from the repository root)
# =============================================================================
source(file.path(dirname(sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)[1])), "00_common.R"))

PROPS <- c(freq = "Frequency\n(events per year)", dur = "Duration\n(days)", imean = "Mean intensity\n(°C)",
           imax = "Maximum intensity\n(°C)", strong = "Strong or higher\n(% of event area)")
fo <- sort(list.files(OE1, "^oe1_z[0-9]+_.*\\.nc$", full.names = TRUE))
fo <- fo[vapply(fo, has_vars, TRUE, v = c("year", "ann_mhw_freq", "ann_mhw_dur", "ann_mhw_imean", "ann_mhw_imax", "area_mhw", "area_mcs"))]; stopifnot("No oe1 files" = length(fo) > 0)

read_oe1 <- function(f) {
  nc <- nc_open(f); on.exit(nc_close(nc))
  u <- ncvar_get(nc, "unit"); iu <- match(ZONES, u); yr <- as.integer(ncvar_get(nc, "year")); iy <- yr %in% YRS
  rbindlist(lapply(c("MHW", "MCS"), function(k) {
    a <- rbindlist(lapply(c("freq", "dur", "imean", "imax"), function(p) {
      m <- ncvar_get(nc, sprintf("ann_%s_%s", tolower(k), p), collapse_degen = FALSE)[iy, iu, drop = FALSE]   # [year, unit]
      data.table(prop = p, zone = ZONES, value = colMeans(m, na.rm = TRUE))
    }))
    ar <- ncvar_get(nc, sprintf("area_%s", tolower(k)), collapse_degen = FALSE)                            # [time, cat, unit]
    s <- vapply(iu, function(j) { tot <- sum(ar[, , j], na.rm = TRUE); if (tot > 0) 100 * sum(ar[, 2:4, j], na.rm = TRUE) / tot else NA_real_ }, 0)
    rbind(a, data.table(prop = "strong", zone = ZONES, value = s))[, kind := k]
  }))[, depth := depth_of(sub("^oe1_", "", basename(f)))]
}
P1 <- keep_levels(rbindlist(lapply(fo, read_oe1)), read_npix())
fwrite(P1, file.path(OUT, "Fig03_OE1_Characterization_data.csv"))

P1[, `:=`(prop = factor(prop, names(PROPS), PROPS), kind = factor(kind, c("MHW", "MCS")), zone = factor(zone, ZONES))]
setorder(P1, kind, prop, zone, depth)
L1 <- letters_on(P1, "kind", "prop")
row1 <- function(k) {                              # one row per event type, own x scale per panel
  d <- P1[kind == k]; l <- L1[kind == k]
  ggplot(d, aes(value, depth, colour = zone)) + geom_path(linewidth = 0.5) +
    geom_text(data = l, aes(x = -Inf, y = min(ZBRK) / 1.7, label = lab), inherit.aes = FALSE, hjust = -0.6, vjust = 0.5, fontface = "bold", size = 2.8) +
    facet_wrap(~ prop, nrow = 1, scales = "free_x", strip.position = "bottom") +
    ylog() + scale_x_continuous(n.breaks = 4) + scale_colour_manual(values = COL_ZONE, name = NULL) +
    labs(x = NULL, y = sprintf("%s\nDepth (m)", k)) +
    theme_pub() + theme(strip.placement = "outside", strip.text = element_text(face = "plain", size = 6.5),
                        panel.spacing.x = unit(3, "mm"))
}
g1 <- (row1("MHW") / row1("MCS")) + plot_layout(guides = "collect") & theme(legend.position = "top")
save_fig(g1, "Fig03_OE1_Characterization", 183, 115)
