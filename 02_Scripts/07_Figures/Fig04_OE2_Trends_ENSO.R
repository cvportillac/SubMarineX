# =============================================================================
# SubMarineX · Fig04_OE2_Trends_ENSO (specific objective 2) - Trends, interannual variability and relation with ENSO
#
#   a-b  Year x depth of annual event days, MHW and MCS, one column per zone (interannual variability)
#   c    Sen slope of annual event days by depth, 1993-2022 (Mann-Kendall with Hamed & Rao 1998; filled = p < 0.05).
#        Shading: depths where the GLORYS zone-mean temperature trend differs from EN4.2.2 beyond their combined
#        95 % uncertainty, |b_GLORYS - b_EN4| > 1.96 * sqrt(se_GLORYS^2 + se_EN4^2) (dark grey), or where EN4 is not
#        available (light grey). Trends at those depths are not supported by the independent in situ analysis.
#   d-e  Lagged correlation of the monthly event-area fraction with Niño 1+2 (0-12 months, index leading), seasonal
#        cycle and trend removed, Bretherton et al. (1999) effective dof, Benjamini-Hochberg FDR (dots: q < 0.05)
# Zone-levels with fewer than MIN_PIX ocean pixels are hidden. Country names only on top of the first row.
#
# Inputs   05_Results/04_OE1/oe1_<level>.nc
#          05_Results/05_OE2/01_ENSO/enso_lag_correlation.csv          (05_OE2/01_enso_correlation.R)
#          05_Results/05_OE2/02_EN4_check/trend_profiles_glorys_en4.csv     (05_OE2/02_en4_check.py)
#          05_Results/06_OE3/01_Observed/oe2_vc_<level>.nc            (npix only)
# Outputs  05_Results/07_Figures/Fig04_OE2_Trends_ENSO.{pdf,tiff},
#          Fig04_OE2_Trends_ENSO_data_{trends,enso,en4}.csv
# Run      Rscript 02_Scripts/07_Figures/Fig04_OE2_Trends_ENSO.R   (from the repository root)
# =============================================================================
source(file.path(dirname(sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)[1])), "00_common.R"))
NP <- read_npix()

# ---------------------------------------------------------------- annual event days per zone and level --
fo <- sort(list.files(OE1, "^oe1_z[0-9]+_.*\\.nc$", full.names = TRUE))
fo <- fo[vapply(fo, has_vars, TRUE, v = c("year", "ann_mhw_days", "ann_mcs_days"))]; stopifnot("No oe1 files" = length(fo) > 0)
D <- rbindlist(lapply(fo, function(f) {
  nc <- nc_open(f); on.exit(nc_close(nc))
  u <- ncvar_get(nc, "unit"); iu <- match(ZONES, u); yr <- as.integer(ncvar_get(nc, "year"))
  rbindlist(lapply(c("MHW", "MCS"), function(k) {
    m <- ncvar_get(nc, sprintf("ann_%s_days", tolower(k)), collapse_degen = FALSE)[, iu, drop = FALSE]   # [year, unit]
    data.table(kind = k, year = rep(yr, length(iu)), zone = rep(ZONES, each = length(yr)), value = as.vector(m))
  }))[, depth := depth_of(sub("^oe1_", "", basename(f)))]
}))[year %in% YRS]
D <- keep_levels(D, NP)
z <- sort(unique(D$depth)); edges <- depth_edges(z)
zbin <- function(d) d[, `:=`(z0 = edges[match(round(depth, 2), round(z, 2))], z1 = edges[match(round(depth, 2), round(z, 2)) + 1])][]
D <- zbin(D)[, `:=`(kind = factor(kind, c("MHW", "MCS")), zone = factor(zone, ZONES))]

hov <- function(k, pal, strip = TRUE) {                     # country names only in the top row
  d <- D[kind == k]
  ggplot(d, aes(fill = value)) + geom_rect(aes(xmin = year - 0.5, xmax = year + 0.52, ymin = z0, ymax = z1 * 1.01)) +   # tiny overlap: no seams in PDF viewers
    facet_grid(. ~ zone) + ylog(expand = c(0, 0)) + scale_x_continuous(expand = c(0, 0), breaks = c(2000, 2010, 2020)) +
    scale_fill_distiller(palette = pal, direction = 1, name = sprintf("%s days\nper year", k),
                         limits = c(0, quantile(d$value, 0.99, na.rm = TRUE)), oob = scales::squish) +
    labs(x = NULL, y = "Depth (m)") + theme_pub() + theme(legend.position = "right") +
    if (!strip) theme(strip.text = element_blank()) else NULL
}

# ---------------------------------------------------------------- trends + EN4 support --
TR <- D[, sen_mk(year, value), by = .(kind, zone, depth)][, b := 10 * b]        # days per year per decade
fwrite(TR, file.path(OUT, "Fig04_OE2_Trends_ENSO_data_trends.csv"))
EN <- fread(file.path(OE2, "02_EN4_check/trend_profiles_glorys_en4.csv"))[zone %in% ZONES]
EN[, support := fifelse(!is.finite(trend_en4) | !is.finite(se_en4), "No EN4 reference",
                fifelse(abs(trend_glorys - trend_en4) > 1.96 * sqrt(se_glorys^2 + se_en4^2), "GLORYS differs from EN4", "Supported"))]
fwrite(EN, file.path(OUT, "Fig04_OE2_Trends_ENSO_data_en4.csv"))
miss <- CJ(zone = ZONES, depth = z)[, dk := round(depth, 2)][!EN[, .(zone, dk = round(depth, 2))], on = .(zone, dk)][, dk := NULL]  # levels absent from EN4 table
SH <- zbin(rbind(EN[support != "Supported", .(zone, depth, support)], if (nrow(miss)) miss[, support := "No EN4 reference"]))
SH <- SH[!is.na(z0)][, zone := factor(zone, ZONES)]
TR[, `:=`(kind = factor(kind, c("MHW", "MCS")), zone = factor(zone, ZONES))]; setorder(TR, kind, zone, depth)
gTR <- ggplot(TR, aes(b, depth, colour = kind)) +
  geom_rect(data = SH, aes(xmin = -Inf, xmax = Inf, ymin = z0, ymax = z1, fill = support), inherit.aes = FALSE) +
  scale_fill_manual(values = c(`GLORYS differs from EN4` = "grey80", `No EN4 reference` = "grey93"), name = NULL) +
  geom_vline(xintercept = 0, linewidth = 0.25, colour = "grey40") + geom_path(linewidth = 0.5) +
  geom_point(aes(shape = p < 0.05), size = 0.8) +
  scale_shape_manual(values = c(`TRUE` = 16, `FALSE` = 1), breaks = c("TRUE", "FALSE"), name = NULL,
                     labels = c("Trend p < 0.05", "Not significant")) +
  facet_grid(. ~ zone) + ylog() + scale_colour_manual(values = COL_KIND, name = NULL) +
  labs(x = "Trend in event days (days per year per decade)", y = "Depth (m)") +
  theme_pub() + theme(legend.position = "right", strip.text = element_blank())

# ---------------------------------------------------------------- ENSO (Niño 1+2) --
C <- fread(file.path(OE2, "01_ENSO/enso_lag_correlation.csv"))[indice == "Niño 1+2" & unit %in% ZONES]
C[, q := p.adjust(p, "BH")]                                                       # FDR over all Niño 1+2 tests
C <- keep_levels(C[, zone := unit], NP)
C <- zbin(C)[, `:=`(zone = factor(zone, ZONES), kind = factor(kind, c("MHW", "MCS")))]
fwrite(C, file.path(OUT, "Fig04_OE2_Trends_ENSO_data_enso.csv"))
enso <- function(k) {
  d <- C[kind == k]
  ggplot(d, aes(fill = r)) + geom_rect(aes(xmin = lag - 0.5, xmax = lag + 0.52, ymin = z0, ymax = z1 * 1.01)) +
    geom_point(data = d[q < 0.05], aes(lag, depth, shape = "q < 0.05 (FDR)"), size = 0.15, colour = "grey15", inherit.aes = FALSE) +
    scale_shape_manual(values = 16, name = NULL, guide = guide_legend(override.aes = list(size = 1.2))) +
    facet_grid(. ~ zone) + ylog(expand = c(0, 0)) + scale_x_continuous(breaks = seq(0, 12, 3), expand = c(0, 0)) +
    scale_fill_distiller(palette = "RdBu", limits = c(-0.8, 0.8), oob = scales::squish, name = "Correlation r\n(d, e)") +   # same scale in d and e: one shared legend
    labs(x = "Lag (months; Niño 1+2 leads)", y = "Depth (m)") + theme_pub() + theme(legend.position = "right", strip.text = element_blank())
}

de <- (enso("MHW") / enso("MCS")) + plot_layout(guides = "collect")             # d and e share one r legend
g2 <- (hov("MHW", "YlOrRd") / hov("MCS", "Blues", strip = FALSE) / gTR / de) +
  plot_layout(heights = c(1, 1, 1, 2)) + plot_annotation(tag_levels = "a") &
  theme(plot.tag = element_text(size = 8, face = "bold"))
save_fig(g2, "Fig04_OE2_Trends_ENSO", 183, 235)
cat("EN4 support:", paste(names(table(EN$support)), table(EN$support), sep = " = ", collapse = "; "), "\n")
