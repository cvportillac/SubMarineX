# =============================================================================
# SubMarineX · Table S1 (Online Resource 1) - Share of surface, mixed and subsurface events by EEZ and depth
#
# Same pixel-wise classes as the vertical-coherence figure (adapted from Sun et al. 2023), relative to the
# surface level (0.494 m), for an event of D days with n_s days coinciding with a surface event in the same pixel:
#   surface     n_s = D       (surface signal during the whole event)
#   mixed       0 < n_s < D
#   subsurface  n_s = 0       (no surface signal)
# Share = events of the class / all events of the level (1993-2022, observed GLORYS12V1, no null model).
# Descriptive table: significance of surface coupling is the null-model test of Table 1, not repeated here.
# Zone-levels with fewer than MIN_PIX ocean pixels are dropped (as in the figures).
#
# Inputs   05_Results/06_OE3/01_Observed/oe2_vc_<level>.nc   (n_mhw, n_mcs [year, cls, unit])
# Outputs  05_Results/07_Figures/TableS1_OE3_Event_classes_all_levels.csv   (36 levels, for the repository/app)
#          05_Results/07_Figures/TableS1_OE3_Event_classes.csv              (levels of Table 1, for the manuscript)
# Run      Rscript 02_Scripts/07_Figures/TableS1_OE3_Event_classes.R   (from the repository root)
# =============================================================================
source(file.path(Sys.getenv("OEX_ROOT", "."), "02_Scripts/07_Figures/00_common.R"))

TAB1_LEVELS <- c(47.374, 92.326, 222.475, 541.089, 1062.440)   # same levels as Table 1 of the manuscript

read_vc <- function(f) {
  nc <- nc_open(f); on.exit(nc_close(nc))
  u <- ncvar_get(nc, "unit"); cl <- ncvar_get(nc, "cls")
  rbindlist(lapply(c("MHW", "MCS"), function(k) {
    n <- ncvar_get(nc, paste0("n_", tolower(k)), collapse_degen = FALSE)          # [year, cls, unit]
    s <- apply(n, c(2, 3), sum, na.rm = TRUE)                                     # 1993-2022 total
    CJ(ic = seq_along(cl), iu = seq_along(u))[, .(kind = k, cls = cl[ic], zone = u[iu], n = s[cbind(ic, iu)])]
  }))[, depth := depth_of(sub("^oe2_vc_", "", basename(f)))]
}

files <- sort(list.files(file.path(OE3, "01_Observed"), "^oe2_vc_z.*\\.nc$", full.names = TRUE))
stopifnot("No files 05_Results/06_OE3/01_Observed/oe2_vc_z*.nc" = length(files) > 0)
V <- rbindlist(lapply(files, read_vc))[zone %in% ZONES]
V <- keep_levels(V, read_npix())
stopifnot("Unexpected class names" = all(c("surface", "mixed", "subsurface") %in% unique(V$cls)))

W <- dcast(V, kind + zone + depth ~ cls, value.var = "n", fill = 0)
W[, n_events := surface + mixed + subsurface]
W <- W[n_events > 0]
W[, `:=`(surface_pct = 100 * surface / n_events, mixed_pct = 100 * mixed / n_events,
         subsurface_pct = 100 * subsurface / n_events)]
W[, surface_connected_pct := surface_pct + mixed_pct]          # = S(z) of the vertical-coherence analysis
W[, `:=`(kind = factor(kind, c("MHW", "MCS")), zone = factor(zone, ZONES))]
setorder(W, kind, zone, depth)
ALL <- W[, .(kind, zone, depth_m = round(depth, 3), n_events, surface_pct, mixed_pct, subsurface_pct, surface_connected_pct)]
fwrite(ALL, file.path(OUT, "TableS1_OE3_Event_classes_all_levels.csv"))

SEL <- ALL[round(depth_m, 1) %in% round(TAB1_LEVELS, 1)]
num <- c("surface_pct", "mixed_pct", "subsurface_pct", "surface_connected_pct")
SEL[, (num) := lapply(.SD, round, 1), .SDcols = num]
fwrite(SEL, file.path(OUT, "TableS1_OE3_Event_classes.csv"))

cat(sprintf("Saved TableS1 (%d zone-levels, %d in the manuscript table)\n", nrow(ALL), nrow(SEL)))
print(SEL[, .(kind, zone, depth_m, surface = surface_pct, mixed = mixed_pct, subsurface = subsurface_pct)], nrows = 100)
