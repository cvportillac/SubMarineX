# =============================================================================
# SubMarineX · Fig05_OE3_VerticalCoherence (specific objective 3) and Table01_OE3_CoherenceExcess - Vertical coherence of MHW and MCS
#
# Pixel-wise class of every event at each level (06_OE3/01_vertical_class.py), at native 1/12° resolution:
#   surface-connected  the same pixel is in a surface (0.494 m) event on all the event's days
#   mixed              on some of its days
#   subsurface         on none of its days
# Stacked areas: share of the events of each level in each class, by zone (rows MHW, MCS).
# Null model (surrogate test in the spirit of event coincidence analysis, Donges et al. 2016): the surface event
# series is shifted circularly by K = 3..27 whole years (25 surrogates; 06_OE3/01_vertical_class.py --shift K), which
# keeps seasonality, duration and persistence of the events and only breaks their timing.
# One-sided p-value per level: p = (1 + #{null >= observed}) / (n_shifts + 1), for the share surface-connected + mixed.
# Dashed line: 95th percentile of the null share (threshold used for the test).
# White line: coherence depth = shallowest level with p >= 0.05, i.e. surface coupling not distinguishable from chance.
# Zone-levels with fewer than MIN_PIX ocean pixels are hidden.
# Caption note: 0.494 m is the surface reference, so all its events are surface-connected by definition.
#
# Inputs   05_Results/06_OE3/01_Observed/oe2_vc_<level>.nc
#          05_Results/06_OE3/02_Null/shiftKK/oe2_vc_<level>.nc   (K = 03..27)
# Outputs  05_Results/07_Figures/Fig05_OE3_VerticalCoherence.{pdf,tiff},
#          Fig05_OE3_VerticalCoherence_data.csv (shares + null), Fig05_OE3_VerticalCoherence_depth.csv,
#          Table01_OE3_CoherenceExcess.{csv,pdf}: excess over chance (percentage points, observed minus null mean of
#          surface-connected + mixed) at 22, 92, 222, 454 and 1062 m, * = p < 0.05, plus the coherence depth
# Run      Rscript 02_Scripts/07_Figures/Fig05_OE3_VerticalCoherence.R   (from the repository root)
# =============================================================================
source(file.path(dirname(sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)[1])), "00_common.R"))
CLS <- c(surface = "Surface-connected", mixed = "Mixed", subsurface = "Subsurface")
COL_CLS <- c(`Surface-connected` = "#C0392B", Mixed = "#F0A35E", Subsurface = "#2C5D8F")

read_vc <- function(f) {
  nc <- nc_open(f); on.exit(nc_close(nc))
  u <- ncvar_get(nc, "unit"); cl <- ncvar_get(nc, "cls")
  rbindlist(lapply(c("MHW", "MCS"), function(k) {
    n <- ncvar_get(nc, paste0("n_", tolower(k)), collapse_degen = FALSE)                         # [year, cls, unit]
    s <- apply(n, c(2, 3), sum, na.rm = TRUE)                                                    # 1993-2022 total
    CJ(ic = seq_along(cl), iu = seq_along(u))[, .(kind = k, cls = cl[ic], zone = u[iu], n = s[cbind(ic, iu)])]
  }))[, depth := depth_of(sub("^oe2_vc_", "", basename(f)))]
}
read_dir <- function(d, src) rbindlist(lapply(sort(list.files(d, "^oe2_vc_z.*\\.nc$", full.names = TRUE)), read_vc))[, src := src]
nulls <- list.dirs(file.path(OE3, "02_Null"), recursive = FALSE)
stopifnot("No null-model runs found" = length(nulls) > 0)
VV <- rbind(read_dir(file.path(OE3, "01_Observed"), "GLORYS"), rbindlist(lapply(nulls, function(d) read_dir(d, basename(d)))))
VV <- keep_levels(VV[zone %in% ZONES], read_npix())
VV[, share := 100 * n / sum(n), by = .(src, kind, zone, depth)]

# shares by class (observed) and connected share (surface-connected + mixed) for observed and null runs
obs <- VV[src == "GLORYS"]
cm  <- VV[cls != "subsurface", .(cm = sum(share)), by = .(src, kind, zone, depth)]
ob  <- cm[src == "GLORYS", .(kind, zone, depth, obs = cm)]
coh <- merge(ob, cm[src != "GLORYS"], by = c("kind", "zone", "depth"))[,
  .(obs = obs[1], null_mean = mean(cm), null_p95 = quantile(cm, 0.95, type = 7), null_min = min(cm), null_max = max(cm),
    n_shifts = .N, p_value = (1 + sum(cm >= obs[1])) / (.N + 1)), by = .(kind, zone, depth)]
coh[, index := obs - null_mean]                                                  # percentage points above chance
if (min(coh$n_shifts) < 19) warning("Fewer than 19 null runs: p < 0.05 cannot be reached")
fwrite(merge(dcast(obs, kind + zone + depth ~ cls, value.var = "share"), coh, by = c("kind", "zone", "depth")),
       file.path(OUT, "Fig05_OE3_VerticalCoherence_data.csv"))
setorder(coh, kind, zone, depth)
CD <- coh[, { i <- which(p_value >= 0.05); .(coherence_depth = if (length(i)) depth[i[1]] else NA_real_, deepest_level = max(depth)) },
          by = .(kind, zone)]
fwrite(CD, file.path(OUT, "Fig05_OE3_VerticalCoherence_depth.csv")); print(CD)

# stacked areas (x = cumulative share, y = depth)
obs[, cls := factor(CLS[cls], CLS)]; setorder(obs, kind, zone, depth, cls)
obs[, `:=`(x1 = pmin(cumsum(share), 100)), by = .(kind, zone, depth)][, x0 := pmax(x1 - share, 0)]   # guard rounding (sum = 100.0000001)
lv <- function(d) d[, `:=`(kind = factor(kind, c("MHW", "MCS")), zone = factor(zone, ZONES))][]
obs <- lv(obs); coh <- lv(coh); CDp <- lv(copy(CD)[!is.na(coherence_depth)])
L3 <- letters_on(obs, "kind", "zone")
g3 <- ggplot() +
  geom_ribbon(data = obs, aes(xmin = x0, xmax = x1, y = depth, fill = cls), orientation = "y") +
  geom_path(data = coh, aes(null_p95, depth, linetype = "Chance, 95th percentile (surface-connected + mixed)"), linewidth = 0.4) +
  geom_hline(data = CDp, aes(yintercept = coherence_depth), colour = "white", linewidth = 0.6) +
  geom_text(data = CDp, aes(x = 98, y = coherence_depth, label = sprintf("%.0f m", coherence_depth)),
            colour = "white", hjust = 1, vjust = -0.4, size = 2.1) +
  geom_text(data = L3, aes(x = 3, y = max(ZBRK), label = lab), colour = "white", fontface = "bold", size = 2.8, hjust = 0, vjust = 0) +
  facet_grid(kind ~ zone) + ylog(expand = c(0, 0)) +
  scale_x_continuous(breaks = c(0, 50, 100), expand = c(0, 0)) + coord_cartesian(xlim = c(0, 100)) +
  scale_fill_manual(values = COL_CLS, name = NULL) + scale_linetype_manual(values = "22", name = NULL) +
  labs(x = "Events (%)", y = "Depth (m)") +
  theme_pub() + theme(legend.position = "bottom", panel.spacing.x = unit(4, "mm"), panel.spacing.y = unit(2, "mm"),
                      strip.text.y = element_text(angle = 0))
save_fig(g3, "Fig05_OE3_VerticalCoherence", 183, 120)
cat("Null-model runs:", paste(basename(nulls), collapse = ", "), "\n")

# ------------------------------------------------------------------------- Table 1 (OE3) --
TD <- c(47.374, 92.326, 222.475, 541.089, 1062.44)                       # levels of Table 1 in the manuscript
T1 <- coh[round(depth, 2) %in% round(TD, 2)]
T1[, cell := paste0(sprintf("%.1f", round(index, 1) + 0), fifelse(p_value < 0.05, "*", ""))]
T1 <- dcast(T1, round(depth) ~ kind + zone, value.var = "cell")
setnames(T1, 1, "Depth (m)")
CDr <- CD[, .(kind, zone, v = fifelse(is.na(coherence_depth), paste0(">", zlab(deepest_level)), zlab(coherence_depth)))]
T1 <- rbind(T1, as.data.table(c(list(`Depth (m)` = "Coherence depth (m)"),
                                 setNames(as.list(CDr$v), paste(CDr$kind, CDr$zone, sep = "_")))), fill = TRUE)
ord <- c("Depth (m)", paste("MHW", ZONES, sep = "_"), paste("MCS", ZONES, sep = "_"))
T1 <- T1[, ..ord]
fwrite(T1, file.path(OUT, "Table01_OE3_CoherenceExcess.csv"))
tb <- gridExtra::tableGrob(as.data.frame(T1), rows = NULL,
        cols = c("Depth (m)", paste0("MHW\n", ZONES), paste0("MCS\n", ZONES)),
        theme = gridExtra::ttheme_minimal(base_size = 7, base_family = "Helvetica",
                                          core = list(fg_params = list(hjust = 0.5, x = 0.5)),
                                          colhead = list(fg_params = list(fontface = "bold", hjust = 0.5, x = 0.5))))
grDevices::pdf(file.path(OUT, "Table01_OE3_CoherenceExcess.pdf"), width = 183 * MM, height = 50 * MM, useDingbats = FALSE)
grid::grid.draw(tb); invisible(grDevices::dev.off())
cat("Saved Table01_OE3_CoherenceExcess (.csv, .pdf)\n"); print(T1)
