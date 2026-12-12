# =============================================================================
# SubMarineX · Shared settings for the manuscript figures (sourced by every Fig*.R in 02_Scripts/07_Figures)
#
# Paths, publication theme (183 mm, Helvetica 7 pt), PDF + 600 dpi TIFF export, depth axis labelled with the
# real GLORYS12V1 levels (m), Sen slope + Mann-Kendall with Hamed & Rao (1998) correction, and the ocean-pixel
# count per zone and level used to hide levels with too few pixels.
#
# Environment variables
#   OEX_ROOT  repository root (default ".")
#   MIN_PIX   minimum ocean pixels of a zone at a level to show that level (default 50; 1 pixel ~ 85 km2)
# =============================================================================
suppressPackageStartupMessages({ library(ncdf4); library(data.table); library(ggplot2); library(patchwork) })

ROOT <- Sys.getenv("OEX_ROOT", ".")
OE1 <- file.path(ROOT, "05_Results/04_OE1")
OE2 <- file.path(ROOT, "05_Results/05_OE2")
OE3 <- file.path(ROOT, "05_Results/06_OE3")
OUT <- file.path(ROOT, "05_Results/07_Figures"); dir.create(OUT, FALSE, TRUE)
MIN_PIX <- as.integer(Sys.getenv("MIN_PIX", "50"))

ZONES <- c("Colombia", "Ecuador", "Peru", "Chile")
COL_ZONE <- c(Colombia = "#009E73", Ecuador = "#E69F00", Peru = "#CC79A7", Chile = "#0072B2")
COL_KIND <- c(MHW = "#D55E00", MCS = "#0072B2")
YRS <- 1993:2022; MM <- 1 / 25.4

# Depth axis: log scale, reversed, ticks at real GLORYS12V1 levels (no conversion needed by the reader)
ZBRK <- c(0.494, 1.541, 5.078, 9.573, 21.599, 47.374, 109.729, 222.475, 453.938, 1062.440)
zlab <- function(v) ifelse(v < 10, sprintf("%.1f", v), sprintf("%.0f", v))
ylog <- function(...) scale_y_continuous(trans = scales::compose_trans("log10", "reverse"), breaks = ZBRK, labels = zlab, ...)

theme_pub <- function() theme_classic(base_size = 7, base_family = "Helvetica") +
  theme(axis.line = element_line(linewidth = 0.3), axis.ticks = element_line(linewidth = 0.3),
        axis.text = element_text(size = 6, colour = "black"), axis.title = element_text(size = 7),
        legend.text = element_text(size = 6), legend.title = element_text(size = 6.5), legend.key.size = unit(3, "mm"),
        strip.background = element_blank(), strip.text = element_text(size = 7, face = "bold"),
        plot.tag = element_text(size = 8, face = "bold"), panel.grid = element_blank(), plot.margin = margin(1, 2, 1, 1, "mm"))

save_fig <- function(p, name, w_mm, h_mm) {
  ggsave(file.path(OUT, paste0(name, ".pdf")), p, width = w_mm * MM, height = h_mm * MM, device = grDevices::pdf, useDingbats = FALSE)
  tf <- file.path(OUT, paste0(name, ".tiff"))
  if (requireNamespace("ragg", quietly = TRUE)) ggsave(tf, p, width = w_mm * MM, height = h_mm * MM, dpi = 600, device = ragg::agg_tiff, compression = "lzw")
  else if (capabilities("aqua")) ggsave(tf, p, width = w_mm * MM, height = h_mm * MM, dpi = 600, device = function(filename, ...) grDevices::tiff(filename, ..., type = "quartz"))
  else ggsave(tf, p, width = w_mm * MM, height = h_mm * MM, dpi = 600)
  cat("Saved", name, "(.pdf, .tiff)\n")
}
letters_on <- function(d, ...) { cols <- c(...); l <- unique(as.data.table(d)[, ..cols]); setorderv(l, cols); l[, lab := letters[seq_len(.N)]]; l }
has_vars <- function(f, v) { nc <- nc_open(f); on.exit(nc_close(nc)); ok <- all(v %in% c(names(nc$var), names(nc$dim)))
  if (!ok) warning("Skipped (outdated file, missing variables): ", basename(f)); ok }
depth_of <- function(tag) as.numeric(sub("^z[0-9]+_([0-9.]+)m.*$", "\\1", tag))
depth_edges <- function(z) { lz <- log10(sort(z)); n <- length(lz)
  10^c(lz[1] - (lz[2] - lz[1]) / 2, (lz[-1] + lz[-n]) / 2, lz[n] + (lz[n] - lz[n - 1]) / 2) }

sen_mk <- function(x, y) {                      # Sen slope + Mann-Kendall, Hamed & Rao (1998) variance correction
  ok <- is.finite(y); x <- x[ok]; y <- y[ok]; n <- length(y)
  if (n < 8 || var(y) == 0) return(list(b = NA_real_, p = NA_real_))
  ij <- combn(n, 2); b <- median((y[ij[2, ]] - y[ij[1, ]]) / (x[ij[2, ]] - x[ij[1, ]])); S <- sum(sign(y[ij[2, ]] - y[ij[1, ]]))
  tt <- table(y); v0 <- (n * (n - 1) * (2 * n + 5) - sum(tt * (tt - 1) * (2 * tt + 5))) / 18
  ac <- acf(rank(y - b * x), lag.max = n - 3, plot = FALSE)$acf[-1]; k <- seq_along(ac); sig <- abs(ac) > qnorm(0.975) / sqrt(n)
  v <- v0 * max(1 + 2 / (n * (n - 1) * (n - 2)) * sum(((n - k) * (n - k - 1) * (n - k - 2) * ac)[sig]), 1e-6)
  z <- if (S > 0) (S - 1) / sqrt(v) else if (S < 0) (S + 1) / sqrt(v) else 0
  list(b = b, p = 2 * pnorm(-abs(z)))
}

# Ocean pixels per zone and level (npix written by 06_OE3/01_vertical_class.py). Levels below MIN_PIX are hidden.
read_npix <- function() {
  f <- sort(list.files(file.path(OE3, "01_Observed"), "^oe2_vc_z.*\\.nc$", full.names = TRUE))
  out <- rbindlist(lapply(f, function(x) { nc <- nc_open(x); on.exit(nc_close(nc))
    if (!"npix" %in% names(nc$var)) return(NULL)
    data.table(zone = ncvar_get(nc, "unit"), npix = as.vector(ncvar_get(nc, "npix")), depth = depth_of(sub("^oe2_vc_", "", basename(x)))) }))
  if (!nrow(out)) { warning("npix not found in 01_Vertical_class files: no level is hidden"); return(NULL) }
  out <- out[zone %in% ZONES]
  fwrite(out, file.path(OUT, "Support_npix_by_zone_depth.csv"))
  hid <- out[npix < MIN_PIX]
  cat(sprintf("Levels hidden (npix < %d): %s\n", MIN_PIX, if (nrow(hid)) paste(sprintf("%s %.0f m (%d px)", hid$zone, hid$depth, hid$npix), collapse = "; ") else "none"))
  out
}
keep_levels <- function(d, NP) {                # drop zone-levels with too few ocean pixels
  if (is.null(NP)) return(d)
  bad <- NP[npix < MIN_PIX, .(zone, dk = round(depth, 2))]           # levels without npix are kept
  d[, dk := round(depth, 2)][!bad, on = .(zone, dk)][, dk := NULL][]
}
