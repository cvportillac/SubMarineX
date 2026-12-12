# =============================================================================
# SubMarineX · OE2 · Lagged correlation between ENSO and the monthly area in MHW / MCS, by zone and depth (1993-2022)
#
# For each zone and GLORYS12 level: % of the zone area in event (monthly mean of the daily area, seasonal cycle and
# linear trend removed) correlated with the relative Nino 3.4 (RONI) and relative Nino 1+2 indices, lags 0-12 months
# (index leading). Significance with the effective degrees of freedom of Bretherton et al. (1999); the FDR correction
# is applied in the figure script (Fig04_OE2_Trends_ENSO.R).
#
# Inputs   05_Results/04_OE1/oe1_<level>.nc                          (04_OE1/01_properties_by_level.py)
#          03_Data/04_Climate_indices/RONI.ascii.txt, rel_mthsst9120.txt   (NOAA CPC)
# Output   05_Results/05_OE2/01_ENSO/enso_lag_correlation.csv
# Run      Rscript 02_Scripts/05_OE2/01_enso_correlation.R   (from the repository root)
# =============================================================================
suppressPackageStartupMessages({ library(ncdf4); library(data.table) })

ROOT <- Sys.getenv("OEX_ROOT", ".")
OE1  <- file.path(ROOT, "05_Results/04_OE1")
IDX  <- file.path(ROOT, "03_Data/04_Climate_indices")
OUT  <- file.path(ROOT, "05_Results/05_OE2/01_ENSO"); dir.create(OUT, FALSE, TRUE)
ZONAS <- c(Colombia = "Colombia", Ecuador = "Ecuador", Peru = "Perú", Chile = "Chile")
MAXLAG <- 12
prof <- function(tag) as.numeric(sub("^z[0-9]+_([0-9.]+)m.*$", "\\1", tag))

# ------------------------------------------------------------------------ ENSO --
leer_roni <- function(f) {                                                     # trimestre centrado -> mes central
  x <- fread(f); setnames(x, c("seas", "year", "v"))
  ss <- c("DJF", "JFM", "FMA", "MAM", "AMJ", "MJJ", "JJA", "JAS", "ASO", "SON", "OND", "NDJ")
  x[, .(year = as.integer(year), mon = match(seas, ss), RONI = as.numeric(v))]
}
leer_n12 <- function(f) { x <- fread(f); setnames(x, 1:3, c("year", "mon", "N12")); x[, .(year = as.integer(year), mon = as.integer(mon), N12 = as.numeric(N12))] }
I <- merge(leer_roni(file.path(IDX, "RONI.ascii.txt")), leer_n12(file.path(IDX, "rel_mthsst9120.txt")), by = c("year", "mon"), all = TRUE)
I <- I[year >= 1993 & year <= 2022][order(year, mon)]
stopifnot("Índices incompletos 1993–2022" = nrow(I) == 360 && !anyNA(I))

fo <- sort(list.files(OE1, "^oe1_z[0-9]+_.*\\.nc$", full.names = TRUE))
leer_area <- function(f) {                                                     # % del área de la zona en evento, mensual
  nc <- nc_open(f); on.exit(nc_close(nc))
  u <- ncvar_get(nc, "unit"); np <- ncvar_get(nc, "npix")
  tu <- ncatt_get(nc, "time", "units")$value; tt <- as.numeric(ncvar_get(nc, "time")); if (grepl("^hours", tu)) tt <- tt / 24
  fe <- as.Date(sub(".*since ([0-9-]+).*", "\\1", tu)) + tt; iu <- match(names(ZONAS), u)
  rbindlist(lapply(c("MHW", "MCS"), function(k) {
    a <- ncvar_get(nc, paste0("area_", tolower(k)), collapse_degen = FALSE)               # [time, cat, unit]
    s <- apply(a[, , iu, drop = FALSE], c(1, 3), sum)
    d <- data.table(fecha = rep(fe, length(iu)), unit = rep(names(ZONAS), each = length(fe)), pct = as.vector(sweep(s, 2, np[iu], "/")) * 100)
    d[, .(pct = mean(pct)), by = .(unit, year = as.integer(format(fecha, "%Y")), mon = as.integer(format(fecha, "%m")))][, kind := k]
  }))[, nivel := sub("^oe1_(.*)\\.nc$", "\\1", basename(f))]
}
M <- rbindlist(lapply(fo, leer_area))[year >= 1993 & year <= 2022]
anom <- function(y, mon) { a <- y - ave(y, mon); t <- seq_along(a); if (all(!is.finite(a)) || var(a, na.rm = TRUE) == 0) return(a * NA); resid(lm(a ~ t, na.action = na.exclude)) }
M[, a := anom(pct, mon), by = .(kind, unit, nivel)]
for (j in c("RONI", "N12")) I[, (paste0(j, "_a")) := anom(get(j), mon)]

cor_lag <- function(x, y, L) {                                                 # x adelanta a y en L meses
  n <- length(x); xx <- x[1:(n - L)]; yy <- y[(1 + L):n]; ok <- is.finite(xx) & is.finite(yy)
  if (sum(ok) < 24) return(c(NA, NA))
  r <- cor(xx[ok], yy[ok]); r1 <- acf(xx[ok], 1, plot = FALSE)$acf[2]; r2 <- acf(yy[ok], 1, plot = FALSE)$acf[2]
  ne <- max(3, sum(ok) * (1 - r1 * r2) / (1 + r1 * r2)); tt <- r * sqrt((ne - 2) / (1 - r^2))
  c(r, 2 * pt(-abs(tt), ne - 2))
}
setorder(M, kind, unit, nivel, year, mon)
E <- M[, {
  rbindlist(lapply(c(RONI = "RONI_a", `Niño 1+2` = "N12_a"), function(ix) {
    rbindlist(lapply(0:MAXLAG, function(L) { z <- cor_lag(I[[ix]], a, L); data.table(lag = L, r = z[1], p = z[2]) }))
  }), idcol = "indice")
}, by = .(kind, unit, nivel)]
E[, `:=`(depth = prof(nivel), zona = factor(ZONAS[unit], ZONAS), indice = factor(indice, c("RONI", "Niño 1+2")))]
fwrite(E, file.path(OUT, "enso_lag_correlation.csv"))
cat("Saved", file.path(OUT, "enso_lag_correlation.csv"), "\n")
