# =============================================================================
# SubMarineX · Tab 1 · Validation: where does GLORYS12V1 reproduce temperature anomalies?
# GLORYS12V1 thetao vs Argo and CTD profiles (EasyCORA, 1993-2022) in the EEZs of the Southeast Pacific.
#
# The validated quantity is the same anomaly used to detect MHW and MCS:
#   anomaly = thetao - daily GLORYS12 climatology of the pixel (heatwave3, 1993-2022).
# Metric: r between the GLORYS12 and the observed anomaly. Spatial unit: 200 km hexagons.
# Synchronised views by zone, source and layer: map (r classes or LISA; click = hexagon), zone x layer table
# (click = zone and layer), vertical profile of r (selected zone or hexagon) and Moran scatter plot.
#
# Inputs  05_Results/02_Validation/02_Matchups/matchups_ArgoCTD_1993-2022_clim_glorys_r2.rds (everything the tab shows;
#         built here from matchups_ArgoCTD_1993-2022_clim.csv.gz, 02_Validation/04_add_glorys_clim.py, if missing)
# =============================================================================
VAL_MATCHUPS <- file.path(ROOT, "05_Results/02_Validation/02_Matchups/matchups_ArgoCTD_1993-2022_clim.csv.gz")
VAL_PAIRS    <- sub("\\.csv(\\.gz)?$", "_valapp7.rds", VAL_MATCHUPS)                   # processed pairs (build only)
VAL_SCORE    <- smx_file("05_Results/02_Validation/02_Matchups/matchups_ArgoCTD_1993-2022_clim_glorys_r2.rds")
VAL_DEPLOYED <- startsWith(VAL_SCORE, DATA)

REGIONS  <- ZONE_KEYS
SRC_COL  <- c(Argo = "#1FB5C9", CTD = "#F08A3C")
HEX_KM         <- 200   # hexagon of the local bias, the map and Moran/LISA
BIAS_MIN_YEARS <- 3     # minimum distinct years per hexagon x level to estimate the local bias
MIN_ZONE_PROF  <- 100   # minimum profiles for a zone x layer cell and for a level of the zone profile
MIN_HEX_PROF   <- 30    # minimum profiles for a hexagon (map and its profile)
CAPAS_BR  <- c(0, 10, 50, 100, 200, 500, Inf)
CAPAS_LAB <- c("0–10 m", "10–50 m", "50–100 m", "100–200 m", "200–500 m", "500–1062 m")
LISA_K <- 6; LISA_NSIM <- 999; LISA_MIN_HEX <- 20
PAR <- list(metodo = "clim_diaria_heatwave3", lisa_version = 3, HEX_KM = HEX_KM, BIAS_MIN_YEARS = BIAS_MIN_YEARS, CAPAS_BR = CAPAS_BR,
            MIN_HEX_PROF = MIN_HEX_PROF, LISA = c(LISA_K, LISA_NSIM, LISA_MIN_HEX))   # if they change, the cache is rebuilt
CRS_EA <- "+proj=aea +lat_0=-25 +lon_0=-80 +lat_1=-5 +lat_2=-45 +datum=WGS84 +units=m +no_defs"
R_LAB <- c("High (≥ 0.8)", "Useful (0.6–0.8)", "Low (0.3–0.6)", "Very low (< 0.3)", "Few profiles")
R_COL <- setNames(c("#1E9E62", "#8FCB7E", "#F2C46D", "#E04A3C", "#3A4A55"), R_LAB)
# LISA is RELATIVE: it compares each hexagon with the mean r of all hexagons ("below average" is not low skill)
LISA_LAB <- c("Cluster above average", "Cluster below average", "Above average, surrounded by low",
              "Below average, surrounded by high", "Not significant", "Few profiles")
LISA_COL <- setNames(c("#3D8BFD", "#F08A3C", "#9DC3E6", "#F5C29E", "#4A5A63", "#2A3640"), LISA_LAB)
clase_r <- function(r, ok) factor(fifelse(!ok, R_LAB[5], fifelse(r >= 0.8, R_LAB[1], fifelse(r >= 0.6, R_LAB[2],
                                   fifelse(r >= 0.3, R_LAB[3], R_LAB[4])))), levels = R_LAB)

# ------------------------------------------------------------ pairs (build) --
val_prep <- function(path) {
  message("Reading ", path, " ...")
  dt <- fread(path, select = c("profile_id", "category", "time", "lat", "lon", "depth", "obs", "glorys", "seas"))
  dt <- dt[category %in% c("PR_PF", "PR_CT_CTD") & is.finite(obs) & is.finite(glorys) & is.finite(seas)]
  dt[, `:=`(src = fifelse(category == "PR_PF", "Argo", "CTD"), depth = round(depth, 3))][, category := NULL]
  pr  <- unique(dt[, .(profile_id, lat, lon)], by = "profile_id")
  pts <- sf::st_as_sf(pr, coords = c("lon", "lat"), crs = 4326, remove = FALSE)
  j   <- suppressMessages(sf::st_join(pts, ZONES_SF, join = sf::st_intersects, left = TRUE))
  zp  <- unique(as.data.table(sf::st_drop_geometry(j))[, .(profile_id, region = zone)], by = "profile_id")
  dt  <- merge(dt, zp[!is.na(region)], by = "profile_id")                     # only profiles inside the EEZs
  profs <- unique(dt[, .(profile_id, src, region, lat, lon, date = as.IDate(substr(as.character(time), 1, 10)))], by = "profile_id")
  profs[, pid := .I]
  levels <- sort(unique(dt$depth))
  pairs <- merge(dt[, .(profile_id, k = match(depth, levels), obs, glorys, seas)], profs[, .(profile_id, pid)], by = "profile_id")
  pairs[, profile_id := NULL]; profs[, profile_id := NULL]
  list(profs = profs, pairs = pairs, levels = levels)
}
val_load_pairs <- function() {
  if (file.exists(VAL_PAIRS) && file.mtime(VAL_PAIRS) > max(file.mtime(c(VAL_MATCHUPS, EEZ_FILE)))) return(readRDS(VAL_PAIRS))
  D <- val_prep(VAL_MATCHUPS)
  tryCatch(saveRDS(D, VAL_PAIRS), error = function(e) message("Could not save the cache: ", e$message))
  D
}

# ------------------------------------------------- r of the anomalies (build) --
# a_mod = M_i - seas_i ; a_obs = O_i - (seas_i - b_h(-year i)): the observed climatology is the GLORYS12 one corrected by
# its local bias b_h (mean M - O in hexagon h and level, from the profiles of the OTHER years, cross-validated), so
# a_mod - a_obs = (M_i - O_i) - b_h. r = Pearson correlation of a_mod and a_obs. Moran/LISA on atanh(r) per hexagon.
val_build_score <- function(D) {
  if (!requireNamespace("spdep", quietly = TRUE)) stop("Install the package spdep to build the validation cache", call. = FALSE)
  message("Computing r of the anomalies and Moran/LISA (first run only) ...")
  P <- as.data.table(D$profs)[, .(pid, src, region, lon, lat, yr = year(date))]
  pts  <- sf::st_transform(sf::st_as_sf(P[, .(pid, lon, lat)], coords = c("lon", "lat"), crs = 4326), CRS_EA)
  grid <- sf::st_make_grid(sf::st_buffer(sf::st_as_sfc(sf::st_bbox(pts)), 250e3), cellsize = HEX_KM * 1e3, square = FALSE)
  P[, hex := vapply(sf::st_intersects(pts, grid), function(i) if (length(i)) i[1] else NA_integer_, integer(1))]
  P <- P[!is.na(hex)]
  e <- P[as.data.table(D$pairs)[, .(pid, k, obs, glorys, seas)], on = "pid", nomatch = NULL]
  e[, `:=`(err = glorys - obs, capa = as.character(cut(D$levels[k], CAPAS_BR, labels = CAPAS_LAB, right = FALSE)))]
  e[, `:=`(n_yr = uniqueN(yr), n_c = .N, s_err = sum(err)), by = .(src, hex, k)]
  e[, `:=`(n_y = .N, sy_err = sum(err)), by = .(src, hex, k, yr)]
  a <- e[n_yr >= BIAS_MIN_YEARS][, b := (s_err - sy_err) / (n_c - n_y)][, `:=`(a_mod = glorys - seas, a_obs = obs - seas + b)]
  m <- function(x) x[, .(n_prof = uniqueN(pid), n_anios = uniqueN(yr), r = cor(a_mod, a_obs))]
  por_zona <- function(x, f, by) rbind(x[, f(.SD), by = c(by, "region")], x[, f(.SD), by = by][, region := "Todas"], use.names = TRUE)
  n_pid <- function(x) x[, .(n = uniqueN(pid))]
  ret <- merge(por_zona(e, n_pid, "src"), por_zona(a, n_pid, "src"), by = c("src", "region"), all.x = TRUE, suffixes = c("_total", "_usados"))
  hex_capa <- a[, m(.SD), by = .(src, hex, capa)]
  hz  <- P[, .N, by = .(hex, region)][order(hex, -N)][, .SD[1], by = hex][, .(hex, zona = region)]
  used <- sort(unique(a$hex))
  geo <- merge(sf::st_sf(hex = used, geometry = sf::st_transform(grid[used], 4326)), as.data.frame(hz), by = "hex")
  cen <- sf::st_coordinates(sf::st_centroid(grid[used]))
  set.seed(20261209)
  loc <- list(); glob <- list()
  for (s in unique(hex_capa$src)) for (cp in CAPAS_LAB) {
    h <- hex_capa[src == s & capa == cp & n_prof >= MIN_HEX_PROF & is.finite(r) & abs(r) < 1]
    if (nrow(h) < LISA_MIN_HEX) next
    lw <- spdep::nb2listw(spdep::knn2nb(spdep::knearneigh(cen[match(h$hex, used), , drop = FALSE], k = LISA_K)), style = "W")
    z  <- atanh(h$r)
    gm <- spdep::moran.mc(z, lw, nsim = LISA_NSIM, alternative = "greater")
    lo <- spdep::localmoran_perm(z, lw, nsim = LISA_NSIM)
    pf <- p.adjust(lo[, grep("^Pr\\(z != E\\(Ii\\)\\) Sim", colnames(lo))[1]], "fdr")
    zs <- as.numeric(scale(z)); lag <- spdep::lag.listw(lw, zs)
    q  <- fifelse(zs >= 0, fifelse(lag >= 0, LISA_LAB[1], LISA_LAB[3]), fifelse(lag >= 0, LISA_LAB[4], LISA_LAB[2]))
    loc[[length(loc) + 1]]   <- data.table(src = s, capa = cp, hex = h$hex, zs = zs, lag = lag, lisa = fifelse(pf < 0.05, q, LISA_LAB[5]))
    glob[[length(glob) + 1]] <- data.table(src = s, capa = cp, n_hex = nrow(h), I = unname(gm$statistic), p = gm$p.value, r_medio = tanh(mean(z)))
  }
  list(par = PAR, levels = D$levels, geo = geo, ret = ret,
       zona_capa = por_zona(a, m, c("src", "capa")), zona_nivel = por_zona(a, m, c("src", "k")),
       hex_capa = hex_capa, hex_nivel = a[, m(.SD), by = .(src, hex, k)],
       lisa = rbindlist(loc), moran = rbindlist(glob), built = Sys.time())
}
val_load_score <- function() {
  if (file.exists(VAL_SCORE)) {
    S <- readRDS(VAL_SCORE)
    fresh <- VAL_DEPLOYED || !file.exists(VAL_MATCHUPS) || file.mtime(VAL_SCORE) > max(file.mtime(c(VAL_MATCHUPS, EEZ_FILE)))
    if (fresh) {
      # the cache stores the Spanish LISA labels of earlier versions: translate them to the English labels of this tab
      es <- c("Grupo sobre el promedio", "Grupo bajo el promedio", "Sobre el promedio, rodeado de bajos",
              "Bajo el promedio, rodeado de altos", "No significativo", "Pocos perfiles")
      if (nrow(S$lisa) && any(S$lisa$lisa %in% es)) S$lisa[, lisa := LISA_LAB[match(lisa, es)]]
      return(S)
    }
  }
  if (!file.exists(VAL_MATCHUPS)) stop("Validation cache not found: ", VAL_SCORE, call. = FALSE)
  S <- val_build_score(val_load_pairs())
  tryCatch(saveRDS(S, VAL_SCORE), error = function(e) message("Could not save the cache: ", e$message))
  S
}
VS <- val_load_score()
VAL_ZONES <- intersect(REGIONS, unique(VS$zona_capa$region))
VAL_CHOICES <- c(VAL_ZONES, "Todas")

# ------------------------------------------------------------------ plots --
theme_smx <- function(base = 12) theme_minimal(base_size = base) +
  theme(plot.background = element_rect(fill = PANEL, colour = NA), panel.background = element_rect(fill = PLOT_BG, colour = NA),
        panel.grid.minor = element_blank(), panel.grid.major = element_line(colour = LINE, linewidth = 0.3),
        text = element_text(colour = INK), axis.text = element_text(colour = MUTED), plot.title = element_text(face = "bold", size = base, colour = "#FFFFFF"),
        plot.subtitle = element_text(colour = MUTED, size = base - 2), legend.position = "bottom", legend.text = element_text(colour = INK))
val_extent <- function(reg) {
  bb <- sf::st_bbox(ZONES_SF[ZONES_SF$zone %in% (if (identical(reg, "Todas")) VAL_ZONES else reg), ])
  pad <- 0.03 * max(bb["xmax"] - bb["xmin"], bb["ymax"] - bb["ymin"])
  list(x = unname(c(bb["xmin"] - pad, bb["xmax"] + pad)), y = unname(c(bb["ymin"] - pad, bb["ymax"] + pad)))
}
hex_layer <- function(s, cp) {
  h <- VS$lisa[src == s & capa == cp][VS$hex_capa[src == s & capa == cp], on = .(src, capa, hex)]
  g <- merge(VS$geo, as.data.frame(h), by = "hex")
  g$ok <- g$n_prof >= MIN_HEX_PROF
  g$clase <- clase_r(g$r, g$ok)
  g$lisa <- factor(ifelse(!g$ok, LISA_LAB[6], ifelse(is.na(g$lisa), LISA_LAB[5], g$lisa)), levels = LISA_LAB)
  g
}
fmt_p <- function(p) if (p <= 1 / (LISA_NSIM + 1)) sprintf("p ≤ %.3f", 1 / (LISA_NSIM + 1)) else sprintf("p = %.3f", p)
moran_txt <- function(s, cp) {
  g <- VS$moran[src == s & capa == cp]
  if (!nrow(g)) return(sprintf("Moran: fewer than %d hexagons with ≥ %d profiles", LISA_MIN_HEX, MIN_HEX_PROF))
  sprintf("Moran's I = %.2f · %s · %d hexagons · mean hexagon r = %.2f (LISA reference)", g$I, fmt_p(g$p), g$n_hex, g$r_medio)
}
moran_data <- function(s, cp) as.data.table(sf::st_drop_geometry(hex_layer(s, cp)))[!is.na(zs)]
plot_moran <- function(s, cp, reg, h, modo = "r") {
  g <- VS$moran[src == s & capa == cp]; d <- moran_data(s, cp)
  if (!nrow(g) || !nrow(d)) return(ggplot() + theme_void() + labs(title = "Moran scatter plot", subtitle = moran_txt(s, cp)))
  d[, `:=`(col = if (modo == "r") as.character(clase) else as.character(lisa), inz = identical(reg, "Todas") | zona == reg)]
  setorder(d, inz)
  ggplot(d, aes(zs, lag)) +
    annotate("rect", xmin = 0, xmax = Inf, ymin = 0, ymax = Inf, fill = "#2C6FB0", alpha = 0.05) +
    annotate("rect", xmin = -Inf, xmax = 0, ymin = -Inf, ymax = 0, fill = "#E07B39", alpha = 0.06) +
    geom_hline(yintercept = 0, colour = "#3A4A55", linewidth = 0.3) + geom_vline(xintercept = 0, colour = "#3A4A55", linewidth = 0.3) +
    geom_abline(intercept = 0, slope = g$I, colour = "#FFFFFF", linewidth = 0.8) +
    geom_point(aes(fill = col, alpha = inz), shape = 21, colour = PLOT_BG, size = 4.4, stroke = 0.3) +
    { if (!is.null(h) && h %in% d$hex) geom_point(data = d[hex == h], shape = 21, fill = NA, colour = "#FFFFFF", size = 6, stroke = 1.3) } +
    scale_fill_manual(values = c(R_COL, LISA_COL), guide = "none") +
    scale_alpha_manual(values = c(`TRUE` = 0.95, `FALSE` = 0.25), guide = "none") +
    labs(x = "Hexagon r (standardised)", y = sprintf("Mean r of its %d neighbours", LISA_K),
         title = sprintf("Moran's I = %.2f · %s", g$I, fmt_p(g$p)),
         subtitle = sprintf("%s · %s · %d hexagons\nmean r = %.2f", s, cp, g$n_hex, g$r_medio),
         caption = "Blue: above average · orange: below\naverage · line slope = Moran's I") +
    theme_smx(14) + theme(plot.title = element_text(size = 16), plot.caption = element_text(colour = MUTED, size = 12, hjust = 0))
}
plot_tabla <- function(s, reg, cp) {
  d <- VS$zona_capa[src == s][CJ(region = VAL_CHOICES, capa = CAPAS_LAB), on = .(region, capa)]
  d[, ok := !is.na(r) & !is.na(n_prof) & n_prof >= MIN_ZONE_PROF]
  d[, `:=`(clase = clase_r(r, ok), region = factor(region, levels = VAL_CHOICES), capa = factor(capa, levels = rev(CAPAS_LAB)))]
  xs <- match(reg, VAL_CHOICES); ys <- match(cp, rev(CAPAS_LAB))
  ggplot(d, aes(region, capa)) +
    geom_tile(aes(fill = clase), colour = PANEL, linewidth = 0.8, show.legend = TRUE) +
    geom_text(aes(label = fifelse(ok, sprintf("%.2f", r), ""), colour = clase %in% R_LAB[c(1, 4)]), size = 4.9, show.legend = FALSE) +
    { if (!is.na(xs) && !is.na(ys)) annotate("rect", xmin = xs - 0.5, xmax = xs + 0.5, ymin = ys - 0.5, ymax = ys + 0.5,
                                             fill = NA, colour = "#FFFFFF", linewidth = 1.1) } +
    scale_colour_manual(values = c(`TRUE` = "#FFFFFF", `FALSE` = "#0B1116")) +
    scale_fill_manual(values = R_COL, limits = R_LAB, drop = FALSE, name = NULL) +
    scale_x_discrete(labels = ZONE_LAB, position = "top") +
    labs(x = NULL, y = NULL, title = sprintf("%s · EEZ × layer", s)) +
    theme_smx(14) + theme(panel.grid = element_blank(), panel.background = element_rect(fill = PANEL, colour = NA), legend.text = element_text(size = 12, colour = INK), axis.text = element_text(size = 13, colour = INK), axis.text.x.top = element_text(size = 12, colour = INK)) +
    guides(fill = guide_legend(nrow = 3), colour = "none")
}
plot_perfil <- function(reg, h, cp) {
  if (!is.null(h) && !h %in% VS$geo$hex) h <- NULL
  if (is.null(h)) { d <- VS$zona_nivel[region == reg & n_prof >= MIN_ZONE_PROF]; ttl <- ZONE_LAB[[reg]] }
  else { d <- VS$hex_nivel[hex == h & n_prof >= MIN_HEX_PROF]; ttl <- sprintf("Selected hexagon (%s)", ZONE_LAB[[VS$geo$zona[VS$geo$hex == h]]]) }
  if (!nrow(d)) return(ggplot() + theme_void() + labs(title = ttl, subtitle = "Too few profiles to compute r"))
  d <- copy(d)[, depth := VS$levels[k]]; setorder(d, src, depth)
  i <- match(cp, CAPAS_LAB)
  ggplot(d, aes(r, depth, colour = src)) +
    { if (!is.na(i)) annotate("rect", xmin = -Inf, xmax = Inf, ymin = max(CAPAS_BR[i], 0.4), ymax = min(CAPAS_BR[i + 1], 1200), fill = ACCENT, alpha = 0.10) } +
    geom_vline(xintercept = 0.6, linetype = "dashed", colour = MUTED, linewidth = 0.4) +
    geom_path(linewidth = 1.1) + geom_point(size = 1.8) +
    scale_y_continuous(trans = scales::compose_trans("log10", "reverse"), breaks = c(1, 5, 10, 50, 100, 200, 500, 1000), name = "Depth (m)") +
    scale_x_continuous(limits = c(min(0, d$r, na.rm = TRUE), 1), breaks = seq(0, 1, 0.2), name = "r of the anomalies") +
    scale_colour_manual(values = SRC_COL, name = NULL) +
    labs(title = ttl, subtitle = "Dashed: r = 0.6 (useful skill)\nBand: selected layer") +
    theme_smx(14) + theme(legend.position = "top", legend.justification = "left")
}
plot_mapa <- function(s, cp, reg, h, modo = "r") {                                          # static map for the PNG figure
  g <- hex_layer(s, cp); ex <- val_extent(reg); g$fill <- if (modo == "r") g$clase else g$lisa
  ggplot() +
    geom_sf(data = g, aes(fill = fill), colour = PANEL, linewidth = 0.15) +
    geom_sf(data = ZONES_SIMPLE, fill = NA, colour = MUTED, linewidth = 0.35) +
    { if (!is.null(h)) geom_sf(data = VS$geo[VS$geo$hex == h, ], fill = NA, colour = "#FFFFFF", linewidth = 1) } +
    { if (modo == "r") scale_fill_manual(values = R_COL, limits = R_LAB, drop = FALSE, name = NULL)
      else scale_fill_manual(values = LISA_COL, limits = LISA_LAB, drop = FALSE, name = NULL) } +
    coord_sf(xlim = ex$x, ylim = ex$y, expand = FALSE) +
    labs(title = sprintf("%s · %s · %d km hexagons", s, cp, HEX_KM), subtitle = if (modo == "r") NULL else paste("LISA of r ·", moran_txt(s, cp))) +
    theme_smx(14) + theme(legend.position = if (modo == "r") "none" else "bottom", legend.text = element_text(size = 7)) +
    guides(fill = guide_legend(nrow = 2))
}

# --------------------------------------------------------------- module --
val_method <- about(
  tags$ol(
    tags$li(tags$b("GLORYS12 anomaly"), " = daily value − its daily climatology in the pixel (heatwave3, 1993–2022), the same one used to detect MHW and MCS."),
    tags$li(tags$b("Observed anomaly"), sprintf(" = profile − that climatology, corrected by the mean GLORYS12 bias in its %d km hexagon and level (from the other years).", HEX_KM)),
    tags$li(tags$b("r"), sprintf(" = correlation between both. ≥ 0.8 high · 0.6–0.8 useful · 0.3–0.6 low · < 0.3 very low. Grey: < %d profiles per hexagon or < %d per zone × layer.", MIN_HEX_PROF, MIN_ZONE_PROF)),
    tags$li(tags$b("Moran / LISA"), sprintf(" on the hexagon r (%d neighbours, %d permutations, FDR 5 %%). Relative to the mean r: «below average» can still be useful skill.", LISA_K, LISA_NSIM))),
  tags$p(tags$b("Limitation. "), "GLORYS12 assimilates these profiles (Argo and CTD): r measures consistency, not an independent validation."))

validationUI <- function(id) {
  ns <- NS(id)
  layout_sidebar(
    sidebar = sidebar(width = 380, open = "desktop",
      grp("smx-pill", ACCENT, radioButtons(ns("region"), "Exclusive Economic Zone", setNames(VAL_CHOICES, ZONE_LAB[VAL_CHOICES]), "Todas", inline = TRUE)),
      grp("smx-src", MUTED, radioButtons(ns("src"), "In situ source", c("Argo", "CTD"), "Argo", inline = TRUE)),
      grp("smx-capa", ACCENT, radioButtons(ns("capa"), "Depth layer", CAPAS_LAB, CAPAS_LAB[1])),
      grp("smx-pill", "#8E6CEF", radioButtons(ns("modo"), "Map colour", c(`r classes` = "r", `LISA (Moran)` = "lisa"), "r", inline = TRUE)),
      actionButton(ns("clear"), "Clear selected hexagon", class = "btn-sm btn-outline-secondary w-100"),
      downloadButton(ns("dl"), "PNG figure", class = "btn-sm btn-outline-secondary w-100 mt-2"),
      val_method),
    tags$p(class = "smx-lead", "Is GLORYS12V1 good enough to detect temperature anomalies? Its anomalies are compared with those of ",
           "Argo and CTD profiles (EasyCORA, 1993–2022) inside each EEZ."),
    layout_columns(col_widths = c(7, 5), fill = FALSE,
      card(card_header(sprintf("Map · %d km hexagons", HEX_KM), hint(" · click a hexagon")),
           card_body(padding = 0, leafletOutput(ns("map"), height = "740px"))),
      card(card_header("r of the anomalies by level", hint(" · selected zone or hexagon")),
           card_body(padding = 6, plotOutput(ns("perfil"), height = "740px")))),
    layout_columns(col_widths = c(7, 5), fill = FALSE,
      card(card_header("EEZ × layer", hint(" · click a cell")),
           card_body(padding = c(6, 6, 2, 6), plotOutput(ns("tab"), height = "500px", click = ns("tab_click")), uiOutput(ns("ret")))),
      card(card_header("Spatial clustering of r", hint(" · points coloured as the map; click = hexagon")),
           card_body(padding = 6, plotOutput(ns("moran"), height = "540px", click = ns("moran_click"))))))
}

validationServer <- function(id) moduleServer(id, function(input, output, session) {
  ready <- map_ready(input)
  sel_hex <- reactiveVal(NULL)
  observeEvent(input$region, sel_hex(NULL))
  observeEvent(input$clear, sel_hex(NULL))
  toggle_hex <- function(h) sel_hex(if (identical(sel_hex(), h)) NULL else h)

  output$map <- renderLeaflet({
    ex <- val_extent(input$region)
    leaflet(options = leafletOptions(preferCanvas = TRUE)) |>
      addTiles(TILES, attribution = TILES_ATTR, options = tileOptions(maxZoom = 16)) |>
      addPolygons(data = ZONES_SIMPLE, color = "#8A9BA6", weight = 1.2, fill = FALSE, label = ~ZONE_LAB[zone],
                  options = pathOptions(interactive = FALSE)) |>
      addScaleBar("bottomright") |> fitBounds(ex$x[1], ex$y[1], ex$x[2], ex$y[2])
  })
  observe({
    req(ready())
    reg <- input$region; lisa <- identical(input$modo, "lisa")
    g <- hex_layer(input$src, input$capa)
    inz <- identical(reg, "Todas") | g$zona == reg
    lab <- sprintf("<b>%s</b> · %s · %s<br>r = %s · %d profiles from %d years<br>LISA: %s", ZONE_LAB[g$zona], input$src, input$capa,
                   ifelse(g$ok, sprintf("%.2f", g$r), "– (few profiles)"), g$n_prof, g$n_anios, as.character(g$lisa))
    fill <- if (lisa) unname(LISA_COL[as.character(g$lisa)]) else unname(R_COL[as.character(g$clase)])
    leafletProxy("map") |> clearGroup("hex") |> removeControl("leg") |>
      addPolygons(data = g, layerId = ~paste0("h", hex), group = "hex", fillColor = fill, fillOpacity = ifelse(inz, 0.85, 0.25),
                  color = PANEL, weight = 0.6, label = lapply(lab, HTML),
                  highlightOptions = highlightOptions(weight = 2, color = "#FFFFFF", bringToFront = TRUE)) |>
      addLegend("bottomleft", layerId = "leg", opacity = 0.9, colors = unname(if (lisa) LISA_COL else R_COL),
                labels = if (lisa) LISA_LAB else R_LAB, title = if (lisa) "LISA of r (relative to mean r)" else "r of the anomalies")
  })
  observe({
    req(ready()); input$region; input$src; input$capa; input$modo
    h <- sel_hex(); px <- leafletProxy("map") |> clearGroup("sel")
    if (!is.null(h)) px |> addPolygons(data = VS$geo[VS$geo$hex == h, ], group = "sel", fill = FALSE, color = "#FFFFFF", weight = 3,
                                       options = pathOptions(interactive = FALSE))
  })
  observeEvent(input$map_shape_click, {
    id <- input$map_shape_click$id
    if (!is.null(id) && startsWith(id, "h")) toggle_hex(as.integer(sub("^h", "", id)))
  })

  output$tab <- renderPlot(plot_tabla(input$src, input$region, input$capa), res = 104)
  observeEvent(input$tab_click, {
    cl <- input$tab_click; z <- VAL_CHOICES[round(cl$x)]; cp <- rev(CAPAS_LAB)[round(cl$y)]
    if (length(z) == 1 && !is.na(z)) updateRadioButtons(session, "region", selected = z)
    if (length(cp) == 1 && !is.na(cp)) updateRadioButtons(session, "capa", selected = cp)
  })
  output$ret <- renderUI({
    r <- VS$ret[src == input$src & region == input$region]
    if (!nrow(r)) return(NULL)
    u <- if (is.na(r$n_usados)) 0L else r$n_usados
    tags$div(class = "smx-note", sprintf("%s · %s: %s of %s profiles evaluated (%d %%).", input$src, ZONE_LAB[[input$region]],
                                         format(u, big.mark = ","), format(r$n_total, big.mark = ","), round(100 * u / r$n_total)))
  })
  output$perfil <- renderPlot(plot_perfil(input$region, sel_hex(), input$capa), res = 104)
  output$moran  <- renderPlot(plot_moran(input$src, input$capa, input$region, sel_hex(), input$modo), res = 104)
  observeEvent(input$moran_click, {
    p <- nearPoints(as.data.frame(moran_data(input$src, input$capa)), input$moran_click, xvar = "zs", yvar = "lag", maxpoints = 1)
    if (nrow(p)) toggle_hex(p$hex)
  })
  output$dl <- downloadHandler(
    function() sprintf("SubMarineX_validation_%s_%s_%s_%s.png", input$src, input$region, gsub("[^0-9]+", "-", input$capa), input$modo),
    function(file) {
      h <- sel_hex()
      f <- (plot_mapa(input$src, input$capa, input$region, h, input$modo) | plot_perfil(input$region, h, input$capa)) /
        (plot_tabla(input$src, input$region, input$capa) | plot_moran(input$src, input$capa, input$region, h, input$modo))
      ggsave(file, f + plot_layout(heights = c(1.5, 1)), width = 15, height = 15, dpi = 300, bg = PANEL)
    })
})
