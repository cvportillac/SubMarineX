# =============================================================================
# SubMarineX · Tab 2 · OE1: MHW and MCS by depth level and EEZ
# GLORYS12V1 (thetao, 1/12°, 36 levels from 0.5 to 1062 m), 1993-2022, detection with heatwave3
# (Hobday et al. 2016: p90 / p10, >= 5 days, gaps <= 2 days; categories of Hobday et al. 2018).
#
# Layout after the Marine Heatwave Tracker (Schlegel 2020) and the figures of the literature:
#   map     layer = maximum category (Hobday et al. 2018) of the period or of a year, or a 1993-2022 mean property
#           per pixel (frequency, days, duration, intensities; Oliver et al. 2018)
#   below   data of the selected EEZ (click on the map or the selector), in tabs: time series (temperature,
#           climatology, p90 and p10 thresholds, fill by category), lolliplot, event table, annual properties with
#           linear trend (Oliver et al. 2018) and % of area by maximum category (Hobday et al. 2018)
#   sync    click a year = that year in the series and the category map; click an event = zoom to the event
#
# Inputs  05_Results/04_OE1/oe1_<level>.nc (02_Scripts/04_OE1/01_properties_by_level.py, on Patagón),
#         03_Data/03_EEZ/pixel_zona_hex_GLORYS12.csv.gz
# =============================================================================
OE1_DIR <- smx_dir("05_Results/04_OE1")
OE1_PIX <- smx_file("03_Data/03_EEZ/pixel_zona_hex_GLORYS12.csv.gz")

CLIM_YEARS <- c(1993, 2022); HALF_WIN <- 5; SMOOTH <- 31; MIN_DUR <- 5; MAX_GAP <- 2
PROPS <- c(freq = "Frequency", days = "Event days", dur = "Duration", imean = "Mean intensity", imax = "Maximum intensity")
UNID  <- c(freq = "events/yr", days = "days/yr", dur = "days", imean = "°C", imax = "°C")
CAPAS <- c(cat = "Maximum category (Hobday et al. 2018)", setNames(sprintf("%s (%s) · 1993–2022 mean", PROPS, UNID), names(PROPS)))
CAT_LAB <- c("I Moderate", "II Strong", "III Severe", "IV Extreme")
CAT_COL <- list(MHW = c("#FFC866", "#FF6900", "#9E0000", "#2D0000"),          # heatwaveR / MHW Tracker colours
                MCS = c("#C7ECF2", "#85B7CC", "#4A6A94", "#111433"))
NOEV <- "#2A3640"
LIN <- c(temp = "#FFFFFF", seas = "#2ECC71", p90 = "#E8553E", p10 = "#B07CF0")
PAL <- list(MHW = "YlOrRd", MCS = "Blues")

REQ <- c("temp", "npix", unlist(lapply(c("mhw", "mcs"), function(k)
  c(sprintf("catmax_%s", k), sprintf("map_%s_%s", k, names(PROPS)), sprintf("ann_%s_%s", k, names(PROPS))))))
OE1_FILES <- sort(list.files(OE1_DIR, "^oe1_z[0-9]+_.*\\.nc$", full.names = TRUE))
falta <- vapply(OE1_FILES, function(f) { nc <- nc_open(f); on.exit(nc_close(nc)); paste(setdiff(REQ, names(nc$var)), collapse = ", ") }, "")
if (any(nzchar(falta))) warning("Skipped ", sum(nzchar(falta)), " file(s) of an older version (missing variables): ",
                                paste(basename(OE1_FILES[nzchar(falta)]), collapse = ", "), call. = FALSE)
OE1_FILES <- OE1_FILES[!nzchar(falta)]
if (!length(OE1_FILES)) stop("No current oe1_<level>.nc files in ", normalizePath(OE1_DIR, mustWork = FALSE), call. = FALSE)
NIVELES <- setNames(OE1_FILES, sub("^oe1_(z[0-9]+_[0-9.]+m)\\.nc$", "\\1", basename(OE1_FILES)))
NIV_LAB <- setNames(names(NIVELES), zlab(depth_of(names(NIVELES))))
PXZ <- fread(OE1_PIX, select = c("i_lon", "i_lat", "zona"))
oe1_extent <- function(reg) {
  bb <- sf::st_bbox(ZONES_SIMPLE[ZONES_SIMPLE$zone %in% (if (reg == "Todas") ZONE_KEYS else reg), ])
  unname(c(bb["xmin"], bb["ymin"], bb["xmax"], bb["ymax"]))
}

OE1_CACHE <- new.env()
leer_nivel <- function(tag) {
  if (!is.null(OE1_CACHE[[tag]])) return(OE1_CACHE[[tag]])
  if (length(ls(OE1_CACHE)) >= 3) rm(list = ls(OE1_CACHE)[1], envir = OE1_CACHE)
  nc <- nc_open(NIVELES[[tag]]); on.exit(nc_close(nc))
  tu <- ncatt_get(nc, "time", "units")$value
  t0 <- as.Date(sub(".*since ([0-9-]+).*", "\\1", tu))
  tt <- as.numeric(ncvar_get(nc, "time")); if (grepl("^hours", tu)) tt <- tt / 24
  g <- function(v) ncvar_get(nc, v, collapse_degen = FALSE)
  L <- list(t = t0 + tt, unit = as.character(ncvar_get(nc, "unit")), lon = as.numeric(ncvar_get(nc, "lon")),
            lat = as.numeric(ncvar_get(nc, "lat")), year = as.integer(ncvar_get(nc, "year")),
            npix = as.integer(g("npix")), temp = g("temp"), ann = list(), map = list(), catmax = list())   # temp [time, unit]
  for (k in c("MHW", "MCS")) {
    for (p in names(PROPS)) {
      L$ann[[k]][[p]] <- g(sprintf("ann_%s_%s", tolower(k), p))                       # [year, unit]
      L$map[[k]][[p]] <- g(sprintf("map_%s_%s", tolower(k), p))                       # [lon, lat]
    }
    L$catmax[[k]] <- g(sprintf("catmax_%s", tolower(k)))                              # [lon, lat, year]; NA = land
  }
  zm <- matrix("", length(L$lon), length(L$lat)); zm[cbind(PXZ$i_lon + 1, PXZ$i_lat + 1)] <- PXZ$zona; L$zona <- zm
  OE1_CACHE[[tag]] <- L; L
}

# Hobday et al. (2016) on one series, as in heatwave3: 1993-2022 climatology, +-5-day window, 31-day smoothing, p90 and
# p10, >= 5 days, gaps <= 2 days, 366-day year. Category (Hobday et al. 2018) = anomaly / (threshold - climatology).
hobday <- function(t, x) {
  yr <- as.integer(format(t, "%Y")); doy <- as.integer(format(t, "%j"))
  leap <- (yr %% 4 == 0 & yr %% 100 != 0) | yr %% 400 == 0
  d366 <- ifelse(!leap & doy >= 60, doy + 1L, doy)
  inC <- yr >= CLIM_YEARS[1] & yr <= CLIM_YEARS[2] & is.finite(x)
  seas <- p90 <- p10 <- numeric(366)
  for (d in 1:366) {
    dd <- abs(d366 - d); dd <- pmin(dd, 366 - dd); v <- x[inC & dd <= HALF_WIN]
    seas[d] <- mean(v); q <- quantile(v, c(0.1, 0.9), names = FALSE, type = 7); p10[d] <- q[1]; p90[d] <- q[2]
  }
  circ <- function(z) { w <- (SMOOTH - 1) / 2; zz <- c(tail(z, w), z, head(z, w)); as.numeric(stats::filter(zz, rep(1 / SMOOTH, SMOOTH)))[(w + 1):(w + 366)] }
  S <- circ(seas)[d366]
  d <- data.table(t, x, S, p90 = circ(p90)[d366], p10 = circ(p10)[d366])
  ev <- list()
  for (k in c("MHW", "MCS")) {
    Th <- if (k == "MHW") d$p90 else d$p10
    ex <- if (k == "MHW") x > Th else x < Th; ex[is.na(ex)] <- FALSE
    r <- rle(ex); fin <- cumsum(r$lengths); ini <- fin - r$lengths + 1; ok <- r$values & r$lengths >= MIN_DUR
    e <- data.table(ini = ini[ok], fin = fin[ok])
    if (nrow(e) > 1) {
      gg <- c(TRUE, e$ini[-1] - e$fin[-nrow(e)] - 1 > MAX_GAP)
      e <- e[, .(ini = min(ini), fin = max(fin)), by = .(grp = cumsum(gg))][, grp := NULL]
    }
    en <- logical(length(x)); for (i in seq_len(nrow(e))) en[e$ini[i]:e$fin[i]] <- TRUE
    d[[paste0("en_", k)]] <- en
    an <- x - S; dl <- Th - S
    ev[[k]] <- if (nrow(e)) e[, {
      idx <- ini:fin; a <- an[idx]; pk <- if (k == "MHW") which.max(a) else which.min(a)
      .(inicio = t[ini], pico = t[idx[pk]], fin = t[fin], duracion = length(idx), imax = a[pk], imean = mean(a), icum = sum(a),
        cat = as.integer(pmin(4, pmax(1, floor(a[pk] / dl[idx[pk]])))))
    }, by = .(id = seq_len(nrow(e)))] else
      data.table(id = integer(), inicio = as.Date(character()), pico = as.Date(character()), fin = as.Date(character()),
                 duracion = integer(), imax = numeric(), imean = numeric(), icum = numeric(), cat = integer())
  }
  list(d = d, ev = ev)
}
on_click <- function(p, id, field)                                            # plotly click -> Shiny input
  htmlwidgets::onRender(p, sprintf("function(el){el.on('plotly_click',function(d){Shiny.setInputValue('%s',d.points[0].%s,{priority:'event'});});}", id, field))
tendencia <- function(y, v) {                                                # OLS slope per decade and 95 % CI
  ok <- is.finite(v); if (sum(ok) < 5) return(NULL)
  m <- lm(v[ok] ~ y[ok]); s <- summary(m)$coefficients
  list(fit = predict(m, data.frame(y = y))[seq_along(y)], b = 10 * s[2, 1], ci = 10 * 1.96 * s[2, 2], p = s[2, 4])
}

oe1_method <- about(tags$ul(
  tags$li(tags$b("Detection"), ": heatwave3 at every 1/12° pixel and level. 1993–2022 climatology; MHW above p90 and MCS below p10 for ≥ 5 days; gaps ≤ 2 days are merged (Hobday et al. 2016)."),
  tags$li(tags$b("Categories"), " (Hobday et al. 2018): anomaly / (threshold − climatology) = 1–2 Moderate, 2–3 Strong, 3–4 Severe, ≥ 4 Extreme. The map shows the maximum category reached in each pixel."),
  tags$li(tags$b("Properties"), " (Oliver et al. 2018): frequency = events per year; event days per year; duration and intensities = mean over events. Each event counts in its start year. Trend = linear regression per decade (95 % CI)."),
  tags$li(tags$b("Time series, lolliplot and table"), ": the same method applied to the zone-mean temperature (regional index). The map and the annual properties come from the events of each pixel.")))

oe1UI <- function(id) {
  ns <- NS(id)
  layout_sidebar(
    sidebar = sidebar(width = 380, open = "desktop",
      kind_input(ns("kind")),
      grp("", "#4C7DD9", selectInput(ns("nivel"), "Depth", setNames(unname(NIV_LAB), names(NIV_LAB)), unname(NIV_LAB)[1])),
      zone_input(ns("zona"), all = TRUE),
      accordion(open = c("Map layer", "Date range"), multiple = TRUE,
        accordion_panel("Map layer", icon = icon("layer-group"),
          grp("", "#8E6CEF", selectInput(ns("capa"), NULL, setNames(names(CAPAS), CAPAS), "cat")),
          conditionalPanel("input.capa == 'cat'", ns = ns,
            grp("", "#8E6CEF", selectInput(ns("anio_map"), "Map period", c("1993–2022" = "todo", setNames(1993:2022, 1993:2022)), "todo")))),
        accordion_panel("Date range", icon = icon("calendar"),
          grp("", "#E0A93B", dateRangeInput(ns("fechas"), NULL, start = "1993-01-01", end = "2022-12-31", min = "1993-01-01",
                                            max = "2022-12-31", separator = " to ")),
          actionButton(ns("completa"), "Full series 1993–2022", class = "btn-sm btn-outline-secondary w-100")),
        accordion_panel("Download", icon = icon("download"),
          download_csv(ns("dl_ev"), "Events of the zone (CSV)"),
          download_csv(ns("dl_serie"), "Daily series of the zone (CSV)"),
          download_csv(ns("dl_anual"), "Annual properties (CSV)"))),
      oe1_method),
    tags$p(class = "smx-lead", "Specific objective 1 · frequency, duration, intensity and severity of MHW and MCS at each of the 36 ",
           "GLORYS12V1 levels, by EEZ."),
    card(card_header(uiOutput(ns("map_title"), inline = TRUE)), card_body(padding = 0, leafletOutput(ns("map"), height = "640px"))),
    navset_card_tab(id = ns("tabs"), title = uiOutput(ns("zona_title"), inline = TRUE),
      nav_panel("Time series", plotlyOutput(ns("serie"), height = "640px")),
      nav_panel("Lolliplot", plotlyOutput(ns("lolli"), height = "600px")),
      nav_panel("Event table", DT::DTOutput(ns("tabla"))),
      nav_panel("Annual properties", plotlyOutput(ns("anual"), height = "820px"))))
}

oe1Server <- function(id) moduleServer(id, function(input, output, session) {
  ns <- session$ns
  ready <- map_ready(input)
  L <- reactive(leer_nivel(input$nivel))
  nivel_txt <- reactive(names(NIV_LAB)[NIV_LAB == input$nivel])
  rango <- reactive({ f <- input$fechas; req(length(f) == 2, all(!is.na(f))); sort(as.Date(f)) })
  poner_rango <- function(a, b) updateDateRangeInput(session, "fechas", start = max(as.Date("1993-01-01"), a), end = min(as.Date("2022-12-31"), b))
  observeEvent(input$completa, { poner_rango(as.Date("1993-01-01"), as.Date("2022-12-31")); updateSelectInput(session, "anio_map", selected = "todo") })

  output$map_title <- renderUI({
    per <- if (input$capa == "cat") (if (input$anio_map == "todo") "maximum over 1993–2022" else paste("year", input$anio_map)) else "1993–2022 mean"
    tags$span(sprintf("%s · %s · %s", input$kind, if (input$capa == "cat") "Maximum category" else PROPS[[input$capa]], nivel_txt()),
              hint(sprintf(" · %s per 1/12° pixel · click an EEZ to see its data", per)))
  })
  output$map <- renderLeaflet({
    leaflet(options = leafletOptions(preferCanvas = TRUE)) |>
      addTiles(TILES, attribution = TILES_ATTR, options = tileOptions(maxZoom = 16)) |>
      addScaleBar("bottomright") |> fitBounds(-85, -57, -66, 8)
  })
  observe({                                                                   # raster layer: pixels inside the EEZs only
    req(ready()); l <- L(); k <- input$kind; p <- input$capa; ya <- input$anio_map
    dx <- abs(diff(l$lon[1:2])); dy <- abs(diff(l$lat[1:2]))
    if (p == "cat") {
      cm <- l$catmax[[k]]
      m <- if (ya == "todo") Reduce(pmax, lapply(seq_along(l$year), function(i) cm[, , i])) else cm[, , match(as.integer(ya), l$year)]
    } else m <- l$map[[k]][[p]]
    m[l$zona == ""] <- NA
    r <- terra::rast(t(m)[length(l$lat):1, , drop = FALSE], crs = "EPSG:4326",
                     extent = terra::ext(min(l$lon) - dx / 2, max(l$lon) + dx / 2, min(l$lat) - dy / 2, max(l$lat) + dy / 2))
    px <- leafletProxy("map") |> clearGroup("capa") |> removeControl("leg")
    if (p == "cat") {
      cols <- c(NOEV, CAT_COL[[k]]); pal <- colorFactor(cols, domain = 0:4, na.color = "transparent")
      px |> addRasterImage(r, colors = pal, opacity = 0.95, group = "capa", project = TRUE, method = "ngb") |>
        addLegend("bottomleft", colors = cols, labels = c("No event", CAT_LAB), layerId = "leg", opacity = 0.95,
                  title = sprintf("%s · maximum category<br>%s", k, if (ya == "todo") "1993–2022" else ya))
    } else {
      q <- quantile(as.vector(m), c(.02, .98), na.rm = TRUE)
      r <- terra::clamp(r, q[1], q[2], values = TRUE)
      pal <- colorNumeric(PAL[[k]], domain = q, na.color = "transparent", reverse = k == "MCS" && p %in% c("imean", "imax"))
      px |> addRasterImage(r, colors = pal, opacity = 0.92, group = "capa", project = TRUE) |>
        addLegend("bottomleft", pal = pal, values = q, layerId = "leg", opacity = 0.95, title = sprintf("%s · %s<br>(%s)", k, PROPS[[p]], UNID[[p]]))
    }
  })
  observe({
    req(ready()); reg <- input$zona; sel <- reg == "Todas" | ZONES_SIMPLE$zone == reg
    leafletProxy("map") |> clearGroup("zonas") |>
      addPolygons(data = ZONES_SIMPLE, layerId = ~id, group = "zonas", color = ifelse(sel, ACCENT, "#8A9BA6"),
                  weight = ifelse(sel, 2.2, 1), opacity = 0.9, fillColor = "#FFFFFF", fillOpacity = 0.01,
                  label = ~ZONE_LAB[zone], highlightOptions = highlightOptions(weight = 3, color = "#FFFFFF"))
    bb <- oe1_extent(reg); leafletProxy("map") |> fitBounds(bb[1], bb[2], bb[3], bb[4])
  })
  observeEvent(input$map_shape_click, {
    id <- input$map_shape_click$id
    if (!is.null(id) && startsWith(id, "z")) updateRadioButtons(session, "zona", selected = sub("^z([^_]+)_.*$", "\\1", id))
  })

  output$zona_title <- renderUI(tags$span(class = "smx-tabhead", sprintf("EEZ: %s · %s", ZONE_LAB[[input$zona]], nivel_txt()),
    hint(sprintf(" · %s to %s", format(rango()[1], "%d %b %Y"), format(rango()[2], "%d %b %Y")))))
  H <- reactive({
    l <- L(); u <- match(input$zona, l$unit)
    validate(need(!is.na(u) && l$npix[u] > 0, "This zone has no ocean at this level."))
    h <- hobday(l$t, l$temp[, u]); h$u <- u; h
  })
  ev_k <- reactive(H()$ev[[input$kind]])
  ev_rango <- reactive({ e <- ev_k(); r <- rango(); e[fin >= r[1] & inicio <= r[2]] })

  output$serie <- renderPlotly({
    d <- H()$d; r <- rango(); d <- d[t >= r[1] - 1 & t <= r[2] + 1]
    p <- plot_ly(d, x = ~t)
    for (k in c("MHW", "MCS")) {
      Th <- if (k == "MHW") d$p90 else d$p10; dl <- Th - d$S; en <- d[[paste0("en_", k)]]
      for (c in 1:4) {
        b <- d$S + c * dl
        i <- which(en & (if (k == "MHW") d$x > b else d$x < b))
        if (length(i)) { cut <- c(FALSE, diff(i) > 1); j <- rep(i, 1 + cut); j[which(cut) + seq_len(sum(cut)) - 1] <- NA } else j <- 1L
        p <- add_ribbons(p, x = d$t[j], ymin = if (length(i)) b[j] else d$x[j], ymax = d$x[j], name = sprintf("%s %s", k, CAT_LAB[c]),
                         fillcolor = CAT_COL[[k]][c], line = list(width = 0), connectgaps = FALSE, hoverinfo = "skip")
      }
    }
    p |>
      add_lines(y = ~S, name = "Climatology", line = list(color = LIN[["seas"]], width = 1.6, dash = "dash")) |>
      add_lines(y = ~p90, name = "p90 threshold (MHW)", line = list(color = LIN[["p90"]], width = 1.4, dash = "dot")) |>
      add_lines(y = ~p10, name = "p10 threshold (MCS)", line = list(color = LIN[["p10"]], width = 1.4, dash = "dot")) |>
      add_lines(y = ~x, name = "Temperature", line = list(color = LIN[["temp"]], width = 1.1)) |>
      dark(xaxis = c(AX, list(title = "", range = r)), yaxis = c(AX, list(title = "Temperature (°C)")),
            legend = list(orientation = "h", x = 0, y = 1.02, yanchor = "bottom", font = list(size = 15), bgcolor = "rgba(0,0,0,0)"),
            margin = list(t = 70, l = 80, r = 10), hovermode = "x unified")
  })
  output$lolli <- renderPlotly({
    e <- ev_rango(); k <- input$kind; validate(need(nrow(e) > 0, "No events in the date range."))
    cc <- CAT_COL[[k]][e$cat]
    plot_ly(e) |>
      add_segments(x = ~pico, xend = ~pico, y = 0, yend = ~imax, customdata = ~id, line = list(color = "#5B6B75", width = 1.2),
                   hoverinfo = "skip", showlegend = FALSE) |>
      add_markers(x = ~pico, y = ~imax, customdata = ~id, marker = list(color = cc, size = 13, line = list(color = "#FFFFFF", width = 0.8)),
                  text = ~sprintf("%s – %s<br>%d days · %s<br>Max. int. %.2f °C · mean %.2f °C", format(inicio, "%d %b %Y"),
                                  format(fin, "%d %b %Y"), duracion, CAT_LAB[cat], imax, imean), hoverinfo = "text", showlegend = FALSE) |>
      dark(xaxis = c(AX, list(title = "Peak date", range = rango())), yaxis = c(AX, list(title = "Maximum intensity (°C)")), margin = list(t = 40, l = 60),
            annotations = list(list(x = 0, y = 1.06, xref = "paper", yref = "paper", showarrow = FALSE, xanchor = "left",
                                    text = paste(sprintf("<span style='color:%s'>●</span> %s", CAT_COL[[k]], CAT_LAB), collapse = "   "),
                                    font = list(size = 16)))) |>
      on_click(ns("lolli_clic"), "customdata")
  })
  observeEvent(input$lolli_clic, {
    e <- ev_k()[id == input$lolli_clic]
    if (nrow(e)) { poner_rango(e$inicio - 30, e$fin + 30); nav_select("tabs", "Time series") }
  })
  output$tabla <- DT::renderDT({
    e <- ev_rango(); k <- input$kind
    x <- e[, .(Event = id, Start = inicio, Peak = pico, End = fin, `Duration (days)` = duracion,
               `Max. int. (°C)` = round(imax, 2), `Mean int. (°C)` = round(imean, 2), `Cum. int. (°C·day)` = round(icum, 1),
               Category = sprintf("<span class='smx-cat' style='background:%s;color:%s'>%s</span>", CAT_COL[[k]][cat],
                                  ifelse(cat >= 3, "#FFFFFF", "#06121A"), CAT_LAB[cat]))]
    DT::datatable(x, escape = FALSE, rownames = FALSE, selection = "single", class = "compact hover",
                  options = list(pageLength = 12, order = list(list(1, "desc")), dom = "ftip"))
  })
  observeEvent(input$tabla_rows_selected, {
    e <- ev_rango()[input$tabla_rows_selected]
    if (nrow(e)) { poner_rango(e$inicio - 30, e$fin + 30); nav_select("tabs", "Time series") }
  })
  anual <- reactive({
    l <- L(); k <- input$kind; u <- H()$u
    a <- as.data.table(lapply(names(PROPS), function(p) l$ann[[k]][[p]][, u])); setnames(a, names(PROPS))
    inz <- if (input$zona == "Todas") l$zona != "" else l$zona == input$zona
    cm <- matrix(l$catmax[[k]], ncol = length(l$year))[as.vector(inz), , drop = FALSE]
    cm <- cm[rowSums(is.na(cm)) == 0, , drop = FALSE]
    f <- sapply(1:4, function(c) colMeans(cm == c) * 100)
    cbind(data.table(year = l$year), a, setnames(as.data.table(f), sprintf("area_cat%d", 1:4)))
  })
  output$anual <- renderPlotly({
    a <- anual(); k <- input$kind; ya <- suppressWarnings(as.integer(input$anio_map)); col <- KIND_COL[[k]]
    ps <- lapply(names(PROPS), function(p) {
      v <- a[[p]]; tr <- tendencia(a$year, v); sel <- !is.na(ya) & a$year == ya
      q <- plot_ly(x = a$year) |>
        add_trace(y = v, type = "scatter", mode = "lines+markers", line = list(color = col, width = 1.6), marker = list(color = col, size = 7),
                  showlegend = FALSE, hovertemplate = paste0("%{x}: %{y:.2f} ", UNID[[p]], "<extra></extra>"))
      if (any(sel)) q <- add_markers(q, x = a$year[sel], y = v[sel], marker = list(color = "#FFFFFF", size = 12, line = list(color = col, width = 2)),
                                     hoverinfo = "skip", showlegend = FALSE)
      if (!is.null(tr)) q <- add_lines(q, y = tr$fit, line = list(color = INK, width = 1.2, dash = "dash"), hoverinfo = "skip", showlegend = FALSE)
      lab <- sprintf("<b>%s</b> (%s)%s", PROPS[[p]], UNID[[p]], if (is.null(tr)) "" else
        sprintf("<br><span style='font-size:14px;color:%s'>trend %+.2f ± %.2f / decade%s</span>", MUTED, tr$b, tr$ci, if (tr$p < 0.05) " *" else ""))
      layout(q, annotations = list(list(text = lab, x = 0, y = 1.02, xref = "paper", yref = "paper", xanchor = "left",
                                        yanchor = "bottom", showarrow = FALSE, align = "left", font = list(size = 16, color = INK))))
    })
    sev <- plot_ly(x = a$year)
    for (c in 1:4) sev <- add_trace(sev, y = a[[sprintf("area_cat%d", c)]], type = "bar", marker = list(color = CAT_COL[[k]][c]),
                                    name = CAT_LAB[c], hovertemplate = paste0(CAT_LAB[c], ": %{y:.1f} %<extra>%{x}</extra>"))
    sev <- layout(sev, barmode = "stack", annotations = list(list(text = "<b>Area by maximum category</b> (% of the zone)", x = 0, y = 1.02,
      xref = "paper", yref = "paper", xanchor = "left", yanchor = "bottom", showarrow = FALSE, font = list(size = 16, color = INK))))
    s <- subplot(c(ps, list(sev)), nrows = 2, shareX = FALSE, margin = c(0.045, 0.045, 0.1, 0.08))
    ax <- c(AX, list(dtick = 5)); lay <- list()
    for (i in 1:6) { lay[[if (i == 1) "xaxis" else paste0("xaxis", i)]] <- ax; lay[[if (i == 1) "yaxis" else paste0("yaxis", i)]] <- AX }
    do.call(dark, c(list(s), lay, list(barmode = "stack", bargap = 0.1, margin = list(t = 50, b = 50, l = 55, r = 10),
      legend = list(orientation = "h", x = 1, xanchor = "right", y = -0.08, yanchor = "top", font = list(size = 15), bgcolor = "rgba(0,0,0,0)")))) |>
      on_click(ns("anual_clic"), "x")
  })
  observeEvent(input$anual_clic, {                                            # click a year = that year (again = all)
    y <- as.integer(round(as.numeric(input$anual_clic)))
    if (length(y) && !is.na(y)) {
      if (identical(input$anio_map, as.character(y))) {
        updateSelectInput(session, "anio_map", selected = "todo"); poner_rango(as.Date("1993-01-01"), as.Date("2022-12-31"))
      } else {
        updateSelectInput(session, "anio_map", selected = as.character(y))
        poner_rango(as.Date(sprintf("%d-01-01", y)), as.Date(sprintf("%d-12-31", y)))
      }
    }
  })
  observeEvent(input$anio_map, {
    if (input$anio_map != "todo") { y <- as.integer(input$anio_map); poner_rango(as.Date(sprintf("%d-01-01", y)), as.Date(sprintf("%d-12-31", y))) }
  }, ignoreInit = TRUE)

  nom <- function(s) sprintf("SubMarineX_OE1_%s_%s_%s_%s.csv", input$kind, input$zona, input$nivel, s)
  output$dl_ev <- downloadHandler(function() nom("events"), function(f) fwrite(copy(ev_k())[, cat := CAT_LAB[cat]][
    , .(event = id, start = inicio, peak = pico, end = fin, duration_days = duracion, imax, imean, icum, category = cat)], f))
  output$dl_serie <- downloadHandler(function() nom("daily_series"), function(f)
    fwrite(H()$d[, .(date = t, temperature = x, climatology = S, threshold_p90 = p90, threshold_p10 = p10, in_MHW = en_MHW, in_MCS = en_MCS)], f))
  output$dl_anual <- downloadHandler(function() nom("annual"), function(f) fwrite(anual(), f))
})
