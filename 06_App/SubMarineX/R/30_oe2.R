# =============================================================================
# SubMarineX · Tab 3 · OE2: trends and relation with ENSO
#   Trend profiles  Sen slope of annual event days (days per year per decade), 1993-2022, Mann-Kendall with the
#                   Hamed & Rao (1998) correction; filled = p < 0.05; all four EEZs, the selected one highlighted
#   EN4 check       zone-mean temperature trend of GLORYS12V1 and EN4.2.2 (°C per decade, 95 % CI with n_eff);
#                   shaded where they differ beyond 1.96 sqrt(se_G^2 + se_E^2) or EN4 has no data
#   ENSO            correlation of the monthly event-area fraction with relative Niño 1+2 at lags 0-12 months
#                   (index leading), seasonal cycle and trend removed, Bretherton et al. (1999) n_eff,
#                   Benjamini-Hochberg FDR over all tests (dots: q < 0.05)
# Inputs  05_Results/07_Figures/Fig04_OE2_Trends_ENSO_data_{trends,en4,enso}.csv (02_Scripts/07_Figures/Fig04_OE2_Trends_ENSO.R)
# =============================================================================
OE2_TR  <- fread(smx_file(file.path(FIG_DIR, "Fig04_OE2_Trends_ENSO_data_trends.csv")))
OE2_EN4 <- fread(smx_file(file.path(FIG_DIR, "Fig04_OE2_Trends_ENSO_data_en4.csv")))
OE2_ENS <- fread(smx_file(file.path(FIG_DIR, "Fig04_OE2_Trends_ENSO_data_enso.csv")))[, .(kind, zone, depth, lag, r, p, q)]
EN4_COL <- c(GLORYS = "#E6EDF0", EN4 = "#F08A3C")

oe2_method <- about(tags$ul(
  tags$li(tags$b("Trend"), ": Sen slope of the annual number of event days in each EEZ and level, 1993–2022, in days per year per decade; Mann-Kendall test with the Hamed & Rao (1998) correction for autocorrelation. Filled markers: p < 0.05."),
  tags$li(tags$b("EN4 check"), ": zone-mean temperature trend of GLORYS12V1 and of the EN4.2.2 objective analysis (OLS of monthly anomalies, 95 % CI with n_eff = n(1 − r1)/(1 + r1)). Grey bands: depths where both differ beyond 1.96 √(se²_G + se²_E) (dark) or EN4 has no data (light); trends there are not supported by in situ observations."),
  tags$li(tags$b("ENSO"), ": correlation of the monthly fraction of the EEZ area in event with the relative Niño 1+2 index (NOAA CPC), index leading by 0–12 months; seasonal cycle and trend removed; Bretherton et al. (1999) effective sample size; Benjamini–Hochberg FDR over all 3744 tests. Dots: q < 0.05.")))

oe2UI <- function(id) {
  ns <- NS(id)
  layout_sidebar(
    sidebar = sidebar(width = 380, open = "desktop",
      kind_input(ns("kind")), zone_input(ns("zone")),
      grp("", "#5B3E96", sliderInput(ns("lag"), "ENSO lag (months, Niño 1+2 leading)", 0, 12, 0, step = 1, ticks = FALSE)),
      accordion(open = FALSE, accordion_panel("Download", icon = icon("download"),
        download_csv(ns("dl_tr"), "Trends (CSV)"), download_csv(ns("dl_en4"), "GLORYS vs EN4 (CSV)"), download_csv(ns("dl_enso"), "ENSO correlations (CSV)"))),
      oe2_method),
    tags$p(class = "smx-lead", "Specific objective 2 · long-term trends of MHW and MCS by depth, whether they are supported by independent ",
           "in situ analyses, and their relation with ENSO."),
    layout_columns(col_widths = c(6, 6), fill = FALSE,
      card(card_header(uiOutput(ns("tr_title"), inline = TRUE)), card_body(padding = 6, fillable = FALSE, plotlyOutput(ns("trend"), height = "680px"))),
      card(card_header(uiOutput(ns("en4_title"), inline = TRUE)), card_body(padding = 6, fillable = FALSE, plotlyOutput(ns("en4"), height = "680px")))),
    layout_columns(col_widths = c(7, 5), fill = FALSE,
      card(card_header(uiOutput(ns("enso_title"), inline = TRUE)), card_body(padding = 6, fillable = FALSE, plotlyOutput(ns("enso"), height = "680px"))),
      card(card_header(uiOutput(ns("lag_title"), inline = TRUE)), card_body(padding = 6, fillable = FALSE, plotlyOutput(ns("lagprof"), height = "680px")))))
}

oe2Server <- function(id) moduleServer(id, function(input, output, session) {
  ns <- session$ns
  bad_bands <- function(z) {                                    # depth bands where the GLORYS trend is not supported
    d <- OE2_EN4[zone == z][order(depth)]
    if (!nrow(d)) return(list())
    lz <- log10(d$depth); n <- length(lz)
    ed <- 10^c(lz[1] - (lz[2] - lz[1]) / 2, (lz[-1] + lz[-n]) / 2, lz[n] + (lz[n] - lz[n - 1]) / 2)
    lapply(which(d$support != "Supported"), function(i) list(type = "rect", xref = "paper", x0 = 0, x1 = 1, y0 = ed[i], y1 = ed[i + 1],
      fillcolor = if (d$support[i] == "No EN4 reference") "#17222A" else "#26343E", line = list(width = 0), layer = "below"))
  }
  output$tr_title <- renderUI(tags$span(sprintf("Trend in %s days by depth", input$kind), hint(" · Sen slope, 1993–2022 · filled: p < 0.05")))
  output$trend <- renderPlotly({
    k <- input$kind; sel <- input$zone
    p <- plot_ly()
    for (z in c(setdiff(ZONE_KEYS, sel), sel)) {
      d <- OE2_TR[kind == k & zone == z][order(depth)]; on <- z == sel
      p <- p |>
        add_trace(x = d$b, y = d$depth, type = "scatter", mode = "lines", name = ZONE_LAB[[z]], legendgroup = z,
                  line = list(color = COL_ZONE[[z]], width = if (on) 2.6 else 1.1), opacity = if (on) 1 else 0.45, hoverinfo = "skip") |>
        add_trace(x = d$b, y = d$depth, type = "scatter", mode = "markers", legendgroup = z, showlegend = FALSE, opacity = if (on) 1 else 0.45,
                  marker = list(size = if (on) 11 else 7, color = ifelse(d$p < 0.05, COL_ZONE[[z]], PLOT_BG), line = list(color = COL_ZONE[[z]], width = 1.2)),
                  text = sprintf("<b>%s</b> · %s<br>%+.1f days/yr per decade · p = %.3f", ZONE_LAB[[z]], zlab(d$depth), d$b, d$p), hoverinfo = "text")
    }
    dark(p, shapes = c(bad_bands(sel), list(list(type = "line", x0 = 0, x1 = 0, yref = "paper", y0 = 0, y1 = 1, line = list(color = "#3A4A55", width = 1)))),
          xaxis = c(AX, list(title = "Trend (days per year per decade)")), yaxis = YDEPTH,
          legend = list(orientation = "h", x = 0, y = 1.04, yanchor = "bottom", font = list(size = 15)), margin = list(t = 50, l = 75, b = 75))
  })
  output$en4_title <- renderUI(tags$span(sprintf("Temperature trend · %s", ZONE_LAB[[input$zone]]), hint(" · GLORYS12V1 vs EN4.2.2, 95 % CI")))
  output$en4 <- renderPlotly({
    d <- OE2_EN4[zone == input$zone][order(depth)]
    p <- plot_ly()
    for (s in c("EN4", "GLORYS")) {
      b <- if (s == "GLORYS") d$trend_glorys else d$trend_en4; se <- if (s == "GLORYS") d$se_glorys else d$se_en4
      ok <- is.finite(b)
      p <- p |>
        add_trace(x = c(b[ok] - 1.96 * se[ok], rev(b[ok] + 1.96 * se[ok])), y = c(d$depth[ok], rev(d$depth[ok])), type = "scatter", mode = "lines",
                  fill = "toself", fillcolor = paste0(EN4_COL[[s]], "26"), line = list(width = 0), hoverinfo = "skip", showlegend = FALSE) |>
        add_trace(x = b[ok], y = d$depth[ok], type = "scatter", mode = "lines+markers", name = if (s == "GLORYS") "GLORYS12V1" else "EN4.2.2",
                  line = list(color = EN4_COL[[s]], width = 2), marker = list(color = EN4_COL[[s]], size = 5),
                  text = sprintf("%s · %+.3f ± %.3f °C per decade<br>%s", zlab(d$depth[ok]), b[ok], 1.96 * se[ok], d$support[ok]), hoverinfo = "text")
    }
    dark(p, shapes = c(bad_bands(input$zone), list(list(type = "line", x0 = 0, x1 = 0, yref = "paper", y0 = 0, y1 = 1, line = list(color = "#3A4A55", width = 1)))),
          xaxis = c(AX, list(title = "Trend (°C per decade)")), yaxis = YDEPTH,
          legend = list(orientation = "h", x = 0, y = 1.04, yanchor = "bottom", font = list(size = 15)), margin = list(t = 50, l = 75, b = 75),
          annotations = list(list(x = 1, y = 0, xref = "paper", yref = "paper", xanchor = "right", yanchor = "bottom", showarrow = FALSE,
                                  font = list(size = 14, color = MUTED), text = "Dark band: GLORYS differs from EN4 · light: no EN4 data")))
  })
  output$enso_title <- renderUI(tags$span(sprintf("Correlation of the %s area with Niño 1+2 · %s", input$kind, ZONE_LAB[[input$zone]]),
                                          hint(" · lag × depth · dots: q < 0.05 · click to choose the lag")))
  output$enso <- renderPlotly({
    d <- OE2_ENS[kind == input$kind & zone == input$zone]; validate(need(nrow(d) > 0, "No data."))
    M <- dcast(d, depth ~ lag, value.var = "r")
    s <- d[q < 0.05]
    plot_ly() |>
      add_heatmap(x = 0:12, y = log10(M$depth), z = as.matrix(M[, -1]), colorscale = list(c(0, "#3D8BFD"), c(0.5, "#121B22"), c(1, "#E8553E")),
                  zmin = -0.85, zmax = 0.85, colorbar = list(title = "r", len = 0.8), text = matrix(zlab(M$depth), nrow(M), 13), hovertemplate = "lag %{x} months · %{text}<br>r = %{z:.2f}<extra></extra>") |>
      add_markers(x = s$lag, y = log10(s$depth), marker = list(color = "#FFFFFF", size = 5.5), hoverinfo = "skip", showlegend = FALSE) |>
      dark(xaxis = c(AX, list(title = "Lag (months, Niño 1+2 leading)", dtick = 1)), margin = list(t = 20, l = 75, b = 75),
            yaxis = c(AX, list(title = "Depth (m)", autorange = "reversed", tickvals = log10(ZTICKS), ticktext = ZTICKS)),
            shapes = list(list(type = "rect", x0 = input$lag - 0.5, x1 = input$lag + 0.5, yref = "paper", y0 = 0, y1 = 1,
                               line = list(color = "#FFFFFF", width = 1.5), fillcolor = "rgba(0,0,0,0)"))) |>
      on_click(ns("enso_clic"), "x")
  })
  observeEvent(input$enso_clic, updateSliderInput(session, "lag", value = as.integer(round(as.numeric(input$enso_clic)))))
  output$lag_title <- renderUI(tags$span(sprintf("Correlation at lag %d · all EEZs", input$lag), hint(" · filled: q < 0.05")))
  output$lagprof <- renderPlotly({
    k <- input$kind; sel <- input$zone; p <- plot_ly()
    for (z in c(setdiff(ZONE_KEYS, sel), sel)) {
      d <- OE2_ENS[kind == k & zone == z & lag == input$lag][order(depth)]; on <- z == sel
      p <- add_trace(p, x = d$r, y = d$depth, type = "scatter", mode = "lines+markers", name = ZONE_LAB[[z]], opacity = if (on) 1 else 0.45,
                     line = list(color = COL_ZONE[[z]], width = if (on) 2.6 else 1.1),
                     marker = list(size = if (on) 11 else 7, color = ifelse(d$q < 0.05, COL_ZONE[[z]], PLOT_BG), line = list(color = COL_ZONE[[z]], width = 1.2)),
                     text = sprintf("<b>%s</b> · %s<br>r = %.2f · q = %.3f", ZONE_LAB[[z]], zlab(d$depth), d$r, d$q), hoverinfo = "text")
    }
    dark(p, shapes = list(list(type = "line", x0 = 0, x1 = 0, yref = "paper", y0 = 0, y1 = 1, line = list(color = "#3A4A55", width = 1))),
          xaxis = c(AX, list(title = "r", range = c(-0.85, 0.85))), yaxis = YDEPTH,
          legend = list(orientation = "h", x = 0, y = 1.04, yanchor = "bottom", font = list(size = 15)), margin = list(t = 50, l = 75, b = 75))
  })
  output$dl_tr   <- downloadHandler(function() "SubMarineX_OE2_trends.csv", function(f) fwrite(OE2_TR, f))
  output$dl_en4  <- downloadHandler(function() "SubMarineX_OE2_GLORYS_vs_EN4.csv", function(f) fwrite(OE2_EN4, f))
  output$dl_enso <- downloadHandler(function() "SubMarineX_OE2_ENSO_correlations.csv", function(f) fwrite(OE2_ENS, f))
})
