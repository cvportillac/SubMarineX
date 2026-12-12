# =============================================================================
# SubMarineX · Tab 4 · OE3: vertical coherence
#   Classes      share of the events of each level that are surface (the same pixel is in a surface event on all the
#                event's days), mixed (some days) or subsurface (none), relative to the surface level (0.494 m)
#   Null model   surface-connected share (surface + mixed) when the surface events are shifted by whole years
#                (25 circular shifts); p = (1 + #null >= observed) / 26; coherence depth = shallowest level with p >= 0.05
#   Excess       observed minus null mean, percentage points
# Inputs  05_Results/07_Figures/Fig05_OE3_VerticalCoherence_data.csv, Fig05_OE3_VerticalCoherence_depth.csv,
#         TableS1_OE3_Event_classes_all_levels.csv (02_Scripts/07_Figures)
# =============================================================================
OE3_D  <- fread(smx_file(file.path(FIG_DIR, "Fig05_OE3_VerticalCoherence_data.csv")))
OE3_CD <- fread(smx_file(file.path(FIG_DIR, "Fig05_OE3_VerticalCoherence_depth.csv")))
OE3_N  <- fread(smx_file(file.path(FIG_DIR, "TableS1_OE3_Event_classes_all_levels.csv")))[, .(kind, zone, dk = round(depth_m, 2), n_events)]
OE3_D  <- merge(OE3_D[, dk := round(depth, 2)], OE3_N, by = c("kind", "zone", "dk"), all.x = TRUE)[, dk := NULL]

oe3_method <- about(tags$ul(
  tags$li(tags$b("Classes"), " (adapted from Sun et al. 2023): for an event of D days at a level and pixel, with n_s days coinciding with an event of the same type at the surface level (0.494 m) of the same pixel: surface if n_s = D, mixed if 0 < n_s < D, subsurface if n_s = 0."),
  tags$li(tags$b("Null model"), ": the surface events are shifted by whole years (25 circular shifts of 3–27 years), which keeps their seasonality and persistence but breaks the coincidence in time. p = (1 + number of shifts with a surface-connected share ≥ the observed one) / 26; minimum p = 0.038."),
  tags$li(tags$b("Coherence depth"), ": shallowest level where the observed surface-connected share is not significantly above chance (p ≥ 0.05)."),
  tags$li(tags$b("Excess"), ": observed minus null-mean surface-connected share, in percentage points. Not comparable one-to-one with Sun et al. (2023), who classify 1° three-dimensional objects of ≥ 125 cells; here every 1/12° event is classified.")))

oe3UI <- function(id) {
  ns <- NS(id)
  layout_sidebar(
    sidebar = sidebar(width = 380, open = "desktop",
      kind_input(ns("kind")), zone_input(ns("zone")),
      accordion(open = FALSE, accordion_panel("Download", icon = icon("download"), download_csv(ns("dl"), "Classes and null model, 36 levels (CSV)"))),
      oe3_method),
    tags$p(class = "smx-lead", "Specific objective 3 · how far below the surface do MHW and MCS remain connected with surface events, ",
           "beyond what chance alone would produce?"),
    layout_columns(col_widths = c(6, 6), fill = FALSE,
      card(card_header(uiOutput(ns("cls_title"), inline = TRUE)), card_body(padding = 6, fillable = FALSE, plotlyOutput(ns("cls"), height = "680px"))),
      card(card_header(uiOutput(ns("ex_title"), inline = TRUE)), card_body(padding = 6, fillable = FALSE, plotlyOutput(ns("excess"), height = "680px")))),
    card(card_header(uiOutput(ns("tab_title"), inline = TRUE)), card_body(DT::DTOutput(ns("tab")))))
}

oe3Server <- function(id) moduleServer(id, function(input, output, session) {
  cd <- reactive(OE3_CD[kind == input$kind & zone == input$zone])
  cd_txt <- function(x) if (is.na(x$coherence_depth)) sprintf("> %.0f m", x$deepest_level) else zlab(x$coherence_depth)
  output$cls_title <- renderUI(tags$span(sprintf("Event classes by depth · %s · %s", input$kind, ZONE_LAB[[input$zone]]),
                                         hint(sprintf(" · coherence depth %s", cd_txt(cd())))))
  output$cls <- renderPlotly({
    d <- OE3_D[kind == input$kind & zone == input$zone][order(depth)]; x <- cd()
    x1 <- d$surface; x2 <- x1 + d$mixed; x3 <- pmin(x2 + d$subsurface, 100)
    band <- function(p, a, b, nm, col, txt) add_trace(p, x = c(a, rev(b)), y = c(d$depth, rev(d$depth)), type = "scatter", mode = "lines",
      fill = "toself", fillcolor = col, line = list(width = 0), name = nm, hoverinfo = "skip")
    p <- plot_ly() |>
      band(rep(0, nrow(d)), x1, "Surface", COL_CLS[["Surface"]]) |>
      band(x1, x2, "Mixed", COL_CLS[["Mixed"]]) |>
      band(x2, x3, "Subsurface", COL_CLS[["Subsurface"]]) |>
      add_trace(x = d$null_p95, y = d$depth, type = "scatter", mode = "lines", name = "Chance, 95th percentile (surface + mixed)",
                line = list(color = "#FFFFFF", width = 1.8, dash = "dash")) |>
      add_trace(x = rep(50, nrow(d)), y = d$depth, type = "scatter", mode = "markers", marker = list(opacity = 0), showlegend = FALSE,
                text = sprintf("<b>%s</b><br>Surface %.1f %% · mixed %.1f %% · subsurface %.1f %%<br>Surface-connected %.1f %% vs chance %.1f %% (p = %.3f)",
                               zlab(d$depth), d$surface, d$mixed, d$subsurface, d$obs, d$null_mean, d$p_value), hoverinfo = "text")
    sh <- list(); an <- list()
    if (!is.na(x$coherence_depth)) {
      sh <- list(list(type = "line", xref = "paper", x0 = 0, x1 = 1, y0 = x$coherence_depth, y1 = x$coherence_depth, line = list(color = "#FFD54F", width = 2.5)))
      an <- list(list(x = 0.98, xref = "paper", y = log10(x$coherence_depth), xanchor = "right", yanchor = "bottom", showarrow = FALSE,
                      text = sprintf("<b>%s</b>", zlab(x$coherence_depth)), font = list(color = "#FFD54F", size = 16)))
    }
    dark(p, xaxis = c(AX, list(title = "Events (%)", range = c(0, 100))), yaxis = c(YDEPTH, list(range = log10(c(1062.44, 0.494)), autorange = FALSE)),
          shapes = sh, annotations = an, hovermode = "y unified",
          legend = list(orientation = "h", x = 0, y = 1.04, yanchor = "bottom", font = list(size = 15)), margin = list(t = 130, l = 75, b = 80))
  })
  output$ex_title <- renderUI(tags$span(sprintf("Surface connection above chance · %s · all EEZs", input$kind), hint(" · filled: p < 0.05")))
  output$excess <- renderPlotly({
    k <- input$kind; sel <- input$zone; p <- plot_ly()
    for (z in c(setdiff(ZONE_KEYS, sel), sel)) {
      d <- OE3_D[kind == k & zone == z & depth > 0.5][order(depth)]; on <- z == sel
      p <- add_trace(p, x = d$index, y = d$depth, type = "scatter", mode = "lines+markers", name = ZONE_LAB[[z]], opacity = if (on) 1 else 0.45,
                     line = list(color = COL_ZONE[[z]], width = if (on) 2.6 else 1.1),
                     marker = list(size = if (on) 11 else 7, color = ifelse(d$p_value < 0.05, COL_ZONE[[z]], PLOT_BG), line = list(color = COL_ZONE[[z]], width = 1.2)),
                     text = sprintf("<b>%s</b> · %s<br>excess %+.1f pp · p = %.3f", ZONE_LAB[[z]], zlab(d$depth), d$index, d$p_value), hoverinfo = "text")
    }
    dark(p, shapes = list(list(type = "line", x0 = 0, x1 = 0, yref = "paper", y0 = 0, y1 = 1, line = list(color = "#3A4A55", width = 1))),
          xaxis = c(AX, list(title = "Excess over chance (percentage points)")), yaxis = YDEPTH,
          legend = list(orientation = "h", x = 0, y = 1.04, yanchor = "bottom", font = list(size = 15)), margin = list(t = 50, l = 75, b = 75))
  })
  tab_data <- reactive(OE3_D[kind == input$kind & zone == input$zone][order(depth)][, .(
    `Depth (m)` = round(depth, 1), Events = format(n_events, big.mark = ","), `Surface (%)` = round(surface, 1), `Mixed (%)` = round(mixed, 1),
    `Subsurface (%)` = round(subsurface, 1), `Surface-connected (%)` = round(obs, 1), `Chance, mean (%)` = round(null_mean, 1),
    `Chance, 95th pct (%)` = round(null_p95, 1), `Excess (pp)` = round(index, 1), p = round(p_value, 3))])
  output$tab_title <- renderUI(tags$span(sprintf("All 36 levels · %s · %s", input$kind, ZONE_LAB[[input$zone]]), hint(" · Table S1 of the article, extended")))
  output$tab <- DT::renderDT(DT::datatable(tab_data(), rownames = FALSE, class = "compact hover", selection = "none",
                                           options = list(pageLength = 12, dom = "tip", ordering = FALSE)))
  output$dl <- downloadHandler(function() "SubMarineX_OE3_vertical_coherence.csv", function(f) fwrite(OE3_D, f))
})
