# =============================================================================
# SubMarineX: Subsurface Marine Extremes Explorer
# Interactive companion of the article «Beneath the surface: marine heatwaves and cold spells in the upper 1000 m of the
# Southeast Pacific exclusive economic zones» (GLORYS12V1 thetao, 1/12°, 36 levels 0.5-1062 m, 1993-2022).
#
# Tabs, in the order of the article:  Validation · OE1 Characterization · OE2 Trends and ENSO · OE3 Vertical coherence
# Each tab lives in R/ (loaded automatically by Shiny): 00_global.R (paths, palette, EEZs), 10_validation.R, 20_oe1.R,
# 30_oe2.R, 40_oe3.R. All data are files of the repository (see the header of each tab).
#
# Logo and favicon: www/ (made by assets/logo/make_logo.py)
# Run locally (from the repository root):  shiny::runApp("06_App/SubMarineX")
# Publish:                                 source("06_App/SubMarineX/deploy_SubMarineX.R")
# Packages: shiny, bslib, data.table, leaflet, plotly, ggplot2, patchwork, ncdf4, sf, terra, DT (+ spdep only to rebuild
#           the validation cache)
# =============================================================================
CSS <- paste0("
html { font-size:17px; }
body, .bslib-page-navbar { background:", BG, " !important; color:", INK, "; }
.navbar { background:linear-gradient(90deg,#0B1116 0%,#13222B 100%) !important; border-bottom:1px solid ", LINE, "; }
.navbar .nav-link { font-weight:600; font-size:1.02rem; color:", MUTED, " !important; padding-left:.9rem !important; padding-right:.9rem !important; }
.navbar .nav-link:hover { color:#FFFFFF !important; }
.navbar .nav-link.active { color:#FFFFFF !important; box-shadow:inset 0 -2px 0 ", ACCENT, "; }
.smx-brand { font-weight:800; color:#FFFFFF; letter-spacing:.01em; font-size:1.75rem; display:flex; align-items:center; padding-right:2.2rem; margin-right:1.6rem; border-right:1px solid ", LINE, "; }
.smx-x { background:linear-gradient(135deg,#FFC866 0%,#FF6900 30%,#E8553E 49.5%,#3D8BFD 50.5%,#5BC8F5 100%); -webkit-background-clip:text; background-clip:text; color:transparent; }
.smx-brand small { font-weight:400; color:", MUTED, "; margin-left:14px; font-size:.95rem; }
.navbar { min-height:78px; } .navbar-nav { flex-wrap:nowrap; }
@media (max-width:1780px) { .smx-sub-reg { display:none; } }
@media (max-width:1400px) { .smx-sub { display:none; } }
@media (max-width:1400px) { .navbar .nav-link { font-size:.92rem; padding-left:.55rem !important; padding-right:.55rem !important; } }
.bslib-sidebar-layout { border:none !important; background:", BG, " !important; }
.bslib-sidebar-layout > .sidebar { background:", PANEL, " !important; border-right:1px solid ", LINE, " !important; color:", INK, "; }
.bslib-sidebar-layout > .main { background:", BG, "; }
.bslib-sidebar-layout > .collapse-toggle { color:", MUTED, "; }
.smx-lead { color:", MUTED, "; font-size:1.05rem; margin:2px 4px 14px; }
.smx-grp { margin-bottom:18px; }
.smx-grp .control-label { display:flex; align-items:center; gap:7px; font-size:.82rem; font-weight:700; text-transform:uppercase;
                          letter-spacing:.08em; color:", MUTED, "; margin-bottom:7px; }
.smx-grp .control-label::before { content:''; width:9px; height:9px; border-radius:3px; background:var(--g); box-shadow:0 0 8px var(--g); }
.smx-grp input[type=radio] { display:none; }
.smx-grp .radio-inline, .smx-grp .radio { padding:0; margin:0 !important; }
.smx-grp label span { display:block; cursor:pointer; transition:all .12s; font-size:.98rem; }
.smx-pill .shiny-options-group { display:flex; flex-wrap:wrap; gap:6px; }
.smx-pill label span { padding:6px 14px; border-radius:999px; border:1px solid ", LINE, "; background:#16222A; color:", INK, "; }
.smx-pill label span:hover { border-color:var(--g); color:var(--g); }
.smx-pill input:checked + span { background:var(--g); border-color:var(--g); color:#06121A; font-weight:600; }
.smx-kind .shiny-options-group, .smx-src .shiny-options-group { display:grid; grid-template-columns:1fr 1fr; gap:6px; }
.smx-kind label span, .smx-src label span { text-align:center; padding:10px 0; font-size:1.02rem !important; border-radius:10px; border:1.5px solid ", LINE, "; background:#16222A; font-weight:700; letter-spacing:.04em; }
.smx-kind input[value=MHW] + span { color:", KIND_COL[["MHW"]], "; } .smx-kind input[value=MCS] + span { color:", KIND_COL[["MCS"]], "; }
.smx-kind input[value=MHW]:checked + span { background:", KIND_COL[["MHW"]], "; border-color:", KIND_COL[["MHW"]], "; color:#fff; box-shadow:0 0 14px ", KIND_COL[["MHW"]], "66; }
.smx-kind input[value=MCS]:checked + span { background:", KIND_COL[["MCS"]], "; border-color:", KIND_COL[["MCS"]], "; color:#fff; box-shadow:0 0 14px ", KIND_COL[["MCS"]], "66; }
.smx-src input[value=Argo] + span { color:#1FB5C9; } .smx-src input[value=CTD] + span { color:#F08A3C; }
.smx-src input[value=Argo]:checked + span { background:#1FB5C9; border-color:#1FB5C9; color:#06121A; box-shadow:0 0 14px #1FB5C966; }
.smx-src input[value=CTD]:checked + span { background:#F08A3C; border-color:#F08A3C; color:#06121A; box-shadow:0 0 14px #F08A3C66; }
.smx-capa .shiny-options-group { display:flex; flex-direction:column; gap:3px; border-left:3px solid ", ACCENT, "44; padding-left:8px; }
.smx-capa label { display:block; width:100%; }
.smx-capa label span { padding:7px 12px; border-radius:8px; color:", INK, "; font-variant-numeric:tabular-nums; }
", paste(sprintf(".smx-capa .radio:nth-child(%d) label span { background:%s; }", 1:6,
                 c("#16303D", "#153442", "#143847", "#133C4C", "#124051", "#114456")), collapse = "\n"), "
.smx-capa label span:hover { outline:1.5px solid ", ACCENT, "; }
.smx-capa input:checked + span { background:", ACCENT, " !important; color:#06121A; font-weight:700; box-shadow:0 0 12px ", ACCENT, "66; }
.form-select, .form-control, .selectize-input, .selectize-dropdown { font-size:.98rem !important; background-color:#16222A !important; color:", INK, " !important; border-color:", LINE, " !important; }
.selectize-input input { color:", INK, " !important; }
.selectize-dropdown .active { background:#22313A !important; color:#fff !important; }
.input-group-text, .input-group-addon { background:#16222A !important; color:", MUTED, " !important; border-color:", LINE, " !important; }
.irs--shiny .irs-bar { background:", ACCENT, "; border-color:", ACCENT, "; } .irs--shiny .irs-line { background:#22313A; border-color:#22313A; }
.irs--shiny .irs-single, .irs--shiny .irs-handle { background:", ACCENT, "; } .irs--shiny .irs-min, .irs--shiny .irs-max { background:#22313A; color:", MUTED, "; }
.card { background:", PANEL, " !important; border-radius:14px !important; border:1px solid ", LINE, " !important; box-shadow:0 2px 10px rgba(0,0,0,.35) !important; color:", INK, "; }
.card-header { background:", PANEL, " !important; border-bottom:1px solid ", LINE, " !important; font-weight:600; color:#FFFFFF; font-size:1.05rem; padding:.75rem 1rem; }
.card-body { background:", PANEL, "; }
.nav-tabs { border-bottom-color:", LINE, " !important; }
.nav-tabs .nav-link { color:", MUTED, " !important; border:none !important; font-weight:600; }
.nav-tabs .nav-link.active { color:#fff !important; background:transparent !important; border-bottom:2px solid ", ACCENT, " !important; }
.smx-tabhead { color:#fff; font-weight:600; font-size:1rem; margin-right:14px; }
.smx-hint { color:", MUTED, "; font-weight:400; font-size:.9rem; }
.smx-note { color:", MUTED, "; font-size:.9rem; padding:2px 6px 0; }
.accordion, .accordion-item, .accordion-button, .accordion-body { background:", PANEL, " !important; color:", INK, " !important; border-color:", LINE, " !important; }
.accordion-button { font-weight:600; font-size:1rem; } .accordion-button::after { filter:invert(1); }
.accordion-button:not(.collapsed) { box-shadow:inset 3px 0 0 ", ACCENT, " !important; }
.btn-outline-secondary, .btn-default { color:", INK, " !important; border-color:", LINE, " !important; background:#16222A !important; }
.btn-outline-secondary:hover, .btn-default:hover { border-color:", ACCENT, " !important; color:", ACCENT, " !important; }
.smx-method { font-size:.9rem; line-height:1.55; } .smx-method ul, .smx-method ol { padding-left:16px; margin:4px 0; } .smx-method b { color:#fff; }
.leaflet-container { border-radius:0 0 14px 14px; background:", BG, " !important; }
.info.legend { background:rgba(18,27,34,.92) !important; color:", INK, " !important; border-radius:10px; font-size:.92rem; line-height:1.5; padding:8px 12px; }
.info.legend i { width:20px; height:20px; margin-right:8px; }
.leaflet-tooltip { background:#121B22; color:", INK, "; border-color:", LINE, "; font-size:.92rem; }
.leaflet-control-attribution { background:rgba(11,17,22,.7) !important; color:", MUTED, " !important; } .leaflet-control-attribution a { color:", MUTED, " !important; }
table.dataTable, .dataTables_wrapper { color:", INK, " !important; font-size:.96rem; }
table.dataTable tbody tr { background:", PANEL, " !important; } table.dataTable tbody tr:hover { background:#1A2832 !important; }
table.dataTable thead th { color:#fff !important; border-bottom:1px solid ", LINE, " !important; }
table.dataTable td { border-top:1px solid ", LINE, " !important; }
.dataTables_wrapper .dataTables_info, .dataTables_wrapper .dataTables_filter, .dataTables_wrapper .dataTables_length, .dataTables_paginate { color:", MUTED, " !important; }
.dataTables_wrapper .paginate_button { color:", INK, " !important; } .dataTables_filter input { background:#16222A !important; color:", INK, " !important; border:1px solid ", LINE, " !important; }
.datepicker, .datepicker table { background:#16222A !important; color:", INK, " !important; }
.smx-cat { display:inline-block; padding:2px 9px; border-radius:6px; font-weight:600; font-size:.88rem; }
.smx-about { max-width:1180px; margin:10px auto; font-size:1.05rem; line-height:1.6; color:", INK, "; }
.smx-brand img { height:56px; width:56px; margin-right:14px; filter:drop-shadow(0 0 6px rgba(31,181,201,.35)); }
.smx-footer { border-top:1px solid ", LINE, "; margin-top:18px; padding:16px 24px 20px; color:", MUTED, "; font-size:.9rem; display:flex;
              flex-wrap:wrap; gap:6px 18px; align-items:center; justify-content:space-between; background:", BG, "; }
.smx-footer b { color:", INK, "; font-weight:600; } .smx-footer a { color:", ACCENT, "; text-decoration:none; }
.smx-footer img { height:34px; vertical-align:-10px; margin-right:10px; }
.smx-dev { display:flex; gap:18px; align-items:flex-start; background:", PANEL, "; border:1px solid ", LINE, "; border-radius:14px; padding:16px 18px; }
.smx-dev img { width:96px; height:96px; } .smx-dev p { margin:0 0 2px; } .smx-dev .smx-hint { font-size:.86rem; }
.smx-table { width:100%; border-collapse:collapse; margin:8px 0 6px; font-size:.95rem; }
.smx-table th { text-align:left; color:#fff; font-weight:700; border-bottom:2px solid ", ACCENT, "; padding:9px 12px; background:#16222A; }
.smx-table td { padding:9px 12px; border-bottom:1px solid ", LINE, "; vertical-align:top; }
.smx-table tr.smx-stage td { background:#0F1A21; color:", ACCENT, "; font-weight:700; font-size:.82rem; text-transform:uppercase; letter-spacing:.07em; padding:7px 12px; }
.smx-table a { color:", ACCENT, "; text-decoration:underline; font-weight:600; } .smx-table .smx-hint { display:block; margin-top:2px; }
.smx-refs { padding-left:1.2rem; } .smx-refs li { margin-bottom:7px; line-height:1.5; } .smx-refs a { color:", ACCENT, "; }
.smx-about h3 { color:#fff; } .smx-about h4 { margin-top:18px; font-weight:700; color:#fff; } .smx-about a { color:", ACCENT, "; }
")

ui <- page_navbar(
  title = tags$span(class = "smx-brand", tags$img(src = "submarinex_icon.svg", alt = ""), HTML("SubMarine<span class='smx-x'>X</span>"), tags$small(class = "smx-sub", "Subsurface Marine Extremes Explorer", tags$span(class = "smx-sub-reg", " · Southeast Pacific EEZs, 1993–2022"))),
  window_title = "SubMarineX · Subsurface Marine Extremes Explorer",
  theme = bs_theme(version = 5, primary = ACCENT, bg = BG, fg = INK, "navbar-bg" = BG, font_scale = 1.12,
                   base_font = font_collection("Inter", "system-ui", "-apple-system", "Segoe UI", "Roboto", "sans-serif")),
  fillable = FALSE, id = "main",
  header = tags$head(tags$style(HTML(CSS)), tags$link(rel = "icon", type = "image/png", href = "favicon.png"),
                     tags$link(rel = "apple-touch-icon", href = "apple-touch-icon.png"),
                     tags$meta(name = "author", content = DEV$name),
                     tags$meta(name = "description", content = "Marine heatwaves and cold spells in the upper 1000 m of the Southeast Pacific EEZs (GLORYS12V1, 1993-2022)")),
  footer = tags$div(class = "smx-footer",
    tags$span(tags$img(src = "submarinex_icon.svg", alt = ""), tags$b(HTML("SubMarine<span class='smx-x'>X</span>")), " · Developed by ", tags$b(DEV$name),
              paste0(" · ", DEV$dept, ", ", DEV$inst)),
    tags$span(tags$a(href = paste0("mailto:", DEV$email), DEV$email), " · ", tags$a(href = REPO_URL, target = "_blank", "GitHub"))),
  nav_panel("Validation", validationUI("val")),
  nav_panel("OE1 · Characterization", oe1UI("oe1")),
  nav_panel("OE2 · Trends and ENSO", oe2UI("oe2")),
  nav_panel("OE3 · Vertical coherence", oe3UI("oe3")),
  nav_spacer(),
  nav_panel("About", about_panel),
  nav_item(tags$a(icon("github"), href = REPO_URL, target = "_blank", title = "GitHub repository", class = "nav-link", style = "font-size:1.3rem;"))
)

server <- function(input, output, session) {
  validationServer("val"); oe1Server("oe1"); oe2Server("oe2"); oe3Server("oe3")
}

shinyApp(ui, server)
