# =============================================================================
# SubMarineX · shared settings for the four tabs of the app (loaded automatically by Shiny before app.R)
#
# Data are read from the repository (SMX_ROOT, default "../..", i.e. the app run from 06_App/SubMarineX) or, in the
# published app, from the data/ folder that deploy_SubMarineX.R fills with the same files.
# =============================================================================
suppressPackageStartupMessages({
  library(shiny); library(bslib); library(data.table); library(leaflet); library(plotly)
  library(ggplot2); library(patchwork); library(ncdf4)
  loadNamespace("R.utils")  # needed by data.table::fread() to read .csv.gz (not detected automatically by rsconnect)
})
for (p in c("sf", "terra", "DT")) if (!requireNamespace(p, quietly = TRUE)) stop("Install the package ", p, call. = FALSE)
sf::sf_use_s2(FALSE)

REPO_URL <- "https://github.com/cvportillac/SubMarineX"
DEV <- list(name = "Cristiam Victoriano Portilla-Cabrera", email = "cvportillac@unal.edu.co",
            dept = "Departamento de Ciencias de la Computación y de la Decisión",
            inst = "Facultad de Minas, Universidad Nacional de Colombia, Sede Medellín",
            addr = "Avenida 80 #65-223, Medellín, 050034, Antioquia, Colombia")

ROOT <- Sys.getenv("SMX_ROOT", "../..")
DATA <- "data"
# file in data/ (published app) if present, otherwise its place in the repository
smx_file <- function(repo_rel) { f <- file.path(DATA, basename(repo_rel)); if (file.exists(f)) f else file.path(ROOT, repo_rel) }
smx_dir  <- function(repo_rel) { d <- file.path(DATA, basename(repo_rel)); if (dir.exists(d)) d else file.path(ROOT, repo_rel) }

EEZ_FILE <- smx_file("03_Data/03_EEZ/eez_southeast_pacific.gpkg")
FIG_DIR  <- "05_Results/07_Figures"

# ------------------------------------------------------------------ constants --
ZONE_KEYS <- c("Colombia", "Ecuador", "Peru", "Chile")
ZONE_LAB  <- c(Colombia = "Colombia", Ecuador = "Ecuador", Peru = "Peru", Chile = "Chile", Todas = "All")
COL_ZONE  <- c(Colombia = "#2ECC9A", Ecuador = "#F2B33D", Peru = "#E58FC4", Chile = "#4DA3FF")   # manuscript hues, brightened for the dark theme
KIND_COL  <- c(MHW = "#E8553E", MCS = "#3D8BFD")
KIND_LAB  <- c(MHW = "Marine heatwaves (MHW)", MCS = "Marine cold spells (MCS)")
COL_CLS   <- c(Surface = "#C0392B", Mixed = "#F0A35E", Subsurface = "#2C5D8F")
TILES <- "https://server.arcgisonline.com/ArcGIS/rest/services/Canvas/World_Dark_Gray_Base/MapServer/tile/{z}/{y}/{x}"
TILES_ATTR <- "Esri, HERE, Garmin, © OpenStreetMap contributors"

BG <- "#0B1116"; PANEL <- "#121B22"; PLOT_BG <- "#0E161C"; INK <- "#E6EDF0"; MUTED <- "#8A9BA6"; LINE <- "#22313A"; ACCENT <- "#1FB5C9"
AX <- list(automargin = TRUE, gridcolor = LINE, zerolinecolor = "#3A4A55", linecolor = LINE, tickfont = list(color = MUTED, size = 16),
           titlefont = list(color = INK, size = 18))
ZTICKS <- c(0.5, 1, 2, 5, 10, 20, 50, 100, 200, 500, 1000)
YDEPTH <- c(AX, list(title = "Depth (m)", type = "log", autorange = "reversed", tickvals = ZTICKS, ticktext = ZTICKS))
dark <- function(p, ...) layout(p, paper_bgcolor = PANEL, plot_bgcolor = PLOT_BG, font = list(color = INK, size = 16),
                                 hoverlabel = list(bgcolor = PANEL, font = list(color = INK, size = 15)), ...) |>
  config(displaylogo = FALSE, modeBarButtonsToRemove = c("lasso2d", "select2d"),
         toImageButtonOptions = list(format = "png", scale = 3))
zlab <- function(z) ifelse(z < 10, sprintf("%.1f m", z), sprintf("%.0f m", z))
depth_of <- function(tag) as.numeric(sub("^z[0-9]+_([0-9.]+)m.*$", "\\1", tag))

# ------------------------------------------------------- EEZ polygons (shared) --
zone_from_text <- function(x) {
  x <- tolower(iconv(as.character(x), to = "ASCII//TRANSLIT"))
  fcase(grepl("colomb", x), "Colombia", grepl("ecuad|galap", x), "Ecuador", grepl("peru", x), "Peru",
        grepl("chile|easter|pascua|juan fern|san felix|desventurad", x), "Chile", default = NA_character_)
}
read_zones <- function(path) {
  if (!file.exists(path)) stop("EEZ polygons not found: ", normalizePath(path, mustWork = FALSE), call. = FALSE)
  parts <- lapply(sf::st_layers(path)$name, function(l) {
    e <- sf::st_transform(sf::st_read(path, layer = l, quiet = TRUE), 4326)
    att <- sf::st_drop_geometry(e)
    cols <- names(att)[vapply(att, function(v) is.character(v) || is.factor(v), logical(1))]
    hits <- vapply(cols, function(cn) sum(!is.na(zone_from_text(att[[cn]]))), numeric(1))
    z <- if (length(hits) && max(hits) > 0) zone_from_text(att[[cols[which.max(hits)]]]) else rep(zone_from_text(l), nrow(e))
    sf::st_sf(zone = z, geometry = sf::st_geometry(e))
  })
  z <- do.call(rbind, parts); z <- z[!is.na(z$zone), ]
  if (!nrow(z)) stop("Colombia, Ecuador, Peru and Chile not found in the EEZ file.", call. = FALSE)
  sf::st_make_valid(z)
}
ZONES_SF <- read_zones(EEZ_FILE)                                              # full geometry (validation build)
ZONES_SIMPLE <- suppressWarnings(sf::st_simplify(ZONES_SF, dTolerance = 0.02)) # for drawing
ZONES_SIMPLE$id <- paste0("z", ZONES_SIMPLE$zone, "_", seq_len(nrow(ZONES_SIMPLE)))

# ------------------------------------------------------------ UI helpers --
grp <- function(cls, color, ...) tags$div(class = paste("smx-grp", cls), style = sprintf("--g:%s", color), ...)
kind_input <- function(id) grp("smx-kind", MUTED, radioButtons(id, "Event type", c(MHW = "MHW", MCS = "MCS"), "MHW", inline = TRUE))
zone_input <- function(id, all = FALSE, selected = if (all) "Todas" else "Chile") {
  ch <- if (all) c(ZONE_KEYS, "Todas") else ZONE_KEYS
  grp("smx-pill", ACCENT, radioButtons(id, "Exclusive Economic Zone", setNames(ch, ZONE_LAB[ch]), selected, inline = TRUE))
}
# map layers are sent only once the map exists in the browser: a tab that is hidden at start-up has no map yet, and
# leafletProxy messages sent before that are lost (the reason why OE1 showed an empty map)
map_ready <- function(input, id = "map") {
  ready <- reactiveVal(FALSE)
  observeEvent(input[[paste0(id, "_zoom")]], ready(TRUE), once = TRUE)
  ready
}
hint <- function(...) tags$span(class = "smx-hint", ...)
about <- function(...) accordion(open = FALSE, class = "mt-2", accordion_panel("How it is computed", tags$div(class = "smx-method", ...)))
download_csv <- function(id, label) downloadButton(id, label, class = "btn-sm btn-outline-secondary w-100 mb-2")
