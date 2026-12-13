# =============================================================================
# SubMarineX · About tab: project summary, data used (variable, unit, source with link), references of the methods,
# software credits, developer and citation.
# =============================================================================
lnk <- function(label, url) tags$a(href = url, target = "_blank", rel = "noopener", label)
doi <- function(d) tags$a(href = paste0("https://doi.org/", d), target = "_blank", rel = "noopener", paste0("doi:", d))

# ------------------------------------------------------------------ data used --
# stage, variable, unit, source acronym, link to the main consultation page, product / note
DATA_USED <- list(
  list(stage = "Study area"),
  list("Exclusive Economic Zone boundaries (Colombia, Ecuador, Peru, Chile)", "polygons",
       "VLIZ", "https://www.marineregions.org/eez.php", "Marine Regions, Maritime Boundaries Geodatabase v12"),
  list("Bathymetry (study-area map)", "m", "NOAA NCEI", "https://www.ncei.noaa.gov/products/etopo-global-relief-model", "ETOPO 2022 Global Relief Model"),
  list(stage = "Reanalysis: detection of MHW and MCS"),
  list("Sea water potential temperature (thetao), daily, 1/12°, 36 levels 0.494–1062.44 m, 1993–2022", "°C",
       "CMEMS", "https://data.marine.copernicus.eu/product/GLOBAL_MULTIYEAR_PHY_001_030/description", "GLORYS12V1, GLOBAL_MULTIYEAR_PHY_001_030"),
  list(stage = "Validation"),
  list("In situ temperature profiles, Argo floats and CTD casts, 1993–2022", "°C",
       "CMEMS", "https://data.marine.copernicus.eu/product/INSITU_GLO_PHY_TS_DISCRETE_MY_013_001/description", "CORA (EasyCORA), INSITU_GLO_PHY_TS_DISCRETE_MY_013_001"),
  list("Practical salinity and pressure of the same profiles", "PSS-78, dbar",
       "CMEMS", "https://data.marine.copernicus.eu/product/INSITU_GLO_PHY_TS_DISCRETE_MY_013_001/description", "used only to convert to potential temperature"),
  list("Potential temperature of the profiles (referenced to 0 dbar)", "°C", "TEOS-10", "https://www.teos-10.org/", "Gibbs SeaWater (GSW) toolbox"),
  list(stage = "OE1 · Characterization (derived in this study)"),
  list("Frequency · event days · duration", "events/yr · days/yr · days", "heatwave3", "https://github.com/robwschlegel/heatwave3", "Hobday et al. (2016)"),
  list("Mean and maximum intensity", "°C", "heatwave3", "https://github.com/robwschlegel/heatwave3", "Hobday et al. (2016)"),
  list("Category (I Moderate – IV Extreme)", "—", "heatwave3", "https://github.com/robwschlegel/heatwave3", "Hobday et al. (2018)"),
  list(stage = "OE2 · Trends and ENSO"),
  list("Monthly objective analysis of in situ temperature, 1°, EN.4.2.2 (g10), 1993–2022", "°C",
       "Met Office", "https://www.metoffice.gov.uk/hadobs/en4/", "EN4, Hadley Centre"),
  list("Relative Niño 1+2 index (0–10°S, 90–80°W), monthly, 1991–2020 base", "°C",
       "NOAA CPC", "https://www.cpc.ncep.noaa.gov/data/indices/", "rel_mthsst9120.txt"),
  list("Trend of annual event days (Sen slope)", "days/yr per decade", "This study", REPO_URL, "Sen (1968); Hamed & Rao (1998)"),
  list(stage = "OE3 · Vertical coherence (derived in this study)"),
  list("Share of surface, mixed and subsurface events; excess over chance", "% · percentage points", "This study", REPO_URL,
       "Classes adapted from Sun et al. (2023)"))

data_table <- function() {
  rows <- lapply(DATA_USED, function(r) {
    if (!is.null(r$stage)) return(tags$tr(class = "smx-stage", tags$td(colspan = 3, r$stage)))
    tags$tr(tags$td(r[[1]]), tags$td(r[[2]]), tags$td(lnk(r[[3]], r[[4]]), tags$span(class = "smx-hint", r[[5]])))
  })
  tags$table(class = "smx-table", tags$thead(tags$tr(tags$th("Variable"), tags$th("Unit"), tags$th("Reference"))), tags$tbody(rows))
}

# ------------------------------------------------------------------ references --
REFS <- list(
  list("Hobday AJ, Alexander LV, Perkins SE, et al. (2016) A hierarchical approach to defining marine heatwaves. Progress in Oceanography 141:227–238.", "10.1016/j.pocean.2015.12.014"),
  list("Hobday AJ, Oliver ECJ, Sen Gupta A, et al. (2018) Categorizing and naming marine heatwaves. Oceanography 31(2):162–173.", "10.5670/oceanog.2018.205"),
  list("Schlegel RW, Darmaraki S, Benthuysen JA, Filbee-Dexter K, Oliver ECJ (2021) Marine cold-spells. Progress in Oceanography 198:102684.", "10.1016/j.pocean.2021.102684"),
  list("Oliver ECJ, Donat MG, Burrows MT, et al. (2018) Longer and more frequent marine heatwaves over the past century. Nature Communications 9:1324.", "10.1038/s41467-018-03732-9"),
  list("Sun D, Li F, Jing Z, Hu S, Zhang B (2023) Frequent marine heatwaves hidden below the surface of the global ocean. Nature Geoscience 16:1099–1104.", "10.1038/s41561-023-01325-w"),
  list("Schlegel RW, Smit AJ (2018) heatwaveR: A central algorithm for the detection of heatwaves and cold-spells. Journal of Open Source Software 3(27):821.", "10.21105/joss.00821"),
  list("Lellouche JM, Greiner E, Bourdallé-Badie R, et al. (2021) The Copernicus global 1/12° oceanic and sea ice GLORYS12 reanalysis. Frontiers in Earth Science 9:698876.", "10.3389/feart.2021.698876"),
  list("Szekely T, Gourrion J, Pouliquen S, Reverdin G (2019) The CORA 5.2 dataset for global in situ temperature and salinity measurements: data description and validation. Ocean Science 15:1601–1614.", "10.5194/os-15-1601-2019"),
  list("Good SA, Martin MJ, Rayner NA (2013) EN4: Quality controlled ocean temperature and salinity profiles and monthly objective analyses with uncertainty estimates. Journal of Geophysical Research: Oceans 118:6704–6716.", "10.1002/2013JC009067"),
  list("McDougall TJ, Barker PM (2011) Getting started with TEOS-10 and the Gibbs Seawater (GSW) Oceanographic Toolbox. SCOR/IAPSO WG127.", NA),
  list("Sen PK (1968) Estimates of the regression coefficient based on Kendall's tau. Journal of the American Statistical Association 63:1379–1389.", "10.1080/01621459.1968.10480934"),
  list("Hamed KH, Rao AR (1998) A modified Mann-Kendall trend test for autocorrelated data. Journal of Hydrology 204:182–196.", "10.1016/S0022-1694(97)00125-X"),
  list("Bretherton CS, Widmann M, Dymnikov VP, Wallace JM, Bladé I (1999) The effective number of spatial degrees of freedom of a time-varying field. Journal of Climate 12:1990–2009.", "10.1175/1520-0442(1999)012<1990:TENOSD>2.0.CO;2"),
  list("Benjamini Y, Hochberg Y (1995) Controlling the false discovery rate: a practical and powerful approach to multiple testing. Journal of the Royal Statistical Society B 57:289–300.", "10.1111/j.2517-6161.1995.tb02031.x"),
  list("Donges JF, Schleussner CF, Siegmund JF, Donner RV (2016) Event coincidence analysis for quantifying statistical interrelationships between event time series. The European Physical Journal Special Topics 225:471–487.", "10.1140/epjst/e2015-50233-y"),
  list("Schreiber T, Schmitz A (2000) Surrogate time series. Physica D 142:346–382.", "10.1016/S0167-2789(00)00043-9"))
ref_list <- function() tags$ol(class = "smx-refs", lapply(REFS, function(r) tags$li(r[[1]], if (!is.na(r[[2]])) tagList(" ", doi(r[[2]])))))

# ------------------------------------------------------------------ software --
SOFT <- list(
  list("heatwave3", "R", "MHW and MCS detection on every pixel and level (NetCDF)", "https://github.com/robwschlegel/heatwave3"),
  list("heatwaveR", "R", "Detection algorithm used by heatwave3 (Hobday et al. 2016, 2018)", "https://CRAN.R-project.org/package=heatwaveR"),
  list("copernicusmarine", "Python", "Download of GLORYS12V1 and EasyCORA", "https://pypi.org/project/copernicusmarine/"),
  list("gsw (TEOS-10)", "Python", "Potential temperature of the in situ profiles", "https://pypi.org/project/gsw/"),
  list("xarray · numpy · pandas", "Python", "Processing of the reanalysis and the profiles", "https://xarray.dev/"),
  list("spdep", "R", "Moran's I and LISA of the validation r", "https://CRAN.R-project.org/package=spdep"),
  list("sf · terra", "R", "EEZ polygons, hexagons and rasters", "https://CRAN.R-project.org/package=sf"),
  list("data.table · ncdf4", "R", "Tables and NetCDF reading", "https://CRAN.R-project.org/package=data.table"),
  list("ggplot2 · patchwork", "R", "Manuscript figures and static panels", "https://CRAN.R-project.org/package=ggplot2"),
  list("shiny · bslib", "R", "This web application and its interface", "https://shiny.posit.co/"),
  list("leaflet · plotly · DT", "R", "Interactive maps, charts and tables", "https://rstudio.github.io/leaflet/"))
soft_table <- function() tags$table(class = "smx-table",
  tags$thead(tags$tr(tags$th("Library"), tags$th("Language"), tags$th("Use in SubMarineX"))),
  tags$tbody(lapply(SOFT, function(r) tags$tr(tags$td(lnk(r[[1]], r[[4]])), tags$td(r[[2]]), tags$td(r[[3]])))))

# ------------------------------------------------------------------ panel --
dev_block <- tags$div(class = "smx-dev",
  tags$img(src = "submarinex_icon.svg", alt = "SubMarineX logo"),
  tags$div(tags$p(tags$b(DEV$name), tags$sup("1*")),
           tags$p(class = "smx-hint", tags$sup("1"), paste0(" ", DEV$dept, ", ", DEV$inst, ", ", DEV$addr)),
           tags$p(class = "smx-hint", tags$sup("*"), " Developer and corresponding author: ", tags$a(href = paste0("mailto:", DEV$email), DEV$email))))

about_panel <- tags$div(class = "smx-about",
  tags$img(src = "submarinex_logo_dark.svg", alt = "SubMarineX: Subsurface Marine Extremes Explorer", style = "width:min(680px,100%);margin:6px 0 18px;"),
  tags$p(tags$b("SubMarineX (Subsurface Marine Extremes Explorer)"), " is an interactive viewer of the results of ",
         tags$i("Beneath the surface: marine heatwaves and cold spells in the upper 1000 m of the Southeast Pacific exclusive economic zones"), ". ",
         "It displays precomputed GLORYS12V1 results (thetao, 1/12°, daily, 36 levels, 0–1062 m, 1993–2022) for the exclusive economic zones ",
         "of Colombia, Ecuador, Peru and Chile; it does not detect events from new data. To apply the workflow elsewhere, see the ",
         tags$a(href = REPO_URL, target = "_blank", "GitHub repository"), " and ",
         tags$a(href = "https://github.com/robwschlegel/heatwave3", target = "_blank", "heatwave3"), "."),
  tags$h4("Tabs"),
  tags$ul(
    tags$li(tags$b("Validation"), " — consistency of GLORYS12V1 anomalies with 45,789 Argo and CTD profiles (EasyCORA)."),
    tags$li(tags$b("OE1 · Characterization"), " — frequency, duration, intensity and severity of MHW and MCS by depth and EEZ."),
    tags$li(tags$b("OE2 · Trends and ENSO"), " — trends of event days, their support by EN4.2.2, and lagged correlation with Niño 1+2."),
    tags$li(tags$b("OE3 · Vertical coherence"), " — surface, mixed and subsurface events, and their connection with the surface beyond chance.")),
  tags$h4("Method"),
  tags$p("Detection with heatwave3 (Schlegel), following Hobday et al. (2016, 2018): fixed 1993–2022 baseline, 11-day window, 31-day smoothing, ",
         "MHW above the 90th percentile and MCS below the 10th for at least 5 days, gaps of up to 2 days merged; marine cold spells as defined by ",
         "Schlegel et al. (2021)."),
  tags$h4("Data used, from start to end of the workflow"),
  data_table(),
  tags$h4("References of the methods"),
  ref_list(),
  tags$h4("Software and libraries"),
  tags$p(class = "smx-hint", "SubMarineX is built on open-source software; credit goes to their authors and maintainers."),
  soft_table(),
  tags$h4("Code and data"),
  tags$p("Every figure and number of this app is produced by the scripts of the repository ", lnk(REPO_URL, REPO_URL), "."),
  tags$h4("Developer"),
  dev_block,
  tags$h4("How to cite"),
  tags$p("Portilla-Cabrera, C. V. et al. Beneath the surface: marine heatwaves and cold spells in the upper 1000 m of the Southeast Pacific ",
         "exclusive economic zones. Manuscript submitted to Climate Dynamics."))
