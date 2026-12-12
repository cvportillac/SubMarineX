# =============================================================================
# SubMarineX · publish the app on shinyapps.io  ->  https://cvportillac10.shinyapps.io/submarinex/
#
# Once per R session, with your credentials (never store the token or the secret in this file or in the repository):
#   rsconnect::setAccountInfo(name = "cvportillac10", token = "...", secret = "...")
# Then, from the repository root:
#   source("06_App/SubMarineX/deploy_SubMarineX.R")
#
# Copies to 06_App/SubMarineX/data/ the repository files the app reads (data/ is not versioned: see .gitignore)
# and publishes the app with only those files.
# =============================================================================
ROOT <- normalizePath(Sys.getenv("SMX_ROOT", "."))
APP  <- file.path(ROOT, "06_App/SubMarineX")
if (!file.exists(file.path(APP, "app.R"))) stop("Run this script from the repository root (or set SMX_ROOT).", call. = FALSE)
APP_NAME <- "submarinex"; ACCOUNT <- "cvportillac10"

files <- file.path(ROOT, c(
  "03_Data/03_EEZ/eez_southeast_pacific.gpkg",
  "03_Data/03_EEZ/pixel_zona_hex_GLORYS12.csv.gz",
  "05_Results/02_Validation/02_Matchups/matchups_ArgoCTD_1993-2022_clim_glorys_r2.rds",
  "05_Results/07_Figures/Fig04_OE2_Trends_ENSO_data_trends.csv",
  "05_Results/07_Figures/Fig04_OE2_Trends_ENSO_data_en4.csv",
  "05_Results/07_Figures/Fig04_OE2_Trends_ENSO_data_enso.csv",
  "05_Results/07_Figures/Fig05_OE3_VerticalCoherence_data.csv",
  "05_Results/07_Figures/Fig05_OE3_VerticalCoherence_depth.csv",
  "05_Results/07_Figures/TableS1_OE3_Event_classes_all_levels.csv"))
oe1 <- sort(list.files(file.path(ROOT, "05_Results/04_OE1"), "^oe1_z[0-9]+_.*\\.nc$", full.names = TRUE))
missing <- files[!file.exists(files)]
if (length(missing)) stop("Missing files:\n  ", paste(missing, collapse = "\n  "), call. = FALSE)
if (length(oe1) != 36) stop("Expected 36 oe1_<level>.nc files in 05_Results/04_OE1, found ", length(oe1), call. = FALSE)

dd <- file.path(APP, "data"); dir.create(file.path(dd, "04_OE1"), recursive = TRUE, showWarnings = FALSE)
stopifnot(all(file.copy(files, dd, overwrite = TRUE, copy.date = TRUE)),
          all(file.copy(oe1, file.path(dd, "04_OE1"), overwrite = TRUE, copy.date = TRUE)))
app_files <- c("app.R", file.path("R", list.files(file.path(APP, "R"))), file.path("www", list.files(file.path(APP, "www"))),
               file.path("data", basename(files)), file.path("data/04_OE1", basename(oe1)))
message(sprintf("Publishing %d files (%.0f MB)", length(app_files), sum(file.size(file.path(APP, app_files))) / 1024^2))

rsconnect::deployApp(appDir = APP, appFiles = app_files, appName = APP_NAME,
                     appTitle = "SubMarineX · 4D Marine Heatwaves and Cold Spells",
                     account = ACCOUNT, forceUpdate = TRUE, launch.browser = TRUE)
