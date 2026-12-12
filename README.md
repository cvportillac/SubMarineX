<p align="center">
  <picture>
    <source media="(prefers-color-scheme: dark)" srcset="assets/logo/submarinex_logo_dark.svg">
    <img src="assets/logo/submarinex_logo_light.svg" alt="SubMarineX: 4D Marine Heatwaves and Cold Spells" width="560">
  </picture>
</p>

# SubMarineX: 4D Marine Heatwaves and Cold Spells

Code and results of the article *«Bajo la superficie: olas de calor y episodios de frío marino en los 1000 m superiores de
las zonas económicas exclusivas del Pacífico Sudeste»* (submitted to Climate Dynamics; Análisis Geoespacial, UNAL Medellín).

MHW and MCS are detected (Hobday et al. 2016, heatwave3) at each of the 36 GLORYS12V1 levels (0.494–1062 m, 1/12°,
daily, 1993–2022) in the Exclusive Economic Zones of Colombia, Ecuador, Peru and Chile.

## Structure

The same tree exists in this repository and on the Patagón cluster (`~/SubMarineX`). Every script reads and writes paths
relative to the repository root; each step writes to the `05_Results` folder with its own number.

| Step | Scripts (`02_Scripts/`) | Results (`05_Results/`) | Used by |
|---|---|---|---|
| 01 Data preparation | `01_Data_prep/`: GLORYS download, EEZ GeoPackage, pixel–zone table | `03_Data/` | all |
| 02 Validation | `02_Validation/`: CORA extraction, match, Argo+CTD file, climatology, metrics | `02_Validation/` | Fig02, app (Validation) |
| 03 Detection | `03_Detection/`: MHW/MCS detection and QC per level (Patagón) | `03_Detection/` (Patagón only, 68 GB) | 04, 06 |
| 04 OE1 | `04_OE1/`: zone properties per level | `04_OE1/` | Fig03, Fig04, app (OE1) |
| 05 OE2 | `05_OE2/`: ENSO lagged correlation, EN4 trend check | `05_OE2/` | Fig04, app (OE2) |
| 06 OE3 | `06_OE3/`: vertical class of every event, observed and 25 time-shift surrogates | `06_OE3/` | Fig05, Table01, TableS1, app (OE3) |
| 07 Figures | `07_Figures/`: one R script per figure or table | `07_Figures/` | manuscript |

Processing is in Python (Patagón, `conda activate oceanex4d`); figures and Shiny apps are in R. `.slurm` files sit next
to the script they run.

## Manuscript figures and tables

| ID | Content | Script |
|---|---|---|
| Fig01_StudyArea | Exclusive Economic Zones and study domain | `07_Figures/Fig01_StudyArea.R` (pending) |
| Fig02_Validation | GLORYS12 vs Argo + CTD profiles | `07_Figures/Fig02_Validation.R` (pending) |
| Fig03_OE1_Characterization | MHW/MCS properties by depth and zone | `07_Figures/Fig03_OE1_Characterization.R` |
| Fig04_OE2_Trends_ENSO | Interannual variability, trends (with EN4 support) and ENSO | `07_Figures/Fig04_OE2_Trends_ENSO.R` |
| Fig05_OE3_VerticalCoherence | Surface-connected, mixed and subsurface events vs chance | `07_Figures/Fig05_OE3_VerticalCoherence.R` |
| Table01_OE3_CoherenceExcess | Excess over chance at five depths and coherence depth | same script as Fig05 |
| TableS1_OE3_Event_classes | Surface, mixed and subsurface events by EEZ and depth (Online Resource 1) | `07_Figures/TableS1_OE3_Event_classes.R` |

Each figure is saved as `.pdf` and 600 dpi `.tiff`, with the data it shows in `<ID>_data*.csv`.
Run any figure from the repository root, e.g. `Rscript 02_Scripts/07_Figures/Fig05_OE3_VerticalCoherence.R`.

## Interactive app

`06_App/SubMarineX/` is a single Shiny app with one tab per part of the article: Validation, OE1 Characterization,
OE2 Trends and ENSO, OE3 Vertical coherence. It reads only repository files (listed in the header of each `R/` file).
Run it with `shiny::runApp("06_App/SubMarineX")` from the repository root; publish it with
`source("06_App/SubMarineX/deploy_SubMarineX.R")` (https://cvportillac10.shinyapps.io/submarinex/).

## Raw data (not in Git)

| Folder | Source | Size |
|---|---|---|
| `03_Data/01_Thetao` | Copernicus Marine GLOBAL_MULTIYEAR_PHY_001_030 (`cmems_mod_glo_phy_my_0.083deg_P1D-m`), thetao, 36 levels | 154 GB |
| `03_Data/02_InSitu_CORA` | Copernicus Marine INSITU_GLO_PHY_TS_DISCRETE_MY_013_001 (EasyCORA), 1993–2022 | 9.4 GB |
| `03_Data/03_EEZ` | EEZ polygons merged into `eez_southeast_pacific.gpkg` (+ pixel–zone table) | 9 MB, versioned |
| `03_Data/04_Climate_indices` | NOAA CPC: RONI, ONI, relative Niño 1+2 (`rel_mthsst9120.txt`), `sstoi.indices` | versioned |
| `03_Data/05_EN4` | Met Office Hadley Centre EN.4.2.2 analyses g10, 1993–2022 (Patagón only) | 9 GB |
| `03_Data/06_Bathymetry` | NOAA ETOPO 2022 (60 arc-s), 95–62 °W, 62 °S–14 °N, downloaded by `Fig01_StudyArea.R` via marmap | cached `.rds` |

The master copy of the raw and heavy intermediate data is on Patagón (`~/SubMarineX/03_Data`, `05_Results/03_Detection`).

## Developer

**Cristiam Victoriano Portilla-Cabrera**<sup>1*</sup>

<sup>1</sup> Departamento de Ciencias de la Computación y de la Decisión, Facultad de Minas, Universidad Nacional de Colombia,
Sede Medellín, Avenida 80 #65-223, Medellín, 050034, Antioquia, Colombia<br>
<sup>*</sup> Developer and corresponding author: [cvportillac@unal.edu.co](mailto:cvportillac@unal.edu.co)

The logo files are in `assets/logo/` (made by `assets/logo/make_logo.py`).
