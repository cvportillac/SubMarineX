<p align="center">
  <picture>
    <source media="(prefers-color-scheme: dark)" srcset="assets/logo/submarinex_logo_dark.svg">
    <img src="assets/logo/submarinex_logo_light.svg" alt="SubMarineX: 4D Marine Heatwaves and Cold Spells" width="560">
  </picture>
</p>

# SubMarineX: 4D Marine Heatwaves and Cold Spells

Code, derived results and figures of the article *Beneath the surface: marine heatwaves and cold spells in the upper
1000 m of the Southeast Pacific exclusive economic zones* (manuscript in preparation for *Climate Dynamics*).

Marine heatwaves (MHW) and marine cold spells (MCS) are detected (Hobday et al. 2016; heatwave3) at each of the 36 levels
of the GLORYS12V1 reanalysis (0.494–1062 m, 1/12°, daily, 1993–2022) in the exclusive economic zones (EEZ) of Colombia,
Ecuador, Peru and Chile.

**Interactive app:** [SubMarineX – Subsurface Marine Extremes Explorer](https://cvportillac.shinyapps.io/submarinex/),
a viewer of the precomputed results of the article.

## Structure

Scripts are in `02_Scripts/` and each step writes to the `05_Results/` folder with the same number. All paths are
relative to the repository root.

| Step | Scripts (`02_Scripts/`) | Results (`05_Results/`) | Used by |
|---|---|---|---|
| 01 Data preparation | `01_Data_prep/`: GLORYS download, EEZ GeoPackage, pixel–zone table | `03_Data/` | all |
| 02 Validation | `02_Validation/`: CORA extraction, matchups, climatology, metrics | `02_Validation/` | Fig02, app |
| 03 Detection | `03_Detection/`: MHW/MCS detection and quality control per level | not versioned (68 GB) | 04, 06 |
| 04 OE1 | `04_OE1/`: event properties per EEZ and level | `04_OE1/` | Fig03, Fig04, app |
| 05 OE2 | `05_OE2/`: lagged correlation with Niño 1+2, EN4 trend check | `05_OE2/` | Fig04, app |
| 06 OE3 | `06_OE3/`: vertical class of every event, observed and 25 time-shift surrogates | `06_OE3/` | Fig05, Table01, TableS1, app |
| 07 Figures | `07_Figures/`: one R script per figure or table | `07_Figures/` | manuscript |

Steps 01–06 are in Python and were run on the Patagón supercomputer of the Universidad Austral de Chile (the `.slurm`
files are its job scripts). Figures, tables and the app are in R.

## Figures and tables

| ID | Content | Script (`02_Scripts/07_Figures/`) |
|---|---|---|
| Fig01 | Study area and EEZs | `Fig01_StudyArea.R` |
| Fig02 | Validation of GLORYS12V1 with Argo and CTD profiles | `Fig02_Validation.R` |
| Fig03 | MHW/MCS properties by depth and EEZ | `Fig03_OE1_Characterization.R` |
| Fig04 | Trends (with EN4 support) and ENSO | `Fig04_OE2_Trends_ENSO.R` |
| Fig05, Table 1 | Surface, mixed and subsurface events vs chance; coherence depth | `Fig05_OE3_VerticalCoherence.R` |
| Table S1 | Event classes by EEZ and depth (Online Resource 1) | `TableS1_OE3_Event_classes.R` |

Each figure is saved as `.pdf` and 600 dpi `.tiff` in `05_Results/07_Figures/`, with the data it shows in `*_data*.csv`.
Run from the repository root, e.g. `Rscript 02_Scripts/07_Figures/Fig05_OE3_VerticalCoherence.R`.

## Data

The input data are public but are not included here because of their size (about 170 GB, far above GitHub limits).
They can be downloaded from their sources; the *About* tab of the [app](https://cvportillac.shinyapps.io/submarinex/)
lists every variable with its unit, source and link.

| Data | Source | Folder |
|---|---|---|
| Potential temperature (thetao), GLORYS12V1 | [Copernicus Marine, GLOBAL_MULTIYEAR_PHY_001_030](https://data.marine.copernicus.eu/product/GLOBAL_MULTIYEAR_PHY_001_030/description) | `03_Data/01_Thetao` |
| Argo and CTD profiles, CORA (EasyCORA) | [Copernicus Marine, INSITU_GLO_PHY_TS_DISCRETE_MY_013_001](https://data.marine.copernicus.eu/product/INSITU_GLO_PHY_TS_DISCRETE_MY_013_001/description) | `03_Data/02_InSitu_CORA` |
| EN.4.2.2 objective analyses | [Met Office Hadley Centre](https://www.metoffice.gov.uk/hadobs/en4/) | `03_Data/05_EN4` |
| Relative Niño 1+2 index | [NOAA CPC](https://www.cpc.ncep.noaa.gov/data/indices/) | `03_Data/04_Climate_indices` (versioned) |
| EEZ boundaries | [Marine Regions (VLIZ)](https://www.marineregions.org/eez.php) | `03_Data/03_EEZ` (versioned) |
| Bathymetry, ETOPO 2022 | [NOAA NCEI](https://www.ncei.noaa.gov/products/etopo-global-relief-model) | `03_Data/06_Bathymetry` |

All derived results needed to reproduce the figures, tables and app are versioned in `05_Results/`. The daily event
catalogues (about 68 GB) are available from the author on reasonable request.

## Developer

**Cristiam Victoriano Portilla-Cabrera**<sup>1*</sup>

<sup>1</sup> Departamento de Ciencias de la Computación y de la Decisión, Facultad de Minas, Universidad Nacional de Colombia,
Sede Medellín, Avenida 80 #65-223, Medellín, 050034, Antioquia, Colombia<br>
<sup>*</sup> [cvportillac@unal.edu.co](mailto:cvportillac@unal.edu.co)
