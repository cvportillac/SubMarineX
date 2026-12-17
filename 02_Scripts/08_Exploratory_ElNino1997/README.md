# Exploratory exercises (final presentation, Análisis Geoespacial)

Annual mean of 1997 (strong El Niño), GLORYS12V1, Colombian Pacific EEZ.
Run from the repository root, in this order:

| Script | What it does | Output (`05_Results/08_Exploratory_ElNino1997/`) |
|---|---|---|
| `01_surface_interpolation_1997.R` | thetao at 0.5 m: IDW (p = 2) vs ordinary kriging. Points inside a validation cross (two 100 km bands) are held out; error vs GLORYS is measured in the cross | `01_surface/` |
| `02_surface_slide_panels_1997.R` | Slide panels of exercise 1 (maps, errors, semivariogram) | `01_surface/slide_panels/` |
| `03_profile_interpolation_1997.R` | Water column rebuilt from 4 measured depths: linear interpolation vs universal kriging with salinity. Coastal profile off the Patía river mouths (northern Nariño), ocean profile far offshore | `02_profiles/` |

Input (not versioned, see `.gitignore`):
`03_Data/05_Exploratory_ElNino1997/GLORYS_annualmean_1997_Colombia_thetao_so.nc`

```bash
copernicusmarine subset --dataset-id cmems_mod_glo_phy_my_0.083deg_P1M-m \
  --variable thetao --variable so \
  --minimum-longitude -85 --maximum-longitude -76.5 --minimum-latitude 1.25 --maximum-latitude 7.5 \
  --minimum-depth 0.49 --maximum-depth 1100 \
  --start-datetime 1997-01-01 --end-datetime 1997-12-31 \
  --output-directory 03_Data/05_Exploratory_ElNino1997 --output-filename GLORYS_monthly_1997.nc
cdo -timmean 03_Data/05_Exploratory_ElNino1997/GLORYS_monthly_1997.nc \
  03_Data/05_Exploratory_ElNino1997/GLORYS_annualmean_1997_Colombia_thetao_so.nc
```

R packages: terra, sf, gstat, ggplot2, patchwork, jsonlite.
