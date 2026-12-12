#!/usr/bin/env python3
"""
SubMarineX - Data preparation step 1: download GLORYS12V1 daily potential temperature (thetao), one file per level.

Product   Copernicus Marine GLOBAL_MULTIYEAR_PHY_001_030, dataset cmems_mod_glo_phy_my_0.083deg_P1D-m
Domain    85-65.5 W, 60 S-9.1 N (Southeast Pacific EEZs of Colombia, Ecuador, Peru and Chile)
Period    1993-01-01 to 2022-12-31 (10 957 days); 36 native levels, 0.494-1062.44 m
Output    03_Data/01_Thetao/thetao_GLORYS12_P1D_PacCol_z<NN>_<depth>m_1993-2022.nc  (~4.3 GB per level)
Needs     copernicusmarine (logged in: `copernicusmarine login`), xarray
Run       python 02_Scripts/01_Data_prep/01_download_glorys.py   (from the repository root; finished levels are skipped)
"""
from pathlib import Path
import time
import copernicusmarine
import xarray as xr

OUT_DIR = Path("03_Data/01_Thetao"); OUT_DIR.mkdir(parents=True, exist_ok=True)
DATASET_ID = "cmems_mod_glo_phy_my_0.083deg_P1D-m"
LON, LAT = (-85, -65.5), (-60, 9.1)
T0, T1 = "1993-01-01", "2022-12-31"
N_DAYS, TOL, MAX_TRIES = 10957, 0.01, 3
DEPTHS = [0.494, 1.541, 2.646, 3.819, 5.078, 6.441, 7.930, 9.573, 11.405, 13.467, 15.810, 18.496, 21.599, 25.211,
          29.445, 34.434, 40.344, 47.374, 55.764, 65.807, 77.854, 92.326, 109.729, 130.666, 155.851, 186.126, 222.475,
          266.040, 318.127, 380.213, 453.938, 541.089, 643.567, 763.333, 902.339, 1062.440]

for i, z in enumerate(DEPTHS, start=1):
    name = f"thetao_GLORYS12_P1D_PacCol_z{i:02d}_{z:08.3f}m_{T0[:4]}-{T1[:4]}.nc"
    path = OUT_DIR / name
    if path.exists():
        print(f"[{i:02d}/36] {z:8.3f} m - exists, skipped"); continue
    for k in range(1, MAX_TRIES + 1):
        try:
            print(f"[{i:02d}/36] {z:8.3f} m - downloading (try {k})")
            copernicusmarine.subset(dataset_id=DATASET_ID, variables=["thetao"],
                                    minimum_longitude=LON[0], maximum_longitude=LON[1],
                                    minimum_latitude=LAT[0], maximum_latitude=LAT[1],
                                    minimum_depth=z - TOL, maximum_depth=z + TOL,
                                    start_datetime=T0, end_datetime=T1, service="arco-time-series",
                                    output_directory=str(OUT_DIR), output_filename=name)
            with xr.open_dataset(path) as ds:                         # one level and 30 complete years
                if ds.depth.size != 1 or ds.time.size != N_DAYS:
                    raise RuntimeError(f"check failed: {ds.depth.size} level(s), {ds.time.size} days")
            print(f"        OK - {path.stat().st_size / 1e6:.0f} MB"); break
        except Exception as e:
            print(f"        error: {e}"); path.unlink(missing_ok=True)
            if k < MAX_TRIES: time.sleep(30 * k)
print("Files:", len(list(OUT_DIR.glob("thetao_GLORYS12_P1D_PacCol_z*.nc"))), "/ 36")
