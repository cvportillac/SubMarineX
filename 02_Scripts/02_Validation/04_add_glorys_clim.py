#!/usr/bin/env python
"""
SubMarineX · Validation · step 4
Add the GLORYS12 daily climatology used for MHW/MCS detection (heatwave3 'seas', 1993-2022,
11-day window, 31-day smoothing) to every Argo/CTD-GLORYS12 matchup: same 1/12 deg cell (nearest),
same day of year and same depth level. With it, the validation evaluates exactly the anomaly
used to detect the events:  anomaly = thetao - seas(cell, doy, level).

Day of year follows the heatwave3/heatwaveR 366-day convention: in non-leap years Feb 29 (doy 60)
is skipped, so from March 1 onwards doy = day of year + 1.

Usage (from ~/SubMarineX):
  python 02_Scripts/02_Validation/04_add_glorys_clim.py \
      --matchups 05_Results/02_Validation/02_Matchups/matchups_ArgoCTD_1993-2022.csv.gz \
      --clim-dir 05_Results/03_Detection/MHW \
      --out      05_Results/02_Validation/02_Matchups/matchups_ArgoCTD_1993-2022_clim.csv.gz
Output: the same matchups with a new column 'seas' (deg C) + a per-level QC table (_clim_qc.csv).
"""
import argparse
import glob
import os
import time

import numpy as np
import pandas as pd
import xarray as xr


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--matchups", required=True)
    ap.add_argument("--clim-dir", required=True)
    ap.add_argument("--out", required=True)
    a = ap.parse_args()
    t0 = time.time()

    df = pd.read_csv(a.matchups)
    print(f"Matchups: {len(df):,} rows | columns: {list(df.columns)}", flush=True)
    t = pd.to_datetime(df["time"].astype(str).str[:10])
    yd = t.dt.dayofyear.to_numpy()
    doy = np.where(~t.dt.is_leap_year.to_numpy() & (yd >= 60), yd + 1, yd)       # heatwave3 366-day convention
    df["seas"] = np.nan

    files = sorted(glob.glob(os.path.join(a.clim_dir, "z*", "mhw_z*_clim.nc")))
    if len(files) != 36:
        print(f"WARNING: {len(files)} climatology files found (36 expected)", flush=True)
    lev = np.array([float(xr.open_dataset(f).attrs["depth_value"]) for f in files])
    # each matchup goes to the nearest GLORYS level; matchup depths are the native levels
    k = np.abs(df["depth"].to_numpy()[:, None] - lev[None, :]).argmin(1)
    dz = np.abs(df["depth"].to_numpy() - lev[k])
    print(f"Max |depth - level| = {dz.max():.4f} m", flush=True)

    qc = []
    for i, f in enumerate(files):
        rows = np.flatnonzero((k == i) & (dz < 0.01 * lev[i] + 0.01))
        if not len(rows):
            continue
        ds = xr.open_dataset(f)
        seas = ds["seas"].transpose("lon", "lat", "doy").values                 # ~0.6 GB in memory
        lon, lat = ds.indexes["lon"], ds.indexes["lat"]
        ilon = lon.get_indexer(df["lon"].to_numpy()[rows], method="nearest")
        ilat = lat.get_indexer(df["lat"].to_numpy()[rows], method="nearest")
        dlon, dlat = np.median(np.diff(lon)), np.median(np.diff(lat))
        ok = ((np.abs(lon[ilon] - df["lon"].to_numpy()[rows]) <= 0.51 * dlon) &
              (np.abs(lat[ilat] - df["lat"].to_numpy()[rows]) <= 0.51 * dlat))
        val = np.full(len(rows), np.nan)
        val[ok] = seas[ilon[ok], ilat[ok], doy[rows][ok] - 1]
        df.loc[df.index[rows], "seas"] = val
        g = df["glorys"].to_numpy()[rows]; an = g - val; fin = np.isfinite(an)
        qc.append(dict(level=os.path.basename(os.path.dirname(f)), depth=lev[i], n=len(rows), n_seas=int(fin.sum()),
                       mean_anom_glorys=np.mean(an[fin]), sd_anom_glorys=np.std(an[fin]), sd_glorys=np.std(g[fin])))
        print(f"  {qc[-1]['level']}: {len(rows):>8,} pairs | with seas {fin.mean():6.1%} | "
              f"GLORYS anomaly mean {qc[-1]['mean_anom_glorys']:+.3f} sd {qc[-1]['sd_anom_glorys']:.3f} "
              f"(sd GLORYS {qc[-1]['sd_glorys']:.3f}) | {time.time() - t0:.0f} s", flush=True)
        del seas
        ds.close()

    df.to_csv(a.out, index=False)
    qcf = a.out.replace(".csv.gz", "_qc.csv")
    pd.DataFrame(qc).to_csv(qcf, index=False)
    print(f"\nRows with seas: {df['seas'].notna().mean():.2%} | out: {a.out} | QC: {qcf} | {time.time() - t0:.0f} s")


if __name__ == "__main__":
    main()
