"""SubMarineX - OE2: are the GLORYS temperature trends supported by observations? Zone-mean trend profiles 0-1062 m.

GLORYS  zone-mean daily thetao of each level (temp(unit, time) in the OE1 files oe1_<level>.nc) -> monthly means
EN4     EN.4.2.2 g10 monthly objective analysis of in situ profiles (Good et al. 2013), 1 degree, cut to the region and
        0-1100 m; a 1 degree cell belongs to the fishing zone holding most of its GLORYS pixels (>= 30 of 144);
        zone mean weighted by cos(latitude)
Trend   OLS of the monthly anomalies (seasonal cycle removed), 1993-2022, per decade; 95 % CI with the effective sample
        size for lag-1 autocorrelation of the residuals, n_eff = n (1 - r1) / (1 + r1)
Agreement at a depth: the GLORYS-EN4 difference is within 1.96 sqrt(se_G^2 + se_E^2) (EN4 interpolated in depth)

Inputs  05_Results/04_OE1/oe1_<level>.nc, 03_Data/05_EN4/EN.4.2.2.analyses.g10.<year>.zip,
        03_Data/03_EEZ/pixel_zona_hex_GLORYS12.csv.gz
Output  05_Results/05_OE2/02_EN4_check/trend_profiles_glorys_en4.csv (+ en4_zone_monthly.csv)
Usage   python 05_OE2/02_en4_check.py [--root ~/SubMarineX]
"""
import argparse
import glob
import os
import shutil
import tempfile
import time
import zipfile

import numpy as np
import pandas as pd
import xarray as xr

ZONAS = ["Colombia", "Ecuador", "Peru", "Chile"]
YEARS = range(1993, 2023)


def trend(t_years, y):
    """OLS trend per decade of monthly anomalies, with an AR(1)-adjusted standard error."""
    ok = np.isfinite(y)
    if ok.sum() < 120:
        return np.nan, np.nan
    t, v = t_years[ok], y[ok]
    X = np.column_stack([np.ones_like(t), t - t.mean()])
    beta, *_ = np.linalg.lstsq(X, v, rcond=None)
    res = v - X @ beta
    r1 = np.corrcoef(res[:-1], res[1:])[0, 1]
    n = len(v); neff = max(3.0, n * (1 - r1) / (1 + r1))
    se = np.sqrt(np.sum(res ** 2) / (neff - 2) / np.sum((t - t.mean()) ** 2))
    return 10 * beta[1], 10 * se


def anomalies(df, col):
    m = df["time"].dt.month
    return df[col] - df.groupby(m)[col].transform("mean")


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--root", default=os.path.expanduser("~/SubMarineX"))
    a = ap.parse_args()
    R, t0 = a.root, time.time()
    out_dir = os.path.join(R, "05_Results", "05_OE2", "02_EN4_check"); os.makedirs(out_dir, exist_ok=True)

    # zone of each EN4 1 degree cell from the GLORYS pixels
    pm = pd.read_csv(os.path.join(R, "03_Data/03_EEZ/pixel_zona_hex_GLORYS12.csv.gz"), keep_default_na=False)
    pm = pm[pm["zona"].isin(ZONAS)]
    lon_rng = (pm["lon"].min() - 1, pm["lon"].max() + 1); lat_rng = (pm["lat"].min() - 1, pm["lat"].max() + 1)

    # EN4 zone-mean monthly profiles
    d4 = os.path.join(R, "03_Data", "05_EN4")
    fz = os.path.join(out_dir, "en4_zone_monthly.csv")
    if os.path.exists(fz):
        en = pd.read_csv(fz, parse_dates=["time"])
    else:
        rows, cell_zone = [], None
        tmp = tempfile.mkdtemp(dir=d4)
        try:
            for y in YEARS:
                with zipfile.ZipFile(os.path.join(d4, f"EN.4.2.2.analyses.g10.{y}.zip")) as zf:
                    zf.extractall(tmp)
                for f in sorted(glob.glob(os.path.join(tmp, f"*analysis*{y}??.nc"))):
                    ds = xr.open_dataset(f)
                    T = ds["temperature"].isel(time=0).sel(depth=slice(0, 1100), lat=slice(*lat_rng),
                                                           lon=slice(lon_rng[0] % 360, lon_rng[1] % 360)).load()
                    tt = pd.Timestamp(ds["time"].values[0]); ds.close(); os.remove(f)
                    if float(T.max()) > 200:
                        T = T - 273.15
                    if cell_zone is None:                                                  # cell -> zone (once)
                        elat, elon = T["lat"].values, T["lon"].values
                        il = pd.Index(elat).get_indexer(pm["lat"].to_numpy(), method="nearest")
                        io = pd.Index(elon).get_indexer(pm["lon"].to_numpy() % 360, method="nearest")
                        cnt = pd.crosstab(il * len(elon) + io, pm["zona"])
                        cnt = cnt[cnt.sum(1) >= 30]
                        cell_zone = cnt.idxmax(axis=1)
                        w = np.cos(np.deg2rad(elat))[:, None] * np.ones((1, len(elon)))
                        print("EN4 cells per zone:", cell_zone.value_counts().to_dict(), flush=True)
                    V = T.values.reshape(T.shape[0], -1)                                     # (depth, cell)
                    for z in ZONAS:
                        c = cell_zone.index[cell_zone == z].to_numpy()
                        vv, ww = V[:, c], w.ravel()[c][None, :] * np.isfinite(V[:, c])
                        m = np.nansum(vv * ww, 1) / np.where(ww.sum(1) > 0, ww.sum(1), np.nan)
                        rows += [dict(time=tt, zone=z, depth=float(dz), temp=float(mz)) for dz, mz in zip(T["depth"].values, m)]
                print(f"  EN4 {y} | {time.time()-t0:.0f} s", flush=True)
        finally:
            shutil.rmtree(tmp, ignore_errors=True)
        en = pd.DataFrame(rows); en.to_csv(fz, index=False)
    en["time"] = pd.to_datetime(en["time"]).dt.to_period("M").dt.to_timestamp()

    # GLORYS zone-mean monthly per level
    gl = []
    for f in sorted(glob.glob(os.path.join(R, "05_Results/04_OE1/oe1_z*.nc"))):
        ds = xr.open_dataset(f)
        dz = float(os.path.basename(f).split("_")[2].rstrip("m.nc"))
        t = ds["temp"].sel(unit=ZONAS).to_pandas()                                          # (unit, time) or (time, unit)
        if t.index.name == "unit":
            t = t.T
        t = t.loc["1993":"2022"].resample("MS").mean()
        for z in ZONAS:
            gl.append(pd.DataFrame(dict(time=t.index, zone=z, depth=dz, temp=t[z].to_numpy())))
        ds.close()
    gl = pd.concat(gl)
    print(f"GLORYS levels: {gl['depth'].nunique()} | {time.time()-t0:.0f} s", flush=True)

    out = []
    for z in ZONAS:
        e = en[en["zone"] == z].copy(); g = gl[gl["zone"] == z].copy()
        etr = []
        for dz, d in e.groupby("depth"):
            d = d.sort_values("time"); ty = d["time"].dt.year + (d["time"].dt.month - 0.5) / 12
            etr.append((dz, *trend(ty.to_numpy(), anomalies(d, "temp").to_numpy())))
        etr = np.array(etr)
        for dz, d in g.groupby("depth"):
            d = d.sort_values("time"); ty = d["time"].dt.year + (d["time"].dt.month - 0.5) / 12
            bg, sg = trend(ty.to_numpy(), anomalies(d, "temp").to_numpy())
            ok = np.isfinite(etr[:, 1])
            if ok.sum() >= 2 and etr[ok, 0].min() - 10 <= dz <= etr[ok, 0].max():
                be = np.interp(dz, etr[ok, 0], etr[ok, 1]); se = np.interp(dz, etr[ok, 0], etr[ok, 2])
            else:
                be = se = np.nan
            agree = bool(np.isfinite(be) and abs(bg - be) <= 1.96 * np.hypot(sg, se))
            out.append(dict(zone=z, depth=dz, trend_glorys=bg, se_glorys=sg, trend_en4=be, se_en4=se, agree=agree))
    out = pd.DataFrame(out)
    f = os.path.join(out_dir, "trend_profiles_glorys_en4.csv"); out.to_csv(f, index=False)
    pd.set_option("display.width", 160)
    for z in ZONAS:
        o = out[out["zone"] == z]
        dd = o["depth"].to_numpy()
        sel = o.iloc[np.unique([np.abs(dd - x).argmin() for x in [0.5, 10, 50, 100, 200, 500, 1000]])]
        print(f"\n{z} (degC per decade)\n" + sel[["depth", "trend_glorys", "trend_en4", "agree"]].round(3).to_string(index=False), flush=True)
    print(f"\nsaved {f} | {time.time()-t0:.0f} s", flush=True)


if __name__ == "__main__":
    main()
