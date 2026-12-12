#!/usr/bin/env python
"""
SubMarineX · OE1 · App data for one GLORYS12 level (MHW and MCS)

Inputs (one level):
  03_Data/01_Thetao/thetao_GLORYS12_P1D_PacCol_<tag>_1993-2022.nc     daily thetao
  05_Results/03_Detection/<KIND>/<tag>/<kind>_<tag>_events.nc   heatwave3 events
  05_Results/03_Detection/<KIND>/<tag>/<kind>_<tag>_clim.nc     heatwave3 climatology (ocean mask)
  03_Data/03_EEZ/pixel_zona_hex_GLORYS12.csv.gz                       zone and 200 km hexagon of each pixel

Output: 05_Results/04_OE1/oe1_<tag>.nc with
  map_<kind>_<prop>(lat, lon)        per-pixel 1993-2022 properties
        freq          events per year
        days          days in event per year
        dur           mean duration (days)
        imean         mean intensity (degC; MCS negative)
        imax          mean of the event maximum intensity (degC)
        strong        % of events Strong to Extreme (category II-IV)
  temp(unit, time)                   daily mean thetao of each unit (hexagon or zone)
  area_<kind>(unit, cat, time)       pixels of the unit inside an event, by event category (I-IV)
  npix(unit)                         ocean pixels of each unit (area fraction = area / npix)
  ann_<kind>_<prop>(unit, year)      yearly properties of the unit (mean over its pixels / events)
  catmax_<kind>(year, lat, lon)      maximum category reached in each pixel and year (0 = none, 1-4; 255 = land),
                                     as in Hobday et al. (2018, Fig. 5)
Units: the 200 km hexagons (hex id) and the zones Colombia, Ecuador, Peru, Chile and Todas.

Usage:  python -u 04_OE1/01_properties_by_level.py --level z01_0000.494m --root ~/SubMarineX
"""
import argparse
import glob
import os
import time

import numpy as np
import pandas as pd
import scipy.sparse as sp
import xarray as xr

YEARS = np.arange(1993, 2023)
ZONAS = ["Colombia", "Ecuador", "Peru", "Chile", "Todas"]
PROPS = ["freq", "days", "dur", "imean", "imax", "strong"]


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--level", required=True)
    ap.add_argument("--root", default=os.path.expanduser("~/SubMarineX"))
    a = ap.parse_args()
    R, tag, t0 = a.root, a.level, time.time()
    out_dir = os.path.join(R, "05_Results", "04_OE1")
    os.makedirs(out_dir, exist_ok=True)
    out = os.path.join(out_dir, f"oe1_{tag}.nc")

    clim = xr.open_dataset(os.path.join(R, "05_Results/03_Detection/MHW", tag, f"mhw_{tag}_clim.nc"))
    lon, lat = clim["lon"].values, clim["lat"].values
    NLON, NLAT = len(lon), len(lat)
    ocean = np.isfinite(clim["seas"].isel(doy=0).transpose("lat", "lon").values)     # (lat, lon)
    depth = float(clim.attrs.get("depth_value", np.nan))
    clim.close()

    # units: hexagons and zones -> sparse indicator (pixel x unit), ocean pixels only
    pm = pd.read_csv(os.path.join(R, "03_Data/03_EEZ/pixel_zona_hex_GLORYS12.csv.gz"), keep_default_na=False)
    pm["il"] = pd.Index(lat).get_indexer(pm["lat"].to_numpy(), method="nearest")
    pm["io"] = pd.Index(lon).get_indexer(pm["lon"].to_numpy(), method="nearest")
    pm["pix"] = pm["il"] * NLON + pm["io"]
    pm = pm[ocean.ravel()[pm["pix"].to_numpy()]]
    hexes = sorted(int(h) for h in pd.to_numeric(pm["hex"], errors="coerce").dropna().unique())
    units = [f"hex{h}" for h in hexes] + ZONAS
    rows, cols = [], []
    for u, name in enumerate(units):
        if name.startswith("hex"):
            sel = pm[pd.to_numeric(pm["hex"], errors="coerce") == int(name[3:])]
        elif name == "Todas":
            sel = pm[pm["zona"] != ""]
        else:
            sel = pm[pm["zona"] == name]
        rows.append(sel["pix"].to_numpy()); cols.append(np.full(len(sel), u))
    rows, cols = np.concatenate(rows), np.concatenate(cols)
    M = sp.csr_matrix((np.ones(len(rows), np.float32), (rows, cols)), shape=(NLAT * NLON, len(units)))
    npix = np.asarray(M.sum(0)).ravel()
    print(f"{tag}: {len(units)} units ({len(hexes)} hexagons + zones) | ocean pixels {ocean.sum():,} | {time.time()-t0:.0f} s", flush=True)

    # daily mean thetao per unit
    f = glob.glob(os.path.join(R, "03_Data/01_Thetao", f"thetao_GLORYS12_P1D_PacCol_{tag}_*.nc"))[0]
    th = xr.open_dataset(f)["thetao"].squeeze(drop=True)
    th = th.rename({d: n for d, n in (("latitude", "lat"), ("longitude", "lon")) if d in th.dims}).transpose("time", "lat", "lon")
    assert th.sizes["lat"] == NLAT and th.sizes["lon"] == NLON, "thetao grid differs from the heatwave3 grid"
    times = pd.DatetimeIndex(th["time"].values).normalize()
    T = th.values.reshape(len(times), -1).astype(np.float32)
    T[:, ~ocean.ravel()] = 0.0
    T = np.nan_to_num(T, nan=0.0)
    temp = np.asarray(M.T @ T.T).T / np.where(npix > 0, npix, np.nan)                 # (time, unit)
    del T
    print(f"  thetao means done | {time.time()-t0:.0f} s", flush=True)

    ds = xr.Dataset(coords=dict(unit=units, time=times, year=YEARS, cat=[1, 2, 3, 4], lat=lat, lon=lon))
    ds["temp"] = (("unit", "time"), temp.T.astype(np.float32))
    ds["npix"] = (("unit",), npix.astype(np.int32))
    day0 = times[0]

    for kind in ("MHW", "MCS"):
        ev = xr.open_dataset(os.path.join(R, "05_Results/03_Detection", kind, tag, f"{kind.lower()}_{tag}_events.nc"))
        e = pd.DataFrame({v: ev[v].values for v in ("lon", "lat", "date_start", "date_end", "duration",
                                                    "intensity_mean", "intensity_max", "category")})
        ev.close()
        e["pix"] = (pd.Index(lat).get_indexer(e["lat"].to_numpy(), method="nearest") * NLON
                    + pd.Index(lon).get_indexer(e["lon"].to_numpy(), method="nearest"))
        e["year"] = pd.DatetimeIndex(e["date_start"]).year
        e["strong"] = (e["category"] >= 2).astype(np.float32)
        e = e[(e["year"] >= YEARS[0]) & (e["year"] <= YEARS[-1])]
        k = kind.lower()

        # per-pixel maps (1993-2022)
        g = e.groupby("pix")
        m = pd.DataFrame({"n": g.size(), "days": g["duration"].sum() / len(YEARS), "dur": g["duration"].mean(), "imean": g["intensity_mean"].mean(),
                          "imax": g["intensity_max"].mean(), "strong": 100 * g["strong"].mean()})
        for p in PROPS:
            a_ = np.full(NLAT * NLON, np.nan, np.float32)
            if p in ("freq", "days"):
                a_[ocean.ravel()] = 0.0
                a_[m.index] = m["n"].to_numpy() / len(YEARS) if p == "freq" else m["days"].to_numpy()
            else:
                a_[m.index] = m[p].to_numpy()
            ds[f"map_{k}_{p}"] = (("lat", "lon"), a_.reshape(NLAT, NLON))

        # daily pixels in event, by category, per unit (difference arrays)
        nd = len(times) + 1
        s0 = np.clip((pd.DatetimeIndex(e["date_start"]) - day0).days.to_numpy(), 0, nd - 1)
        s1 = np.clip((pd.DatetimeIndex(e["date_end"]) - day0).days.to_numpy() + 1, 0, nd - 1)
        cat = np.clip(e["category"].to_numpy(), 1, 4) - 1
        U = M[e["pix"].to_numpy()]                                                     # event x unit
        area = np.zeros((len(units), 4, nd), np.float32)
        for c in range(4):
            i = np.flatnonzero(cat == c)
            if not len(i):
                continue
            ue = U[i].tocoo()                                                          # (event, unit) pairs
            ei = i[ue.row]
            np.add.at(area[:, c, :], (ue.col, s0[ei]), 1.0)
            np.add.at(area[:, c, :], (ue.col, s1[ei]), -1.0)
        area = np.cumsum(area, axis=2)[:, :, :-1]
        ds[f"area_{k}"] = (("unit", "cat", "time"), np.rint(area).astype(np.uint16))

        # yearly properties per unit: events per pixel and year, means over the unit's events
        ue = U.tocoo()
        pe = pd.DataFrame({"unit": ue.col, "year": e["year"].to_numpy()[ue.row],
                           "dur": e["duration"].to_numpy()[ue.row], "imean": e["intensity_mean"].to_numpy()[ue.row],
                           "imax": e["intensity_max"].to_numpy()[ue.row], "strong": e["strong"].to_numpy()[ue.row]})
        gy = pe.groupby(["unit", "year"])
        ann = pd.DataFrame({"freq": gy.size(), "days": gy["dur"].sum(), "dur": gy["dur"].mean(), "imean": gy["imean"].mean(),
                            "imax": gy["imax"].mean(), "strong": 100 * gy["strong"].mean()}).reset_index()
        for p in PROPS:
            a_ = np.full((len(units), len(YEARS)), np.nan, np.float32)
            if p in ("freq", "days"):
                a_[:] = 0.0
            a_[ann["unit"].to_numpy(), ann["year"].to_numpy() - YEARS[0]] = ann[p].to_numpy()
            if p in ("freq", "days"):
                a_ /= np.maximum(npix, 1)[:, None]                                    # per pixel per year
            ds[f"ann_{k}_{p}"] = (("unit", "year"), a_)
        # maximum category per pixel and year (Hobday et al. 2018, Fig. 5); event year = year of start
        cm = np.zeros((len(YEARS), NLAT * NLON), np.uint8)
        gm = e.groupby(["year", "pix"])["category"].max()
        cm[gm.index.get_level_values(0).to_numpy() - YEARS[0], gm.index.get_level_values(1).to_numpy()] = np.clip(gm.to_numpy(), 1, 4)
        cm[:, ~ocean.ravel()] = 255
        ds[f"catmax_{k}"] = (("year", "lat", "lon"), cm.reshape(len(YEARS), NLAT, NLON))
        print(f"  {kind}: {len(e):,} events | {time.time()-t0:.0f} s", flush=True)

    ds.attrs.update(level=tag, depth=depth, years="1993-2022", hex_km=200,
                    note="map_* per pixel; temp, area_* and ann_* per unit (200 km hexagon or zone)")
    enc = {v: {"zlib": True, "complevel": 4} for v in ds.data_vars}
    for k in ("mhw", "mcs"):
        enc[f"catmax_{k}"]["_FillValue"] = np.uint8(255)
    ds.to_netcdf(out, encoding=enc)
    print(f"  saved {out} ({os.path.getsize(out) / 1e6:.0f} MB) | {time.time()-t0:.0f} s", flush=True)


if __name__ == "__main__":
    main()
