"""SubMarineX - OE2: vertical class of each event (surface / mixed / subsurface) per level, zone and year.

Pixel-wise adaptation of Sun et al. (2023, Nat. Geosci. 16, 1099-1104): for every event detected by
heatwave3 at level z, count the days on which the same pixel is also in an event of the same kind at the
surface level (z01, 0.494 m):
    surface     all its days have a surface event      (the event at the surface level is always "surface")
    mixed       some of its days have a surface event
    subsurface  none of its days has a surface event
Each event is counted in the year it starts (Oliver et al. 2018), like the OE1 annual properties.

Inputs (under --root)
  05_Results/03_Detection/<KIND>/<tag>/<kind>_<tag>_events.nc   heatwave3 events
  05_Results/03_Detection/MHW/<tag>/mhw_<tag>_clim.nc           grid and ocean mask of the level
  03_Data/03_EEZ/pixel_zona_hex_GLORYS12.csv.gz                       fishing zone of each pixel
Output
  05_Results/06_OE3/01_Observed/oe2_vc_<tag>.nc
    n_<kind>(unit, cls, year)      number of events (all pixels of the zone)
    freq_<kind>(unit, cls, year)   events per pixel per year       (n / ocean pixels of the zone at this level)
    days_<kind>(unit, cls, year)   event days per pixel per year
    npix(unit)                     ocean pixels of the zone at this level
  units: Colombia, Ecuador, Peru, Chile, Todas; cls: surface, mixed, subsurface
Usage: python 06_OE3/01_vertical_class.py --level z05_0005.078m [--root ~/SubMarineX]
"""
import argparse
import os
import time

import numpy as np
import pandas as pd
import xarray as xr

YEARS = np.arange(1993, 2023)
ZONAS = ["Colombia", "Ecuador", "Peru", "Chile", "Todas"]
CLS = ["surface", "mixed", "subsurface"]
DAY0 = pd.Timestamp("1993-01-01")
ND = (pd.Timestamp("2022-12-31") - DAY0).days + 1
EVD = "05_Results/03_Detection"


def grid(R, tag):
    c = xr.open_dataset(os.path.join(R, EVD, "MHW", tag, f"mhw_{tag}_clim.nc"))
    lon, lat = c["lon"].values, c["lat"].values
    ocean = np.isfinite(c["seas"].isel(doy=0).transpose("lat", "lon").values).ravel()
    depth = float(c.attrs.get("depth_value", np.nan))
    c.close()
    return lon, lat, ocean, depth


def events(R, kind, tag, lon, lat, row_of_pix):
    """Events inside the fishing zones: zone row, first and last day (index from 1993-01-01), year."""
    ev = xr.open_dataset(os.path.join(R, EVD, kind, tag, f"{kind.lower()}_{tag}_events.nc"))
    e = pd.DataFrame({v: ev[v].values for v in ("lon", "lat", "date_start", "date_end")})
    ev.close()
    il = pd.Index(lat).get_indexer(e["lat"].to_numpy(), method="nearest")
    io = pd.Index(lon).get_indexer(e["lon"].to_numpy(), method="nearest")
    on_grid = (np.abs(lat[il] - e["lat"].to_numpy()) < 1e-3) & (np.abs(lon[io] - e["lon"].to_numpy()) < 1e-3)
    e["row"] = np.where(on_grid, row_of_pix[il * len(lon) + io], -1)
    e["s"] = (pd.DatetimeIndex(e["date_start"]) - DAY0).days.to_numpy()
    e["e"] = (pd.DatetimeIndex(e["date_end"]) - DAY0).days.to_numpy()
    e["year"] = pd.DatetimeIndex(e["date_start"]).year
    e = e[(e["row"] >= 0) & (e["year"] >= YEARS[0]) & (e["year"] <= YEARS[-1])]
    e["s"], e["e"] = e["s"].clip(0, ND - 1), e["e"].clip(0, ND - 1)
    return e[["row", "s", "e", "year"]].reset_index(drop=True)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--level", required=True)
    ap.add_argument("--root", default=os.path.expanduser("~/SubMarineX"))
    ap.add_argument("--shift", type=int, default=0,
                    help="null model: shift the surface events by this many whole years (circular, 365 d/yr)")
    a = ap.parse_args()
    R, tag, t0 = a.root, a.level, time.time()
    out_dir = os.path.join(R, "05_Results", "06_OE3", f"02_Null/shift{a.shift:02d}" if a.shift else "01_Observed")
    os.makedirs(out_dir, exist_ok=True)
    out = os.path.join(out_dir, f"oe2_vc_{tag}.nc")
    tags = sorted(t for t in os.listdir(os.path.join(R, EVD, "MHW")) if t.startswith("z"))
    tag0 = tags[0]                                                                     # surface level

    lon, lat, ocean, depth = grid(R, tag)
    lon0, lat0, ocean0, _ = grid(R, tag0)
    assert np.allclose(lon, lon0) and np.allclose(lat, lat0), "grid differs from the surface level"

    # pixels of the fishing zones (rows of the surface mask); zone of each row
    pm = pd.read_csv(os.path.join(R, "03_Data/03_EEZ/pixel_zona_hex_GLORYS12.csv.gz"), keep_default_na=False)
    pm = pm[pm["zona"] != ""]
    pix = (pd.Index(lat).get_indexer(pm["lat"].to_numpy(), method="nearest") * len(lon)
           + pd.Index(lon).get_indexer(pm["lon"].to_numpy(), method="nearest"))
    pm = pm.assign(pix=pix).drop_duplicates("pix")
    pm = pm[ocean0[pm["pix"].to_numpy()]].reset_index(drop=True)                     # ocean at the surface
    row_of_pix = np.full(len(lon) * len(lat), -1, np.int64)
    row_of_pix[pm["pix"].to_numpy()] = np.arange(len(pm))
    zona_row = pm["zona"].to_numpy()
    ocean_row = ocean[pm["pix"].to_numpy()]                                            # ocean at this level
    npix = np.array([ocean_row.sum() if z == "Todas" else (ocean_row & (zona_row == z)).sum() for z in ZONAS])
    print(f"{tag}: depth {depth:.1f} m | zone pixels {len(pm):,} | ocean here {ocean_row.sum():,} | {time.time()-t0:.0f} s", flush=True)

    ds = xr.Dataset(coords=dict(unit=ZONAS, cls=CLS, year=YEARS))
    ds["npix"] = (("unit",), npix.astype(np.int32))
    for kind in ("MHW", "MCS"):
        k = kind.lower()
        e = events(R, kind, tag, lon, lat, row_of_pix)
        if tag == tag0 and a.shift == 0:
            e["cls"] = 0
        else:
            # cumulative surface-event days per zone pixel: C[row, d] = surface event days before day d
            e0 = events(R, kind, tag0, lon, lat, row_of_pix)
            npx = len(pm)
            D = np.zeros(npx * (ND + 1), np.int8)
            np.add.at(D, e0["row"].to_numpy() * (ND + 1) + e0["s"].to_numpy(), 1)
            np.add.at(D, e0["row"].to_numpy() * (ND + 1) + e0["e"].to_numpy() + 1, -1)
            on = np.cumsum(D.reshape(npx, ND + 1), axis=1, dtype=np.int8)[:, :ND]          # 1 = surface in event
            del D
            if a.shift:                                                                     # null model: same surface
                on = np.roll(on, a.shift * 365, axis=1)                                     # events, unrelated in time
            assert on.min() >= 0 and on.max() <= 1, "overlapping surface events in one pixel"
            C = np.zeros((npx, ND + 1), np.int16)
            np.cumsum(on, axis=1, dtype=np.int16, out=C[:, 1:])
            del on
            r, s, f = e["row"].to_numpy(), e["s"].to_numpy(), e["e"].to_numpy()
            both = C[r, f + 1] - C[r, s]                                                     # days with surface event
            dur = f - s + 1
            e["cls"] = np.where(both == dur, 0, np.where(both == 0, 2, 1))
            del C
        e["days"] = e["e"] - e["s"] + 1
        e["zona"] = zona_row[e["row"].to_numpy()]
        n = np.zeros((len(ZONAS), len(CLS), len(YEARS)), np.float64)
        d = np.zeros_like(n)
        for u, z in enumerate(ZONAS):
            ez = e if z == "Todas" else e[e["zona"] == z]
            g = ez.groupby(["cls", "year"])
            cnt, dd = g.size(), g["days"].sum()
            for (c, y), v in cnt.items():
                n[u, c, y - YEARS[0]] = v
                d[u, c, y - YEARS[0]] = dd[(c, y)]
        den = np.where(npix > 0, npix, np.nan)[:, None, None]
        ds[f"n_{k}"] = (("unit", "cls", "year"), n.astype(np.int32))
        ds[f"freq_{k}"] = (("unit", "cls", "year"), (n / den).astype(np.float32))
        ds[f"days_{k}"] = (("unit", "cls", "year"), (d / den).astype(np.float32))
        sh = np.bincount(e["cls"], minlength=3) / max(len(e), 1) * 100
        print(f"  {kind}: {len(e):,} events | surface {sh[0]:.1f} % mixed {sh[1]:.1f} % subsurface {sh[2]:.1f} % | {time.time()-t0:.0f} s", flush=True)

    ds.attrs.update(shift_years=a.shift, level=tag, depth=depth, surface_level=tag0, years="1993-2022",
                    method="pixel-wise vertical class after Sun et al. (2023): share of event days with a surface event of the same kind")
    ds.to_netcdf(out)
    print(f"  saved {out} | {time.time()-t0:.0f} s", flush=True)


if __name__ == "__main__":
    main()
