"""
02_qc_level.py  (SubMarineX - Objective 1, quality control)
----------------------------------------------------------
Summary and quality-control maps of the MHW and MCS detection on ONE level.

Per pixel it computes
  * frequency (events/yr), mean duration (days), max |intensity| (degC),
    share of Strong-Extreme events (categories II-IV)
  * threshold amplitude: mean |thresh - seas| over the year (degC)
and flags suspicious pixels:
  * low amplitude   : |thresh - seas| < AMP_MIN (any tiny wiggle becomes an "event")
  * extreme frequency: above the 99.9th percentile of the level

Outputs in --out/<level_tag>/:
  qc_<level_tag>.png            4 x 2 panel map (MHW left, MCS right)
  qc_<level_tag>_summary.csv    domain summary per event type
  qc_<level_tag>_flags.csv      flagged pixels (lon, lat, reason)

Usage:
  python -u 02_qc_level.py --level z01_0000.494m \
         --events-root ~/SubMarineX/05_Results/03_Detection \
         --out ~/SubMarineX/05_Results/03_Detection/00_QC
"""

import argparse
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import xarray as xr

YEARS = 30.0
AMP_MIN = 0.05  # degC
CAT_NAMES = {1: "I Moderate", 2: "II Strong", 3: "III Severe", 4: "IV Extreme"}


def per_pixel(kind_dir, kind, tag):
    clim = xr.open_dataset(kind_dir / f"{kind.lower()}_{tag}_clim.nc")
    lon, lat = clim["lon"].values, clim["lat"].values
    amp = np.abs(clim["thresh"] - clim["seas"]).mean("doy").transpose("lat", "lon").values
    ocean = np.isfinite(clim["seas"].isel(doy=0).transpose("lat", "lon").values)

    ev = xr.open_dataset(kind_dir / f"{kind.lower()}_{tag}_events.nc")
    df = pd.DataFrame({
        "j": np.searchsorted(lat, ev["lat"].values),
        "i": np.searchsorted(lon, ev["lon"].values),
        "duration": ev["duration"].values,
        "imax": np.abs(ev["intensity_max"].values),
        "cat": ev["category"].values,
    })
    g = df.groupby(["j", "i"])
    shape = (lat.size, lon.size)
    grids = {}
    for name, ser in {
        "freq": g.size() / YEARS,
        "dur": g["duration"].mean(),
        "imax": g["imax"].max(),
        "strong": g["cat"].apply(lambda c: (c >= 2).mean() * 100),
    }.items():
        a = np.full(shape, np.nan)
        a[ser.index.get_level_values(0), ser.index.get_level_values(1)] = ser.values
        a[ocean & np.isnan(a)] = 0 if name == "freq" else np.nan
        grids[name] = a
    grids["amp"] = np.where(ocean, amp, np.nan)

    cats = df["cat"].value_counts().sort_index()
    summ = {
        "type": kind, "events": len(df), "ocean_pixels": int(ocean.sum()),
        "pixels_with_events": int(g.ngroups),
        "freq_mean_per_yr": np.nanmean(grids["freq"]),
        "freq_p50": np.nanpercentile(grids["freq"], 50), "freq_p99_9": np.nanpercentile(grids["freq"], 99.9),
        "duration_median_d": df["duration"].median(), "duration_p95_d": df["duration"].quantile(0.95),
        "duration_max_d": int(df["duration"].max()),
        "imax_median_C": df["imax"].median(), "imax_max_C": df["imax"].max(),
        "amp_min_C": np.nanmin(grids["amp"]), "amp_median_C": np.nanmedian(grids["amp"]),
    }
    for c, n in cats.items():
        summ[f"cat_{CAT_NAMES.get(int(c), c)}_%"] = 100 * n / len(df)

    flags = []
    jj, ii = np.where(grids["amp"] < AMP_MIN)
    flags += [(lon[i], lat[j], kind, f"low_amplitude<{AMP_MIN}") for j, i in zip(jj, ii)]
    thr = summ["freq_p99_9"]
    jj, ii = np.where(grids["freq"] > thr)
    flags += [(lon[i], lat[j], kind, f"freq>p99.9 ({thr:.2f}/yr)") for j, i in zip(jj, ii)]
    return lon, lat, grids, summ, flags


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--level", required=True, help="level tag, e.g. z01_0000.494m")
    ap.add_argument("--events-root", required=True)
    ap.add_argument("--out", required=True)
    args = ap.parse_args()
    root = Path(args.events_root).expanduser()
    out = Path(args.out).expanduser() / args.level
    out.mkdir(parents=True, exist_ok=True)

    res = {k: per_pixel(root / k / args.level, k, args.level) for k in ["MHW", "MCS"]}

    rows = [
        ("freq", "Frequency (events/yr)", "viridis"),
        ("dur", "Mean duration (days)", "magma"),
        ("imax", "Max |intensity| (°C)", "inferno"),
        ("strong", "Strong–Extreme events (%)", "plasma"),
        ("amp", "Threshold amplitude |p - clim| (°C)", "cividis"),
    ]
    fig, axs = plt.subplots(len(rows), 2, figsize=(8.5, 4.2 * len(rows)), constrained_layout=True)
    for c, kind in enumerate(["MHW", "MCS"]):
        lon, lat, grids, _, _ = res[kind]
        for r, (key, title, cmap) in enumerate(rows):
            a = grids[key]
            vmax = np.nanpercentile(a, 99)
            im = axs[r, c].pcolormesh(lon, lat, a, cmap=cmap, vmin=0, vmax=vmax, shading="auto")
            axs[r, c].set_title(f"{kind} – {title}", fontsize=10)
            axs[r, c].set_aspect("equal")
            fig.colorbar(im, ax=axs[r, c], shrink=0.8, extend="max")
    fig.suptitle(f"SubMarineX QC – GLORYS12 level {args.level} (1993–2022)")
    fig.savefig(out / f"qc_{args.level}.png", dpi=130)

    summ = pd.DataFrame([res[k][3] for k in ["MHW", "MCS"]]).set_index("type").T
    summ.to_csv(out / f"qc_{args.level}_summary.csv")
    flags = pd.DataFrame(res["MHW"][4] + res["MCS"][4], columns=["lon", "lat", "type", "reason"])
    flags.to_csv(out / f"qc_{args.level}_flags.csv", index=False)

    pd.set_option("display.width", 140)
    print(summ.to_string(float_format=lambda x: f"{x:,.3f}"))
    print("\n== Flagged pixels ==")
    print(flags.groupby(["type", "reason"]).size().to_string() if len(flags) else "none")
    print(f"\nSaved in {out}")


if __name__ == "__main__":
    main()
