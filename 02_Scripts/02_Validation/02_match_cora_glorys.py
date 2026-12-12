"""
02_match_cora_glorys.py
-----------------------
Pilot step 2: match quality-controlled EasyCORA profiles (output of
01_extract_cora_profiles.py) with GLORYS12 daily `thetao` and compute
validation metrics by observation category and depth level.

Matching rules
  * Space : nearest GLORYS12 grid cell (1/12 deg)
  * Time  : same calendar day (GLORYS12 P1D = daily mean; profile = instantaneous)
  * Depth : observed profile interpolated to each GLORYS level
      - interior : linear interpolation if the bracketing observations are
                   no more than max(20 m, 25 % of level depth) apart
      - edges    : nearest observation if within max(6 m, 10 % of level depth)
  * Pairs where GLORYS is NaN (land / below sea floor) are dropped.

Observation categories
  PR_PF            Argo floats
  PR_CT_CTD        CTD casts            (WMO 830)
  PR_CT_hydrocast  Bottle hydrocasts    (WMO 810)
  PR_CT_mammal     Instrumented mammals (WMO 995)
  PR_CT_other      Other CTD-type codes
  PR_BT            XBT / MBT

Bias convention: bias = GLORYS - observation.

Outputs (in --out):
  matchups_<year>.csv.gz             one row per profile x level pair
  metrics_<year>_by_level.csv        N, bias, RMSE, r per category x level
  metrics_<year>_by_layer.csv        same, aggregated in depth layers

Usage:
  python 02_match_cora_glorys.py \
      --profiles ../../05_Results/02_Validation/01_Profiles/cora_profiles_2010_domain.csv.gz \
      --glorys-dir ../../03_Data/01_Thetao --year 2010 \
      --out ../../05_Results/02_Validation/02_Matchups
"""

import argparse
import glob
import re
import warnings
from pathlib import Path

import numpy as np
import pandas as pd
import xarray as xr

warnings.filterwarnings("ignore", category=RuntimeWarning)

LAYERS = [0, 50, 200, 500, 1100]  # layer edges (m) for the aggregated table
CT_CODES = {"830": "PR_CT_CTD", "810": "PR_CT_hydrocast", "995": "PR_CT_mammal"}


def category(row_platform, wmo):
    if row_platform == "PR_CT":
        return CT_CODES.get(str(wmo).strip().split(".")[0], "PR_CT_other")
    return row_platform


def glorys_files(gdir):
    """Return [(level_index, depth_m, path)] sorted by depth."""
    out = []
    for f in glob.glob(str(Path(gdir) / "thetao_GLORYS12_*_z*_*m_*.nc")):
        m = re.search(r"_z(\d+)_([\d.]+)m_", Path(f).name)
        if m:
            out.append((int(m.group(1)), float(m.group(2)), f))
    return sorted(out, key=lambda x: x[1])


def interp_profile(depth, value, levels):
    """Interpolate one observed profile to GLORYS levels following the matching rules."""
    order = np.argsort(depth)
    d, v = depth[order], value[order]
    d, keep = np.unique(d, return_index=True)
    v = v[keep]
    res = np.full(levels.shape, np.nan)
    if d.size == 0:
        return res
    for k, z in enumerate(levels):
        edge_tol = max(6.0, 0.10 * z)
        gap_tol = max(20.0, 0.25 * z)
        if z <= d[0]:
            if d[0] - z <= edge_tol:
                res[k] = v[0]
        elif z >= d[-1]:
            if z - d[-1] <= edge_tol:
                res[k] = v[-1]
        else:
            j = np.searchsorted(d, z)
            if d[j] - d[j - 1] <= gap_tol:
                w = (z - d[j - 1]) / (d[j] - d[j - 1])
                res[k] = v[j - 1] + w * (v[j] - v[j - 1])
    return res


def metrics(df):
    diff = df["glorys"] - df["obs"]
    r = df["glorys"].corr(df["obs"]) if len(df) > 2 else np.nan
    return pd.Series({"N": len(df), "n_profiles": df["profile_id"].nunique(),
                      "bias": diff.mean(), "rmse": np.sqrt((diff ** 2).mean()),
                      "mae": diff.abs().mean(), "r": r})


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--profiles", required=True)
    ap.add_argument("--glorys-dir", required=True)
    ap.add_argument("--year", type=int, required=True)
    ap.add_argument("--out", required=True)
    args = ap.parse_args()
    out = Path(args.out)
    out.mkdir(parents=True, exist_ok=True)

    files = glorys_files(args.glorys_dir)
    if not files:
        raise SystemExit(f"No GLORYS files found in {args.glorys_dir}")
    levels = np.array([f[1] for f in files])
    print(f"GLORYS levels found: {len(levels)} ({levels.min():.2f} - {levels.max():.2f} m)")

    obs = pd.read_csv(args.profiles, parse_dates=["time"])
    obs["category"] = [category(p, w) for p, w in zip(obs["platform"], obs["wmo_inst_type"])]

    # ---- 1. Interpolate each observed profile to GLORYS levels ----
    prof_rows, interp = [], []
    for pid, g in obs.groupby("profile_id", sort=False):
        vals = interp_profile(g["depth"].to_numpy(float), g["theta"].to_numpy(float), levels)
        if np.isfinite(vals).any():
            first = g.iloc[0]
            prof_rows.append((pid, first["category"], first["data_mode"], first["theta_method"],
                              first["time"], first["lat"], first["lon"]))
            interp.append(vals)
    prof = pd.DataFrame(prof_rows, columns=["profile_id", "category", "data_mode",
                                            "theta_method", "time", "lat", "lon"])
    interp = np.vstack(interp)  # (n_profiles, n_levels)
    prof["day"] = prof["time"].dt.floor("D")
    print(f"Profiles with at least one usable level: {len(prof)}")

    # ---- 2. Sample GLORYS at each profile (nearest cell, same day), level by level ----
    t0, t1 = f"{args.year}-01-01", f"{args.year}-12-31"
    glo = np.full(interp.shape, np.nan)
    for k, (_, z, f) in enumerate(files):
        with xr.open_dataset(f) as ds:
            da = ds["thetao"].squeeze(drop=True).sel(time=slice(t0, t1)).load()
            lat_name = "latitude" if "latitude" in da.dims else "lat"
            lon_name = "longitude" if "longitude" in da.dims else "lon"
            sel = da.sel({"time": xr.DataArray(prof["day"].values, dims="p"),
                          lat_name: xr.DataArray(prof["lat"].values, dims="p"),
                          lon_name: xr.DataArray(prof["lon"].values, dims="p")},
                         method="nearest")
            glo[:, k] = sel.values
        print(f"  level {k + 1:02d}/{len(files)}  {z:8.2f} m  done")

    # ---- 3. Build match-up table ----
    ip, ik = np.where(np.isfinite(interp) & np.isfinite(glo))
    mu = prof.iloc[ip].reset_index(drop=True).drop(columns="day")
    mu["level"] = ik + 1
    mu["depth"] = levels[ik]
    mu["obs"] = interp[ip, ik]
    mu["glorys"] = glo[ip, ik]
    mu.to_csv(out / f"matchups_{args.year}.csv.gz", index=False)

    by_level = mu.groupby(["category", "level", "depth"]).apply(metrics, include_groups=False).reset_index()
    by_level.to_csv(out / f"metrics_{args.year}_by_level.csv", index=False)

    mu["layer"] = pd.cut(mu["depth"], LAYERS, include_lowest=True,
                         labels=[f"{a}-{b} m" for a, b in zip(LAYERS[:-1], LAYERS[1:])])
    by_layer = (mu.groupby(["category", "layer"], observed=True)
                  .apply(metrics, include_groups=False).reset_index())
    by_layer.to_csv(out / f"metrics_{args.year}_by_layer.csv", index=False)

    # ---- Console report ----
    pd.set_option("display.width", 140)
    print(f"\n== Match-ups: {len(mu)} pairs from {mu['profile_id'].nunique()} profiles ==")
    print("\n== Metrics by category (all depths) ==")
    print(mu.groupby("category").apply(metrics, include_groups=False).round(3).to_string())
    print("\n== Metrics by category and layer (bias = GLORYS - obs, degC) ==")
    print(by_layer.round(3).to_string(index=False))
    print("\n== Argo/CTD by data mode (all depths) ==")
    sub = mu[mu["category"].isin(["PR_PF", "PR_CT_CTD"])]
    print(sub.groupby(["category", "data_mode"]).apply(metrics, include_groups=False).round(3).to_string())
    print("\n== Effect of missing salinity (all categories) ==")
    print(mu.groupby("theta_method").apply(metrics, include_groups=False).round(3).to_string())


if __name__ == "__main__":
    main()
