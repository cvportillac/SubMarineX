"""
01_extract_cora_profiles.py
---------------------------
Pilot step 1: extract EasyCORA profiles (PR_PF Argo, PR_CT CTD, PR_BT XBT/MBT)
that fall inside the GLORYS12 study domain, apply quality control and compute
potential temperature so they can be compared with GLORYS12 `thetao`.

Quality control (per measurement):
  * POSITION_QC, TIME_QC, TEMP_QC, depth/pressure QC in {1, 2} (good / probably good)
  * depth between 0 and MAX_DEPTH m
Potential temperature:
  * if PSAL (QC 1-2) is available -> gsw.pt0_from_t (TEOS-10)
  * otherwise theta = TEMP and theta_method = "no_salinity" (e.g. XBT)

Output (in --out):
  cora_profiles_<year>_domain.csv.gz   one row per valid measurement
  cora_profiles_<year>_summary.csv     one row per profile

Usage:
  python 01_extract_cora_profiles.py --cora-dir ../../03_Data/02_InSitu_CORA \
         --year 2010 --out ../../05_Results/02_Validation/01_Profiles
"""

import argparse
import glob
from pathlib import Path

import gsw
import numpy as np
import pandas as pd
import xarray as xr

LON_MIN, LON_MAX = -85.0, -65.5
LAT_MIN, LAT_MAX = -60.0, 9.083
MAX_DEPTH = 1100.0
GOOD = (1, 2)
PLATFORMS = ["PF", "CT", "BT"]


def as_str(arr):
    """Decode netCDF char/bytes arrays into stripped Python strings."""
    arr = np.asarray(arr)
    if arr.ndim == 2:  # (N_PROF, STRINGxx) char matrix -> join characters
        arr = np.array([b"".join(np.atleast_1d(r).astype("S1")) if arr.dtype.kind == "S"
                        else "".join(map(str, r)) for r in arr])
    if arr.dtype.kind == "S":
        arr = np.char.decode(arr, "utf-8", errors="ignore")
    elif arr.dtype.kind == "O":
        arr = np.array([a.decode("utf-8", "ignore") if isinstance(a, bytes) else str(a)
                        for a in arr.ravel()]).reshape(arr.shape)
    return np.char.strip(arr.astype(str))


def qc_ok(ds, var, shape):
    """True where <var>_QC is good/probably good; True everywhere if QC is absent."""
    name = f"{var}_QC"
    if name not in ds:
        return np.ones(shape, dtype=bool)
    q = ds[name].values.astype(float)
    return np.isin(q, GOOD)


def extract_file(path, platform):
    ds = xr.open_dataset(path, decode_times=False, mask_and_scale=True)
    lon, lat = ds["LONGITUDE"].values, ds["LATITUDE"].values
    in_dom = (lon >= LON_MIN) & (lon <= LON_MAX) & (lat >= LAT_MIN) & (lat <= LAT_MAX)
    in_dom &= qc_ok(ds, "POSITION", lon.shape) & qc_ok(ds, "TIME", lon.shape)
    idx = np.where(in_dom)[0]
    if idx.size == 0:
        ds.close()
        return None

    ds = ds.isel(N_PROF=idx)
    shape = ds["TEMP"].shape  # (N_PROF, N_LEVELS)
    lat2 = np.broadcast_to(ds["LATITUDE"].values[:, None], shape)
    lon2 = np.broadcast_to(ds["LONGITUDE"].values[:, None], shape)

    # Depth: DEPH if present (metres), otherwise from PRES via TEOS-10
    depth = np.full(shape, np.nan)
    depth_qc = np.zeros(shape, dtype=bool)
    if "DEPH" in ds:
        d = ds["DEPH"].values.astype(float)
        ok = np.isfinite(d) & qc_ok(ds, "DEPH", shape)
        depth[ok], depth_qc[ok] = d[ok], True
    if "PRES" in ds:
        p = ds["PRES"].values.astype(float)
        need = ~depth_qc & np.isfinite(p) & qc_ok(ds, "PRES", shape)
        depth[need] = -gsw.z_from_p(p[need], lat2[need])
        depth_qc |= need

    temp = ds["TEMP"].values.astype(float)
    valid = depth_qc & np.isfinite(temp) & qc_ok(ds, "TEMP", shape)
    valid &= (depth >= 0) & (depth <= MAX_DEPTH)

    psal = np.full(shape, np.nan)
    if "PSAL" in ds:
        s = ds["PSAL"].values.astype(float)
        ok = np.isfinite(s) & qc_ok(ds, "PSAL", shape)
        psal[ok] = s[ok]

    # Potential temperature (reference 0 dbar)
    theta = temp.copy()
    has_s = valid & np.isfinite(psal)
    if has_s.any():
        pres = gsw.p_from_z(-depth[has_s], lat2[has_s])
        sa = gsw.SA_from_SP(psal[has_s], pres, lon2[has_s], lat2[has_s])
        theta[has_s] = gsw.pt0_from_t(sa, temp[has_s], pres)

    t = pd.to_datetime(ds["TIME"].values, unit="D", origin="1950-01-01")
    meta = pd.DataFrame({
        "platform": f"PR_{platform}",
        "file": Path(path).name,
        "prof": idx,
        "platform_number": as_str(ds["PLATFORM_NUMBER"].values) if "PLATFORM_NUMBER" in ds else "",
        "wmo_inst_type": as_str(ds["WMO_INST_TYPE"].values) if "WMO_INST_TYPE" in ds else "",
        "data_mode": as_str(ds["DATA_MODE"].values) if "DATA_MODE" in ds else "",
        "time": t,
        "lat": ds["LATITUDE"].values,
        "lon": ds["LONGITUDE"].values,
    })
    ds.close()

    ip, il = np.where(valid)
    if ip.size == 0:
        return None
    rows = meta.iloc[ip].reset_index(drop=True)
    rows["depth"] = depth[ip, il]
    rows["temp"] = temp[ip, il]
    rows["psal"] = psal[ip, il]
    rows["theta"] = theta[ip, il]
    rows["theta_method"] = np.where(np.isfinite(rows["psal"]), "teos10", "no_salinity")
    return rows


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--cora-dir", required=True)
    ap.add_argument("--year", type=int, required=True)
    ap.add_argument("--out", required=True)
    args = ap.parse_args()
    out = Path(args.out)
    out.mkdir(parents=True, exist_ok=True)

    tables = []
    for p in PLATFORMS:
        files = sorted(glob.glob(f"{args.cora_dir}/**/{args.year}/*_PR_{p}.nc", recursive=True))
        n_before = len(tables)
        for f in files:
            r = extract_file(f, p)
            if r is not None:
                tables.append(r)
        print(f"PR_{p}: {len(files)} files read, {len(tables) - n_before} with data in domain")

    if not tables:
        print("No valid profiles found.")
        return
    df = pd.concat(tables, ignore_index=True)
    df["profile_id"] = df["file"] + ":" + df["prof"].astype(str)
    df.to_csv(out / f"cora_profiles_{args.year}_domain.csv.gz", index=False)

    summ = (df.groupby("profile_id")
              .agg(platform=("platform", "first"), wmo_inst_type=("wmo_inst_type", "first"),
                   data_mode=("data_mode", "first"), time=("time", "first"),
                   lat=("lat", "first"), lon=("lon", "first"),
                   n_levels=("depth", "size"), max_depth=("depth", "max"),
                   theta_method=("theta_method", "first"))
              .reset_index())
    summ.to_csv(out / f"cora_profiles_{args.year}_summary.csv", index=False)

    # ---- Console report ----
    print("\n== Valid profiles by platform ==")
    print(summ.groupby("platform").size().to_string())
    print("\n== Profiles by platform and WMO instrument type ==")
    print(summ.groupby(["platform", "wmo_inst_type"]).size().to_string())
    print("\n== Data mode by platform ==")
    print(summ.groupby(["platform", "data_mode"]).size().to_string())
    print("\n== Maximum profile depth (m) by platform: quantiles ==")
    print(summ.groupby("platform")["max_depth"].quantile([0.1, 0.5, 0.9]).unstack().round(0).to_string())
    print("\n== Profiles reaching >= 500 m and >= 1000 m ==")
    print(summ.groupby("platform")["max_depth"]
              .agg(ge500=lambda x: (x >= 500).sum(), ge1000=lambda x: (x >= 1000).sum()).to_string())
    print("\n== Theta method by platform ==")
    print(summ.groupby(["platform", "theta_method"]).size().to_string())
    print("\n== Latitude range by platform ==")
    print(summ.groupby("platform")["lat"].describe()[["min", "25%", "50%", "75%", "max"]].round(1).to_string())


if __name__ == "__main__":
    main()
