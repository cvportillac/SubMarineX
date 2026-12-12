"""
01_detect_level.py  (SubMarineX - Objective 1)
---------------------------------------------
Detect marine heatwaves (MHW) and/or marine cold spells (MCS) on ONE GLORYS12
depth level with heatwave3 (Hobday et al. 2016, 2018), at native 1/12 deg.

Definition (shared by MHW and MCS)
  * Climatology  : 1993-01-01 to 2022-12-31 (30 years), 11-day window,
                   31-day smoothing of mean and percentile (heatwave3 defaults)
  * Threshold    : 90th percentile (MHW) / 10th percentile (MCS)
  * Events       : >= 5 days, gaps <= 2 days joined
  * Categories   : Hobday et al. (2018), computed inline

Outputs (per level and event type) in --out/<MHW|MCS>/<level_tag>/:
  <kind>_<level_tag>_clim.nc     seasonal climatology and threshold
  <kind>_<level_tag>_events.nc   one record per event and pixel (19 metrics)
The per-day event mask needed by Objective 3 is rebuilt later from the events
table (start/end dates), so the large per-day file is not written here.

Usage:
  python -u 01_detect_level.py --file <thetao_...zNN_...nc> --kind both \
         --out ~/SubMarineX/05_Results/03_Detection --threads 32
"""

import argparse
import os
import re
import time
from pathlib import Path

import heatwave3 as hw3

CLIM_PERIOD = ("1993-01-01", "2022-12-31")
KINDS = {
    "MHW": dict(pctile=90, coldSpells=False),
    "MCS": dict(pctile=10, coldSpells=True),
}


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--file", required=True, help="GLORYS12 thetao file of one level")
    ap.add_argument("--kind", choices=["MHW", "MCS", "both"], default="both")
    ap.add_argument("--out", required=True)
    ap.add_argument("--threads", type=int, default=int(os.environ.get("SLURM_CPUS_PER_TASK", 8)))
    args = ap.parse_args()

    f = Path(args.file).expanduser()
    m = re.search(r"_(z\d+_[\d.]+m)_", f.name)
    level_tag = m.group(1) if m else f.stem
    kinds = ["MHW", "MCS"] if args.kind == "both" else [args.kind]
    print(f"heatwave3 {hw3.__version__} | file {f.name} | level {level_tag} | threads {args.threads}")

    for kind in kinds:
        out_dir = Path(args.out).expanduser() / kind / level_tag
        out_dir.mkdir(parents=True, exist_ok=True)
        stem = str(out_dir / f"{kind.lower()}_{level_tag}")
        t0 = time.time()
        res = hw3.detect3(
            str(f), stem, CLIM_PERIOD,
            var_name="thetao",
            category=True, hemisphere="south",
            minDuration=5, joinAcrossGaps=True, maxGap=2,
            n_threads=args.threads,
            **KINDS[kind],
        )
        dt = time.time() - t0
        print(f"\n[{kind}] done in {dt / 60:.1f} min")
        for key, path in res.items():
            size = Path(path).stat().st_size / 1e9 if Path(path).exists() else float("nan")
            print(f"  {key:7s} {path}  ({size:.2f} GB)")
        if "events" in res:
            ev = hw3.hw3_export(res["events"], n=5)
            print(f"  first events:\n{ev}")


if __name__ == "__main__":
    main()
