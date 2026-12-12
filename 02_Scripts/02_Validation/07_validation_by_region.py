"""
05_validation_by_region.py  (SubMarineX - validation by fishing zone)
--------------------------------------------------------------------
GLORYS12 thetao vs Argo + CTD (EasyCORA), 1993-2022, one block per region:

  left  : density scatter of GLORYS12 vs observed theta (all 36 levels pooled),
          with N (profiles and pairs), bias and RMSE
  right : mean vertical profile of theta, GLORYS12 vs observations, +-1 SD,
          on the 36 native GLORYS levels

Regions: provisional latitude bands (Colombia > 1.5N, Ecuador 3.4S-1.5N,
Peru 18.35S-3.4S, Chile < 18.35S), to be replaced by the fishing-zone polygons.

Outputs (in --out):
  fig_val_by_region.png / .pdf      manuscript figure (4 rows x 2 panels)
  app_validation_by_region.json     compact data for the app (2-D histograms
                                    as non-empty cells + mean profiles)
"""

import argparse
import json
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from matplotlib.colors import LogNorm

REGIONS = ["Colombia", "Ecuador", "Peru", "Chile"]
LABELS = {"Colombia": "Colombia", "Ecuador": "Ecuador", "Peru": "Perú", "Chile": "Chile"}
BIN = 0.25  # degC, 2-D histogram bin


def region(lat):
    return np.select([lat > 1.5, lat > -3.4, lat > -18.35], ["Colombia", "Ecuador", "Peru"], "Chile")


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--matchups", required=True, help="matchups_ArgoCTD_1993-2022.csv.gz")
    ap.add_argument("--out", required=True)
    args = ap.parse_args()
    out = Path(args.out).expanduser()
    out.mkdir(parents=True, exist_ok=True)

    mu = pd.read_csv(args.matchups, usecols=["profile_id", "lat", "level", "depth", "obs", "glorys"])
    mu["region"] = region(mu["lat"].values)
    mu["err"] = mu["glorys"] - mu["obs"]

    app = {"bin": BIN, "regions": {}}
    plt.rcParams.update({"font.family": "sans-serif", "font.size": 9,
                         "axes.spines.top": False, "axes.spines.right": False})
    fig, axs = plt.subplots(len(REGIONS), 2, figsize=(8.2, 3.3 * len(REGIONS)),
                            gridspec_kw={"width_ratios": [1.15, 1]}, constrained_layout=True)

    for k, r in enumerate(REGIONS):
        d = mu[mu["region"] == r]
        e = d["err"]
        stats = dict(n_profiles=int(d["profile_id"].nunique()), n_pairs=int(len(d)),
                     bias=float(e.mean()), rmse=float(np.sqrt((e ** 2).mean())))
        lo = np.floor(min(d["obs"].quantile(0.001), d["glorys"].quantile(0.001)) / BIN) * BIN
        hi = np.ceil(max(d["obs"].quantile(0.999), d["glorys"].quantile(0.999)) / BIN) * BIN
        edges = np.arange(lo, hi + BIN, BIN)
        H, _, _ = np.histogram2d(d["obs"], d["glorys"], bins=[edges, edges])
        ii, jj = np.nonzero(H)
        prof = (d.groupby("depth").agg(n=("obs", "size"), obs_mean=("obs", "mean"), obs_sd=("obs", "std"),
                                       gl_mean=("glorys", "mean"), gl_sd=("glorys", "std"))
                  .reset_index().sort_values("depth"))
        app["regions"][r] = {
            **{k2: round(v, 3) if isinstance(v, float) else v for k2, v in stats.items()},
            "range": [float(lo), float(hi)],
            "cells": [[int(i), int(j), int(H[i, j])] for i, j in zip(ii, jj)],
            "profile": prof.round(3).values.tolist(),
            "profile_cols": list(prof.columns),
        }

        # ---- left: density scatter
        ax = axs[k, 0]
        hb = ax.hexbin(d["obs"], d["glorys"], gridsize=55, bins="log", extent=(lo, hi, lo, hi),
                       cmap="viridis", mincnt=1)
        ax.plot([lo, hi], [lo, hi], color="white", ls="--", lw=1)
        ax.set_xlim(lo, hi)
        ax.set_ylim(lo, hi)
        ax.set_aspect("equal")
        ax.set_xlabel("θ observada (°C)")
        ax.set_ylabel("θ GLORYS12 (°C)")
        ax.set_title(f"{LABELS[r]} · N = {stats['n_profiles']:,} perfiles ({stats['n_pairs']:,} pares)\n"
                     f"sesgo = {stats['bias']:+.2f} °C · RMSE = {stats['rmse']:.2f} °C".replace(",", " "),
                     loc="left", fontsize=9)
        fig.colorbar(hb, ax=ax, shrink=0.8, label="pares (log)")

        # ---- right: mean profiles +- 1 SD
        bx = axs[k, 1]
        z = prof["depth"].values
        for col, c, lab in [("obs", "#c2620e", "Argo + CTD"), ("gl", "#1f5fa8", "GLORYS12")]:
            m, s = prof[f"{col}_mean"].values, prof[f"{col}_sd"].values
            bx.fill_betweenx(z, m - s, m + s, color=c, alpha=0.18, lw=0)
            bx.plot(m, z, color=c, lw=1.8, label=lab)
        bx.set_yscale("symlog", linthresh=10)
        bx.set_ylim(1100, 0)
        bx.set_yticks([0, 5, 10, 50, 100, 200, 500, 1000])
        bx.set_yticklabels(["0", "5", "10", "50", "100", "200", "500", "1000"])
        bx.set_xlabel("θ media ± 1 DE (°C)")
        bx.set_ylabel("Profundidad (m)")
        bx.grid(alpha=0.3)
        if k == 0:
            bx.legend(frameon=False, loc="lower right")

    fig.savefig(out / "fig_val_by_region.png", dpi=300)
    fig.savefig(out / "fig_val_by_region.pdf")
    (out / "app_validation_by_region.json").write_text(json.dumps(app, separators=(",", ":")))
    for r in REGIONS:
        a = app["regions"][r]
        print(f"{r:9s} perfiles={a['n_profiles']:>6} pares={a['n_pairs']:>8} sesgo={a['bias']:+.3f} "
              f"RMSE={a['rmse']:.3f} rango=[{a['range'][0]:.2f}, {a['range'][1]:.2f}] celdas={len(a['cells'])}")
    print(f"JSON: {(out / 'app_validation_by_region.json').stat().st_size / 1024:.0f} KB | saved in {out}")


if __name__ == "__main__":
    main()
