"""
03_validation_summary.py  (SubMarineX - GLORYS12 thetao validation, 1993-2022)
-----------------------------------------------------------------------------
Consolidates the yearly CORA-GLORYS12 match-ups (output of 02_match_cora_glorys.py)
into validation tables and figures.

Observation sources (categories)
  Main          : PR_PF (Argo), PR_CT_CTD (CTD, WMO 830)
  Supplementary : PR_BT (XBT/MBT), PR_CT_hydrocast (bottles, WMO 810)
  Excluded      : PR_CT_mammal (WMO 995), PR_CT_other
Bias convention: GLORYS - observation (degC).

Strata
  layer   : 0-50, 50-200, 200-500, 500-1100 m
  period  : 1993-2003 (pre-Argo) / 2004-2022 (Argo era)
  region  : provisional latitude bands of the four countries
            (Colombia > 1.5N, Ecuador 3.4S-1.5N, Peru 18.35S-3.4S, Chile < 18.35S)
            to be replaced by the fishing-zone polygons

Outputs in --out:
  val_metrics_by_level.csv, val_metrics_by_layer.csv, val_metrics_by_period.csv,
  val_metrics_by_region.csv, val_metrics_by_year.csv
  fig_val_profiles.png     bias, RMSE and r vs depth (main + supplementary sources)
  fig_val_scatter.png      GLORYS vs observation density, main sources, by layer
  fig_val_bias_maps.png    2x2 deg binned bias, main sources, by layer
  fig_val_by_year.png      yearly number of match-ups and RMSE by source
"""

import argparse
import glob
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

MAIN = ["PR_PF", "PR_CT_CTD"]
SUPP = ["PR_BT", "PR_CT_hydrocast"]
LABEL = {"PR_PF": "Argo", "PR_CT_CTD": "CTD", "PR_BT": "XBT/MBT", "PR_CT_hydrocast": "Hydrocast"}
COLOR = {"PR_PF": "#1f5fa8", "PR_CT_CTD": "#d1495b", "PR_BT": "#edae49", "PR_CT_hydrocast": "#66a182"}
LAYERS = [0, 50, 200, 500, 1100]


def region(lat):
    return np.select([lat > 1.5, lat > -3.4, lat > -18.35], ["Colombia", "Ecuador", "Peru"], "Chile")


def metrics(df):
    d = df["glorys"] - df["obs"]
    return pd.Series({
        "N": len(df), "n_profiles": df["profile_id"].nunique(),
        "bias": d.mean(), "rmse": np.sqrt((d ** 2).mean()), "mae": d.abs().mean(),
        "r": df["glorys"].corr(df["obs"]) if len(df) > 2 else np.nan,
        "std_ratio": df["glorys"].std() / df["obs"].std() if len(df) > 2 else np.nan,
    })


def table(df, keys):
    return df.groupby(keys, observed=True).apply(metrics, include_groups=False).reset_index()


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--matchups", required=True, help="folder with matchups_<year>.csv.gz")
    ap.add_argument("--out", required=True)
    args = ap.parse_args()
    out = Path(args.out).expanduser()
    out.mkdir(parents=True, exist_ok=True)

    files = sorted(glob.glob(str(Path(args.matchups).expanduser() / "matchups_[0-9][0-9][0-9][0-9].csv.gz")))
    mu = pd.concat([pd.read_csv(f, parse_dates=["time"]) for f in files], ignore_index=True)
    mu = mu[mu["category"].isin(MAIN + SUPP)].copy()
    mu["year"] = mu["time"].dt.year
    mu["period"] = np.where(mu["year"] <= 2003, "1993-2003", "2004-2022")
    mu["region"] = region(mu["lat"].values)
    mu["layer"] = pd.cut(mu["depth"], LAYERS, include_lowest=True,
                         labels=[f"{a}-{b} m" for a, b in zip(LAYERS[:-1], LAYERS[1:])])
    mu["src"] = mu["category"].map(LABEL)
    print(f"{len(files)} files | {len(mu):,} match-ups | {mu['profile_id'].nunique():,} profiles")

    t_lev = table(mu, ["src", "level", "depth"])
    t_lay = table(mu, ["src", "layer"])
    t_per = table(mu, ["src", "period", "layer"])
    t_reg = table(mu[mu["category"].isin(MAIN)], ["region", "layer"])
    t_yr = table(mu, ["src", "year"])
    for name, t in [("level", t_lev), ("layer", t_lay), ("period", t_per), ("region", t_reg), ("year", t_yr)]:
        t.to_csv(out / f"val_metrics_by_{name}.csv", index=False)

    # ---- Figure 1: profiles ----
    fig, axs = plt.subplots(1, 3, figsize=(12, 6), sharey=True, constrained_layout=True)
    for cat in MAIN + SUPP:
        s = t_lev[(t_lev["src"] == LABEL[cat]) & (t_lev["N"] >= 30)].sort_values("depth")
        if s.empty:
            continue
        kw = dict(color=COLOR[cat], lw=2.2 if cat in MAIN else 1.2, ls="-" if cat in MAIN else "--",
                  marker="o", ms=3, label=LABEL[cat])
        axs[0].plot(s["bias"], s["depth"], **kw)
        axs[1].plot(s["rmse"], s["depth"], **kw)
        axs[2].plot(s["r"], s["depth"], **kw)
    axs[0].axvline(0, color="k", lw=0.8)
    for ax, t in zip(axs, ["Bias GLORYS − obs (°C)", "RMSE (°C)", "Correlation r"]):
        ax.set_xlabel(t)
        ax.grid(alpha=0.3)
    axs[0].set_ylabel("Depth (m)")
    axs[0].set_yscale("symlog", linthresh=10)
    axs[0].set_ylim(1100, 0)
    if axs[0].get_legend_handles_labels()[0]:
        axs[0].legend(loc="lower left")
    fig.suptitle("GLORYS12 thetao vs EasyCORA, 1993–2022 (levels with N ≥ 30)")
    fig.savefig(out / "fig_val_profiles.png", dpi=150)

    # ---- Figure 2: density scatter, main sources by layer ----
    lays = mu["layer"].cat.categories
    fig, axs = plt.subplots(len(MAIN), len(lays), figsize=(4 * len(lays), 4 * len(MAIN)), constrained_layout=True)
    for r_, cat in enumerate(MAIN):
        for c_, lay in enumerate(lays):
            ax = axs[r_, c_]
            s = mu[(mu["category"] == cat) & (mu["layer"] == lay)]
            if len(s) < 10:
                ax.set_axis_off()
                continue
            lo, hi = np.nanpercentile(np.r_[s["obs"], s["glorys"]], [0.5, 99.5])
            ax.hexbin(s["obs"], s["glorys"], gridsize=60, bins="log", extent=(lo, hi, lo, hi), cmap="viridis", mincnt=1)
            ax.plot([lo, hi], [lo, hi], "w--", lw=1)
            m = metrics(s)
            ax.set_title(f"{LABEL[cat]} {lay}\nN={int(m.N):,} bias={m.bias:+.2f} RMSE={m.rmse:.2f} r={m.r:.3f}", fontsize=9)
            ax.set_xlabel("Observed θ (°C)")
            ax.set_ylabel("GLORYS θ (°C)")
    fig.savefig(out / "fig_val_scatter.png", dpi=130)

    # ---- Figure 3: binned bias maps, main sources ----
    m = mu[mu["category"].isin(MAIN)].copy()
    m["bx"] = np.floor(m["lon"] / 2) * 2 + 1
    m["by"] = np.floor(m["lat"] / 2) * 2 + 1
    m["d"] = m["glorys"] - m["obs"]
    fig, axs = plt.subplots(1, len(lays), figsize=(3.2 * len(lays), 8), constrained_layout=True)
    for ax, lay in zip(axs, lays):
        g = m[m["layer"] == lay].groupby(["bx", "by"])["d"].agg(["mean", "size"]).reset_index()
        g = g[g["size"] >= 20]
        sc = ax.scatter(g["bx"], g["by"], c=g["mean"], cmap="RdBu_r", vmin=-1, vmax=1, s=60, marker="s")
        ax.set_title(f"{lay}", fontsize=10)
        ax.set_xlim(-85, -65.5)
        ax.set_ylim(-60, 9.1)
        ax.set_aspect("equal")
        ax.grid(alpha=0.3)
    fig.colorbar(sc, ax=axs, shrink=0.6, label="Bias GLORYS − obs (°C), 2°×2° bins with N ≥ 20")
    fig.suptitle("Argo + CTD")
    fig.savefig(out / "fig_val_bias_maps.png", dpi=130)

    # ---- Figure 4: by year ----
    fig, axs = plt.subplots(2, 1, figsize=(10, 6), sharex=True, constrained_layout=True)
    for cat in MAIN + SUPP:
        s = t_yr[t_yr["src"] == LABEL[cat]]
        axs[0].plot(s["year"], s["n_profiles"], color=COLOR[cat], marker="o", ms=3, label=LABEL[cat])
        s = s[s["N"] >= 30]
        axs[1].plot(s["year"], s["rmse"], color=COLOR[cat], marker="o", ms=3)
    axs[0].set_yscale("log")
    axs[0].set_ylabel("Profiles per year")
    axs[0].legend(ncol=4)
    axs[1].set_ylabel("RMSE (°C)")
    for ax in axs:
        ax.grid(alpha=0.3)
    fig.savefig(out / "fig_val_by_year.png", dpi=130)

    # ---- Console report ----
    pd.set_option("display.width", 160)
    pd.set_option("display.max_rows", 200)
    print("\n== By source and layer ==")
    print(t_lay.round(3).to_string(index=False))
    print("\n== Main sources by period and layer ==")
    print(t_per[t_per["src"].isin([LABEL[c] for c in MAIN])].round(3).to_string(index=False))
    print("\n== Main sources (Argo + CTD) by region and layer ==")
    print(t_reg.round(3).to_string(index=False))
    print(f"\nSaved in {out}")


if __name__ == "__main__":
    main()
