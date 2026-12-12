"""
04_fig_validation_regions.py  (SubMarineX - validation figure for the manuscript)
---------------------------------------------------------------------------------
GLORYS12 thetao vs Argo + CTD (EasyCORA), 1993-2022, by region.

  (a) Box plots of the error (GLORYS - observation) per region, all 36 levels
      pooled. Box = interquartile range, line = median, whiskers = 5th-95th
      percentiles (outliers not drawn). Under each box: N (profiles and pairs),
      bias (mean error) and RMSE.
  (b) RMSE versus depth per region (36 native GLORYS levels).

Correlation is deliberately NOT reported here: pooled over depth it reflects the
vertical temperature gradient, not model skill. It is reported on anomalies.

Regions: provisional latitude bands (Colombia > 1.5N, Ecuador 3.4S-1.5N,
Peru 18.35S-3.4S, Chile < 18.35S), to be replaced by the fishing-zone polygons.

Outputs (in --out): fig_val_regions.png / .pdf, val_regions_summary.csv
"""

import argparse
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

REGIONS = ["Colombia", "Ecuador", "Peru", "Chile"]
LABELS = {"Colombia": "Colombia", "Ecuador": "Ecuador", "Peru": "Perú", "Chile": "Chile"}
COLORS = {"Colombia": "#c2620e", "Ecuador": "#7a5195", "Peru": "#1b7f8e", "Chile": "#1f5fa8"}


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

    rows = []
    for r in REGIONS:
        e = mu.loc[mu["region"] == r, "err"]
        q = np.percentile(e, [5, 25, 50, 75, 95])
        rows.append(dict(region=r, n_profiles=mu.loc[mu["region"] == r, "profile_id"].nunique(), n_pairs=len(e),
                         bias=e.mean(), rmse=np.sqrt((e ** 2).mean()), sd=e.std(),
                         p05=q[0], p25=q[1], median=q[2], p75=q[3], p95=q[4]))
    summ = pd.DataFrame(rows)
    summ.to_csv(out / "val_regions_summary.csv", index=False)

    prof = (mu.groupby(["region", "depth"])["err"].apply(lambda x: np.sqrt((x ** 2).mean()))
              .rename("rmse").reset_index())

    plt.rcParams.update({"font.family": "sans-serif", "font.size": 10, "axes.spines.top": False,
                         "axes.spines.right": False})
    fig, (ax, bx) = plt.subplots(1, 2, figsize=(10, 4.6), gridspec_kw={"width_ratios": [1.5, 1]},
                                 constrained_layout=True)

    # (a) box plots from precomputed percentiles
    stats = [dict(label=LABELS[s.region], whislo=s.p05, q1=s.p25, med=s.median, q3=s.p75, whishi=s.p95, fliers=[])
             for s in summ.itertuples()]
    bp = ax.bxp(stats, showfliers=False, widths=0.55, patch_artist=True,
                medianprops=dict(color="black", lw=1.6), whiskerprops=dict(lw=1), capprops=dict(lw=1))
    for patch, r in zip(bp["boxes"], REGIONS):
        patch.set_facecolor(COLORS[r])
        patch.set_alpha(0.35)
        patch.set_edgecolor(COLORS[r])
    for i, s in enumerate(summ.itertuples(), start=1):
        ax.plot(i, s.bias, marker="D", color=COLORS[s.region], ms=5, zorder=3)
    ax.axhline(0, color="0.4", lw=0.8, ls="--")
    ax.set_ylabel("Error GLORYS12 − observación (°C)")
    ax.set_title("(a) Error por región, 0–1062 m", loc="left", fontsize=11, fontweight="bold")
    ylo = summ["p05"].min()
    ax.set_ylim(ylo - 0.55 * (summ["p95"].max() - ylo), summ["p95"].max() * 1.15)
    ytxt = ylo - 0.12 * (summ["p95"].max() - ylo)
    for i, s in enumerate(summ.itertuples(), start=1):
        ax.text(i, ytxt, f"N = {s.n_profiles:,} perfiles\n({s.n_pairs:,} pares)\nSesgo = {s.bias:+.2f} °C\nRMSE = {s.rmse:.2f} °C"
                .replace(",", " "), ha="center", va="top", fontsize=8.5)
    ax.text(0.99, 0.99, "◆ sesgo (media)   — mediana\ncaja: P25–P75   bigotes: P5–P95", transform=ax.transAxes,
            ha="right", va="top", fontsize=8, color="0.3")

    # (b) RMSE vs depth
    for r in REGIONS:
        p = prof[prof["region"] == r].sort_values("depth")
        bx.plot(p["rmse"], p["depth"], color=COLORS[r], lw=1.8, label=LABELS[r])
    bx.set_yscale("symlog", linthresh=10)
    bx.set_ylim(1100, 0)
    bx.set_yticks([0, 5, 10, 50, 100, 200, 500, 1000])
    bx.set_yticklabels(["0", "5", "10", "50", "100", "200", "500", "1000"])
    bx.set_xlabel("RMSE (°C)")
    bx.set_ylabel("Profundidad (m)")
    bx.set_xlim(left=0)
    bx.grid(alpha=0.3)
    bx.legend(frameon=False, loc="lower right")
    bx.set_title("(b) RMSE con la profundidad", loc="left", fontsize=11, fontweight="bold")

    fig.savefig(out / "fig_val_regions.png", dpi=300)
    fig.savefig(out / "fig_val_regions.pdf")
    pd.set_option("display.width", 150)
    print(summ.round(3).to_string(index=False))
    print(f"\nSaved in {out}")


if __name__ == "__main__":
    main()
