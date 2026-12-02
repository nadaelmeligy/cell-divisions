#!/usr/bin/env python3
"""
medium_cells.py -- do the medium cells' volume and area stiffness change the organoid?

Reads runs/medium_cells/{baseline,soft_volume,soft_area} and plots, against time, the number of
organoid cells, their median pressure and their mean surface area (from the saved topologies).
The medium cells are not counted. Writes experiments/medium_cells/results/medium_cells.png and
prints, per run, the pressure rise from t = 60 to 80 and, for the baseline, the medium cells at
t = 1 and 80: how many, how many touch the organoid, their mean volume and mean area.
    python3 experiments/medium_cells/medium_cells.py
"""

import csv
import os
import sys
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT))
os.environ.setdefault("MPLBACKEND", "Agg")
import matplotlib.pyplot as plt  # noqa: E402
from toolbox import growthViz as gv  # noqa: E402

RUNS = {
    "baseline": "baseline: medium kv 10, kS 1",
    "soft_volume": "medium kv 1, kS 1",
    "soft_area": "medium kv 10, kS 0.1",
}


def metrics(run):
    rows = list(csv.DictReader(open(ROOT / "runs/medium_cells" / run / "metrics.csv")))
    return (
        [float(r["t"]) for r in rows],
        [float(r["n_cells"]) for r in rows],
        [float(r["median_P"]) for r in rows],
    )


def topo(run, t):
    return gv.read_topo(ROOT / f"runs/medium_cells/{run}/seg_{t:07d}/{t:07d}.sample.topo")


def face_area(p, V, E, P):
    pts = np.array([V[v] for v in gv.polygon_loop(P[p], E)])
    c = pts.mean(axis=0)
    return sum(
        0.5 * np.linalg.norm(np.cross(pts[i] - c, pts[(i + 1) % len(pts)] - c))
        for i in range(len(pts))
    )


def mean_cell_area(run, t):
    V, E, P, C = topo(run, t)
    return np.mean([sum(face_area(p, V, E, P) for p in ps) for ps, typ in C.values() if typ > 0])


def medium_layer(run, t):
    """Number of medium cells, the fraction touching the organoid, their mean volume and area."""
    V, E, P, C = topo(run, t)
    medium = [cid for cid, (_, typ) in C.items() if typ == 0]
    touching = set()
    for owners in gv.polygon_cells(C).values():
        if any(typ > 0 for _, typ in owners):
            touching.update(cid for cid, typ in owners if typ == 0)
    volume = np.mean([gv.cell_geometry(cid, V, E, P, C)[0] for cid in medium])
    area = np.mean([sum(face_area(p, V, E, P) for p in C[cid][0]) for cid in medium])
    return len(medium), len(touching) / len(medium), volume, area


def main():
    fig, axes = plt.subplots(1, 3, figsize=(14, 4), dpi=130)
    for run, label in RUNS.items():
        t, n, p = metrics(run)
        ts = list(range(10, int(t[-1]) + 1, 10))
        area = [mean_cell_area(run, s) for s in ts]
        axes[0].plot(t, n, lw=2, label=label)
        axes[1].plot(t, p, lw=2, label=label)
        axes[2].plot(ts, area, "o-", lw=2, label=label)
        p_at = dict(zip(t, p))
        rise = p_at[80] - p_at[60]
        print(
            f"{label}: t = {t[-1]:g}, {n[-1]:.0f} cells, median P {p[-1]:.2f} "
            f"(rise from t = 60: {rise:+.2f}), area {area[-1]:.2f}"
        )
    for s in (1, 80):
        count, touching, volume, area = medium_layer("baseline", s)
        print(
            f"baseline medium at t = {s}: {count} cells, {touching:.0%} touch the organoid, "
            f"mean volume {volume:.2f} (target 1), mean area {area:.2f} (target 5.6)"
        )
    axes[0].set_title("number of organoid cells")
    axes[1].set_title("median pressure P of organoid cells")
    axes[2].set_title("mean surface area of an organoid cell")
    for ax in axes:
        ax.set_xlabel("time")
    axes[0].legend(frameon=False)
    fig.tight_layout()
    out = ROOT / "experiments/medium_cells/results"
    out.mkdir(exist_ok=True)
    fig.savefig(out / "medium_cells.png")


if __name__ == "__main__":
    main()
