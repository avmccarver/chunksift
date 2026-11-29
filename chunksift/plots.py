"""Plots made from the Part A output files.

Every plot reads only the CSV files in the output directory, so plots can
be remade (`chunksift plot OUTDIR`) without rerunning the matching.
"""

from __future__ import annotations

import os

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt                       # noqa: E402
from matplotlib.colors import ListedColormap          # noqa: E402
from matplotlib.patches import Patch, Rectangle       # noqa: E402
import numpy as np                                    # noqa: E402

from .io import read_csv                              # noqa: E402

INK = "#0b0b0b"
INK_SOFT = "#5c5c5c"
GRID = "#e7e7e7"
AXIS = "#c2c2c2"

# Status of a pulsar on a day -> (colour, marker drawn in the cell, label).
# Colours follow a fixed status palette; markers mean colour never carries
# the meaning alone.
STATUS = {
    "detected":        ("#0aac23", "",  "Detected"),
    "suspicious_only": ("#fbb315", "?", "Only suspicious harmonics"),
    "zapped_in_search": ("#9aa7b8", "z", "Removed by the birds file before the search"),
    "missed":          ("#dc3c3d", "x", "Expected but not detected"),
    "not_expected":    ("#e7e7e7", "",  "Not expected (|z| > zmax or out of band)"),
    "not_covered":     ("#ffffff", "",  "DM not searched that day"),
}


def _style(ax):
    for side in ("top", "right"):
        ax.spines[side].set_visible(False)
    for side in ("left", "bottom"):
        ax.spines[side].set_color(AXIS)
    ax.tick_params(colors=INK_SOFT, labelcolor=INK)


def _sort_key(name: str):
    """J1748-2446A ... Z, then aa ... ax (catalogue order)."""
    suffix = name.split("2446")[-1] if "2446" in name else name
    return (len(suffix), suffix.lower() if len(suffix) > 1 else suffix)


def detection_grid(outdir: str) -> str:
    rows = read_csv(os.path.join(outdir, "known_detections.csv"))
    pulsars = sorted({r["pulsar"] for r in rows}, key=_sort_key)
    days = sorted({int(r["day"]) for r in rows})
    codes = list(STATUS)
    grid = np.zeros((len(pulsars), len(days)), dtype=int)
    pi = {p: i for i, p in enumerate(pulsars)}
    di = {d: j for j, d in enumerate(days)}
    for r in rows:
        grid[pi[r["pulsar"]], di[int(r["day"])]] = codes.index(r["status"])

    fig, ax = plt.subplots(figsize=(max(8, 0.32 * len(days) + 3),
                                    max(5, 0.22 * len(pulsars) + 2)))
    cmap = ListedColormap([STATUS[c][0] for c in codes])
    ax.imshow(grid, cmap=cmap, vmin=-0.5, vmax=len(codes) - 0.5,
              aspect="auto", interpolation="nearest")
    # Thin white gaps between cells.
    ax.set_xticks(np.arange(-0.5, len(days)), minor=True)
    ax.set_yticks(np.arange(-0.5, len(pulsars)), minor=True)
    ax.grid(which="minor", color="white", linewidth=1.0)
    ax.tick_params(which="minor", length=0)
    for i in range(len(pulsars)):
        for j in range(len(days)):
            mark = STATUS[codes[grid[i, j]]][1]
            if mark:
                ax.text(j, i, mark, ha="center", va="center", fontsize=7,
                        color=INK, fontweight="bold")
    ax.set_xticks(range(len(days)))
    ax.set_xticklabels([str(d) for d in days], rotation=90, fontsize=7)
    ax.set_yticks(range(len(pulsars)))
    ax.set_yticklabels([p.replace("J1748-2446", "Ter5 ") for p in pulsars], fontsize=7)
    ax.set_xlabel("Observation (MJD)", color=INK)
    ax.set_title("Known Terzan 5 pulsars detected in each observation",
                 color=INK, loc="left", fontsize=11)
    for s in ax.spines.values():
        s.set_visible(False)
    handles = [Patch(facecolor=STATUS[c][0], edgecolor=AXIS,
                     label=(f"[{STATUS[c][1]}] " if STATUS[c][1] else "") + STATUS[c][2])
               for c in codes]
    ax.legend(handles=handles, loc="upper left", bbox_to_anchor=(1.01, 1.0),
              frameon=False, fontsize=8)
    fig.tight_layout()
    path = os.path.join(outdir, "plots", "detection_grid.png")
    os.makedirs(os.path.dirname(path), exist_ok=True)
    fig.savefig(path, dpi=150)
    plt.close(fig)
    return path


def detections_per_pulsar(outdir: str) -> str:
    rows = read_csv(os.path.join(outdir, "known_totals.csv"))
    rows.sort(key=lambda r: _sort_key(r["pulsar"]), reverse=True)
    names = [r["pulsar"].replace("J1748-2446", "Ter5 ") for r in rows]
    exp = np.array([int(r["days_expected"]) for r in rows])
    det = np.array([int(r["days_detected"]) for r in rows])
    y = np.arange(len(rows))
    fig, ax = plt.subplots(figsize=(7, max(5, 0.22 * len(rows) + 1.5)))
    ax.barh(y, exp, height=0.7, color="#e7e7e7", label="Days expected detectable")
    ax.barh(y, det, height=0.42, color="#0aac23", label="Days detected")
    ax.set_yticks(y)
    ax.set_yticklabels(names, fontsize=7)
    ax.set_xlabel("Number of observation days", color=INK)
    ax.xaxis.grid(True, color=GRID, linewidth=0.8)
    ax.set_axisbelow(True)
    _style(ax)
    ax.set_title("Detections per known pulsar vs days it was detectable",
                 color=INK, loc="left", fontsize=11)
    ax.legend(frameon=False, fontsize=8, loc="upper left", ncol=2,
              bbox_to_anchor=(0.0, -0.08 * 12 / max(12, len(rows)) - 0.04))
    fig.tight_layout()
    path = os.path.join(outdir, "plots", "detections_per_pulsar.png")
    os.makedirs(os.path.dirname(path), exist_ok=True)
    fig.savefig(path, dpi=150)
    plt.close(fig)
    return path


def match_residuals(outdir: str, r_tol: float | None = None,
                    z_tol: float | None = None) -> str:
    """Candidate r and z minus prediction, for every direct match.

    A cloud centred on (0, 0) means the predictions are right; a shift in
    dr points at the r reference time (start vs middle of the chunk).
    """
    rows = [r for r in read_csv(os.path.join(outdir, "known_matches.csv"))
            if not r["related_to"]]
    fig, ax = plt.subplots(figsize=(6, 5))
    for label, sel, color, mk in (
            ("Fundamental", lambda r: r["harmonic"] == "1", "#2a5bd7", "o"),
            ("Other harmonics", lambda r: r["harmonic"] != "1", "#f18a59", "s")):
        pts = [r for r in rows if sel(r)]
        if pts:
            ax.scatter([float(r["dr"]) for r in pts], [float(r["dz"]) for r in pts],
                       s=18, color=color, marker=mk, alpha=0.75,
                       edgecolor="white", linewidth=0.5, label=f"{label} ({len(pts)})")
    if r_tol and z_tol:
        ax.add_patch(Rectangle((-r_tol, -z_tol), 2 * r_tol, 2 * z_tol, fill=False,
                               edgecolor=INK_SOFT, linestyle="--", linewidth=1))
        ax.text(r_tol, z_tol, " match tolerance", color=INK_SOFT, fontsize=8,
                va="bottom", ha="right")
    ax.axhline(0, color=AXIS, linewidth=0.8)
    ax.axvline(0, color=AXIS, linewidth=0.8)
    ax.set_xlabel("r - r_pred (Fourier bins)", color=INK)
    ax.set_ylabel("z - z_pred (Fourier bins)", color=INK)
    _style(ax)
    ax.set_title("Known-pulsar matches: offset from prediction",
                 color=INK, loc="left", fontsize=11)
    if rows:
        ax.legend(frameon=False, fontsize=8, loc="upper center", ncol=2,
                  bbox_to_anchor=(0.5, -0.13))
    fig.tight_layout()
    path = os.path.join(outdir, "plots", "match_residuals.png")
    os.makedirs(os.path.dirname(path), exist_ok=True)
    fig.savefig(path, dpi=150)
    plt.close(fig)
    return path


def make_all(outdir: str, cfg: dict | None = None) -> list[str]:
    k = (cfg or {}).get("known", {})
    return [detection_grid(outdir), detections_per_pulsar(outdir),
            match_residuals(outdir, k.get("r_tol"), k.get("z_tol"))]
