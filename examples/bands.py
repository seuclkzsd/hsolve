#!/usr/bin/env python3
# SPDX-License-Identifier: Apache-2.0
# SPDX-FileCopyrightText: 2026 Lin Zihan and the hsolve contributors
"""Band diagram of a photonic crystal with hsolve.sweep (docs/SWEEP.md).

A simple cubic lattice of dielectric spheres (eps = 13, radius 0.25 a), Yee cells, along the path
Gamma - X - M - R - Gamma of the Bloch wave vector. At every point all eigenvalues lambda = (omega/c)^2
of a window above the zero band are computed, and the certificate proves that none is missing.

    tools/dev/build.sh release && source env/activate.sh
    PYTHONPATH=build/release/python python3 examples/bands.py            # bands.npz, and bands.png with matplotlib
    PYTHONPATH=build/release/python python3 examples/bands.py --cells 14 --points 12 --processes 4
"""
from __future__ import annotations

import argparse
import functools
import sys
import time
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
import hsolve  # noqa: E402
from tools.gen import yee  # noqa: E402

CORNERS = {"Γ": (0, 0, 0), "X": (1, 0, 0), "M": (1, 1, 0), "R": (1, 1, 1)}  # in units of pi / a
PATH = "ΓXMRΓ"


def matrices(cells: int, phases: tuple[float, float, float]):
    """A = curl 1/mu curl and B = eps of one cell of the crystal, for the phases k a over the cell."""
    grid = yee.YeeGrid((cells,) * 3, (1.0,) * 3, "bloch", tuple(phases))
    return yee.assemble(grid, yee.photonic_permittivity(grid, "spheres", 0.25, 13.0))


def wave_vectors(per_segment: int) -> tuple[list[tuple], np.ndarray, np.ndarray]:
    """Phases k a, the length along the path, and the positions of its corners."""
    corners = np.pi * np.array([CORNERS[c] for c in PATH], dtype=float)
    points = [corners[0]]
    for a, b in zip(corners, corners[1:]):
        points += [a + (b - a) * t for t in np.linspace(0, 1, per_segment + 1)[1:]]
    length = np.r_[0.0, np.cumsum(np.linalg.norm(np.diff(points, axis=0), axis=1))]
    return [tuple(map(float, p)) for p in points], length, length[::per_segment]


def draw(path: Path, length: np.ndarray, corners: np.ndarray, bands: hsolve.Bands) -> None:
    import matplotlib

    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    frequency = np.sqrt(bands.values) / (2 * np.pi)  # omega a / (2 pi c)
    fig, ax = plt.subplots(figsize=(6.4, 4.4), layout="constrained")
    for x in corners:
        ax.axvline(x, color="#d9d9d9", linewidth=0.8, zorder=0)
    for j in range(frequency.shape[1]):
        ax.plot(length, frequency[:, j], color="#257de0", linewidth=2.0, solid_capstyle="round",
                marker="o", markersize=2.5, zorder=2)
    # Steps in which modes exchange: which of them continues which one is not known.
    label = "modes exchange in this step"
    for i, j in zip(*np.nonzero(bands.status == hsolve.EXCHANGED)):
        ax.plot(length[i - 1:i + 1], frequency[i - 1:i + 1, j], color="white", linewidth=3.0, zorder=3)
        ax.plot(length[i - 1:i + 1], frequency[i - 1:i + 1, j], color="#666666", linewidth=1.4,
                linestyle=(0, (2, 2)), zorder=4, label=label)
        label = None
    ax.set_xticks(corners, list(PATH))
    ax.set_xlim(length[0], length[-1])
    ax.set_ylim(bottom=0)
    ax.set_ylabel("frequency  ωa / 2πc")
    ax.grid(axis="y", color="#ececec", linewidth=0.6)
    ax.set_axisbelow(True)
    ax.tick_params(length=0)
    for side in ("top", "right", "left"):
        ax.spines[side].set_visible(False)
    if label is None:
        fig.legend(loc="outside upper right", frameon=False, fontsize=9)
    fig.savefig(path, dpi=160)


def main() -> int:
    p = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    p.add_argument("--cells", type=int, default=10, help="Yee cells per direction; n = 3 cells^3 (default 10)")
    p.add_argument("--points", type=int, default=10, help="points per segment of the path (default 10)")
    p.add_argument("--top", type=float, default=20.0, help="upper end of the window for lambda (default 20)")
    p.add_argument("--processes", default="auto", help='number or "auto" (default)')
    p.add_argument("--out", type=Path, default=Path("bands.npz"))
    a = p.parse_args()

    vectors, length, corners = wave_vectors(a.points)
    start = time.perf_counter()
    result = hsolve.sweep(vectors, functools.partial(matrices, a.cells), lower=0.05, upper=a.top, track=True,
                          vectors=False, processes=a.processes if a.processes == "auto" else int(a.processes))
    seconds = time.perf_counter() - start
    for i in result.failed:
        print(f"point {i}: {result[i].error or 'no success, see result.report'}")
    proven = sum(bool(q.result and q.result.report["certificate"]["passed"]) for q in result)
    print(f"{len(result)} points of order {3 * a.cells**3} in {seconds:.1f} s with {result.processes} x "
          f"{result.threads} (processes x threads); no eigenvalue missing in [0.05, {a.top:g}]: proven at {proven}")

    bands = result.bands()
    np.savez(a.out, wave_vectors=np.array(vectors), length=length, corners=corners, values=bands.values,
             status=bands.status)
    print(f"{bands.values.shape[1]} bands -> {a.out}")
    try:
        draw(a.out.with_suffix(".png"), length, corners, bands)
        print(f"figure -> {a.out.with_suffix('.png')}")
    except ImportError:
        print("no matplotlib: no figure")
    return 0 if result.success else 1


if __name__ == "__main__":
    sys.exit(main())
