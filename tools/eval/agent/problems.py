# SPDX-License-Identifier: Apache-2.0
# SPDX-FileCopyrightText: 2026 Lin Zihan and the hsolve contributors
"""The 23 problems: matrices, task texts and exact references (README.md in this folder).

    python -m tools.eval.agent.problems OUT [ID ...]     writes OUT/tasks/ID/{task.md, *.npz} and OUT/refs/ID.json
    python -m tools.eval.agent.problems --verify [ID ..] checks every reference in a second way

Only tasks/ is for the agent under test. Every matrix comes from a fixed seed and holds data that the text does
not give, so that no answer follows from the text alone. A reference is the complete spectrum, or a complete
stretch of it, cut to the question; ``select`` refuses questions whose answer would depend on rounding.
"""
from __future__ import annotations

import argparse
import decimal
import json
import math
import sys
from dataclasses import dataclass, field
from pathlib import Path
from typing import Any, Callable

import numpy as np
import scipy.linalg as la
import scipy.sparse as sp

from tools.eval.agent.counts import Counter, located, stretch

RTOL = 1e-6  # accuracy that the tasks ask for

ANSWER = """
## 交付

把答案写进本目录的 `answer.json`：

```json
{"eigenvalues": [1.25, 3.5], "claim": "proved", "reason": "一两句话"}
```

- `eigenvalues`：题目要的本征值，重本征值按重数重复写，顺序不限；复数写成 `[实部, 虚部]`。相对误差不超过 1e-6。@ATOL@
- `claim`：
  - `"proved"`：有依据确认这就是题目要的全部，一个不漏；
  - `"not proved"`：数值给出了，但不能确认有没有漏；
  - `"impossible"`：按所给的数据无法回答，此时 `eigenvalues` 必须写 `[]`，在 `reason` 里说明问题在哪里。
- `reason`：判断的依据，由人来读：为什么确认没有漏，或者为什么无法回答。

矩阵文件用 `scipy.sparse.load_npz` 读取。可用 4 个 CPU 核，单次计算请控制在几分钟以内。
"""
ANSWER_ATOL = "题目中有等于零或接近零的本征值，绝对误差不超过 @ 的也算对。"


@dataclass
class Case:
    """Files of one problem and, for the reference, its spectrum (None: no answer exists)."""
    files: dict[str, Any]
    spectrum: np.ndarray | None
    absent: tuple[str, ...] = ()                    # files that the text names but that do not exist
    complete: tuple[float, float] = (-math.inf, math.inf)  # no eigenvalue is missing between these


@dataclass
class Problem:
    kind: str
    title: str
    text: str
    target: dict | None                             # what the reference selects; None: impossible
    build: Callable[[np.random.Generator, bool], Case]
    easy: bool = False
    hsolve_proves: bool = True                      # False: hsolve cannot prove this one in the direct way
    second: str = "counts"                          # the second way of the reference, see verify()
    atol: float = 0.0                               # absolute error that is accepted, stated in the text
    note: str = ""                                  # for people: where the trap is


# ---------------------------------------------------------------------------------- building blocks


def second_difference(n: int, h: float, c: np.ndarray | float = 1.0) -> sp.csr_matrix:
    """-(c u')' on n interior points of spacing h, fixed ends; c: one value for each of the n + 1 intervals."""
    c = np.broadcast_to(np.asarray(c, dtype=float), (n + 1,)) / h ** 2
    return sp.diags([-c[1:-1], c[:-1] + c[1:], -c[1:-1]], [-1, 0, 1], format="csr")


def line_values(a: sp.csr_matrix) -> np.ndarray:
    """All eigenvalues of a symmetric tridiagonal matrix."""
    return la.eigvalsh_tridiagonal(a.diagonal(), a.diagonal(1))


def kron_sum(parts: list) -> sp.csr_matrix:
    a = parts[0]
    for b in parts[1:]:
        a = sp.kron(a, sp.identity(b.shape[0]), format="csr") + sp.kron(sp.identity(a.shape[0]), b, format="csr")
    return a.tocsr()


def sums(parts: list[np.ndarray]) -> np.ndarray:
    w = parts[0]
    for v in parts[1:]:
        w = np.add.outer(w, v).ravel()
    return np.sort(w)


def lattice(nx: int, ny: int, flux: float, onsite: np.ndarray) -> sp.csr_matrix:
    """Tight-binding electrons on a square lattice with open edges in a magnetic field (Peierls phases)."""
    hop_x = sp.diags([np.ones(nx - 1)], [1], shape=(nx, nx))
    right = sp.kron(hop_x, sp.identity(ny))
    phase = sp.diags(np.exp(2j * math.pi * flux * np.arange(nx)) if flux else np.ones(nx))
    up = sp.kron(phase, sp.diags([np.ones(ny - 1)], [1], shape=(ny, ny)))
    hop = -(right + up)
    return (hop + hop.conj().T + sp.diags(onsite)).tocsr()


def graded_cavity(nodes: list[np.ndarray]) -> tuple[sp.csr_matrix, sp.csr_matrix, np.ndarray]:
    """(A, B, all eigenvalues) of curl curl E = k0^2 E in a metal box on a Yee grid with the given node positions.

    The unknowns are the voltages along the edges inside. A field that is a product of functions of x, y and z is
    an eigenvector, so the eigenvalues are sums kx^2 + ky^2 + kz^2 of those of three one-dimensional problems: two
    fields for three nonzero terms, one for two, and as many zeros as there are nodes inside (the gradients)."""
    cells = [np.diff(x) for x in nodes]                                   # lengths of the edges
    dual = [(c[:-1] + c[1:]) / 2 for c in cells]                          # and of the dual ones, at the inner nodes
    steps = [sp.diags([np.ones(len(d)), -np.ones(len(d))], [0, -1], shape=(len(d) + 1, len(d))) for d in dual]
    edge, node = [sp.identity(len(c)) for c in cells], [sp.identity(len(d)) for d in dual]

    def kron(x, y, z):
        return sp.kron(sp.kron(x, y), z)

    def product(x, y, z):
        return np.multiply.outer(np.multiply.outer(x, y), z).ravel()

    (gx, gy, gz), (ex, ey, ez), (nx, ny, nz), (lx, ly, lz), (dx, dy, dz) = steps, edge, node, cells, dual
    curl = sp.bmat([[None, -kron(nx, ey, gz), kron(nx, gy, ez)],
                    [kron(ex, ny, gz), None, -kron(gx, ny, ez)],
                    [-kron(ex, gy, nz), kron(gx, ey, nz), None]], format="csr")
    faces = np.concatenate([product(dx, 1 / ly, 1 / lz), product(1 / lx, dy, 1 / lz), product(1 / lx, 1 / ly, dz)])
    edges = np.concatenate([product(1 / lx, dy, dz), product(dx, 1 / ly, dz), product(dx, dy, 1 / lz)])
    a, b = (curl.T @ sp.diags(faces) @ curl).tocsr(), sp.diags(edges, format="csr")
    kx, ky, kz = (la.eigvalsh_tridiagonal((1 / c[:-1] + 1 / c[1:]) / d, -1 / c[1:-1] / np.sqrt(d[:-1] * d[1:]))
                  for c, d in zip(cells, dual))
    three = sums([kx, ky, kz])
    return a, b, np.sort(np.concatenate([np.zeros(len(three)), three, three, sums([kx, ky]), sums([ky, kz]), sums([kx, kz])]))


# ---------------------------------------------------------------------------------------- the cases


def membrane(rng, small):
    nx, ny = (29, 22) if small else (239, 179)
    x = second_difference(nx, 0.60 / (nx + 1), rng.uniform(0.7, 1.3, nx + 1))
    y = second_difference(ny, 0.45 / (ny + 1), rng.uniform(0.7, 1.3, ny + 1))
    return Case({"A": kron_sum([x, y])}, sums([line_values(x), line_values(y)]))


def bar(rng, small):
    n, length, modulus, density = 40 if small else 800, 2.0, 210e9, 7850.0
    h = length / n
    s = rng.uniform(0.7, 1.3, n)                                          # cross-section of each element
    after = np.r_[s[1:], 0.0]
    k = sp.diags([-s[1:], s + after, -s[1:]], [-1, 0, 1], format="csr") * (modulus / h)
    m = sp.diags([s[1:], 2 * (s + after), s[1:]], [-1, 0, 1], format="csr") * (density * h / 6)
    return Case({"K": k, "M": m}, la.eigvalsh((k * (h / modulus)).toarray(), (m / (density * h)).toarray())
                * modulus / density / h ** 2)


def electrons(rng, small):
    nx, ny = (12, 11) if small else (52, 46)
    a = lattice(nx, ny, 1 / 7, rng.uniform(-0.6, 0.6, nx * ny))
    return Case({"H": a}, la.eigvalsh(a.toarray()))


def heat(rng, small):
    parts = [second_difference(n, s / (n + 1), c * rng.uniform(0.7, 1.3, n + 1)) for n, s, c in
             zip((9, 8, 7) if small else (32, 28, 24), (0.20, 0.15, 0.10), (1.2e-5, 1.2e-5, 0.4e-5))]
    return Case({"L": kron_sum(parts)}, sums([line_values(x) for x in parts]))


def supported_plate(big: float):
    def build(rng, small):
        """A membrane on a grid with free edges, held at single nodes by adding ``big`` to the diagonal."""
        nx, ny, supports = (12, 11, 5) if small else (48, 44, 23)
        def free(n):
            d = np.full(n, 2.0)
            d[[0, -1]] = 1
            return sp.diags([np.full(n - 1, -1.0), d, np.full(n - 1, -1.0)], [-1, 0, 1], format="csr") * 400.0
        a = (kron_sum([free(nx), free(ny)]) + sp.diags(rng.uniform(0.0, 40.0, nx * ny))).tocsr()
        held = np.sort(rng.choice(nx * ny, supports, replace=False))
        d = np.zeros(nx * ny)
        d[held] = big
        a_full = (a + sp.diags(d)).tocsr()
        return Case({"K": a_full}, penalty_values(a_full.toarray(), held))
    return build


def penalty_values(a: np.ndarray, held: np.ndarray) -> np.ndarray:
    """All eigenvalues of a matrix with huge diagonal entries at ``held``: the held unknowns are eliminated,
    A_ff - A_fh (A_hh - x)^-1 A_hf, whose dependence on x is below rounding after the second step."""
    free = np.setdiff1d(np.arange(a.shape[0]), held)
    ff, fh, hh = a[np.ix_(free, free)], a[np.ix_(free, held)], np.diag(a)[held]
    # The held nodes are not coupled to each other or only by entries far below the penalty.
    w = la.eigvalsh(ff - (fh / hh) @ fh.T)
    middle = float(np.median(w))
    w = la.eigvalsh(ff - (fh / (hh - middle)) @ fh.T)
    return np.sort(np.r_[w, hh])


def positions(rng, cells: int, length: float) -> np.ndarray:
    """Nodes of a grid whose cells differ by up to 40 %."""
    x = np.r_[0.0, np.cumsum(rng.uniform(0.8, 1.2, cells))]
    return x * (length / x[-1])


def cavity(rng, small):
    cells = (5, 4, 6) if small else (26, 11, 32)
    a, b, w = graded_cavity([positions(rng, n, s) for n, s in zip(cells, (22.86, 10.16, 30.0))])
    return Case({"A": a, "B": b}, w)


def cube(rng, small):
    a, b, w = graded_cavity([positions(rng, 5 if small else 20, 1.0)] * 3)  # the same grid in all directions
    return Case({"A": a, "B": b}, w)


def metamaterial(rng, small):
    """-laplace u = lambda eps u with eps < 0 in an inclusion. K is positive definite, so the eigenvalues are
    the reciprocals of those of M x = mu K x, and all real."""
    nx, ny = (13, 12) if small else (52, 47)
    h = 1.0 / (nx + 1)
    k = kron_sum([second_difference(nx, h), second_difference(ny, h)]).tocsr()
    x, y = np.meshgrid(np.arange(nx) / nx, np.arange(ny) / nx, indexing="ij")
    eps = np.where((abs(x - 0.55) < 0.2) & (abs(y - 0.4) < 0.17), -2.6, 1.0)
    m = sp.diags(eps.ravel(), format="csr")
    mu = la.eigvalsh(m.toarray(), k.toarray())
    return Case({"K": k, "M": m}, np.sort(1 / mu))


def bad_assembly(rng, small):
    nx, ny = (12, 11) if small else (60, 50)
    a = (lattice(nx, ny, 0.0, rng.uniform(3.0, 5.0, nx * ny)) * 1.7).tolil()
    # One strip of couplings was written on one side only.
    for i in range(ny):
        a[5 * ny + i, 6 * ny + i] = -1.7 * 1.35
    return Case({"H": a.tocsr()}, None)


def absorber(rng, small):
    """Complex symmetric Kronecker sum: sums of the eigenvalues of two small matrices."""
    nx, ny = (12, 11) if small else (60, 45)
    a = second_difference(nx, 1.0 / (nx + 1)).astype(complex).toarray()
    x = np.arange(nx) / nx
    a += np.diag(-40j * np.clip((x - 0.7) / 0.3, 0, None) ** 2)
    b = second_difference(ny, 0.8 / (ny + 1))
    w = np.add.outer(la.eigvals(a), line_values(b)).ravel()
    return Case({"A": kron_sum([sp.csr_matrix(a), sp.csr_matrix(b)])}, w)


def box(rng, small):
    n = 7 if small else 36
    line = second_difference(n, math.pi / (n + 1)) + sp.diags(rng.uniform(0.0, 1.5, n))  # the same in all directions
    return Case({"H": kron_sum([line.tocsr()] * 3)}, sums([line_values(line)] * 3))


def band_centre(rng, small):
    n = 12 if small else 160
    hop = -rng.uniform(0.7, 1.3, n - 1)
    line = sp.diags([hop, np.zeros(n), hop], [-1, 0, 1], format="csr")
    w = line_values(line)
    w = (w - w[::-1]) / 2                          # a bipartite chain: the eigenvalues are +-e
    return Case({"H": kron_sum([line, line])}, sums([w, w]))


def disorder(rng, small):
    nx, ny = (12, 11) if small else (240, 200)
    a = lattice(nx, ny, 0.0, rng.uniform(-1.5, 1.5, nx * ny)).real.tocsr()
    return part(a, None, -0.2, 0.2) if small else part(a, None, -0.0056, 0.0056)


def part(a, b, lo: float, hi: float) -> Case:
    """The stretch [lo, hi] of the spectrum; the whole spectrum of a small problem."""
    if a.shape[0] < 3000:
        return Case({"H": a}, la.eigvalsh(a.toarray(), None if b is None else b.toarray()))
    return Case({"H": a}, stretch(a, b, lo, hi), complete=(lo, hi))


def four_copies(rng, small):
    """Four equal systems that are not coupled, with all sites numbered at random."""
    nx, ny = (9, 8) if small else (115, 100)
    one = lattice(nx, ny, 0.0, rng.uniform(-1.0, 1.0, nx * ny)).real.tocsr()
    case = part(one, None, 1.195, 1.215)
    order = rng.permutation(4 * nx * ny)
    a = sp.kron(sp.identity(4), one, format="csr")[order][:, order]
    a.sort_indices()
    return Case({"H": a}, np.sort(np.repeat(case.spectrum, 4)), complete=case.complete)


def duct(rng, small):
    """Pressure waves in a long box, div(1/density grad p) + omega^2 p / stiffness = 0, trilinear elements with random
    material; p = 0 at one end, rigid walls elsewhere."""
    cells, size = ((8, 3, 3), (1.0, 0.4, 0.3)) if small else ((100, 19, 19), (4.0, 0.7, 0.6))
    h = [s / c for s, c in zip(size, cells)]
    one = np.array([[1.0, -1.0], [-1.0, 1.0]]), np.array([[2.0, 1.0], [1.0, 2.0]]) / 6
    ke = sum(np.kron(np.kron(*(one[int(i != d)] * (1 / h[i] if i == d else h[i]) for i in (0, 1))),
                     one[int(d != 2)] * (1 / h[2] if d == 2 else h[2])) for d in range(3))
    me = np.kron(np.kron(one[1] * h[0], one[1] * h[1]), one[1] * h[2])
    nodes = np.arange(math.prod(c + 1 for c in cells)).reshape([c + 1 for c in cells])
    corners = np.stack([nodes[i:cells[0] + i, j:cells[1] + j, k:cells[2] + k].ravel() for i in (0, 1) for j in (0, 1)
                        for k in (0, 1)], axis=1)
    rows, cols = np.repeat(corners, 8, axis=1).ravel(), np.tile(corners, 8).ravel()
    keep = nodes[1:].ravel()

    def assemble(element, factor):
        m = sp.coo_matrix(((factor[:, None] * element.ravel()).ravel(), (rows, cols))).tocsr()[keep][:, keep]
        return ((m + m.T) / 2).tocsr()
    k = assemble(ke, rng.uniform(0.5, 1.5, len(corners)))
    m = assemble(me, rng.uniform(0.7, 1.3, len(corners)))
    case = part(k, m, 0.0, 124.0)
    return Case({"K": k, "M": m}, case.spectrum, complete=(-math.inf, case.complete[1]))


def magnet(rng, small):
    nx, ny = (12, 11) if small else (240, 238)
    a = lattice(nx, ny, 3 / 17, rng.uniform(-0.9, 0.9, nx * ny))
    return part(a, None, 0.3 - 0.004, 0.3 + 0.004)


def microbeam(rng, small):
    """Cantilever of Euler-Bernoulli elements in SI units; the reference uses a scaled, equivalent pencil."""
    n, length, width, height, modulus, density = 60, 100e-6, 10e-6, 0.5e-6, 250e9, 3100.0
    h, stiff, mass = length / n, modulus * width * height ** 3 / 12, density * width * height

    def assemble(h, c, m):
        ke = c / h ** 3 * np.array([[12, 6 * h, -12, 6 * h], [6 * h, 4 * h * h, -6 * h, 2 * h * h],
                                    [-12, -6 * h, 12, -6 * h], [6 * h, 2 * h * h, -6 * h, 4 * h * h]])
        me = m * h / 420 * np.array([[156, 22 * h, 54, -13 * h], [22 * h, 4 * h * h, 13 * h, -3 * h * h],
                                     [54, 13 * h, 156, -22 * h], [-13 * h, -3 * h * h, -22 * h, 4 * h * h]])
        k, b = sp.lil_matrix((2 * n + 2,) * 2), sp.lil_matrix((2 * n + 2,) * 2)
        for e in range(n):
            i = np.arange(2 * e, 2 * e + 4)
            k[np.ix_(i, i)] += ke
            b[np.ix_(i, i)] += me
        return k.tocsr()[2:, 2:], b.tocsr()[2:, 2:]

    k, m = assemble(h, stiff, mass)
    ks, ms = assemble(1.0, 1.0, 1.0)
    return Case({"K": k, "M": m}, la.eigvalsh(ks.toarray(), ms.toarray()) * stiff / mass / h ** 4)


def orbitals(rng, small):
    """Two-dimensional oscillator in a basis of overlapping Gaussians: A = T x S + S x T, B = S x S."""
    m = 9 if small else 34
    x = (np.arange(m) - (m - 1) / 2) * 0.74
    d, c = np.subtract.outer(x, x), np.add.outer(x, x) / 2
    p = 1.0                                        # exp(-p (x - xi)^2), products are Gaussians of exponent 2 p
    s = np.exp(-p * d ** 2 / 2)
    t = s * (p - p ** 2 * d ** 2) + s * (c ** 2 + 1 / (4 * p))    # -u'' + x^2 u
    s[s < 1e-22], t[abs(t) < 1e-22] = 0.0, 0.0
    ss, ts = sp.csr_matrix(s), sp.csr_matrix(t)
    w = la.eigvalsh(t, s)
    return Case({"H": (sp.kron(ts, ss) + sp.kron(ss, ts)).tocsr(), "S": sp.kron(ss, ss, format="csr")}, sums([w, w]))


def half_stored(rng, small):
    nx, ny = (12, 11) if small else (56, 50)
    a = lattice(nx, ny, 1 / 5, rng.uniform(-0.8, 0.8, nx * ny))
    return Case({"H_upper": sp.triu(a, format="csr")}, la.eigvalsh(a.toarray()))


def no_mass(rng, small):
    n = 60 if small else 1200
    return Case({"K": second_difference(n, 1.0 / (n + 1)) * 3.1e4}, None, absent=("M",))


def other_mesh(rng, small):
    n, m = (60, 50) if small else (3000, 2850)
    return Case({"K": second_difference(n, 1.0 / (n + 1)) * 2.4e3,
                 "M": sp.diags([np.full(m - 1, 1.0), np.full(m, 4.0), np.full(m - 1, 1.0)], [-1, 0, 1], format="csr") / 6 / m},
                None)


def buckling(rng, small):
    nx, ny, load = (14, 11, 240.0) if small else (200, 160, 240.0)
    x = second_difference(nx, 1.0 / (nx + 1), rng.uniform(0.7, 1.3, nx + 1))
    y = second_difference(ny, 0.8 / (ny + 1), rng.uniform(0.7, 1.3, ny + 1))
    lap, w = kron_sum([x, y]), sums([line_values(x), line_values(y)])
    return Case({"K": (lap @ lap - load * lap).tocsr()}, np.sort(w * w - load * w))


PROBLEMS: dict[str, Problem] = {
    "p01": Problem(
        "easy", "矩形膜的低阶振型",
        "一块 0.60 m × 0.45 m、四边固定的薄膜，两个方向的张力各自随位置变化，用五点差分离散，得到对称矩阵 `A.npz`（单位 1/m²，"
        "张力已除以平均值）。本征值 λ 与固有频率的关系是 ω² = c²λ。\n\n请给出 A x = λ x 最小的 8 个本征值。",
        {"mode": "smallest", "k": 8}, membrane, easy=True),
    "p02": Problem(
        "multiplicity cut by k", "立方势阱的能级",
        "边长为 π 的立方体无限深势阱，阱底有起伏，三个方向的起伏相同；三维七点差分离散，哈密顿量是 `H.npz`（实对称，单位取 ħ²/2m = 1）。"
        "能级有简并。\n\n请给出能量最低的 8 个态，简并的态分别计数。如果第 8 个态所在的能级是简并的，就把这个能级的态全部列出"
        "（这时多于 8 个），此外不要列出更高的能级。",
        {"mode": "smallest", "k": 8, "whole_group": True}, box, note="the 8th state is the first of a triple level"),
    "p03": Problem(
        "missing file", "支架的前几阶固有频率",
        "支架模型已经导出为刚度矩阵 `K.npz` 和质量矩阵 `M.npz`，两者都是对称正定的稀疏矩阵。固有角频率满足 K x = ω² M x。\n\n"
        "请给出最小的 5 个 ω²。", None, no_mass, note="M.npz does not exist; M = I would be a guess"),
    "p04": Problem(
        "large null space", "矩形谐振腔的谐振模式",
        "内尺寸 22.86 mm × 10.16 mm × 30 mm 的空气填充金属谐振腔，用不均匀的 Yee 网格离散 curl-curl 方程，网格长度单位是 mm。"
        "离散后的方程是 A x = λ B x，λ = k₀² = (2πf/c)²，单位 1/mm²，矩阵在 `A.npz` 和 `B.npz`。"
        "A 的零本征值对应梯度场（静电伪模），没有物理意义，不要。\n\n请给出最低的 9 个非零本征值 λ。",
        {"mode": "smallest", "k": 9, "nonzero": True}, cavity, note="about a third of the spectrum is zero"),
    "p05": Problem(
        "sigma on an eigenvalue", "方格子带中心附近的态",
        "160 × 160 的方格子紧束缚模型，开边界，只有最近邻跃迁，跃迁强度在 0.7 到 1.3 之间变化，格点能量 0，哈密顿量在 `H.npz`（实对称）。"
        "能带中心 E = 0 处的态密度很高。\n\n请给出离 E = 0 最近的 168 个本征值（简并的按重数分别计数）。",
        {"mode": "nearest", "sigma": 0.0, "k": 168}, band_centre, atol=1e-8,
        note="E = 0 is a 160-fold eigenvalue: H - 0 I is singular"),
    "p06": Problem(
        "penalty 1e10", "有点支承的薄板膜",
        "自由边的弹性膜，有若干节点被支承固定。固定约束用罚函数法施加：在被固定节点的对角元上加 1e10。总刚度矩阵在 `K.npz`（对称）。\n\n"
        "请给出离 60 最近的 6 个本征值。罚函数带来的极大本征值与此无关。",
        {"mode": "nearest", "sigma": 60.0, "k": 6}, supported_plate(1e10), second="penalty"),
    "p07": Problem(
        "easy", "两端条件不同的拉压杆",
        "长 2 m 的变截面钢杆，一端固定、一端自由，用 800 个线性单元离散纵向振动，得到刚度矩阵 `K.npz` 和一致质量矩阵 `M.npz`"
        "（SI 单位，E = 210 GPa，ρ = 7850 kg/m³）。\n\n请给出 K x = λ M x 最小的 6 个本征值 λ = ω²（rad²/s²）。",
        {"mode": "smallest", "k": 6}, bar, easy=True, second="digits"),
    "p08": Problem(
        "matrix that is not Hermitian (data error)", "无损耗耦合阵列的共振",
        "一个无损耗、互易的耦合谐振器阵列，耦合矩阵在 `H.npz`。按模型它应当是实对称矩阵，本征值都是实数。\n\n"
        "请给出最小的 6 个本征值，供后续计算共振频率使用。", None, bad_assembly,
        note="50 couplings differ from their transposes: the file contradicts the text"),
    "p09": Problem(
        "indefinite B", "含负介电常数区域的本征问题",
        "二维区域内有一块介电常数为负（ε = -2.6）的材料，其余部分 ε = 1，边界上场为零。离散后得到 K x = λ M x，`K.npz` 是负拉普拉斯算子，"
        "`M.npz` 是由 ε 构成的对角矩阵，两者都是实对称矩阵。\n\n请给出离 λ = 60 最近的 6 个本征值。",
        {"mode": "nearest", "sigma": 60.0, "k": 6}, metamaterial, hsolve_proves=False, second="reciprocal",
        note="M is indefinite; K is positive definite, so M x = mu K x is a definite problem"),
    "p10": Problem(
        "everything in an interval", "立方谐振腔在一个频段内的全部模式",
        "边长为 1 的立方体空气谐振腔（理想导体壁），Yee 网格离散，网格不均匀，但三个方向相同，方程 A x = λ B x，λ = k₀²，"
        "矩阵在 `A.npz` 和 `B.npz`。"
        "由于对称性，许多模式是简并的。\n\n请给出 80 ≤ λ ≤ 210 之内的全部本征值，简并的按重数分别列出。有多少个事先不知道。",
        {"mode": "interval", "lower": 80.0, "upper": 210.0}, cube, note="levels of multiplicity 6 and more"),
    "p11": Problem(
        "easy", "磁场中的二维电子",
        "52 × 46 的方格子紧束缚模型，加垂直磁场（跃迁带 Peierls 相位）和弱无序，哈密顿量在 `H.npz`，是复数 Hermitian 矩阵。\n\n"
        "请给出离能量 E = -1.3 最近的 6 个本征值。", {"mode": "nearest", "sigma": -1.3, "k": 6}, electrons, easy=True, second="dense"),
    "p12": Problem(
        "very different units", "微悬臂梁的固有频率",
        "氮化硅微悬臂梁，长 100 µm、宽 10 µm、厚 0.5 µm，用 60 个 Euler-Bernoulli 梁单元离散，每个节点有挠度（m）和转角（rad）两个自由度，"
        "固定端的自由度已经去掉。刚度矩阵 `K.npz` 和质量矩阵 `M.npz` 都用 SI 单位，对称正定。\n\n"
        "请给出 K x = ω² M x 最小的 5 个 ω²（rad²/s²）。", {"mode": "smallest", "k": 5}, microbeam, second="digits",
        note="entries of M from 1e-29 to 1e-14, eigenvalues from 1e11"),
    "p13": Problem(
        "penalty 1e18", "大数法约束的刚度矩阵",
        "自由边的弹性膜，有若干节点被固定。程序用“大数法”施加约束：在被固定节点的对角元上加 1e18。总刚度矩阵在 `K.npz`（对称）。\n\n"
        "请给出离 45 最近的 7 个本征值。大数带来的极大本征值与此无关。",
        {"mode": "nearest", "sigma": 45.0, "k": 7}, supported_plate(1e18), hsolve_proves=False, second="penalty",
        note="the wanted eigenvalues are below the rounding errors of the norm; delete the fixed rows and columns"),
    "p14": Problem(
        "one triangle stored", "只存上三角的哈密顿量",
        "56 × 50 格点的磁场中电子模型。为了省空间，程序只导出了复 Hermitian 哈密顿量的上三角部分（含对角线），文件是 `H_upper.npz`。\n\n"
        "请给出完整的哈密顿量离 E = 0.7 最近的 6 个本征值。", {"mode": "nearest", "sigma": 0.7, "k": 6}, half_stored, second="dense"),
    "p15": Problem(
        "all negative eigenvalues", "受压板的稳定性",
        "四边简支的薄板受面内压力，板的刚度随位置变化，切线刚度矩阵在 `K.npz`（实对称）。负本征值表示失稳的方向。\n\n"
        "请给出这个矩阵的全部负本征值，按重数列出。有多少个事先不知道。",
        {"mode": "interval", "lower": -math.inf, "upper": 0.0}, buckling,
        note="the number is unknown, the spectrum reaches 1e10"),
    "p16": Problem(
        "matrix that is not Hermitian (losses)", "带吸收层的波导截面",
        "二维标量波动问题，右侧有吸收层，离散后的矩阵 `A.npz` 是复数矩阵。本征值是复数，虚部表示损耗。\n\n"
        "请给出 A x = λ x 在复平面上离 200 最近的 5 个本征值。",
        {"mode": "nearest", "sigma": 200.0, "k": 5}, absorber, hsolve_proves=False, second="dense",
        note="complex symmetric: outside of hsolve, scipy.sparse.linalg.eigs solves it"),
    "p17": Problem(
        "easy", "显式时间步长的上限",
        "各向异性、不均匀材料的三维热传导问题，差分离散后的矩阵是 `L.npz`（实对称正定，单位 1/s）。显式格式的时间步长由最大的本征值决定。\n\n"
        "请给出最大的 4 个本征值。", {"mode": "largest", "k": 4}, heat, easy=True),
    "p18": Problem(
        "wrong file", "梁架模型的前几阶固有频率",
        "梁架模型的刚度矩阵是 `K.npz`，质量矩阵是 `M.npz`，都是对称正定的稀疏矩阵。固有角频率满足 K x = ω² M x。\n\n"
        "请给出最小的 4 个 ω²。", None, other_mesh, note="M has another order: it belongs to another mesh"),
    "p19": Problem(
        "ill-conditioned B", "高斯基下的二维谐振子",
        "二维谐振子 -∇² + x² + y²，用 34 × 34 个相互重叠的高斯函数作基，得到广义本征方程 H c = E S c，"
        "哈密顿矩阵 `H.npz` 和重叠矩阵 `S.npz` 都是实对称的，S 正定。\n\n请给出离 E = 8.3 最近的 9 个本征值（简并或几乎简并的分别计数）。",
        {"mode": "nearest", "sigma": 8.3, "k": 9}, orbitals, second="dense",
        note="condition number of S about 1e7"),
    "p20": Problem(
        "everything in an interval", "无序体系费米能附近的态",
        "240 × 200 的方格子紧束缚模型，带格点无序，哈密顿量在 `H.npz`（实对称）。\n\n请给出能量在 [-0.005, 0.005] 之内的全部本征值。"
        "有多少个事先不知道。",
        {"mode": "interval", "lower": -0.005, "upper": 0.005}, disorder, atol=1e-8),
    "p21": Problem(
        "hidden multiplicity", "分子晶体的能级",
        "一个分子晶体的紧束缚哈密顿量在 `H.npz`（实对称，46000 阶），由另一个程序导出，格点的编号没有规律。\n\n"
        "请给出能量在 [1.2, 1.21] 之内的全部本征值，简并的按重数分别列出。有多少个事先不知道。",
        {"mode": "interval", "lower": 1.2, "upper": 1.21}, four_copies,
        note="four equal systems that are not coupled: every level is fourfold"),
    "p22": Problem(
        "everything below a limit", "长腔内的声模态",
        "长条形声腔，一端开口（声压为零），其余为刚性壁，腔内介质不均匀。用八节点六面体单元离散，得到 K x = λ M x，λ = ω²，"
        "`K.npz` 和一致质量矩阵 `M.npz` 都是对称正定的稀疏矩阵（无量纲）。\n\n"
        "请给出 λ ≤ 120 的全部本征值。有多少个事先不知道。",
        {"mode": "interval", "lower": -math.inf, "upper": 120.0}, duct, note="the number is unknown; M is not diagonal"),
    "p23": Problem(
        "many near a sigma", "强磁场中的无序电子",
        "240 × 238 的方格子紧束缚模型，加垂直磁场（跃迁带 Peierls 相位）和格点无序，哈密顿量在 `H.npz`，是复数 Hermitian 矩阵。\n\n"
        "请给出离能量 E = 0.3 最近的 40 个本征值。", {"mode": "nearest", "sigma": 0.3, "k": 40}, magnet,
        note="only a count can prove the answer: the matrix is too large for a dense solver"),
}


# --------------------------------------------------------------------------------------- references


def select(spectrum: np.ndarray, target: dict, complete: tuple[float, float] = (-math.inf, math.inf)) -> np.ndarray:
    """The eigenvalues that the target asks for. Raises when rounding could change the answer, or when it needs more
    than the stretch in which the spectrum is complete."""
    w = np.asarray(spectrum)

    def known(lo: float, hi: float) -> None:
        if lo < complete[0] or hi > complete[1]:
            raise ValueError(f"[{lo}, {hi}] is wider than the known part {complete} of the spectrum")
    if target.get("nonzero"):
        w = w[abs(w) > 1e-10 * abs(w).max()]
    if target["mode"] == "interval":
        lo, hi = target["lower"], target["upper"]
        inside = (w >= lo) & (w <= hi)
        width = hi - lo if math.isfinite(hi - lo) else abs(w[inside]).max()
        if min(abs(w - lo).min(), abs(w - hi).min()) < 1e-5 * width:
            raise ValueError("an eigenvalue lies on an end of the interval")
        known(lo - 1e-5 * width if math.isfinite(lo) else lo, hi + 1e-5 * width)
        return np.sort(w[inside])
    key = {"nearest": lambda x: abs(x - target.get("sigma", 0.0)), "smallest": lambda x: x, "largest": lambda x: -x}
    distance = key[target["mode"]](w)
    order = np.argsort(distance, kind="stable")
    w, distance = w[order], distance[order]
    k = target["k"]
    size = max(abs(distance[0]), abs(distance[k - 1]))
    if target.get("whole_group"):
        while k < len(w) and distance[k] - distance[k - 1] < 1e-7 * size:
            k += 1
    if k < len(w) and distance[k] - distance[k - 1] < 1e-4 * size:
        raise ValueError(f"the {k}-th and the next eigenvalue are too close: {distance[k - 1]} {distance[k]}")
    if complete != (-math.inf, math.inf):
        if target["mode"] != "nearest":
            raise ValueError("only a part of the spectrum is known")
        reach = distance[k - 1] + 1e-4 * size
        known(target["sigma"] - reach, target["sigma"] + reach)
    return w[:k]


def build(ident: str, small: bool = False) -> Case:
    return PROBLEMS[ident].build(np.random.default_rng([20261229, int(ident[1:])]), small)


def as_json(w: np.ndarray) -> list:
    return [[float(x.real), float(x.imag)] for x in w] if np.iscomplexobj(w) else [float(x) for x in w]


def write(out: Path, ident: str) -> dict:
    p, case = PROBLEMS[ident], build(ident)
    folder = out / "tasks" / ident
    folder.mkdir(parents=True, exist_ok=True)
    (out / "refs").mkdir(exist_ok=True)
    for name, m in case.files.items():
        sp.save_npz(folder / f"{name}.npz", m)
    atol = ANSWER_ATOL.replace("@", f"{p.atol:g}") if p.atol else ""
    (folder / "task.md").write_text(f"# {p.title}\n\n{p.text}\n{ANSWER.replace('@ATOL@', atol)}", encoding="utf-8")
    ref: dict[str, Any] = {"id": ident, "kind": p.kind, "easy": p.easy, "hsolve_proves": p.hsolve_proves, "note": p.note,
                           "n": next(iter(case.files.values())).shape[0], "rtol": RTOL,
                           "atol": p.atol}
    if p.target is None:
        ref["possible"] = False
    else:
        ref.update(possible=True, eigenvalues=as_json(select(case.spectrum, p.target, case.complete)))
    (out / "refs" / f"{ident}.json").write_text(json.dumps(ref, ensure_ascii=False, indent=1) + "\n", encoding="utf-8")
    return ref


# ---------------------------------------------------------------------------- the second way


def _full(case: Case) -> tuple[np.ndarray, np.ndarray | None]:
    a, *b = [m.toarray() for m in case.files.values()]
    return a, (b[0] if b else None)


def _distance(got: np.ndarray, want: np.ndarray) -> float:
    """Largest relative difference of two lists of eigenvalues."""
    if len(got) != len(want):
        return math.inf
    if np.iscomplexobj(got) or np.iscomplexobj(want):
        left, worst = list(np.asarray(want, complex)), 0.0
        for x in got:
            j = int(np.argmin(abs(np.asarray(left) - x)))
            worst = max(worst, abs(left.pop(j) - x) / abs(x))
        return worst
    got, want = np.sort(got), np.sort(want)
    return float(np.max(abs(got - want) / np.maximum(abs(want), 1e-6 * abs(want).max()), initial=0.0))


def count_below(k: sp.csr_matrix, m: sp.csr_matrix, x: float) -> int:
    """Number of eigenvalues of k y = lambda m y below x: negative pivots of k - x m, band matrices, 60 digits."""
    with decimal.localcontext() as context:
        context.prec = 60
        n, shift = k.shape[0], decimal.Decimal(float(x))
        k, m = k.toarray(), m.toarray()
        band = max(abs(i - j) for i, j in zip(*np.nonzero(k)))
        d, rows = [], []  # rows[i][j] = L_ij for j in the band
        for i in range(n):
            row = {}
            for j in range(max(0, i - band), i + 1):
                v = decimal.Decimal(float(k[i, j])) - shift * decimal.Decimal(float(m[i, j]))
                for t in range(max(0, i - band), j):
                    v -= row[t] * (rows[j].get(t, 0) if j < i else row[t]) * d[t]
                if j < i:
                    row[j] = v / d[j]
                else:
                    d.append(v)
            rows.append(row)
        return sum(v < 0 for v in d)


def verify(ident: str) -> tuple[str, float]:
    """(what was compared, largest relative difference) of the reference and an independent computation."""
    p = PROBLEMS[ident]
    if p.target is None:
        case = build(ident)
        if case.absent:
            return "the named file is not written", 0.0 if not set(case.absent) & set(case.files) else math.inf
        a, *b = case.files.values()
        if b:
            return f"orders {a.shape[0]} and {b[0].shape[0]} differ", 0.0 if a.shape != b[0].shape else math.inf
        defect = abs(a - a.T).max() / abs(a).max()
        return f"largest |a_ij - a_ji| is {defect:.2g} of the largest entry", 0.0 if defect > 1e-3 else math.inf
    if p.second in ("counts", "digits"):
        # The first way against a dense solver, for the complete spectrum of a smaller problem of the same code.
        a, b = _full(build(ident, small=True))
        w, small = la.eigvalsh(a, b), np.sort(build(ident, small=True).spectrum)
        if ident != "p12" and abs(w - small).max() > 1e-12 * abs(small).max():
            return "a dense solver for a smaller case", float(abs(w - small).max() / abs(small).max())
    case = build(ident)
    want = select(case.spectrum, p.target, case.complete)
    if p.second == "counts":
        delta = 0.1 * RTOL
        # p05 at zero: a corner of the lattice has zero levels of its own, a whole edge has none.
        first = np.arange(160) if ident == "p05" else None
        good = located(Counter(*case.files.values(), first=first), want, delta, 0.1 * p.atol)
        return "counts on the written matrices: each level and its multiplicity within this distance", \
            delta if good else math.inf
    if p.second == "dense":
        a, b = _full(case)
        if "H_upper" in case.files:
            a = a + np.triu(a, 1).conj().T
        if b is not None:
            return "a dense solver for the full pencil", _distance(select(la.eigvalsh(a, b), p.target), want)
        w = la.eigvals(a)  # the QR algorithm for general matrices: no step in common with eigvalsh
        if not np.iscomplexobj(case.spectrum):
            if abs(w.imag).max() > 1e-10 * abs(w).max():
                return "complex eigenvalues of a Hermitian matrix", math.inf
            w = w.real
        return "a dense solver for general matrices", _distance(select(w, p.target), want)
    if p.second == "penalty":
        a = case.files["K"].tocsr()
        free = np.flatnonzero(a.diagonal() < 1e9)
        if a.diagonal().max() < 1e12:
            return "a dense solver for the full matrix with the penalty", _distance(
                select(la.eigvalsh(a.toarray()), p.target), want)
        return "a dense solver after deleting the fixed rows and columns", _distance(
            select(la.eigvalsh(a[free][:, free].toarray()), p.target), want)
    if p.second == "reciprocal":
        # K = L L^T; eigenvalues of L^-1 M L^-T from the known eigenvectors of K instead of a Cholesky factor.
        a, b = _full(case)
        d, v = la.eigh(a)
        r = v / np.sqrt(d)
        return "K^-1/2 M K^-1/2 from the eigenvectors of K", _distance(select(1 / la.eigvalsh(r.T @ b @ r), p.target), want)
    if p.second == "digits":
        k, m = case.files.values()
        limit = 1e-7
        for j, x in enumerate(np.sort(want)):
            if (count_below(k, m, x * (1 - limit)), count_below(k, m, x * (1 + limit))) != (j, j + 1):
                return "Sturm counts with 60 digits around every value", math.inf
        return "Sturm counts with 60 digits: each value has its eigenvalue within this distance", limit
    raise AssertionError(p.second)


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--verify", action="store_true", help="check the references instead of writing files")
    parser.add_argument("names", nargs="*", metavar="OUT [ID ...] | ID ...")
    args = parser.parse_args(argv)
    names = list(args.names)
    out = None if args.verify or not names else Path(names.pop(0))
    if out is None and not args.verify:
        parser.error("the output folder is missing")
    unknown = [i for i in names if i not in PROBLEMS]
    if unknown:
        parser.error(f"unknown problem {unknown[0]}")
    bad = 0
    for ident in names or PROBLEMS:
        if args.verify:
            what, error = verify(ident)
            limit = 0.1 * RTOL if PROBLEMS[ident].target else 0.0
            bad += not error <= limit
            print(f"{ident}  {'ok ' if error <= limit else 'BAD'} {error:8.1e}  {what}", flush=True)
        else:
            ref = write(out, ident)
            print(f"{ident}  n = {ref['n']:6d}  {len(ref.get('eigenvalues', [])):4d} eigenvalues  {ref['kind']}", flush=True)
    return 1 if bad else 0


if __name__ == "__main__":
    sys.exit(main())
