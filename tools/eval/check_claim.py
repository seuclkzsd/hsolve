# SPDX-License-Identifier: Apache-2.0
# SPDX-FileCopyrightText: 2026 Lin Zihan and the hsolve contributors
"""Read a claim directory of hsolve --export-certificate and compare it with the matrices.

    python -m tools.eval.check_claim DIR A.npz [B.npz] [--tol TOL] [--json]

A reader of its own (NumPy and SciPy, nothing of hsolve) for the format of docs/FORMATS.md section 6. It
checks every rule of the format, that D has the claimed number of negative eigenvalues, that the counts
at the two ends differ by the claimed number of eigenvalues, that as many of the given ones lie in the
window, that the given pairs are eigenpairs to the tolerance of the solve (--tol) with B-orthonormal
vectors, and with random vectors that L D L^H is P S (A - s B) S P^H. The checks on matrices are
floating-point tests, not proofs: they find a broken export, they do not certify a result.

Exit status: 0 = consistent, 1 = not, 2 = no complete claim directory.
"""
from __future__ import annotations

import argparse
import json
import math
import sys
from dataclasses import dataclass
from pathlib import Path

import numpy as np
import scipy.sparse as sp

MAGIC = b"HSLDLT01"
ALIGN = 64
KINDS = {0: np.dtype("<f8"), 2: np.dtype("<c16")}


class ClaimError(ValueError):
    """The directory breaks a rule of the format, or its numbers do not fit the matrices."""


def require(condition: bool, message: str) -> None:
    if not condition:
        raise ClaimError(message)


@dataclass
class Factor:
    """P S K S P^H = L D L^H for K = A - shift B (of order N; the real form of a complex K has N = 2n)."""

    shift: float
    negatives: int
    real_form: bool
    perm: np.ndarray
    scale: np.ndarray
    d: np.ndarray
    e: np.ndarray
    two: np.ndarray
    first: np.ndarray
    rowptr: np.ndarray
    valptr: np.ndarray
    rows: np.ndarray
    values: np.ndarray

    @property
    def order(self) -> int:
        return self.perm.size

    def blocks(self):
        """(first pivot, pivots, rows below, dense block of L with the pivots' own rows first)."""
        for b in range(self.first.size - 1):
            i, w = int(self.first[b]), int(self.first[b + 1] - self.first[b])
            below = self.rows[self.rowptr[b]:self.rowptr[b + 1]]
            yield i, w, below, self.values[self.valptr[b]:self.valptr[b + 1]].reshape(-1, w)

    def negatives_of_d(self) -> int:
        """Negative eigenvalues of D. The sign of det = a b - |e|^2 is that of exact arithmetic on fractions."""
        from fractions import Fraction

        alone = np.ones(self.order, dtype=bool)
        heads = np.flatnonzero(self.two)
        alone[heads] = alone[heads + 1] = False
        count = int(np.count_nonzero(self.d[alone] < 0))
        for k in heads:
            a, b, e = Fraction(self.d[k]), Fraction(self.d[k + 1]), self.e[k]
            det = a * b - Fraction(e.real) ** 2 - Fraction(e.imag) ** 2
            require(det != 0, f"the 2x2 pivot {k} is singular")
            count += 1 if det < 0 else (2 if a < 0 else 0)
        return count

    def multiply(self, x: np.ndarray, absolute: bool = False) -> np.ndarray:
        """L D L^H x, or |L| |D| |L^H| x."""
        dense = np.abs if absolute else (lambda v: v)
        y = np.zeros(self.order, dtype=np.result_type(self.values, x))
        for i, w, below, block in self.blocks():
            v = np.conj(dense(block)).T
            y[i:i + w] = v[:, :w] @ x[i:i + w] + v[:, w:] @ x[below]
        z = dense(self.d) * y
        k = np.flatnonzero(self.two)
        e = dense(self.e[k]) if np.iscomplexobj(self.values) or absolute else self.e[k].real
        z[k + 1] += e * y[k]
        z[k] += np.conj(e) * y[k + 1]
        out = np.zeros_like(z)
        for i, w, below, block in self.blocks():
            t = dense(block) @ z[i:i + w]
            out[i:i + w] += t[:w]
            np.add.at(out, below, t[w:])
        return out


def read_factor(path: str | Path) -> Factor:
    raw = np.memmap(path, dtype=np.uint8, mode="r")
    require(raw.size >= 128, f"{path}: shorter than its header")
    head = raw[:128].tobytes()
    require(head[:8] == MAGIC, f"{path}: not a factorization file of version 1")
    words = np.frombuffer(head, dtype="<i8")
    n, nb, nr, nv, kind, variables, flags = (int(w) for w in words[1:8])
    shift = float(np.frombuffer(head, dtype="<f8")[8])
    require(kind in KINDS, f"{path}: unknown kind {kind}")
    require(variables in (0, 1) and (variables == 0 or (n % 2 == 0 and kind == 0)), f"{path}: unknown variables {variables}")
    require(flags in ((0, 1) if kind == 2 else (0,)), f"{path}: unknown flags {flags}")
    require(0 < n <= 2**31 - 1 and 0 < nb <= n and nr >= 0 and nv >= n, f"{path}: impossible sizes")
    require(math.isfinite(shift), f"{path}: the shift is not finite")
    require(not np.any(words[11:16]), f"{path}: the reserved words are not zero")
    require(int(words[10]) == raw.size, f"{path}: {raw.size} bytes, the header says {int(words[10])}")

    at = 128

    def segment(dtype, count: int) -> np.ndarray:
        nonlocal at
        begin = (at + ALIGN - 1) // ALIGN * ALIGN
        end = begin + count * np.dtype(dtype).itemsize
        require(end <= raw.size, f"{path}: a segment ends beyond the file")
        require(not np.any(raw[at:begin]), f"{path}: the padding is not zero")
        at = end
        return raw[begin:end].view(dtype)

    perm = segment("<i4", n)
    scale = segment("<f8", n)
    d = segment("<f8", n)
    e = segment("<c16", n)
    two = segment("u1", n)
    first = segment("<i4", nb + 1)
    rowptr = segment("<i8", nb + 1)
    valptr = segment("<i8", nb + 1)
    rows = segment("<i4", nr)
    values = segment(KINDS[kind], nv)
    require(raw.size - at < ALIGN and not np.any(raw[at:]), f"{path}: {raw.size - at} bytes after the last segment")

    require(np.array_equal(np.sort(perm), np.arange(n)), f"{path}: perm is not a permutation")
    require(bool(np.all(np.isfinite(scale)) and np.all(scale > 0)), f"{path}: a scaling factor is not positive")
    require(bool(np.all(np.isfinite(d)) and np.all(np.isfinite(e))), f"{path}: D is not finite")
    require(bool(np.all(np.isfinite(values))), f"{path}: L is not finite")
    require(first[0] == 0 and first[-1] == n and bool(np.all(np.diff(first) > 0)), f"{path}: the blocks do not cover the pivots")
    widths, below = np.diff(first).astype(np.int64), np.diff(rowptr)
    require(rowptr[0] == 0 and rowptr[-1] == nr and bool(np.all(below >= 0)), f"{path}: wrong rowptr")
    require(valptr[0] == 0 and valptr[-1] == nv and np.array_equal(np.diff(valptr), (widths + below) * widths),
            f"{path}: wrong valptr")
    require(bool(np.all(two <= 1)), f"{path}: wrong pivot flags")
    heads = np.flatnonzero(two)
    ends = np.zeros(n, dtype=bool)
    ends[first[1:] - 1] = True
    require(not np.any(ends[heads]) and not np.any(two[heads + 1] if heads.size else heads),
            f"{path}: 2x2 pivots overlap or cross a block")
    require(not np.any(e[two == 0]), f"{path}: an off-diagonal entry of D outside a 2x2 pivot")
    require(kind == 2 or not np.any(e.imag), f"{path}: a complex entry in a real D")

    if flags & 1:
        values = np.conj(values)
    f = Factor(shift, int(words[9]), variables == 1, perm, scale, d, e, two, first, rowptr, valptr, rows, values)
    for i, w, r, block in f.blocks():
        require(r.size == 0 or (r[0] >= i + w and r[-1] < n and bool(np.all(np.diff(r) > 0))),
                f"{path}: wrong rows below the pivots from {i} on")
        own = block[:w]
        require(bool(np.all(np.diagonal(own) == 1)) and not np.any(np.triu(own, 1)),
                f"{path}: the pivots from {i} on are not unit lower triangular")
        k = np.flatnonzero(two[i:i + w])
        require(not np.any(own[k + 1, k]), f"{path}: L repeats an entry of D")
    return f


def factor_error(f: Factor, a: sp.spmatrix, b: sp.spmatrix | None, seed: int = 0) -> float:
    """max |(P S K S P^H - L D L^H) x| / max |L| |D| |L^H| |x| for a random x."""
    n = a.shape[0]
    require(f.order == (2 * n if f.real_form else n), f"a factorization of order {f.order} for matrices of order {n}")
    k = sp.csr_matrix(a - f.shift * (sp.identity(n, format="csr") if b is None else b))
    require(f.real_form or np.iscomplexobj(f.values) or not np.iscomplexobj(k.data), "a real factorization of a complex matrix")
    rng = np.random.default_rng(seed)
    x = rng.standard_normal(f.order)
    y = np.empty(f.order)
    y[f.perm] = x
    y = y * f.scale
    if f.real_form:
        kx = k @ (y[:n] + 1j * y[n:])
        y = np.concatenate([kx.real, kx.imag])
    else:
        y = k @ y
    y = (y * f.scale)[f.perm]
    return float(np.max(np.abs(y - f.multiply(x))) / np.max(np.abs(f.multiply(np.abs(x), absolute=True))))


def check_pairs(a: sp.spmatrix, b: sp.spmatrix | None, values: np.ndarray, vectors: np.ndarray, tol: float) -> dict:
    """That the pairs meet hsolve's own conditions: a backward error of at most tol, relative to
    (||A|| + |lambda| ||B||) ||x||, and max |X^H B X - I| <= 1e-8 (section 3 of the format)."""
    if not values.size:
        return {"max_residual": 0.0, "max_backward_error": 0.0, "orthonormality": 0.0}
    eps = np.finfo(float).eps
    tiny = np.finfo(float).tiny
    bx = np.asarray(vectors) if b is None else b @ vectors
    ax = a @ vectors
    residual = np.linalg.norm(ax - bx * values, axis=0)
    size = np.linalg.norm(ax, axis=0) + np.abs(values) * np.linalg.norm(bx, axis=0)
    # The norms by rows are not below the 2-norms that hsolve estimates.
    rows_a, rows_b = (1.0 if m is None else float(np.max(abs(m).sum(axis=1))) for m in (a, b))
    scale = (rows_a + np.abs(values) * rows_b) * np.linalg.norm(vectors, axis=0)
    error = residual / np.maximum(scale, tiny)
    worst = int(np.argmax(error))
    require(bool(np.all(error <= tol + 8 * eps)),
            f"pair {worst} is not an eigenpair to {tol:.1e}: its backward error is {error[worst]:.1e}")
    gram = np.conj(np.asarray(vectors)).T @ bx - np.eye(values.size)
    absolute = np.abs(vectors)
    rounding = float(np.max(absolute.T @ (absolute if b is None else abs(b) @ absolute)))
    loss = float(np.max(np.abs(gram)))
    require(loss <= 1e-8 + 8 * eps * rounding, f"the eigenvectors are not B-orthonormal: max |X^H B X - I| = {loss:.1e}")
    return {"max_residual": float(np.max(residual / np.maximum(size, tiny))), "max_backward_error": float(error[worst]),
            "orthonormality": loss}


def check_claim(directory: str | Path, a: sp.spmatrix, b: sp.spmatrix | None = None, tol: float = 1e-10,
                factor_tol: float = 1e-10) -> dict:
    """Checks one claim directory; returns what it says. Raises ClaimError, or FileNotFoundError without a claim.

    tol: the tolerance of the solve (SolverConfig.tol), which the claim does not state.
    """
    directory = Path(directory)
    claim = json.loads((directory / "claim.json").read_text())
    require(set(claim) == {"format", "version", "n", "complex", "lower", "upper", "count", "eigenvalues", "eigenvectors"},
            "claim.json: wrong keys")
    require(claim["format"] == "hsolve-claim" and claim["version"] == 1, "claim.json: not a claim of version 1")
    n = a.shape[0]
    is_complex = any(m is not None and np.any(np.imag(m.data)) for m in (a, b))  # whatever type stores them
    require(claim["n"] == n and a.shape == (n, n) and (b is None or b.shape == (n, n)), "claim.json: another order")
    require(claim["complex"] is bool(is_complex), "claim.json: another type of matrix")
    if not is_complex:  # real matrices in a complex type, which hsolve solves as real ones
        a, b = (m if m is None or not np.iscomplexobj(m.data) else sp.csr_matrix(m.real) for m in (a, b))

    below, shifts, ends = [], [], {}
    for name, nothing in (("lower", 0), ("upper", n)):
        end = claim[name]
        if end["shift"] is None:
            require(set(end) == {"shift"}, f"claim.json: an open {name} end with more than a shift")
            below.append(nothing)
            shifts.append(-math.inf if name == "lower" else math.inf)
            continue
        require(set(end) == {"shift", "negatives", "file"} and end["file"] == f"{name}.ldl", f"claim.json: wrong {name} end")
        f = read_factor(directory / end["file"])
        require(f.shift == end["shift"] and f.negatives == end["negatives"], f"{name}: claim.json and the file differ")
        found = f.negatives_of_d()
        require(found == f.negatives, f"{name}: D has {found} negative eigenvalues, {f.negatives} are claimed")
        copies = 2 if f.real_form else 1
        require(found % copies == 0, f"{name}: an odd count in the real form")
        error = factor_error(f, a, b)
        require(error <= factor_tol, f"{name}: L D L^H is not A - s B (relative error {error:.1e})")
        below.append(found // copies)
        shifts.append(f.shift)
        ends[name] = {"shift": f.shift, "below": found // copies, "error": error, "blocks": int(f.first.size - 1),
                      "entries": int(f.values.size), "rows": int(f.rows.size), "pivots_2x2": int(np.count_nonzero(f.two)),
                      "scaled": bool(np.any(f.scale != 1))}
    require(shifts[0] < shifts[1], "the window is empty or reversed")
    require(below[1] - below[0] == claim["count"],
            f"the counts differ by {below[1] - below[0]}, {claim['count']} eigenvalues are claimed")

    values = np.load(directory / claim["eigenvalues"], allow_pickle=False)
    vectors = np.load(directory / claim["eigenvectors"], mmap_mode="r", allow_pickle=False)
    require(values.ndim == 1 and values.dtype == np.dtype("<f8"), "eigenvalues: not a vector of doubles")
    require(vectors.shape == (n, values.size) and vectors.dtype == KINDS[2 if is_complex else 0], "eigenvectors: wrong shape or type")
    require(bool(np.all(np.isfinite(values)) and np.all(np.isfinite(vectors))), "a pair is not finite")
    inside = int(np.count_nonzero((values > shifts[0]) & (values < shifts[1])))
    require(inside == claim["count"], f"{inside} of the given eigenvalues lie in the window, {claim['count']} are claimed")
    pairs = check_pairs(a, b, values, vectors, tol)
    return {"n": n, "complex": bool(is_complex), "window": shifts, "count": claim["count"], "pairs": int(values.size),
            "ends": ends, **pairs}


def claim_directories(directory: str | Path) -> list[Path]:
    """The directory itself, or its window1, window2, ... when a zero band splits the target."""
    directory = Path(directory)
    if (directory / "claim.json").is_file():
        return [directory]
    return sorted(p.parent for p in directory.glob("window*/claim.json"))


def main(argv: list[str] | None = None) -> int:
    p = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    p.add_argument("directory")
    p.add_argument("a", metavar="A.npz")
    p.add_argument("b", metavar="B.npz", nargs="?")
    p.add_argument("--tol", type=float, default=1e-10, help="the tolerance of the solve (default: hsolve's, 1e-10)")
    p.add_argument("--json", action="store_true", help="print the results as JSON")
    args = p.parse_args(argv)
    claims = claim_directories(args.directory)
    if not claims:
        print(f"{args.directory}: no complete claim", file=sys.stderr)
        return 2
    a = sp.csr_matrix(sp.load_npz(args.a))
    b = sp.csr_matrix(sp.load_npz(args.b)) if args.b else None
    results = {}
    for claim in claims:
        try:
            results[str(claim)] = check_claim(claim, a, b, args.tol)
        except (ClaimError, KeyError, TypeError, ValueError, OSError) as e:
            print(f"{claim}: {e}", file=sys.stderr)
            return 1
    if args.json:
        print(json.dumps(results, indent=1, default=str))
        return 0
    for name, r in results.items():
        print(f"{name}: consistent: {r['count']} eigenvalues in ({r['window'][0]!r}, {r['window'][1]!r}), {r['pairs']} pairs, "
              f"backward error {r['max_backward_error']:.1e}, orthonormal to {r['orthonormality']:.1e}, factorization error "
              + ", ".join(f"{e['error']:.1e}" for e in r["ends"].values()))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
