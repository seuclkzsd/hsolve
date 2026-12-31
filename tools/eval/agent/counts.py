# SPDX-License-Identifier: Apache-2.0
# SPDX-FileCopyrightText: 2026 Lin Zihan and the hsolve contributors
"""Eigenvalue counts for the references of the large problems (README.md in this folder), without hsolve.

By Sylvester's law of inertia A - x B has as many negative eigenvalues as A x = lambda B x has eigenvalues below x
(B positive definite). The matrix is ordered by breadth-first levels, which makes it block tridiagonal, and the
blocks are eliminated with dense LDL^H factorizations (LAPACK sytrf / hetrf).
"""
from __future__ import annotations

import numpy as np
import scipy.linalg.lapack as lapack
import scipy.sparse as sp
import scipy.sparse.linalg as sla


GROWTH = 1e6  # a block above this times the largest entry of the matrix would spoil the count by rounding


def levels(a: sp.csr_matrix, first: np.ndarray | None = None) -> list[np.ndarray]:
    """Breadth-first levels of the graph of a, component after component: from the nodes ``first``, else from a node
    far away from another one."""
    n = a.shape[0]
    pattern = sp.csr_matrix((np.ones(a.nnz, dtype=np.int32), a.indices, a.indptr), shape=a.shape)
    seen, out = np.zeros(n, dtype=bool), []

    def search(front: np.ndarray) -> list[np.ndarray]:
        done, found = np.zeros(n, dtype=bool), []
        while len(front):
            done[front] = True
            found.append(front)
            front = np.unique(pattern[front].indices)
            front = front[~done[front]]
        return found

    while not seen.all():
        start = np.array([np.argmin(seen)]) if first is None or seen[first].any() else np.asarray(first)
        for _ in range(2 if first is None else 0):
            start = search(start)[-1][:1]
        for level in search(start):
            seen[level] = True
            out.append(level)
    return out


class Counter:
    """``below(x)``: the number of eigenvalues of A x = lambda B x (B = None: identity) below x."""

    def __init__(self, a: sp.spmatrix, b: sp.spmatrix | None = None, first: np.ndarray | None = None):
        a, b = sp.csr_matrix(a), sp.identity(a.shape[0], format="csr") if b is None else sp.csr_matrix(b)
        kind = np.result_type(a.dtype, b.dtype, float)
        # The pattern of both: a sum of values could cancel.
        pattern = sp.csr_matrix(abs(a) + abs(b))
        parts = levels(pattern, first)
        self._largest = float(abs(a).max())
        self._diagonal = [(a[p][:, p].astype(kind), b[p][:, p].astype(kind)) for p in parts]
        self._coupling = [(a[p][:, q].astype(kind), b[p][:, q].astype(kind)) for p, q in zip(parts, parts[1:])]
        self._factor, self._solve = (lapack.zhetrf, lapack.zhetrs) if kind == complex else (lapack.dsytrf, lapack.dsytrs)

    def below(self, x: float) -> int:
        negative, last = 0, None
        for i, (a, b) in enumerate(self._diagonal):
            s = (a - x * b).toarray(order="F")
            if last is not None:
                s -= last
            work = 64 * len(s)
            ldl, pivots, info = self._factor(s, lower=1, lwork=work, overwrite_a=1)
            if info < 0 or info > 0:
                raise ArithmeticError(f"a pivot block is singular at {x}: take another number")
            # Blocks of order 2 (negative pivot indices, in pairs) have one negative and one positive eigenvalue.
            single = pivots > 0 if pivots.min(initial=1) >= 0 else pivots >= 0
            negative += int((np.diag(ldl).real[single] < 0).sum()) + int((~single).sum()) // 2
            if i < len(self._coupling):
                ca, cb = self._coupling[i]
                c = (ca - x * cb).tocsr()
                if c.nnz:
                    y, info = self._solve(ldl, pivots, c.toarray(order="F"), lower=1)
                    last = c.getH() @ y
                    last = (last + last.conj().T) / 2
                    if not abs(last).max() <= GROWTH * self._largest:
                        raise ArithmeticError(f"the elimination is unstable at {x}: take another number or order")
                else:
                    last = None
        return negative


def stretch(a: sp.spmatrix, b: sp.spmatrix | None, lo: float, hi: float) -> np.ndarray:
    """All eigenvalues in [lo, hi]: Lanczos with shift-invert finds as many different ones as the counts demand."""
    counter = Counter(a, b)
    want = counter.below(hi) - counter.below(lo)
    n, sigma = a.shape[0], 0.5 * (lo + hi)
    m = sp.identity(n, format="csc") if b is None else sp.csc_matrix(b)
    lu = sla.splu(sp.csc_matrix(a - sigma * m), permc_spec="MMD_AT_PLUS_A", diag_pivot_thresh=0.01,
                  options={"SymmetricMode": True})
    k = min(n - 2, want + 10)
    v0 = np.random.default_rng(7).standard_normal(n).astype(a.dtype)
    w, v = sla.eigsh(a, k, M=None if b is None else m, sigma=sigma, v0=v0, ncv=min(n - 1, 3 * k + 30), tol=1e-13,
                     OPinv=sla.LinearOperator(a.shape, lu.solve, dtype=a.dtype))
    inside = (w >= lo) & (w <= hi)
    w, v = w[inside], v[:, inside]
    if len(w) != want:
        raise ArithmeticError(f"{len(w)} eigenvalues found in [{lo}, {hi}], the counts say {want}")
    mv = m @ v
    residual = np.linalg.norm(a @ v - mv * w, axis=0).max(initial=0.0) / max(abs(lo), abs(hi), 1e-300)
    defect = abs(v.conj().T @ mv - np.eye(want)).max(initial=0.0)
    if not (residual < 1e-6 and defect < 1e-8):
        raise ArithmeticError(f"poor vectors: residual {residual:.1e}, orthogonality {defect:.1e}")
    return np.sort(w)


def located(counter: Counter, values: np.ndarray, rtol: float, atol: float) -> bool:
    """Whether the eigenvalues between the ends of the sorted ``values`` are these, each within rtol * |x| + atol:
    counts just below and above every group of values that are closer together than that."""
    w = np.sort(np.asarray(values, dtype=float))
    reach = rtol * abs(w) + atol
    first = 0
    base = counter.below(w[0] - reach[0])
    while first < len(w):
        last = first
        while last + 1 < len(w) and w[last + 1] - reach[last + 1] <= w[last] + reach[last]:
            last += 1
        if counter.below(w[first] - reach[first]) != base + first or \
                counter.below(w[last] + reach[last]) != base + last + 1:
            return False
        first = last + 1
    return True
