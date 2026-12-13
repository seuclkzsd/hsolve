# SPDX-License-Identifier: Apache-2.0
# SPDX-FileCopyrightText: 2026 Lin Zihan and the hsolve contributors
"""tools/bench/stress_rescue.py (the residual-correction stress inputs of P33 / P34) and the solver on
one of them.

holdout-00 (n = 2048, real HEP, four pairs sigma + 2^-30 apart, everything scaled by 2^-12, the 8
nearest wanted): hsolve 1.0 returned 4 of the 8 pairs, all four above the tolerance. The residual
correction of 1.1 (projected steps kept only where the backward error decreases, reruns that deflate
the corrected pairs within tol; docs/DESIGN.md §3.6-7/8) must return all 8, each within it.
"""
from __future__ import annotations

import os
import sys
from pathlib import Path

import numpy as np
import pytest
import scipy.sparse as sp

from tools import case
from tools.bench import stress_rescue

_ROOT = Path(__file__).resolve().parents[2]
_PY_DIR = Path(os.environ.get("HSOLVE_PYTHON_DIR", _ROOT / "build" / "release" / "python"))


def test_the_regenerated_inputs_are_those_of_the_record(tmp_path):
    # P33's four inputs and the first holdout; the compressed matrix files depend on the zlib build
    # (the cluster's matched the record byte for byte), the spectra, targets and metadata do not.
    for ix in range(len(stress_rescue.ORIGINAL)):
        stress_rescue.original_case(ix, tmp_path)
    stress_rescue.p34_case("holdout", 0, tmp_path)
    checked, diffs = stress_rescue.verify(tmp_path, groups={"original"}, skip_suffixes=(".npz",))
    assert checked == 4 * 4 and diffs == []  # config.json, meta.json, refs/<case>/eigenvalues.npy, ref.json
    checked, diffs = stress_rescue.verify(tmp_path, groups={"holdout"}, skip_suffixes=(".npz",))
    assert checked == 16 * 4 and len(diffs) == 15 * 4  # only holdout-00 generated
    assert not any("holdout-00-" in d for d in diffs)


def test_the_groups_have_the_record_s_sizes():
    assert len(stress_rescue.ORIGINAL) + sum(g["count"] for g in stress_rescue.P34_GROUPS.values()) == 60


def _backward_errors(A, B, lam, X):
    """||A x - lam B x||_2 / ((||A||_2 + |lam| ||B||_2) ||x||_2), the norms bounded from above."""
    def norm2_bound(M):
        if M is None:
            return 1.0
        absm = abs(M)
        return float(np.sqrt(absm.sum(axis=0).max() * absm.sum(axis=1).max()))  # sqrt(||M||_1 ||M||_inf)
    na, nb = norm2_bound(A), norm2_bound(B)
    BX = X if B is None else B @ X
    R = A @ X - BX * lam
    return np.linalg.norm(R, axis=0) / ((na + np.abs(lam) * nb) * np.linalg.norm(X, axis=0))


def test_residual_correction_returns_every_pair_of_a_near_double_spectrum(tmp_path):
    if not (_PY_DIR / "hsolve" / "__init__.py").is_file():
        pytest.skip(f"hsolve Python package not built in {_PY_DIR} (tools/dev/build.sh release)")
    sys.path.insert(0, str(_PY_DIR))
    import hsolve

    name = stress_rescue.p34_case("holdout", 0, tmp_path)
    c = case.load_case(name, root=tmp_path)
    ref = case.load_ref(name, root=tmp_path)
    target = c.config["target"]
    sigma, k, tol = target["sigma"], target["k"], c.config.get("tol", 1e-10)
    assert c.B is None and c.n == 2048 and k == 8
    res = hsolve.solve(c.A, sigma=sigma, k=k, tol=tol, config={"deterministic": True, "threads": 2})
    assert res.success, res.report.get("warnings")
    assert res.eigenvalues.size == k
    assert all(p["accepted"] for p in res.report["pairs"])
    assert res.report["certificate"]["passed"]
    eta = _backward_errors(c.A, None, res.eigenvalues, res.eigenvectors)
    assert eta.max() <= tol
    # the k nearest of the prescribed spectrum, each multiplet copy once
    want = np.sort(ref.eigenvalues[np.argsort(np.abs(ref.eigenvalues - sigma), kind="stable")[:k]])
    scale = np.abs(ref.eigenvalues).max()
    np.testing.assert_allclose(np.sort(res.eigenvalues), want, rtol=0, atol=1e-8 * scale)
    # B-orthonormal (B = I) vectors: the two copies of each pair are distinct
    gram = res.eigenvectors.conj().T @ res.eigenvectors
    assert np.abs(gram - np.eye(k)).max() < 1e-8
