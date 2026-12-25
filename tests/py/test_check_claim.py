# SPDX-License-Identifier: Apache-2.0
# SPDX-FileCopyrightText: 2026 Lin Zihan and the hsolve contributors
"""hsolve --export-certificate from outside (docs/FORMATS.md section 6): the claim directories of the
command line and of the Python package, read by tools/eval/check_claim.py, which shares no code with
hsolve; that this reader refuses damaged claims; exit statuses, refusals and an interrupted run.

The executable and the Python package come from the build tree: $HSOLVE_BUILD_DIR, default build/release.
"""
from __future__ import annotations

import json
import math
import os
import re
import signal
import struct
import subprocess
import sys
import time
from pathlib import Path

import numpy as np
import pytest
import scipy.linalg as la
import scipy.sparse as sp

from tools.eval import check_claim as cc

_ROOT = Path(__file__).resolve().parents[2]
_BUILD = Path(os.environ.get("HSOLVE_BUILD_DIR", _ROOT / "build" / "release"))
_EXE = _BUILD / "hsolve"
_PY_DIR = Path(os.environ.get("HSOLVE_PYTHON_DIR", _BUILD / "python"))

# By the configuration, not by what the program says: a default build without the patch must fail here.
_CACHE = _BUILD / "CMakeCache.txt"
_ENV_MUMPS = _CACHE.is_file() and re.search(r"^HSOLVE_MUMPS_ROOT:\w+=$", _CACHE.read_text(), re.M) is not None

pytestmark = [
    pytest.mark.skipif(not _EXE.is_file(), reason=f"hsolve not built in {_BUILD} (tools/dev/build.sh)"),
    pytest.mark.skipif(_ENV_MUMPS, reason="the environment's MUMPS (HS_MUMPS=env) cannot give its factors"),
]


def lap2d(n: int) -> sp.csr_matrix:
    t = sp.diags([-np.ones(n - 1), 2 * np.ones(n), -np.ones(n - 1)], [-1, 0, 1], format="csr")
    return sp.kronsum(t, t, format="csr")


def mass(n: int) -> sp.csr_matrix:
    return sp.diags([np.full(n - 1, 1 / 6), np.full(n, 2 / 3), np.full(n - 1, 1 / 6)], [-1, 0, 1], format="csr")


def with_phases(a: sp.csr_matrix, seed: int = 1) -> sp.csr_matrix:
    """D A D^H with random phases: complex, the same eigenvalues, exactly Hermitian."""
    d = sp.diags(np.exp(1j * np.random.default_rng(seed).uniform(0, 6, a.shape[0])), format="csr")
    upper = sp.triu(d @ a @ d.conj(), 1, format="csr")
    return sp.csr_matrix(upper + upper.conj().T + sp.diags(a.diagonal()))


def run(*args, check: int = 0) -> subprocess.CompletedProcess:
    r = subprocess.run([str(_EXE), *map(str, args)], capture_output=True, text=True, timeout=300,
                       env=dict(os.environ, OMP_NUM_THREADS="2"))
    assert r.returncode == check, r.stdout + r.stderr
    return r


@pytest.mark.parametrize("complex_", [False, True])
@pytest.mark.parametrize("general", [False, True])
@pytest.mark.parametrize("target", [["--sigma", 0.5, "--k", 6], ["--interval", 0.2, 0.9], ["--smallest", 4], ["--largest", 4]],
                         ids=lambda t: t[0][2:])
def test_claims_of_the_command_line(tmp_path, complex_, general, target):
    a = with_phases(lap2d(17)) if complex_ else lap2d(17)
    b = mass(17 * 17) if general else None
    sp.save_npz(tmp_path / "A.npz", a)
    args = ["--A", tmp_path / "A.npz"]
    if general:
        sp.save_npz(tmp_path / "B.npz", b)
        args += ["--B", tmp_path / "B.npz"]
    out = tmp_path / "out"
    r = run(*args, *target, "--threads", 2, "--out", out, "--export-certificate", out / "claim")
    assert "certificate export: written" in r.stdout
    claim = cc.check_claim(out / "claim", a, b)
    lo, hi = claim["window"]
    truth = la.eigvalsh(a.toarray(), None if b is None else b.toarray())
    assert claim["count"] == np.count_nonzero((truth > lo) & (truth < hi)) > 0
    assert claim["complex"] is complex_ and claim["max_residual"] < 1e-9
    assert (lo == -math.inf) == (target[0] == "--smallest") and (hi == math.inf) == (target[0] == "--largest")
    # The first pairs are the files of --out, bit for bit.
    k = np.load(out / "eigenvalues.npy").size
    assert np.array_equal(np.load(out / "claim/eigenvalues.npy")[:k], np.load(out / "eigenvalues.npy"))
    assert np.array_equal(np.load(out / "claim/eigenvectors.npy")[:, :k], np.load(out / "eigenvectors.npy"))
    report = json.loads((out / "report.json").read_text())["certificate_export"]
    assert report["written"] and report["note"] == "" and report["windows"][0]["count"] == claim["count"]
    command = [sys.executable, "-m", "tools.eval.check_claim", out / "claim", *args[1::2]]
    assert subprocess.run(command, cwd=_ROOT, capture_output=True).returncode == 0


@pytest.fixture(scope="module")
def claim(tmp_path_factory):
    """A claim to damage: 2x2 pivots at both ends."""
    d = tmp_path_factory.mktemp("claim")
    rng = np.random.default_rng(3)
    g = sp.triu(sp.random(300, 300, 0.02, random_state=rng, data_rvs=lambda n: rng.uniform(-1, 1, n)), 1)
    a = sp.csr_matrix(g + g.T + sp.diags(rng.uniform(-1e-3, 1e-3, 300)))
    sp.save_npz(d / "A.npz", a)
    run("--A", d / "A.npz", "--sigma", 0.0, "--k", 3, "--out", d / "out", "--export-certificate", d / "claim")
    result = cc.check_claim(d / "claim", a)
    assert result["ends"]["lower"]["pivots_2x2"] > 0
    return d / "claim", a


def damaged(tmp_path: Path, claim: Path, name: str, edit) -> Path:
    """A copy of the claim, with edit(bytearray) applied to one file."""
    copy = tmp_path / "copy"
    copy.mkdir()
    for f in claim.iterdir():
        data = bytearray(f.read_bytes())
        if f.name == name:
            data = edit(data) or data
        (copy / f.name).write_bytes(data)
    return copy


def word(i: int, value, kind: str = "<q"):
    return lambda data: struct.pack_into(kind, data, 8 * i, value)


def offsets(path: Path) -> dict:
    n, nb, nr, _ = np.fromfile(path, dtype="<i8", count=5)[1:]
    at, out = 128, {}
    for key, size in [("perm", 4 * n), ("scale", 8 * n), ("d", 8 * n), ("e", 16 * n), ("two", n), ("first", 4 * (nb + 1)),
                      ("rowptr", 8 * (nb + 1)), ("valptr", 8 * (nb + 1)), ("rows", 4 * nr), ("l", 0)]:
        out[key] = int(at)
        at += int(size + 63) // 64 * 64
    return out


@pytest.mark.parametrize("what", ["magic", "order", "kind", "variables", "flags", "shift", "negatives", "length", "reserved",
                                  "short", "long", "perm", "scale", "nan", "d", "rows", "l", "unit"])
def test_the_reader_refuses_damaged_factors(tmp_path, claim, what):
    directory, a = claim
    at = offsets(directory / "lower.ldl")

    def put(key, value, kind, index=0):
        return lambda data: struct.pack_into(kind, data, at[key] + index * struct.calcsize(kind), value)

    edits = {"magic": word(0, 0), "order": word(1, 301), "kind": word(5, 1), "variables": word(6, 1), "flags": word(7, 1),
             "shift": word(8, 0.123, "<d"), "negatives": word(9, 5), "length": word(10, 5), "reserved": word(12, 1),
             "short": lambda data: data[:-64], "long": lambda data: data + bytes(64),
             "perm": put("perm", 300, "<i"), "scale": put("scale", 0.0, "<d"), "nan": put("l", math.nan, "<d"),
             "d": put("d", 1e3, "<d", 7), "rows": put("rows", 0, "<i"), "l": put("l", 0.5, "<d", 1),
             "unit": put("l", 1.5, "<d")}
    copy = damaged(tmp_path, directory, "lower.ldl", edits[what])
    with pytest.raises(cc.ClaimError):
        cc.check_claim(copy, a)


@pytest.mark.parametrize("conjugated", [0, 1])
def test_the_reader_multiplies_complex_factors(tmp_path, conjugated):
    """A Hermitian L D L^H by hand (kind 2), two blocks and a 2x2 pivot, L stored as it is or conjugated."""
    rng = np.random.default_rng(5)
    n, first, rows = 5, [0, 3, 5], [[3, 4], []]
    two, d, e = np.array([0, 1, 0, 0, 0], "u1"), np.array([2.0, 0.5, -0.25, -3.0, 1.0]), np.zeros(n, "<c16")
    e[1] = 1 + 2j
    lower = np.eye(n, dtype="<c16") + np.tril(rng.normal(size=(n, n)) + 1j * rng.normal(size=(n, n)), -1)
    lower[2, 1] = 0
    dense_d = np.diag(d).astype(complex)
    dense_d[2, 1], dense_d[1, 2] = e[1], np.conj(e[1])
    perm, scale = np.array([3, 0, 4, 2, 1]), np.array([1.0, 2.0, 0.5, 1.0, 4.0])
    a = np.empty((n, n), complex)
    a[np.ix_(perm, perm)] = lower @ dense_d @ lower.conj().T
    a = a / np.outer(scale, scale) + 0.75 * np.eye(n)

    stored = np.conj(lower) if conjugated else lower
    values = np.concatenate([stored[first[b]:][:, first[b]:first[b + 1]].ravel() for b in range(2)])
    header = np.array([0, n, 2, 2, values.size, 2, 0, conjugated, 0, 2, 0, 0, 0, 0, 0, 0], "<i8")
    header[:1].view("S8")[0] = b"HSLDLT01"
    header[8:9].view("<f8")[0] = 0.75
    segments = [perm.astype("<i4"), scale, d, e, two, np.array(first, "<i4"), np.array([0, 2, 2], "<i8"),
                np.array([0, 15, 19], "<i8"), np.array(rows[0], "<i4"), values]
    padded = [s.tobytes() + bytes(-s.nbytes % 64) for s in segments]
    header[10] = 128 + sum(map(len, padded))
    path = tmp_path / "f.ldl"
    path.write_bytes(header.tobytes() + b"".join(padded))
    f = cc.read_factor(path)
    assert f.negatives_of_d() == np.count_nonzero(la.eigvalsh(a - 0.75 * np.eye(n)) < 0) == 2
    assert cc.factor_error(f, sp.csr_matrix(a), None) < 1e-14
    assert cc.factor_error(f, sp.csr_matrix(a.conj()), None) > 1e-3


def test_the_reader_refuses_wrong_claims(tmp_path, claim):
    directory, a = claim
    text = json.loads((directory / "claim.json").read_text())

    def refused(i: int, change: dict, says: str):
        (tmp_path / str(i)).mkdir()
        new = json.dumps({**text, **change}).encode()
        with pytest.raises(cc.ClaimError, match=says):
            cc.check_claim(damaged(tmp_path / str(i), directory, "claim.json", lambda _: new), a)

    refused(1, {"version": 2}, "version 1")
    refused(2, {"count": text["count"] - 1}, "the counts differ")
    refused(3, {"lower": {"shift": None}}, "the counts differ")
    refused(4, {"lower": {**text["lower"], "shift": 0.5}}, "differ")
    refused(5, {"complex": True}, "another type")
    refused(6, {"extra": 1}, "wrong keys")
    other = sp.csr_matrix(a + 1e-6 * sp.identity(a.shape[0]))  # another matrix
    with pytest.raises(cc.ClaimError, match="not A - s B"):
        cc.check_claim(directory, other)


@pytest.fixture(scope="module", params=[False, True], ids=["real", "complex"])
def general_claim(tmp_path_factory, request):
    """A claim with several pairs and a mass matrix."""
    d = tmp_path_factory.mktemp("general")
    a, b = lap2d(17), mass(17 * 17)
    if request.param:
        a = with_phases(a)
    sp.save_npz(d / "A.npz", a)
    sp.save_npz(d / "B.npz", b)
    run("--A", d / "A.npz", "--B", d / "B.npz", "--interval", 0.2, 0.9, "--out", d / "out", "--export-certificate", d / "claim")
    assert cc.check_claim(d / "claim", a, b)["pairs"] >= 4
    return d / "claim", a, b


@pytest.mark.parametrize("what, says", [("random", "not an eigenpair"), ("exchanged", "not an eigenpair"),
                                        ("moved", "not an eigenpair"), ("repeated", "not B-orthonormal"),
                                        ("scaled", "not B-orthonormal"), ("zero", "not B-orthonormal")])
def test_the_reader_refuses_wrong_pairs(tmp_path, general_claim, what, says):
    """The factors and the counts are right, the pairs are not."""
    directory, a, b = general_claim
    copy = damaged(tmp_path, directory, "", None)
    values, x = np.load(copy / "eigenvalues.npy"), np.load(copy / "eigenvectors.npy")
    if what == "random":
        x[:] = np.random.default_rng(1).standard_normal(x.shape)
        x /= np.sqrt(np.sum(np.conj(x) * (b @ x), axis=0).real)
    elif what == "exchanged":
        x[:, [0, 3]] = x[:, [3, 0]]
    elif what == "moved":
        values[2] *= 1.001
    elif what == "repeated":  # an eigenvector twice, with a residual that the tolerance allows
        x[:, 1], values[1] = x[:, 0], values[0]
    elif what == "scaled":
        x[:, 0] *= 1 + 1e-6
    else:
        x[:] = 0
    np.save(copy / "eigenvalues.npy", values)
    np.save(copy / "eigenvectors.npy", x)
    with pytest.raises(cc.ClaimError, match=says):
        cc.check_claim(copy, a, b)


def test_the_reader_takes_the_tolerance_of_the_solve(tmp_path, general_claim):
    directory, a, b = general_claim
    copy = damaged(tmp_path, directory, "", None)
    values = np.load(copy / "eigenvalues.npy")
    values[2] *= 1 + 1e-7
    np.save(copy / "eigenvalues.npy", values)
    with pytest.raises(cc.ClaimError, match="not an eigenpair"):
        cc.check_claim(copy, a, b)
    assert cc.check_claim(copy, a, b, tol=1e-6)["max_backward_error"] > 1e-10


def test_real_matrices_in_a_complex_type(tmp_path):
    """hsolve solves them as real ones; the claim about them is a real one, and right."""
    a, b = lap2d(15), mass(225)
    sp.save_npz(tmp_path / "A.npz", a.astype(complex))
    sp.save_npz(tmp_path / "B.npz", b)
    run("--A", tmp_path / "A.npz", "--B", tmp_path / "B.npz", "--sigma", 0.5, "--k", 3, "--out", tmp_path / "out",
        "--export-certificate", tmp_path / "claim")
    result = cc.check_claim(tmp_path / "claim", a.astype(complex), b.astype(complex))
    assert not result["complex"] and result["count"] >= 3


def test_refusals_of_the_command_line(tmp_path):
    a = lap2d(15)
    sp.save_npz(tmp_path / "A.npz", a)
    args = ["--A", tmp_path / "A.npz", "--sigma", 0.5, "--k", 3, "--out", tmp_path / "out"]
    # The directory of --out holds other files at the end.
    r = run(*args, "--export-certificate", tmp_path / "x" / ".." / "out", check=2)
    assert "--out" in r.stderr
    run(*args, "--export-certificate", "", check=2)
    (tmp_path / "used").mkdir()
    (tmp_path / "used/notes").write_text("mine")
    r = run(*args, "--export-certificate", tmp_path / "used", check=2)
    assert "not an empty directory" in r.stderr and os.listdir(tmp_path / "used") == ["notes"]
    # Hermitian to rounding only: the claim would be about another matrix.
    b = a.tolil()
    b[0, 1] *= 1 + 2**-40
    sp.save_npz(tmp_path / "B.npz", b.tocsr())
    r = run("--A", tmp_path / "B.npz", *args[2:], "--export-certificate", tmp_path / "claim", check=2)
    assert "not_hermitian" in r.stderr
    # Indefinite B.
    sp.save_npz(tmp_path / "C.npz", sp.diags(np.where(np.arange(225) % 9, 1.0, -1.0), format="csr"))
    r = run(*args, "--B", tmp_path / "C.npz", "--export-certificate", tmp_path / "claim", check=2)
    assert "positive definite" in r.stderr
    assert not (tmp_path / "claim").exists()


def test_a_killed_run_leaves_no_complete_claim(tmp_path):
    sp.save_npz(tmp_path / "A.npz", lap2d(400))
    claim = tmp_path / "claim"
    p = subprocess.Popen([str(_EXE), "--A", str(tmp_path / "A.npz"), "--sigma", "1.0", "--k", "40", "--threads", "1", "-q",
                          "--out", str(tmp_path / "out"), "--export-certificate", str(claim)])
    try:
        limit = time.time() + 60
        while not (claim / "claim.json.partial").exists():
            assert time.time() < limit and p.poll() is None
            time.sleep(0.002)
    finally:
        p.send_signal(signal.SIGKILL)
        p.wait()
    assert (claim / "claim.json.partial").exists() and not (claim / "claim.json").exists()
    assert cc.main([str(claim), str(tmp_path / "A.npz")]) == 2
    r = run("--A", tmp_path / "A.npz", "--sigma", 1.0, "--k", 2, "--out", tmp_path / "out",
            "--export-certificate", claim, check=2)
    assert "not an empty directory" in r.stderr


def test_secure_mode(tmp_path):
    sp.save_npz(tmp_path / "A.npz", lap2d(15))
    out = tmp_path / "private-out"
    run("--A", tmp_path / "A.npz", "--sigma", 0.5, "--k", 3, "--out", out, "--secure", "--log", tmp_path / "log",
        "--export-certificate", out / "claim")
    for f in (out / "claim").iterdir():
        assert f.stat().st_mode & 0o777 == 0o600, f
    assert (out / "claim").stat().st_mode & 0o777 == 0o700
    for text in ((out / "report.json").read_text(), (tmp_path / "log").read_text()):
        assert "private-out" not in text and "certificate_export" in text


def test_python_argument(tmp_path):
    if not (_PY_DIR / "hsolve").is_dir():
        pytest.skip("Python package not built")
    sys.path.insert(0, str(_PY_DIR))
    import hsolve

    a = with_phases(lap2d(16))
    r = hsolve.solve(a, sigma=0.5, k=5, threads=2, export_certificate=tmp_path / "claim")
    assert r.report["certificate_export"]["written"]
    result = cc.check_claim(tmp_path / "claim", a)
    assert result["count"] == r.report["certificate"]["count_inertia"]
    assert np.array_equal(np.load(tmp_path / "claim/eigenvalues.npy")[:5], r.eigenvalues)
    assert "certificate_export" not in hsolve.solve(a, sigma=0.5, k=5, threads=2).report
    with pytest.raises(hsolve.HsolveError, match="not an empty directory"):
        hsolve.solve(a, sigma=0.5, k=5, threads=2, export_certificate=tmp_path / "claim")
