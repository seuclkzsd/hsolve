# SPDX-License-Identifier: Apache-2.0
# SPDX-FileCopyrightText: 2026 Lin Zihan and the hsolve contributors
"""Parameter sweeps in Python (hsolve.Sweep, hsolve.sweep, docs/SWEEP.md) against the exact spectra of
homogeneous Yee boxes and against single solves: in this process and in worker processes, with
crossings, modes that enter and leave, points that fail and workers that die.
"""
from __future__ import annotations

import gc
import json
import os
import signal
import subprocess
import sys
import textwrap
import time
import types
import warnings
from pathlib import Path

import numpy as np
import pytest
import scipy.sparse as sp

from tools.gen import yee

_ROOT = Path(__file__).resolve().parents[2]
_PY_DIR = Path(os.environ.get("HSOLVE_PYTHON_DIR", _ROOT / "build" / "release" / "python"))
if not (_PY_DIR / "hsolve" / "__init__.py").is_file():
    pytest.skip(f"hsolve Python package not built in {_PY_DIR} (tools/dev/build.sh release)",
                allow_module_level=True)
sys.path.insert(0, str(_PY_DIR))
import hsolve  # noqa: E402
from hsolve import _sweep  # noqa: E402

# ------------------------------------------------------------------------------------ problems
# Functions of this module: the worker processes import them.


def bloch_grid(t: float) -> yee.YeeGrid:
    """A path through the zone of a homogeneous Bloch box; t = 0 is Gamma, a real problem."""
    return yee.YeeGrid((7, 6, 5), (1.0, 0.9, 0.8), "bloch", (np.pi * t, 0.6 * np.pi * t, 0.3 * np.pi * t))


def bloch(t: float):
    return yee.assemble(bloch_grid(t))


def pec_grid(length: float) -> yee.YeeGrid:
    return yee.YeeGrid((8, 7, 6), (length, 0.7, 0.45), "pec")


def pec(length: float):
    return yee.assemble(pec_grid(length))


def pec_broken(length: float):
    """The box of pec(); the point 1.2 is not Hermitian, 1.3 raises, 1.4 has another size."""
    a, b = pec(length)
    if abs(length - 1.2) < 1e-9:
        a = a.tolil()
        a[0, 1] = 1e3
        a = a.tocsr()
    if abs(length - 1.3) < 1e-9:
        raise ArithmeticError("no matrices for 1.3")
    if abs(length - 1.4) < 1e-9:
        return yee.assemble(yee.YeeGrid((8, 7, 5), (length, 0.7, 0.45), "pec"))
    return a, b


def pec_deadly(length: float):
    if abs(length - 1.2) < 1e-9:
        os.kill(os.getpid(), signal.SIGKILL)
    return pec(length)


def pec_slow(length: float):
    time.sleep(0.3)
    return pec(length)


SCALE = 1.0  # of B: state of this module that a caller sets at run time


def pec_scaled(length: float):
    a, b = pec(length)
    return a, b * SCALE


def pec_scaled_late(length: float):
    """No matrices for the short boxes, the first points."""
    if length < 1.1:
        raise ArithmeticError("too short")
    return pec_scaled(length)


class MeshError(Exception):
    """As in many mesh packages: pickle can write it, but not read it again."""

    def __init__(self, name: str, line: int):
        super().__init__(f"{name}, line {line}")


def pec_mesh_error(length: float):
    if abs(length - 1.2) < 1e-9:
        raise MeshError("box.msh", 7)
    if abs(length - 1.3) < 1e-9:
        sys.exit(3)
    return pec(length)


def pec_of_object(p):
    return pec(getattr(p, "length", p))


SIGMA, K = 90.0, 8
QUIET = {"threads": 1}


def exact(grid: yee.YeeGrid, sigma: float = SIGMA, k: int = K) -> np.ndarray:
    w = yee.exact_eigenvalues(grid)
    return np.sort(w[np.argsort(np.abs(w - sigma), kind="stable")[:k]])


def check(result, grids, k: int = K, sigma: float = SIGMA) -> None:
    assert result.success, [(p, p.error) for p in result if not p.success]
    assert len(result) == len(grids)
    for point, grid in zip(result, grids):
        cert = point.result.report["certificate"]
        assert cert["performed"] and cert["passed"] and cert["method"] == "exact"
        w = yee.exact_eigenvalues(grid)
        assert cert["count_inertia"] == np.sum((w > cert["lower"]) & (w < cert["upper"]))
        np.testing.assert_allclose(point.eigenvalues, exact(grid, sigma, k), rtol=1e-9)


# ------------------------------------------------------------------------------------- hsolve.Sweep


def test_object_equals_single_solves():
    s = hsolve.Sweep(sigma=SIGMA, k=K, threads=2)
    for i, length in enumerate(np.linspace(1.0, 1.4, 6)):
        a, b = pec(length)
        one = hsolve.solve(a, b, sigma=SIGMA, k=K, threads=2)
        r = s.solve(a, b)
        assert r.success and one.success
        np.testing.assert_allclose(np.sort(r.eigenvalues), np.sort(one.eigenvalues), rtol=1e-11)
        np.testing.assert_allclose(np.sort(r.eigenvalues), exact(pec_grid(length)), rtol=1e-9)
        assert r.eigenvectors.shape == one.eigenvectors.shape
        assert set(r.report) == set(one.report) | {"sweep"}
        assert set(r.report["certificate"]) == set(one.report["certificate"])
        w, cert = yee.exact_eigenvalues(pec_grid(length)), r.report["certificate"]
        assert cert["count_inertia"] == np.sum((w > cert["lower"]) & (w < cert["upper"]))
        assert r.report["sweep"]["point"] == i
        assert r.report["sweep"]["analysis_reused"] == r.report["sweep"]["predicted_window"] == (i > 0)
        assert (r.report["sweep"]["start_vectors"] >= K) == (i > 0)
    r = s.solve(a, b, k=3)
    assert r.eigenvalues.size == 3 and r.report["sweep"]["analysis_reused"]
    s.reset()
    assert s.solve(a, b).report["sweep"]["new_analysis"] == "first point"


def test_object_real_and_complex():
    s = hsolve.Sweep(sigma=SIGMA, k=K, threads=2)
    why = []
    for t in (0.2, 0.1, 0.0, 0.1):
        r = s.solve(*bloch(t))
        np.testing.assert_allclose(np.sort(r.eigenvalues), exact(bloch_grid(t)), rtol=1e-9)
        why.append(r.report["sweep"]["new_analysis"])
    assert why == ["first point", "", "the matrices became real", "the matrices became complex"]


def test_object_rejects_unknown_options():
    with pytest.raises(TypeError, match="unknown option 'sgima'"):
        hsolve.Sweep(sgima=1.0)
    with pytest.raises(TypeError, match="unknown option"):
        hsolve.Sweep().solve(sp.identity(5), processes=2)
    with pytest.raises(hsolve.InvalidInputError):
        hsolve.Sweep(k=0).solve(sp.identity(5))


# ------------------------------------------------------------------------------------ hsolve.sweep


@pytest.mark.parametrize("processes", [1, 2])
def test_exact_spectra(processes):
    lengths = np.linspace(1.0, 1.4, 9)
    r = hsolve.sweep(lengths, pec, sigma=SIGMA, k=K, processes=processes, threads=1)
    check(r, [pec_grid(x) for x in lengths])
    assert r.processes == processes and r.threads == 1
    np.testing.assert_array_equal(r.parameters, lengths)
    assert r.eigenvalues.shape == (9, K)
    new = [p.result.report["sweep"]["new_analysis"] for p in r]
    assert sum(bool(w) for w in new) == processes  # one analysis per process
    ts = np.linspace(0.05, 0.9, 8)
    r = hsolve.sweep(ts, bloch, sigma=SIGMA, k=K, processes=processes, threads=1)
    check(r, [bloch_grid(t) for t in ts])


@pytest.mark.parametrize("processes", [1, 2])
def test_ways_to_give_points(processes):
    lengths = [1.0, 1.05, 1.1, 1.15, 1.2]
    grids = [pec_grid(x) for x in lengths]
    options = dict(sigma=SIGMA, k=K, processes=processes, threads=1)
    triples = [(x, *pec(x)) for x in lengths]
    check(hsolve.sweep(triples, **options), grids)
    check(hsolve.sweep(((x, *pec(x)) for x in lengths), **options), grids)
    check(hsolve.sweep(lengths, lambda x: pec(x), **options), grids)  # noqa: PLW0108 - cannot be sent
    r = hsolve.sweep(((x, yee.standard_form(*pec(x))) for x in lengths), **options)
    check(r, grids)
    assert r[0].result.report["problem"] == "standard"
    upper = [(x, sp.triu(a), b) for x, a, b in triples]
    check(hsolve.sweep(upper, track=True, storage="upper", **options), grids)
    assert len(hsolve.sweep([], **options)) == 0
    assert len(hsolve.sweep(iter([]), **options)) == 0
    assert hsolve.sweep([], **options).eigenvalues.shape == (0, 0)


def test_generator_reads_ahead_little():
    read = []

    def points():
        for i in range(24):
            read.append(i)
            yield i, *pec(1.0 + 0.01 * i)

    most = []
    r = hsolve.sweep(points(), sigma=SIGMA, k=K, processes=2, threads=1,
                     callback=lambda p: most.append(len(read) - len(most)))
    check(r, [pec_grid(1.0 + 0.01 * i) for i in range(24)])
    assert max(most) <= 2 * _sweep._Stream._CHUNK + 2


@pytest.mark.parametrize("processes", [1, 2, "auto"])
def test_generator_that_writes_in_place(processes):
    """One pair of matrices and one parameter array for all points, as for a fixed mesh."""
    lengths = [1.0 + 0.05 * i for i in range(9)]

    def points():
        a, b = pec(lengths[0])
        p = np.zeros(1)
        for x in lengths:
            new_a, new_b = pec(x)
            a.data[:], b.data[:], p[0] = new_a.data, new_b.data, x
            yield p, a, b
        a.data[:] = 0.0

    r = hsolve.sweep(points(), sigma=lambda p: SIGMA * p[0], k=K, processes=processes, threads=1, track=True)
    assert r.success and [p.parameter[0] for p in r] == lengths
    for x, p in zip(lengths, r):
        np.testing.assert_allclose(p.eigenvalues, exact(pec_grid(x), SIGMA * x), rtol=1e-9)
        assert p.result.config["target"]["sigma"] == SIGMA * x


@pytest.mark.parametrize("off", [{"certificate": "off"}, {"inertia_check": "off"}])
def test_without_a_check_as_single_solves(off):
    """Nothing would notice an eigenvalue that the start from the neighbour's vectors loses."""
    grids = [yee.YeeGrid((12, 10, 8), (1 + 0.01 * i, 0.7, 0.45), "pec") for i in range(28, 34)]
    r = hsolve.sweep(grids, yee.assemble, sigma=SIGMA, k=14, threads=1, config=off)
    assert r.success
    for grid, p in zip(grids, r):
        assert not p.result.report["certificate"]["performed"]
        np.testing.assert_allclose(p.eigenvalues, exact(grid, k=14), rtol=1e-9)
    assert [p.result.report["sweep"]["start_vectors"] for p in r] == [0] * len(r)


def test_function_of_sigma_and_targets():
    lengths = np.linspace(1.0, 1.2, 4)
    r = hsolve.sweep(lengths, pec, sigma=lambda x: SIGMA * x, k=5, threads=1)
    for x, p in zip(lengths, r):
        np.testing.assert_allclose(p.eigenvalues, exact(pec_grid(x), SIGMA * x, 5), rtol=1e-9)
        assert p.result.report["target"]["sigma"] == SIGMA * x if "target" in p.result.report else True
    r = hsolve.sweep(lengths, pec, lower=60.0, upper=130.0, processes=2, threads=1)
    assert r.success
    for x, p in zip(lengths, r):
        w = yee.exact_eigenvalues(pec_grid(x))
        np.testing.assert_allclose(p.eigenvalues, np.sort(w[(w >= 60) & (w <= 130)]), rtol=1e-9)
    assert np.isnan(r.eigenvalues).any() == (len({p.eigenvalues.size for p in r}) > 1)
    with pytest.warns(hsolve.HsolveWarning, match="returned None"):  # not a solve at 0
        r = hsolve.sweep(lengths, pec, sigma=lambda x: None if x == lengths[1] else SIGMA, k=5, threads=1)
    assert r.failed == [1] and isinstance(r[1].error, hsolve.InvalidInputError)


@pytest.mark.parametrize("processes", [1, 2])
def test_points_that_fail(processes):
    lengths = [1.0, 1.1, 1.2, 1.25, 1.3, 1.35, 1.4, 1.45]
    with pytest.warns(hsolve.HsolveWarning, match="2 of 8 points have no complete result, 2 of them ended"):
        r = hsolve.sweep(lengths, pec_broken, sigma=SIGMA, k=K, processes=processes, threads=1, track=True)
    assert r.failed == [2, 4] and not r.success
    assert isinstance(r[2].error, hsolve.NotHermitianError) and r[2].result is None
    assert isinstance(r[4].error, ArithmeticError) and "no matrices for 1.3" in str(r[4].error)
    assert r[2].eigenvalues.size == 0 and np.isnan(r.eigenvalues[2]).all()
    for i in (0, 1, 3, 5, 7):
        np.testing.assert_allclose(r[i].eigenvalues, exact(pec_grid(lengths[i])), rtol=1e-9)
    assert r[6].success  # another size: a new analysis, no failure
    assert r[6].result.report["sweep"]["new_analysis"] in ("the order changed", "first point")
    assert [p.link is None for p in r] == [True, False, True, True, True, True, True, True]
    bands = r.bands()
    assert np.isnan(bands.values[2]).all() and (bands.status[2] == -1).all()
    assert (bands.status[3][bands.index[3] >= 0] == hsolve.NEW).all()


def test_worker_that_dies():
    lengths = [1.0, 1.05, 1.1, 1.15, 1.2, 1.25, 1.3, 1.35]
    with pytest.warns(hsolve.HsolveWarning, match="1 of 8 points"):
        r = hsolve.sweep(lengths, pec_deadly, sigma=SIGMA, k=K, processes=2, threads=1)
    assert r.failed == [4]
    assert r[4].error.code == "worker" and "signal 9" in str(r[4].error)
    for i in (0, 1, 2, 3, 5, 6, 7):
        np.testing.assert_allclose(r[i].eigenvalues, exact(pec_grid(lengths[i])), rtol=1e-9)


@pytest.mark.parametrize("processes", [1, 2])
def test_error_that_cannot_be_sent(processes):
    lengths = [1.0, 1.05, 1.1, 1.15, 1.2, 1.25]
    with pytest.warns(hsolve.HsolveWarning, match="1 of 6 points"):
        r = hsolve.sweep(lengths, pec_mesh_error, sigma=SIGMA, k=K, processes=processes, threads=1)
    assert r.failed == [4] and "box.msh, line 7" in str(r[4].error)
    assert isinstance(r[4].error, MeshError) if processes == 1 else "MeshError" in str(r[4].error)
    for i in (0, 1, 2, 3, 5):
        np.testing.assert_allclose(r[i].eigenvalues, exact(pec_grid(lengths[i])), rtol=1e-9)


def test_worker_that_exits():
    with pytest.warns(hsolve.HsolveWarning, match="1 of 3 points"):
        r = hsolve.sweep([1.0, 1.1, 1.3], pec_mesh_error, sigma=SIGMA, k=K, processes=2, threads=1)
    assert r.failed == [2] and "exit status 3" in str(r[2].error) and "memory" not in str(r[2].error)


@pytest.mark.parametrize("function, failed", [(pec_scaled, []), (pec_scaled_late, [0, 1])])
def test_state_of_the_caller(monkeypatch, function, failed):
    """A global set at run time does not exist in the workers: the matrices are then made here."""
    monkeypatch.setattr(sys.modules[__name__], "SCALE", 2.0)
    lengths, seen = [1.0, 1.05, 1.1, 1.15], []
    with warnings.catch_warnings(record=True) as caught:
        warnings.simplefilter("always")
        r = hsolve.sweep(lengths, function, sigma=SIGMA, k=K, processes=2, threads=1, track=True,
                         callback=lambda p: seen.append(p.parameter))
    assert sum("gives other matrices in a worker process" in str(w.message) for w in caught) == 1
    assert r.failed == failed and sorted(seen) == lengths
    for i in set(range(4)) - set(failed):
        np.testing.assert_allclose(2 * r[i].eigenvalues, exact(pec_grid(lengths[i]), 2 * SIGMA), rtol=1e-9)
    assert no_children()


def test_same_matrices():
    a, b = (_sweep._Sent(hsolve._matrix_arg(m, "M")) for m in pec(1.0))
    other = _sweep._Sent((*b[:-1], b[-1] * (1 + 1e-6)))
    rounded = _sweep._Sent((*b[:-1], b[-1] * (1 + 4e-16)))
    assert _sweep._same((a, b), (a, b)) and _sweep._same((a, b), (a, rounded)) and _sweep._same((a, None), (a, None))
    assert not _sweep._same((a, b), (a, other)) and not _sweep._same((a, b), (a, None))
    assert not _sweep._same((a, b), "builtins.ValueError") and _sweep._same("x.E", "x.E")
    dense = _sweep._Sent(hsolve._matrix_arg(np.eye(3), "M"))
    assert not _sweep._same((a, b), (dense, b)) and _sweep._same((dense, None), (dense, None))


@pytest.mark.parametrize("which", ["all", "one"])
def test_parameter_of_a_class_the_workers_do_not_know(monkeypatch, which):
    class Length:
        def __init__(self, length):
            self.length = length

    Length.__module__, Length.__qualname__ = "only_here", "Length"  # as a class of the caller's script
    monkeypatch.setitem(sys.modules, "only_here", types.ModuleType("only_here"))
    sys.modules["only_here"].Length = Length
    lengths = [1.0 + 0.05 * i for i in range(8)]
    points = [Length(x) if which == "all" or i == 3 else x for i, x in enumerate(lengths)]
    check(hsolve.sweep(points, pec_of_object, sigma=SIGMA, k=K, processes=2, threads=1),
          [pec_grid(x) for x in lengths])


def test_module_of_the_same_name(tmp_path):
    """The user's geometry.py, and another one in the folder that holds the hsolve package. The workers
    must take the module the caller has; if they find another one, the matrices are made in the caller."""
    for folder, shift in (("user", 0.0), ("site", 0.03)):
        (tmp_path / folder).mkdir()
        (tmp_path / folder / "geometry.py").write_text(textwrap.dedent(f"""
            import numpy as np, scipy.sparse as sp
            def matrices(p):
                return sp.diags(np.arange(200.0) + p + {shift})
            """))
    (tmp_path / "site" / "hsolve").symlink_to(_PY_DIR / "hsolve")
    script = tmp_path / "user" / "run.py"
    script.write_text(textwrap.dedent(f"""
        import json, sys, warnings
        sys.path.append({str(tmp_path / "site")!r})
        import geometry, hsolve
        def run():
            with warnings.catch_warnings(record=True) as w:
                warnings.simplefilter("always")
                r = hsolve.sweep([0.0, 0.1, 0.2], geometry.matrices, sigma=5.2, k=1, processes=2, threads=1)
            print(json.dumps([r.success, r.eigenvalues.ravel().tolist(), [str(x.message) for x in w]]))
        run()
        del sys.path[0]  # the folder of this script, where geometry came from
        run()
        """))
    out = subprocess.run([sys.executable, str(script)], capture_output=True, text=True, timeout=120)
    assert out.returncode == 0, out.stderr
    first, second = map(json.loads, out.stdout.splitlines())
    for success, values, _ in (first, second):
        assert success
        np.testing.assert_allclose(values, [5.0, 5.1, 5.2], atol=1e-9)
    assert first[2] == [] and len(second[2]) == 1 and "finds the module geometry" in second[2][0]


def test_fallback_to_a_complete_solve():
    r = hsolve.sweep([1.0, 1.1, 1.2], pec, sigma=SIGMA, k=K, threads=1, config={"sweep_fault_reject": True})
    check(r, [pec_grid(x) for x in (1.0, 1.1, 1.2)])
    reports = [p.result.report["sweep"] for p in r]
    assert [s["fallback"] for s in reports] == [False, True, True]
    assert all(s["fallback_reason"] for s in reports[1:])


def test_generator_that_raises():
    def points():
        yield 1.0, *pec(1.0)
        raise KeyError("no more")

    for processes in (1, 2):
        with pytest.raises(KeyError):
            hsolve.sweep(points(), sigma=SIGMA, k=K, processes=processes, threads=1)
    assert no_children()


def test_wrong_arguments():
    two = [1.0, 1.1]
    for wrong in (dict(processes=0), dict(processes="all"), dict(threads=-1), dict(threads="many"), dict(k=0),
                  dict(tol=-1.0), dict(storage="diagonal"), dict(config={"no_such_key": 1}), dict(mode="closest")):
        with pytest.raises(hsolve.InvalidInputError):
            hsolve.sweep(two, pec, sigma=SIGMA, **wrong)
    for wrong in (dict(sgima=3.0), dict(processes=1.5), dict(processes=True), dict(k="6")):
        with pytest.raises(TypeError):
            hsolve.sweep(two, pec, **wrong)
    with pytest.raises(TypeError):
        hsolve.sweep(two, pec(1.0))
    with pytest.raises(TypeError):
        hsolve.sweep(3)
    with pytest.raises(hsolve.InvalidInputError, match="a point must be"):
        hsolve.sweep(two)
    with pytest.raises(hsolve.InvalidInputError, match="track=True"):
        hsolve.sweep(two, pec, sigma=SIGMA, k=2, threads=1).bands()
    for processes in (1, 2):
        with pytest.raises(hsolve.InvalidInputError, match="cores"):
            hsolve.sweep(two, pec, sigma=SIGMA, processes=processes, cores=0)


def test_vectors_callback_and_export(tmp_path):
    seen = []
    r = hsolve.sweep([1.0, 1.1, 1.2], pec, sigma=SIGMA, k=3, processes=2, threads=1, vectors=False, track=True,
                     callback=lambda p: seen.append((p.parameter, p.result.eigenvectors.shape)),
                     export_certificate=tmp_path / "claims")
    n = pec(1.0)[0].shape[0]
    assert sorted(seen) == [(x, (n, 3)) for x in (1.0, 1.1, 1.2)]
    assert all(p.result.eigenvectors.shape == (n, 0) for p in r)
    assert all(p.link is not None for p in r[1:])
    assert sorted(p.name for p in (tmp_path / "claims").iterdir()) == ["0000", "0001", "0002"]
    assert all(p.result.report["certificate_export"]["written"] for p in r)


# ---------------------------------------------------------------------------------- following modes


@pytest.mark.parametrize("processes", [1, 2, 3])
def test_bands_through_crossings(processes):
    """The modes of a homogeneous PEC box have fixed fields; their eigenvalues are functions of the
    length: a band must keep its (m, n, p), whatever it crosses."""
    lengths = np.linspace(1.0, 1.4, 13)
    r = hsolve.sweep(lengths, pec, sigma=SIGMA, k=K, processes=processes, threads=1, track=True)
    check(r, [pec_grid(x) for x in lengths])
    bands = r.bands()
    sizes = (8, 7, 6)
    levels = {m: [sum((2 / g.spacing[d] * np.sin(m[d] * np.pi / (2 * sizes[d]))) ** 2 for d in range(3))
                  for g in map(pec_grid, lengths)]
              for m in np.ndindex(*sizes) if sum(q > 0 for q in m) >= 2}
    long, crossed = 0, 0
    order = np.argsort(np.argsort(bands.values, axis=1), axis=1)
    for j in range(bands.values.shape[1]):
        there = np.isfinite(bands.values[:, j])
        fits = [m for m, w in levels.items()
                if np.allclose(np.array(w)[there], bands.values[there, j], rtol=1e-9)]
        assert fits, f"band {j} is no mode of the box"
        long += there.sum() >= 6
        crossed += len(set(order[there, j])) > 1
    assert long >= 5 and crossed >= 2
    assert set(np.unique(bands.status)) <= {-1, hsolve.NEW, hsolve.SAME}
    for i, p in enumerate(r):  # index leads to the vectors
        there = bands.index[i] >= 0
        np.testing.assert_array_equal(p.result.eigenvalues[bands.index[i][there]], bands.values[i][there])
        assert there.sum() == K


@pytest.mark.parametrize("processes", [1, 2])
@pytest.mark.parametrize("when", ["callback, new arrays", "callback, in place", "afterwards"])
def test_bands_of_results_that_the_user_sorts(processes, when):
    """Results come by the distance to sigma; sorting them must not lead the bands to other modes."""
    lengths = np.linspace(1.0, 1.4, 9)
    options = dict(sigma=SIGMA, k=K, processes=processes, threads=1, track=True)
    returned = {}

    def ascending(point):
        r = point.result
        returned[point.parameter] = r.eigenvalues.copy()
        order = np.argsort(r.eigenvalues)
        if "in place" in when:
            r.eigenvalues[:], r.eigenvectors[:] = r.eigenvalues[order], r.eigenvectors[:, order]
        else:
            r.eigenvalues, r.eigenvectors = r.eigenvalues[order], r.eigenvectors[:, order]

    want = hsolve.sweep(lengths, pec, **options).bands()
    r = hsolve.sweep(lengths, pec, callback=ascending if "callback" in when else None, **options)
    if when == "afterwards":
        for p in r:
            ascending(p)
    got = r.bands()
    np.testing.assert_allclose(got.values, want.values, rtol=1e-9)
    np.testing.assert_array_equal(got.status, want.status)
    for i, p in enumerate(r):  # index counts in the order in which hsolve returned them
        there = got.index[i] >= 0
        np.testing.assert_array_equal(returned[p.parameter][got.index[i][there]], got.values[i][there])
        np.testing.assert_allclose(p.result.eigenvalues, exact(pec_grid(p.parameter)), rtol=1e-9)


def test_links_say_what_is_not_known():
    values = np.array([1.0, 2.0, 3.0])
    link = _sweep._link(values, values, np.array([[0.02, 0.97, 0], [0.97, 0.02, 0], [0, 0, 0.3]]))
    assert link.previous.tolist() == [1, 0, -1] and link.left.tolist() == [2]
    assert link.status.tolist() == [hsolve.SAME, hsolve.SAME, hsolve.NEW]
    link = _sweep._link(values, values, np.array([[0.52, 0.47, 0], [0.48, 0.51, 0], [0, 0, 0.99]]))
    assert link.previous.tolist() == [0, 1, 2] and link.left.size == 0
    assert link.status.tolist() == [hsolve.EXCHANGED, hsolve.EXCHANGED, hsolve.SAME]
    assert link.share[0] == pytest.approx(0.99)
    # Equal eigenvalues are followed as a group; a group that splits cannot say into which part.
    link = _sweep._link(np.array([5.0, 5.0]), np.array([5.1, 5.1]), np.array([[0.5, 0.5], [0.5, 0.5]]))
    assert link.status.tolist() == [hsolve.SAME, hsolve.SAME] and sorted(link.previous) == [0, 1]
    link = _sweep._link(np.array([5.0, 5.0]), np.array([5.1, 5.2]), np.array([[0.5, 0.5], [0.5, 0.5]]))
    assert link.status.tolist() == [hsolve.EXCHANGED, hsolve.EXCHANGED]
    # Spread over many: nothing is claimed.
    link = _sweep._link(np.array([5.0]), np.arange(6.0), np.full((1, 6), 1 / 6))
    assert link.left.tolist() == [0] and (link.previous == -1).all()
    link = _sweep._link(np.empty(0), values, np.empty((0, 3)))
    assert (link.status == hsolve.NEW).all()
    link = _sweep._link(values, np.empty(0), np.empty((3, 0)))
    assert link.left.tolist() == [0, 1, 2]


def test_avoided_crossing_is_not_decided():
    """Two levels that repel, in the middle of their exchange: neither new mode is one of the old ones."""
    def at(p):
        a = sp.diags(np.r_[p, -p, np.arange(3.0, 40.0)], format="lil")
        a[0, 1] = a[1, 0] = 0.1
        return a.tocsr()

    r = hsolve.sweep([-1.0, 0.0, 1.0], at, sigma=0.0, k=2, threads=1, track=True)
    assert (r.bands().status[1:] == hsolve.EXCHANGED).all()
    fine = hsolve.sweep(np.linspace(-1, 1, 201), at, sigma=0.0, k=2, threads=1, track=True).bands()
    assert (fine.status[1:] == hsolve.SAME).all() and fine.values.shape == (201, 2)
    assert (np.diff(fine.values, axis=1) > 0).all() or (np.diff(fine.values, axis=1) < 0).all()


def test_follow_modes_of_results():
    a0, b0 = pec(1.0)
    a1, b1 = pec(1.05)
    old, new = (hsolve.solve(a, b, sigma=SIGMA, k=K, threads=1) for a, b in ((a0, b0), (a1, b1)))
    link = hsolve.follow_modes(old, new, b1)
    swept = hsolve.sweep([(0, a0, b0), (1, a1, b1)], sigma=SIGMA, k=K, threads=1, track=True)[1].link
    assert sorted(link.status) == sorted(swept.status) and (link.share[link.status == 1] > 0.9).all()
    bad = hsolve.solve(sp.identity(9), sigma=0.0, k=1)
    with pytest.raises(hsolve.InvalidInputError):
        hsolve.follow_modes(old, bad)
    old.eigenvectors = old.eigenvectors[:, :0]  # as after hsolve.sweep(..., vectors=False)
    with pytest.raises(hsolve.InvalidInputError, match="eigenvectors of both"):
        hsolve.follow_modes(old, new, b1)


def test_cores_limit_one_process_too():
    r = hsolve.sweep([1.0, 1.1], pec, sigma=SIGMA, k=K, cores=1)
    check(r, [pec_grid(1.0), pec_grid(1.1)])
    assert r.threads == 1 and r[0].result.report["factor_options"]["threads"] == 1


# ------------------------------------------------------------------- processes, memory, interruption


def children() -> list[int]:
    with open(f"/proc/self/task/{os.getpid()}/children") as f:
        return [int(x) for x in f.read().split()]


def no_children() -> bool:
    return not children()


def test_choice_of_processes():
    choose = _sweep._choose
    tiny, small, middle, large = dict(factor_mb=2.0), dict(factor_mb=20.0), dict(factor_mb=120.0), dict(factor_mb=3000.0)
    assert [choose(16, 100, e, 1e6, None, None) for e in (small, middle, large)] == [(8, 2), (4, 4), (2, 8)]
    assert [choose(4, 100, e, 1e6, None, None) for e in (small, middle, large)] == [(4, 1), (4, 1), (2, 2)]
    assert choose(16, 100, tiny, 1e6, None, None) == (16, 1)
    assert choose(32, 100, large, 1e6, None, None) == (4, 8)
    for n in range(1, 40):  # never more threads than cores, nor many cores without work
        for e in (tiny, small, middle, large, None):
            p, t = choose(n, 100, e, 1e6, None, None)
            assert n / 2 < p * t <= n
    assert choose(16, 3, small, 1e6, None, None) == (3, 5)  # few points: more threads for each
    assert choose(16, 100, large, 6000.0, None, None) == (1, 16)  # memory for one
    assert choose(16, 100, large, -1.0, None, None) == (1, 16)
    assert choose(16, 100, None, 1e6, 4, None) == (4, 4)  # a given number stays
    assert choose(16, 100, small, 1e6, None, 4) == (4, 4)
    assert choose(16, 100, large, 1e6, None, 1) == (16, 1)
    cores = _sweep._cores()
    assert cores and set(cores) <= os.sched_getaffinity(0) and len(set(cores)) == len(cores)


def test_auto_and_the_shared_budget():
    lengths = np.linspace(1.0, 1.2, 6)
    r = hsolve.sweep(lengths, pec, sigma=SIGMA, k=K, processes="auto", cores=2, config={"memory_budget_gb": 6.0})
    check(r, [pec_grid(x) for x in lengths])
    assert r.processes * r.threads <= 2
    share = r[0].result.report["memory"]["budget_gb"]
    assert share * r.processes < 6.0
    assert share * r.processes > 6.0 - 1.0  # what this process holds
    with pytest.raises(hsolve.OutOfMemoryBudgetError):
        hsolve.sweep(lengths, pec, sigma=SIGMA, processes=2, threads=1, config={"memory_budget_gb": 0.001})
    assert no_children()


def test_script_without_main_guard(tmp_path):
    script = tmp_path / "plain.py"
    script.write_text(textwrap.dedent(f"""
        import sys
        sys.path[:0] = [{str(_PY_DIR)!r}, {str(_ROOT)!r}]
        import hsolve, scipy.sparse as sp, numpy as np
        print("start")
        def matrices(p):
            return sp.diags(np.arange(200.0) + p)
        r = hsolve.sweep([0.0, 0.1, 0.2], matrices, sigma=5.2, k=1, processes=2, threads=1)
        print(r.success, r.eigenvalues.ravel().tolist())
        """))
    out = subprocess.run([sys.executable, str(script)], capture_output=True, text=True, timeout=120)
    assert out.returncode == 0, out.stderr
    lines = out.stdout.splitlines()
    assert lines[0] == "start" and len(lines) == 2 and lines[1].startswith("True")
    np.testing.assert_allclose(json.loads(lines[1][5:]), [5.0, 5.1, 5.2], atol=1e-9)


@pytest.mark.parametrize("sig", [signal.SIGINT, signal.SIGKILL])
def test_interruption_leaves_no_workers(tmp_path, sig):
    script = tmp_path / "long.py"
    script.write_text(textwrap.dedent(f"""
        import signal, sys
        signal.signal(signal.SIGINT, signal.default_int_handler)  # ignored if the tests run in the background
        sys.path[:0] = [{str(_PY_DIR)!r}, {str(_ROOT)!r}, {str(Path(__file__).parent)!r}]
        import test_sweep, hsolve
        print("ready", flush=True)
        try:
            hsolve.sweep([1.0 + 0.001 * i for i in range(400)], test_sweep.pec_slow, sigma=90.0, k=4, processes=2,
                         threads=1, callback=lambda p: print("point", flush=True))
        except KeyboardInterrupt:
            print("interrupted", flush=True)
        """))
    p = subprocess.Popen([sys.executable, str(script)], stdout=subprocess.PIPE, stderr=subprocess.PIPE, text=True,
                         start_new_session=True, env=dict(os.environ, HSOLVE_PYTHON_DIR=str(_PY_DIR)))
    try:
        assert p.stdout.readline() == "ready\n"
        assert p.stdout.readline() == "point\n"
        with open(f"/proc/{p.pid}/task/{p.pid}/children") as f:
            workers = [int(x) for x in f.read().split()]
        assert len(workers) == 2
        (os.killpg if sig == signal.SIGINT else os.kill)(p.pid, sig)  # Ctrl-C reaches the whole group
        out, _ = p.communicate(timeout=60)
    finally:
        if p.poll() is None:
            os.killpg(p.pid, signal.SIGKILL)
    if sig == signal.SIGINT:
        assert out.splitlines()[-1] == "interrupted" and p.returncode == 0
    end = time.time() + 20
    while (alive := [w for w in workers if running(w)]) and time.time() < end:
        time.sleep(0.1)
    assert not alive


def running(pid: int) -> bool:
    try:
        with open(f"/proc/{pid}/stat") as f:
            return f.read().rsplit(")", 1)[1].split()[0] != "Z"
    except OSError:
        return False


def test_workers_stop_and_nothing_piles_up():
    with warnings.catch_warnings():
        warnings.simplefilter("error")
        hsolve.sweep(np.linspace(1.0, 1.1, 4), pec, sigma=SIGMA, k=3, processes=2, threads=1)
    gc.collect()
    assert no_children()
    fds = len(os.listdir("/proc/self/fd"))
    hsolve.sweep(np.linspace(1.0, 1.1, 4), pec, sigma=SIGMA, k=3, processes=2, threads=1)
    gc.collect()
    assert len(os.listdir("/proc/self/fd")) <= fds


# ------------------------------------------------------------------------ the first points, the start


def pec_first_bad(length: float):
    if length < 1.05:
        raise ArithmeticError("no matrices")
    return pec(length)


@pytest.mark.parametrize("processes", [1, 2, "auto"])
def test_generator_that_fails_at_its_first_point(processes):
    """The choice of the processes looks at the first point: an error there is not lost."""
    def raises():
        raise FileNotFoundError("mesh.msh is missing")
        yield

    def malformed():
        yield (0.0,)
        yield 1.0, *pec(1.0)

    with pytest.raises(FileNotFoundError):
        hsolve.sweep(raises(), sigma=SIGMA, k=K, processes=processes, cores=2)
    with pytest.raises(hsolve.InvalidInputError):
        hsolve.sweep(malformed(), sigma=SIGMA, k=K, processes=processes, cores=2)
    assert len(hsolve.sweep(iter([]), sigma=SIGMA, k=K, processes=processes, cores=2)) == 0
    assert no_children()


@pytest.mark.parametrize("lengths", [[1.0, 1.1, 1.15], [1.0, 1.02, 1.1, 1.15]])
def test_link_behind_failed_first_points(lengths):
    """The first worker had only points without matrices: the neighbours that were solved are still compared."""
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        r = hsolve.sweep(lengths, pec_first_bad, sigma=SIGMA, k=K, processes=2, threads=1, track=True)
    assert r.failed == [i for i, x in enumerate(lengths) if x < 1.05]
    assert r[len(lengths) - 1].link is not None


def test_a_worker_that_cannot_start(monkeypatch):
    popen, started = subprocess.Popen, []

    def limited(*args, **options):
        if len(started) == 2:
            raise BlockingIOError("no more processes")
        started.append(popen(*args, **options))
        return started[-1]

    monkeypatch.setattr(_sweep.subprocess, "Popen", limited)
    with pytest.raises(BlockingIOError):
        hsolve.sweep([1.0, 1.1, 1.2, 1.3], pec, sigma=SIGMA, k=K, processes=4, threads=1)
    assert len(started) == 2 and all(p.poll() is not None for p in started)


def test_output_of_the_workers(tmp_path):
    """What the caller's function prints in a worker arrives, also where the output is not a terminal."""
    (tmp_path / "talks.py").write_text(textwrap.dedent("""
        import numpy as np, scipy.sparse as sp
        def matrices(p):
            print("point", p)
            return sp.diags(np.arange(200.0) + p)
        """))
    script = tmp_path / "main.py"
    script.write_text(textwrap.dedent(f"""
        import sys
        sys.path[:0] = [{str(_PY_DIR)!r}, {str(_ROOT)!r}, {str(tmp_path)!r}]
        import hsolve, talks
        hsolve.sweep([0.0, 0.1, 0.2, 0.3], talks.matrices, sigma=5.2, k=1, processes=2, threads=1)
        """))
    out = subprocess.run([sys.executable, str(script)], capture_output=True, text=True, timeout=120)
    assert out.returncode == 0, out.stderr
    assert {f"point {p}" for p in (0.0, 0.1, 0.2, 0.3)} <= set(out.stdout.splitlines())
