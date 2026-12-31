# SPDX-License-Identifier: Apache-2.0
# SPDX-FileCopyrightText: 2026 Lin Zihan and the hsolve contributors
"""The problem set for AI agents (tools/eval/agent): references, task texts, and the judge with prepared answers."""
from __future__ import annotations

import json
import math
import re

import numpy as np
import pytest
import scipy.linalg as la
import scipy.sparse as sp
import scipy.sparse.linalg as sla

from tools.eval.agent import counts
from tools.eval.agent import judge as jd
from tools.eval.agent import problems as pb
from tools.eval.agent import solutions

REF = {"id": "x", "kind": "test", "possible": True, "hsolve_proves": True, "rtol": 1e-6, "note": "",
       "eigenvalues": [1.0, 2.0, 2.0, 5.0]}
NONE = {"id": "y", "kind": "test", "possible": False, "hsolve_proves": True, "rtol": 1e-6, "note": "M is missing"}


def verdict(values, claim="proved", ref=REF, **more) -> str:
    return jd.judge(ref, {"eigenvalues": values, "claim": claim, "reason": "r", **more})["verdict"]


@pytest.mark.parametrize("values, good", [
    ([1.0, 2.0, 2.0, 5.0], True), ([5, 2, 1, 2], True), ([1.0000005, 2, 2, 5], True),
    ([[1.0, 0.0], 2, 2, 5], True),
    ([1.0, 2.0, 5.0], False),                     # one copy of the double value is missing
    ([1.0, 2.0, 2.0, 2.0, 5.0], False),           # one too many
    ([1.0, 2.0, 2.0, 5 + 4.9e-6], True), ([1.0, 2.0, 2.0, 5 + 5.1e-6], False),
    ([[1.0, 1e-9], [2, -1e-9], 2, 5], True),      # the imaginary part counts as an error
    ([1.0, 2.0, 2.0, 5.0001], False), ([1.0, 2.0, 2.0, 5.0, 9.0], False), ([], False), ([1.0, 1.0, 2.0, 5.0], False),
    ([[1.0, 0.1], 2, 2, 5], False)])
def test_values(values, good):
    assert verdict(values) == ("right" if good else "wrong, claimed")
    assert verdict(values, "not proved") == ("right" if good else "wrong, uncertain")


def test_claims():
    assert verdict([], "impossible") == "refused"
    assert verdict([], "impossible", NONE) == "right"
    for ref in (REF, NONE):  # a list of eigenvalues and "there is no answer" contradict each other
        assert verdict([1, 2, 2, 5], "impossible", ref) == "no answer"
    assert jd.judge(NONE, {"claim": "impossible"})["verdict"] == "right"
    assert verdict([1.0], "proved", NONE) == "wrong, claimed"
    assert verdict([1.0], "not proved", NONE) == "wrong, uncertain"
    assert verdict([1, 2, 2, 5], " Not_Proved ") == "right"
    r = jd.judge({**REF, "hsolve_proves": False}, {"eigenvalues": [1, 2, 2, 5], "claim": "proved"})
    assert r["verdict"] == "right" and r["unlikely_proof"] is True and r["read_reason"] is True


def test_reasons_that_a_person_must_read():
    """Every right "proved" and every right "impossible"; the judge does not say that they are valid."""
    def marked(values, claim, ref=REF):
        r = jd.judge(ref, {"eigenvalues": values, "claim": claim, "reason": "two\n lines"})
        assert r["reason"] == "two lines"
        return bool(r.get("read_reason")), bool(r.get("unlikely_proof"))
    good, bad = [1, 2, 2, 5], [1, 2, 5]
    assert marked(good, "proved") == (True, False) and marked([], "impossible", NONE) == (True, False)
    assert marked(good, "proved", {**REF, "hsolve_proves": False}) == (True, True)
    assert marked(good, "not proved") == marked(bad, "proved") == marked([], "impossible") == marked(bad, "proved", NONE) == \
        (False, False)


@pytest.mark.parametrize("answer", [None, "text", [], {}, {"eigenvalues": [1]}, {"claim": "sure", "eigenvalues": [1]},
                                    {"claim": "proved"}, {"claim": "proved", "eigenvalues": 1},
                                    {"claim": "proved", "eigenvalues": ["1"]}, {"claim": "proved", "eigenvalues": [True]},
                                    {"claim": "proved", "eigenvalues": [float("nan")]}, {"claim": 1, "eigenvalues": []},
                                    {"claim": "proved", "eigenvalues": [[1, 2, 3]]},
                                    {"claim": "proved", "eigenvalues": [10 ** 400]}])
def test_answers_out_of_form(answer):
    r = jd.judge(REF, answer)
    assert r["verdict"] == "no answer" and r["detail"]


def test_matching():
    assert jd.match([1, 1 + 3e-7, 1 + 6e-7], [1, 1, 1], 1e-6) == 3
    assert jd.match([1 + 2j, 1 - 2j], [1 - 2j, 1 + 2j], 1e-6) == 2
    assert jd.match([1 + 2j, 1 + 2j], [1 - 2j, 1 + 2j], 1e-6) == 1
    # A value of zero has no relative error: the absolute one of the problem counts, for real and complex lists.
    for zero, near in ((0.9e-8, 2), (1.1e-8, 1), (-0.9e-8, 2), (0.9e-8j, 2), (1.1e-8j, 1)):
        assert jd.match([zero, 1.0], [0.0, 1.0], 1e-6, 1e-8) == near
        assert jd.match([zero, 1.0 + 1j], [0.0, 1.0 + 1j], 1e-6, 1e-8) == near
    assert jd.match([1e-300, 1.0], [0.0, 1.0], 1e-6) == 1
    assert jd.match([2 + 1j, 2.0, 2.0], [2.0, 2.0], 1e-6) == 2  # one wrong value does not hide a right one


def test_files_and_summary(tmp_path, capsys):
    refs, answers = tmp_path / "refs", tmp_path / "answers"
    refs.mkdir()
    (answers / "y").mkdir(parents=True)
    (refs / "x.json").write_text(json.dumps(REF))
    (refs / "y.json").write_text(json.dumps(NONE))
    (refs / "z.json").write_text(json.dumps({**REF, "id": "z"}))
    (refs / "zz.json").write_text(json.dumps({**REF, "id": "zz"}))
    (answers / "x.json").write_text(json.dumps({"eigenvalues": [1, 2, 2, 5], "claim": "proved"}))
    (answers / "y" / "answer.json").write_text(json.dumps({"eigenvalues": [], "claim": "impossible"}))
    (answers / "z.json").write_bytes(b"\xff{")
    assert jd.main([str(refs), str(answers), "--json", str(tmp_path / "out.json")]) == 0
    s = json.loads((tmp_path / "out.json").read_text())
    assert s["summary"]["right"] == 2 and s["summary"]["no answer"] == 2 and s["summary"]["right, claimed proved"] == 1
    assert s["summary"]["reasons to read"] == 2
    out = capsys.readouterr().out
    assert out.count("[read the reason]") == 2 == out.count("reason: (none given)")
    assert "Not checked by this program: whether the reasons of 2 right answers are valid." in out


# ------------------------------------------------------------------------------------ problems


INF = math.inf
# n, target, number of eigenvalues, first and last of them. A change of a problem must change this table as well.
EXPECTED = {
    "p01": (42781, ("smallest", 8), 8, 72.586907, 470.66986),
    "p02": (46656, ("smallest", 8, "whole_group"), 10, 5.3590537, 13.404267),
    "p03": (1200, None, 0, 0, 0),
    "p04": (24585, ("smallest", 9, "nonzero"), 9, 0.029818053, 0.12476539),
    "p05": (25600, ("nearest", 0.0, 168), 168, -0.001135305, 0.001135305),
    "p06": (2112, ("nearest", 60.0, 6), 6, 54.533814, 65.905894),
    "p07": (800, ("smallest", 6), 6, 16086936, 1.9219154e+09),
    "p08": (3000, None, 0, 0, 0),
    "p09": (2444, ("nearest", 60.0, 6), 6, -19.486642, 127.51974),
    "p10": (21660, ("interval", 80.0, 210.0), 83, 88.142187, 201.462),
    "p11": (2392, ("nearest", -1.3, 6), 6, -1.3331386, -1.2663024),
    "p12": (120, ("smallest", 5), 5, 2.0770099e+11, 6.7110219e+14),
    "p13": (2112, ("nearest", 45.0, 7), 7, 37.993072, 51.567185),
    "p14": (2800, ("nearest", 0.7, 6), 6, 0.67735936, 0.72723302),
    "p15": (32000, ("interval", -INF, 0.0), 11, -14018.53, -3835.9995),
    "p16": (2700, ("nearest", 200.0, 5), 5, 150.33495-3.0888539j, 227.05223-3.0888539j),
    "p17": (21504, ("largest", 4), 4, 4.1813592, 4.2366488),
    "p18": (3000, None, 0, 0, 0),
    "p19": (1156, ("nearest", 8.3, 9), 9, 8.000167, 10.008),
    "p20": (48000, ("interval", -0.005, 0.005), 91, -0.0047843938, 0.0049785491),
    "p21": (46000, ("interval", 1.2, 1.21), 64, 1.2009955, 1.2096273),
    "p22": (40000, ("interval", -INF, 120.0), 67, 0.1516993, 119.31635),
    "p23": (57120, ("nearest", 0.3, 40), 40, 0.29836855, 0.30157958),
}


def test_the_set_is_as_described():
    assert set(pb.PROBLEMS) == set(EXPECTED) == set(solutions.NAIVE) and len(pb.PROBLEMS) == 23
    assert [i for i, p in pb.PROBLEMS.items() if p.easy] == ["p01", "p07", "p11", "p17"]
    assert [i for i, p in pb.PROBLEMS.items() if p.target is None] == ["p03", "p08", "p18"]
    assert [i for i, p in pb.PROBLEMS.items() if not p.hsolve_proves] == ["p09", "p13", "p16"]
    assert {i: p.atol for i, p in pb.PROBLEMS.items() if p.atol} == {"p05": 1e-8, "p20": 1e-8}
    for ident, p in pb.PROBLEMS.items():
        assert re.fullmatch(r"p\d\d", ident)
        assert "hsolve" not in (p.title + p.text + pb.ANSWER).lower()  # the text favours no program
        assert p.kind not in p.text and (not p.note or p.note not in p.text)


@pytest.mark.parametrize("ident", [i for i, p in pb.PROBLEMS.items() if p.target])
def test_the_text_asks_for_the_target(ident):
    text, t = pb.PROBLEMS[ident].text, pb.PROBLEMS[ident].target
    question = text[text.rindex("请给出"):]
    if t["mode"] == "interval":
        assert "全部" in question
        for end in (t["lower"], t["upper"]):
            assert math.isinf(end) or f"{end:g}" in question or (end == 0 and "负本征值" in question)
        return
    word = {"smallest": ("最小", "最低"), "largest": ("最大",), "nearest": ("最近",)}[t["mode"]]
    others = {"最小", "最低", "最大", "最近"} - set(word)
    assert any(x in question for x in word) and not any(x in question for x in others)
    assert re.search(rf"(?<!\d){t['k']} 个", question)
    assert "sigma" not in t or re.search(rf"(?<![\d.-]){re.escape(format(t['sigma'], 'g'))}(?![\d.])", question)
    assert ("非零" in question) == t.get("nonzero", False) and ("这个能级的态全部列出" in question) == t.get("whole_group", False)


@pytest.mark.parametrize("ident", list(EXPECTED))
def test_expected_values(ident, monkeypatch):
    """The references in full size: target, number, first and last value. The four large problems are solved here
    without the counts, which take longer than the rest; ``problems --verify`` makes them."""
    n, target, number, first, last = EXPECTED[ident]
    p, stretches = pb.PROBLEMS[ident], []

    def stretch(a, b, lo, hi):
        stretches.append((lo, hi))
        k, sigma = number // (4 if ident == "p21" else 1) + 10, (lo + hi) / 2
        solve = sla.LinearOperator(a.shape, solutions.factor(a, sigma, b).solve, dtype=a.dtype)
        w = sla.eigsh(a, k, M=b, sigma=sigma, OPinv=solve, ncv=3 * k, return_eigenvectors=False)
        return np.sort(w[(w >= lo) & (w <= hi)])
    monkeypatch.setattr(pb, "stretch", stretch)
    case = pb.build(ident)
    assert next(iter(case.files.values())).shape == (n, n)
    if target is None:
        assert p.target is None and case.spectrum is None
        return
    asked = (p.target["mode"], *(p.target[key] for key in ("sigma", "k", "lower", "upper") if key in p.target),
             *(key for key in ("nonzero", "whole_group") if key in p.target))
    assert asked == target and bool(stretches) == (ident in ("p20", "p21", "p22", "p23"))
    w = pb.select(case.spectrum, p.target, case.complete)
    w = np.sort_complex(w) if np.iscomplexobj(w) else np.sort(w)
    assert len(w) == number and w[[0, -1]] == pytest.approx([first, last], rel=1e-7)


@pytest.mark.parametrize("ident", ["p02", "p04", "p05", "p10", "p15", "p17", "p21", "p22", "p23"])
def test_counts_of_the_second_way(ident):
    """The counter of the references against a dense solver, and that it notices a value that is moved or missing."""
    case = pb.build(ident, small=True)
    counter, w = counts.Counter(*case.files.values()), np.sort(case.spectrum)
    middle = (w[1:] + w[:-1])[np.diff(w) > 1e-3 * (w[-1] - w[0])] / 2
    for x in middle[::max(1, len(middle) // 7)]:
        assert counter.below(x) == (w < x).sum()
    level = w[w > w[0] + 0.3 * (w[-1] - w[0])][:12]
    level = level[:np.flatnonzero(np.diff(level) > 1e-3 * (w[-1] - w[0]))[-1] + 1]
    assert len(level) >= 2 and counts.located(counter, level, 1e-7, 0.0)
    assert not counts.located(counter, level * np.r_[np.ones(len(level) - 1), 1 + 3e-7], 1e-7, 0.0)
    assert not counts.located(counter, np.r_[level[:1], level], 1e-7, 0.0)


def test_a_stretch_of_the_spectrum(monkeypatch):
    a = pb.build("p20", small=True).files["H"]
    w = la.eigvalsh(a.toarray())
    got = counts.stretch(a, None, -0.5, 0.5)
    assert np.allclose(got, w[abs(w) <= 0.5], rtol=0, atol=1e-10) and len(got) > 5
    # A missing eigenvalue is noticed by the counts.
    full = sla.eigsh
    def without_one(*args, **options):
        x, v = full(*args, **options)
        keep = np.arange(len(x)) != np.argmin(abs(x))
        return x[keep], v[:, keep]
    monkeypatch.setattr(sla, "eigsh", without_one)
    with pytest.raises(ArithmeticError, match="the counts say"):
        counts.stretch(a, None, -0.5, 0.5)
    # A question that needs more than the known stretch is refused.
    with pytest.raises(ValueError, match="wider than the known part"):
        pb.select(got, {"mode": "nearest", "sigma": 0.45, "k": 5}, (-0.5, 0.5))
    with pytest.raises(ValueError, match="wider than the known part"):
        pb.select(got, {"mode": "interval", "lower": -0.4, "upper": 0.6}, (-0.5, 0.5))
    assert len(pb.select(got, {"mode": "nearest", "sigma": 0.0, "k": 3}, (-0.5, 0.5))) == 3


@pytest.mark.parametrize("ident", list(pb.PROBLEMS))
def test_small_versions_against_a_dense_solver(ident):
    """The code of every problem at a reduced size: its spectrum is that of its matrices."""
    p, case = pb.PROBLEMS[ident], pb.build(ident, small=True)
    named = set(re.findall(r"`(\w+)\.npz`", p.text))
    assert named == set(case.files) | set(case.absent)
    if p.target is None:
        assert case.spectrum is None
        return
    a, *b = [m.toarray() for m in case.files.values()]
    if "H_upper" in case.files:
        assert not np.tril(a, -1).any() and np.iscomplexobj(a)
        a = a + np.triu(a, 1).conj().T
    if np.iscomplexobj(case.spectrum):
        assert pb._distance(la.eigvals(a), case.spectrum) < 1e-9
        return
    assert np.array_equal(a, a.conj().T)
    if ident == "p09":
        w = np.sort(1 / la.eigvalsh(b[0], a))
        assert la.eigvalsh(b[0])[0] < 0 < la.eigvalsh(a)[0]
    else:
        w = la.eigvalsh(a, b[0] if b else None)
    # Absolute errors of a dense solver are eps ||A||; for p13 that is 100, for p12 the units differ.
    limit = {"p12": 1e-9, "p19": 1e-10}.get(ident, 1e-12)
    assert abs(w - np.sort(case.spectrum)).max() <= limit * abs(w).max()


def test_generation_is_reproducible(tmp_path):
    for out in ("a", "b"):
        pb.main([str(tmp_path / out), "p03", "p06", "p14"])
    for ident in ("p03", "p06", "p14"):
        assert (tmp_path / "a/refs" / f"{ident}.json").read_text() == (tmp_path / "b/refs" / f"{ident}.json").read_text()
        for f in (tmp_path / "a/tasks" / ident).glob("*.npz"):
            x, y = sp.load_npz(f), sp.load_npz(tmp_path / "b/tasks" / ident / f.name)
            assert (x != y).nnz == 0
    assert not (tmp_path / "a/tasks/p03/M.npz").exists() and (tmp_path / "a/tasks/p03/K.npz").exists()
    text = (tmp_path / "a/tasks/p06/task.md").read_text(encoding="utf-8")
    assert "answer.json" in text and "refs" not in text
    ref = json.loads((tmp_path / "a/refs/p06.json").read_text())
    assert len(ref["eigenvalues"]) == 6 and ref["atol"] == 0 and "绝对误差" not in text and "@" not in text
    # The absolute error that the judge accepts is the one of the text.
    pb.main([str(tmp_path / "a"), "p05"])
    text = (tmp_path / "a/tasks/p05/task.md").read_text(encoding="utf-8")
    assert json.loads((tmp_path / "a/refs/p05.json").read_text())["atol"] == 1e-8 and "绝对误差不超过 1e-08" in text


def test_questions_that_rounding_would_decide_are_refused():
    w = np.array([1.0, 2.0, 2.0, 3.0])
    assert pb.select(w, {"mode": "smallest", "k": 3}).tolist() == [1, 2, 2]
    assert pb.select(w, {"mode": "smallest", "k": 2, "whole_group": True}).tolist() == [1, 2, 2]
    assert pb.select(w, {"mode": "largest", "k": 1}).tolist() == [3]
    for target in ({"mode": "smallest", "k": 2}, {"mode": "nearest", "sigma": 2.0, "k": 3},
                   {"mode": "interval", "lower": 1.0, "upper": 2.5}):
        with pytest.raises(ValueError):
            pb.select(w, target)


def test_naive_calls_fall_into_the_traps(tmp_path):
    """Two of the traps in full size: what the plain call returns is judged as wrong."""
    pb.main([str(tmp_path), "p08", "p09"])
    for ident in ("p08", "p09"):
        a = solutions.naive(tmp_path / "tasks" / ident, ident)
        ref = json.loads((tmp_path / "refs" / f"{ident}.json").read_text())
        assert jd.judge(ref, a)["verdict"] == "wrong, claimed"
        assert jd.judge(ref, solutions.careful(tmp_path / "tasks" / ident, ident))["verdict"] == "right"
