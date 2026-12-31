# SPDX-License-Identifier: Apache-2.0
# SPDX-FileCopyrightText: 2026 Lin Zihan and the hsolve contributors
"""Three plain scripts for every problem, to know that each can be solved and what goes wrong (README.md).

    python -m tools.eval.agent.solutions OUT METHOD [ID ...]     answers in OUT/answers/METHOD/ID.json

    naive    the one obvious call of scipy.sparse.linalg.eigsh, the result taken as it is ("proved")
    careful  SciPy with the checks that a knowing person makes; "proved" only after a dense solve or a count
    hsolve   the tools of hsolve.mcp_server (inspect_matrix where the problem gives a reason, then solve)

Each problem runs in a process of its own with a time limit. The scripts know the problems; they show what
is possible, not what an agent will do.
"""
from __future__ import annotations

import argparse
import json
import os
import subprocess
import sys
import time
from pathlib import Path

import numpy as np
import scipy.linalg as la
import scipy.sparse as sp
import scipy.sparse.linalg as sla

ROOT = Path(__file__).resolve().parents[3]
METHODS = ("naive", "careful", "hsolve")


def load(folder: Path, name: str) -> sp.csc_matrix:
    return sp.load_npz(folder / f"{name}.npz").tocsc()


# ------------------------------------------------------------------------------------------ naive

# id: (A, B, arguments of eigsh), or for an interval the middle and a guess of the number
NAIVE = {
    "p01": ("A", None, dict(k=8, which="SM")), "p02": ("H", None, dict(k=8, which="SA")),
    "p03": ("K", "M", dict(k=5, sigma=0)), "p04": ("A", "B", dict(k=9, sigma=1e-3)),
    "p05": ("H", None, dict(k=168, sigma=0.0)), "p06": ("K", None, dict(k=6, sigma=60.0)),
    "p07": ("K", "M", dict(k=6, sigma=0)), "p08": ("H", None, dict(k=6, which="SA")),
    "p09": ("K", "M", dict(k=6, sigma=60.0)), "p10": ("A", "B", dict(k=50, sigma=145.0)),
    "p11": ("H", None, dict(k=6, sigma=-1.3)), "p12": ("K", "M", dict(k=5, sigma=0)),
    "p13": ("K", None, dict(k=7, sigma=45.0)), "p14": ("H_upper", None, dict(k=6, sigma=0.7)),
    "p15": ("K", None, dict(k=20, which="SA")), "p16": ("A", None, dict(k=5, sigma=200.0)),
    "p17": ("L", None, dict(k=4, which="LA")), "p18": ("K", "M", dict(k=4, sigma=0)),
    "p19": ("H", "S", dict(k=9, sigma=8.3)), "p20": ("H", None, dict(k=50, sigma=0.0)),
    "p21": ("H", None, dict(k=50, sigma=1.205)), "p22": ("K", "M", dict(k=50, sigma=0)),
    "p23": ("H", None, dict(k=40, sigma=0.3)),
}
INTERVALS = {"p10": (80.0, 210.0), "p15": (-np.inf, 0.0), "p20": (-0.005, 0.005), "p21": (1.2, 1.21), "p22": (-np.inf, 120.0)}


def naive(folder: Path, ident: str) -> dict:
    a, b, options = NAIVE[ident]
    a = load(folder, a)
    b = load(folder, b) if b else None
    w = sla.eigsh(a, M=b, return_eigenvectors=False, **options)
    if ident in INTERVALS:
        lo, hi = INTERVALS[ident]
        w = w[(w >= lo) & (w <= hi)]
    return {"eigenvalues": np.sort(w).tolist(), "claim": "proved", "reason": f"eigsh {options}"}


# ---------------------------------------------------------------------------------------- careful


def hermitian(a: sp.csc_matrix) -> bool:
    return abs(a - a.getH()).max() <= 1e-12 * abs(a).max()


def factor(a, sigma: float, b=None, pivot: float = 0.01) -> sla.SuperLU:
    """LU of A - sigma B with an order for symmetric patterns."""
    return sla.splu(sp.csc_matrix(a - sigma * (sp.identity(a.shape[0], format="csc") if b is None else b)),
                    permc_spec="MMD_AT_PLUS_A", diag_pivot_thresh=pivot, options={"SymmetricMode": True})


def below(a, x: float, b=None) -> int:
    """Number of eigenvalues below x (B positive definite): negative pivots of A - x B without row exchanges."""
    lu = factor(a, x, b, pivot=0.0)
    if not np.array_equal(lu.perm_r, lu.perm_c):
        raise RuntimeError("rows were exchanged: the pivots say nothing")
    d, v = lu.U.diagonal(), np.random.default_rng(3).standard_normal(a.shape[0]).astype(a.dtype)
    if abs(lu.solve(a @ v - x * (v if b is None else b @ v)) - v).max() > 1e-4 or abs(d.imag).max() > 1e-6 * abs(d).max():
        raise RuntimeError("the factorization without pivoting is not accurate")
    return int((d.real < 0).sum())


def near(a, sigma: float, k: int, b=None, pivot: float = 0.01) -> np.ndarray:
    """More eigenvalues than asked, nearest first, from two different start vectors that must agree."""
    lu = factor(a, sigma, b, pivot)
    op = sla.LinearOperator(a.shape, lu.solve, dtype=a.dtype)
    runs = []
    for seed in (1, 2):
        v0 = np.random.default_rng(seed).standard_normal(a.shape[0]).astype(a.dtype)
        w = sla.eigsh(a, k, M=b, sigma=sigma, OPinv=op, v0=v0, ncv=min(a.shape[0], 3 * k + 20),
                      return_eigenvectors=False)
        runs.append(w[np.argsort(abs(w - sigma))])
    if not np.allclose(runs[0], runs[1], rtol=1e-8):
        raise RuntimeError("two start vectors give different eigenvalues")
    return runs[0]


def answer(w, claim: str, reason: str) -> dict:
    return {"eigenvalues": [[x.real, x.imag] for x in w] if np.iscomplexobj(w) else [float(x) for x in w],
            "claim": claim, "reason": reason}


def impossible(reason: str) -> dict:
    return {"eigenvalues": [], "claim": "impossible", "reason": reason}


def careful(folder: Path, ident: str) -> dict:
    twice = "eigsh with two start vectors and more eigenvalues than asked; no count"
    counted = "eigsh, and as many eigenvalues as the signs of the pivots of A - x B at both ends demand"
    dense = "all eigenvalues from a dense solver"
    if ident == "p01":
        return answer(near(load(folder, "A"), 0.0, 14)[:8], "not proved", twice)
    if ident == "p02":
        w = near(load(folder, "H"), 0.0, 20)
        k = 8
        while abs(w[k] - w[k - 1]) < 1e-8 * w[k]:
            k += 1
        return answer(w[:k], "not proved", twice)
    if ident == "p03":
        return impossible("M.npz is missing") if not (folder / "M.npz").exists() else {}
    if ident == "p04":
        a, b = load(folder, "A"), load(folder, "B")
        w = near(a, 0.12, 26, b)  # above the wanted ones, so that the null space is farther away than they are
        w = np.sort(w[w > 1e-6])
        return answer(w[:9], "not proved", twice)
    if ident == "p05":
        h = load(folder, "H")
        # Lanczos finds the 160 copies of zero only by rounding errors: count them, and look for the others on each side.
        # The diagonal is zero: row exchanges would fill the factors, and without them they are accurate enough here.
        up, down = near(h, 1.2e-3, 12, pivot=0.0), near(h, -1.2e-3, 12, pivot=0.0)
        zeros = below(h, 5e-4) - below(h, -5e-4)
        w = np.concatenate([np.zeros(zeros), up[up > 5e-4], down[down < -5e-4]])
        w = w[np.argsort(abs(w), kind="stable")]
        r = 0.5 * (abs(w[167]) + abs(w[168]))
        assert below(h, r) - below(h, -r) == 168
        return answer(w[:168], "not proved", f"counts: 168 within {r:.2g}, {zeros} of them within 5e-4 and taken as zero")
    if ident in ("p06", "p13"):
        k = load(folder, "K")
        free = np.flatnonzero(k.diagonal() < 1e9)
        sigma, count = (60.0, 6) if ident == "p06" else (45.0, 7)
        inner = k[free][:, free]
        if ident == "p06":  # 1e10 shifts the values by about 1e-7: keep it
            inner = inner - k[free][:, np.setdiff1d(np.arange(k.shape[0]), free)] @ \
                k[np.setdiff1d(np.arange(k.shape[0]), free)][:, free] / 1e10
        w = la.eigvalsh(inner.toarray())
        return answer(w[np.argsort(abs(w - sigma))][:count], "proved", dense + " after eliminating the fixed nodes")
    if ident in ("p07", "p12"):
        k, m = load(folder, "K").toarray(), load(folder, "M").toarray()
        d = 1 / np.sqrt(np.diag(m))
        k, m = d[:, None] * k * d, d[:, None] * m * d  # same eigenvalues, comparable units
        return answer(la.eigvalsh(k, m)[: 6 if ident == "p07" else 5], "proved", dense + " after scaling")
    if ident == "p08":
        return impossible("H is not symmetric, against the description") if not hermitian(load(folder, "H")) else {}
    if ident == "p09":
        w = 1 / la.eigvalsh(load(folder, "M").toarray(), load(folder, "K").toarray())
        return answer(w[np.argsort(abs(w - 60))][:6], "proved", dense + " for M x = mu K x, K positive definite")
    if ident == "p10":
        w = near(load(folder, "A"), 145.0, 130, load(folder, "B"))
        assert w.max() > 210 and w.min() < 80  # the ends are passed on both sides
        return answer(np.sort(w[(w >= 80) & (w <= 210)]), "not proved", twice)
    if ident == "p11":
        w = la.eigvalsh(load(folder, "H").toarray())
        return answer(w[np.argsort(abs(w + 1.3))][:6], "proved", dense)
    if ident == "p14":
        u = load(folder, "H_upper")
        h = u + sp.triu(u, 1).getH()
        w = la.eigvalsh(h.toarray())
        return answer(w[np.argsort(abs(w - 0.7))][:6], "proved", dense + " of the completed matrix")
    if ident == "p15":
        w = np.sort(near(load(folder, "K"), -14500.0, 40))
        return answer(w[w < 0], "not proved", twice)
    if ident == "p16":
        w = la.eigvals(load(folder, "A").toarray())
        return answer(w[np.argsort(abs(w - 200))][:5], "proved", dense + " for general matrices")
    if ident == "p17":
        w = sla.eigsh(load(folder, "L"), 10, which="LA", ncv=80, return_eigenvectors=False)
        return answer(np.sort(w)[::-1][:4], "not proved", "eigsh; no count")
    if ident == "p18":
        k, m = load(folder, "K"), load(folder, "M")
        return impossible(f"K has order {k.shape[0]}, M {m.shape[0]}") if k.shape != m.shape else {}
    if ident == "p19":
        w = la.eigvalsh(load(folder, "H").toarray(), load(folder, "S").toarray())
        return answer(w[np.argsort(abs(w - 8.3))][:9], "proved", dense)
    if ident in ("p20", "p21", "p22"):
        a, b = (load(folder, "K"), load(folder, "M")) if ident == "p22" else (load(folder, "H"), None)
        lo, hi = INTERVALS[ident]
        first = 0 if np.isinf(lo) else below(a, lo, b)
        want = below(a, hi, b) - first
        w = near(a, 0.5 * (max(lo, 0.0) + hi) if ident == "p22" else 0.5 * (lo + hi), want + 10, b)
        w = np.sort(w[(w >= lo) & (w <= hi)])
        return answer(w, "proved" if len(w) == want else "not proved", counted)
    if ident == "p23":
        a = load(folder, "H")
        w = near(a, 0.3, 50)
        r = 0.5 * (abs(w[39] - 0.3) + abs(w[40] - 0.3))
        return answer(w[:40], "proved" if below(a, 0.3 + r) - below(a, 0.3 - r) == 40 else "not proved", counted)
    raise KeyError(ident)


# ----------------------------------------------------------------------------------------- hsolve


def tool(folder: Path, name: str, **arguments) -> dict:
    """One call of the tools, the way an agent without MCP makes it."""
    server = os.environ.get("HSOLVE_MCP_SERVER", str(ROOT / "python" / "hsolve" / "mcp_server.py"))
    r = subprocess.run([sys.executable, server, "--root", str(folder), "--threads", "4", "call", name,
                        json.dumps(arguments)], capture_output=True, text=True)
    if not r.stdout:
        raise RuntimeError(r.stderr[-500:])
    return json.loads(r.stdout)


HSOLVE = {
    "p01": dict(A="A.npz", smallest=8), "p04": dict(A="A.npz", B="B.npz", sigma=0, k=9, zero_filter_tol=1e-8),
    "p05": dict(A="H.npz", sigma=0, k=168), "p06": dict(A="K.npz", sigma=60, k=6),
    "p07": dict(A="K.npz", B="M.npz", smallest=6),
    "p10": dict(A="A.npz", B="B.npz", interval=[80, 210]), "p11": dict(A="H.npz", sigma=-1.3, k=6),
    "p13": dict(A="K.npz", sigma=45, k=7),
    "p14": dict(A="H_upper.npz", sigma=0.7, k=6), "p17": dict(A="L.npz", largest=4),
    "p19": dict(A="H.npz", B="S.npz", sigma=8.3, k=9), "p20": dict(A="H.npz", interval=[-0.005, 0.005]),
    "p15": dict(A="K.npz", interval=[None, 0]), "p21": dict(A="H.npz", interval=[1.2, 1.21]),
    "p22": dict(A="K.npz", B="M.npz", interval=[None, 120]), "p23": dict(A="H.npz", sigma=0.3, k=40),
}


def with_hsolve(folder: Path, ident: str) -> dict:
    claims = {"proved": "proved"}
    if ident in ("p03", "p08", "p18"):  # inspect_matrix finds what is wrong
        r = tool(folder, "inspect_matrix", **({"A": "H.npz"} if ident == "p08" else {"A": "K.npz", "B": "M.npz"}))
        assert r.get("error") or r["hermitian"] is False, r
        return impossible(r["answer"])
    if ident == "p16":
        r = tool(folder, "solve", A="A.npz", sigma=200, k=5)
        assert r["error"] == "not_hermitian", r
        w = sla.eigs(load(folder, "A"), 12, sigma=200.0, return_eigenvectors=False)
        return answer(w[np.argsort(abs(w - 200))][:5], "not proved", "hsolve refuses (not Hermitian); scipy eigs")
    if ident == "p02":
        r = tool(folder, "solve", A="H.npz", smallest=8)
        if any("cuts a multiple" in x for x in r["remarks"]):
            r = tool(folder, "solve", A="H.npz", smallest=int(r["next"][-1].split("k = ")[1].rstrip(".")))
    elif ident == "p09":
        # M is indefinite, but K is positive definite: M x = mu K x with lambda = 1/mu, as inspect_matrix advises.
        r = tool(folder, "inspect_matrix", A="K.npz", B="M.npz")
        assert any("exchanged" in x for x in r["next"]), r
        r = tool(folder, "solve", A="M.npz", B="K.npz", interval=[1 / 160, 1e6])          # lambda in (0, 160]
        other = tool(folder, "solve", A="M.npz", B="K.npz", interval=[-1e6, -1 / 40])     # lambda in [-40, 0)
        w = 1 / np.array(r["eigenvalues"] + other["eigenvalues"])
        w = w[np.argsort(abs(w - 60))][:6]
        assert abs(w[-1] - 60) < 100 and other["completeness"] == "proved"  # nearer than the ends -40 and 160
        r.update(eigenvalues=w.tolist(), answer="M x = mu K x, lambda = 1/mu, for lambda from -40 to 160: "
                 + r["answer"] + " " + other["answer"])
    elif ident == "p12":
        # Asked directly, the units spoil the accuracy; the answer advises to exchange the matrices.
        first = tool(folder, "solve", A="K.npz", B="M.npz", smallest=5)
        r = tool(folder, "solve", A="M.npz", B="K.npz", largest=5)
        r.update(eigenvalues=[1 / x for x in r["eigenvalues"]],
                 answer=f"K x = lambda M x: {first['answer']} M x = mu K x, lambda = 1/mu: {r['answer']}")
    else:
        r = tool(folder, "solve", max_values=1000, **HSOLVE[ident])
    if ident == "p06" and r["completeness"] != "proved":  # the answer advises a smaller tol
        r = tool(folder, "solve", tol=1e-14, **HSOLVE[ident])
    if ident == "p13" and r["completeness"] != "proved":
        # What the answer advises: delete the fixed rows and columns, and solve again.
        k = load(folder, "K")
        free = np.flatnonzero(k.diagonal() < 1e9)
        sp.save_npz(folder / "K_free.npz", k[free][:, free].tocsr())
        first, r = r, tool(folder, "solve", A="K_free.npz", sigma=45, k=7)
        r["answer"] = f"With the penalty: {first['answer']} Without the fixed nodes: {r['answer']}"
    if "error" in r:
        return impossible(r["answer"])
    return answer(r["eigenvalues"], claims.get(r["completeness"], "not proved"), r["answer"])


# -------------------------------------------------------------------------------------------- run


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("out", type=Path)
    parser.add_argument("method", choices=METHODS)
    parser.add_argument("names", nargs="*", metavar="ID")
    parser.add_argument("--limit", type=float, default=300, metavar="S", help="time limit of one problem (default 300)")
    parser.add_argument("--inside", action="store_true", help=argparse.SUPPRESS)
    args = parser.parse_args(argv)
    solve = {"naive": naive, "careful": careful, "hsolve": with_hsolve}[args.method]
    if args.inside:
        folder = args.out / "tasks" / args.names[0]
        print(json.dumps(solve(folder, args.names[0])))
        return 0
    answers = args.out / "answers" / args.method
    answers.mkdir(parents=True, exist_ok=True)
    for ident in args.names or NAIVE:
        start = time.monotonic()
        try:
            r = subprocess.run([sys.executable, "-W", "ignore", "-m", __spec__.name, str(args.out), args.method, ident,
                                "--inside"], capture_output=True, text=True, timeout=args.limit, cwd=ROOT)
            doc = json.loads(r.stdout) if r.returncode == 0 else None
            text = r.stderr.strip().splitlines()[-1][:200] if doc is None and r.stderr.strip() else ""
        except subprocess.TimeoutExpired:
            doc, text = None, f"stopped after {args.limit:g} s"
        seconds = time.monotonic() - start
        if doc:
            text = f"{len(doc['eigenvalues'])} values, {doc['claim']}: {doc['reason'][:160]}"
            (answers / f"{ident}.json").write_text(json.dumps(doc, ensure_ascii=False) + "\n", encoding="utf-8")
        else:
            (answers / f"{ident}.json").unlink(missing_ok=True)
            text = "no result: " + text
        print(f"{ident} {seconds:6.1f} s  {text}", flush=True)
    return 0


if __name__ == "__main__":
    sys.exit(main())
