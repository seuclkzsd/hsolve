# SPDX-License-Identifier: Apache-2.0
# SPDX-FileCopyrightText: 2026 Lin Zihan and the hsolve contributors
"""Child process of the tool inspect_matrix (hsolve.agent_tools): {"A", "B", "sigma"} on stdin, one JSON
object on stdout. Needs NumPy and SciPy. A few dozen matrix-vector products, no factorization."""
from __future__ import annotations

import json
import sys
from typing import Any

HERMITIAN_TOL = 1e-10  # hsolve's default for ||M - M^H||_F / ||M||_F
DENSE = 1200           # up to this order the small eigenproblems are solved completely
STEPS, STARTS = 60, 3
EPS = 2.0 ** -53


class Refused(Exception):
    def __init__(self, code: str, message: str, *advice: str):
        super().__init__(message)
        self.answer = {"error": code, "message": message, **({"next": list(advice)} if advice else {})}


def fmt(x: float) -> str:
    return f"{x:.4g}"


def load(path: str, name: str) -> tuple[Any, dict]:
    """The matrix as full CSR, the way hsolve reads it, and what the file stores."""
    import numpy as np
    import scipy.io
    import scipy.sparse as sp
    kind, symmetry = path.rsplit(".", 1)[-1].lower(), "general"
    try:
        if kind == "npz":
            m = sp.load_npz(path)
            if hasattr(m, "check_format"):  # before anything uses the indices: a bad one is a memory fault
                m.check_format(full_check=True)
            stored = m.format
        elif kind == "npy":
            m = np.load(path, allow_pickle=False)
            stored = "dense"
        else:
            symmetry = scipy.io.mminfo(path)[5]
            m = scipy.io.mmread(path)
            stored = f"MatrixMarket {symmetry}"
        if m.ndim != 2:
            raise ValueError(f"an array with {m.ndim} dimensions is not a matrix")
        if m.dtype.kind not in "fiubc":
            raise ValueError(f"entries of type {m.dtype} are not numbers")
        shape = m.shape
        m = sp.csr_matrix(m).astype(np.complex128 if m.dtype.kind == "c" else np.float64)
        entries = m.nnz
        m.sum_duplicates()
    except MemoryError:
        raise
    except Exception as e:  # SciPy raises many types for a damaged file (zipfile, zlib, KeyError, ...)
        raise Refused("io", f"{name}: '{path}' cannot be read as a matrix: {type(e).__name__}: {e}",
                      "The file is damaged or in another format. Do not guess its content; ask for the right file.")
    info: dict = {"file": path, "shape": list(shape), "stored_entries": int(entries), "format": stored}
    if shape[0] != shape[1]:
        raise Refused("invalid_input", f"{name} is not square: {shape[0]} x {shape[1]}",
                      "An eigenproblem needs a square matrix; this is probably the wrong file.")
    if shape[0] == 0:
        raise Refused("invalid_input", f"{name} has order 0")
    if entries != m.nnz:
        info["duplicates_summed"] = int(entries - m.nnz)
    bad = int(np.count_nonzero(~np.isfinite(m.data)))
    if bad:
        raise Refused("invalid_input", f"{name} holds {bad} infinite or NaN entries", "The file is damaged.")
    zeros = int(np.count_nonzero(m.data == 0))
    m.eliminate_zeros()
    if zeros:
        info["explicit_zeros"] = zeros
    if m.dtype.kind == "c" and not np.any(m.data.imag):
        info["note"] = "stored as complex, but every entry is real"
    info["stored_triangle"] = "both"
    if symmetry != "general":
        info["stored_triangle"] = "one (declared by the file)"
    else:
        rows = np.repeat(np.arange(shape[0]), np.diff(m.indptr))
        lower, upper = bool(np.any(m.indices < rows)), bool(np.any(m.indices > rows))
        if lower != upper:
            info["stored_triangle"] = "lower" if lower else "upper"
            t = sp.csr_matrix(m)
            t.data = t.data.conj()
            t = t.T.tocsr()
            t.setdiag(0)
            m = (m + t).tocsr()
            m.eliminate_zeros()
        elif not lower:
            info["stored_triangle"] = "diagonal matrix"
    info["nonzeros"] = int(m.nnz)
    return m, info


def describe(m: Any, info: dict) -> None:
    """Hermitian defect, diagonal and magnitudes; fills ``info``."""
    import numpy as np
    n = m.shape[0]
    top = float(np.abs(m.data).max()) if m.nnz else 0.0
    info["scalars"] = "complex" if m.dtype.kind == "c" else "real"
    if top:
        s = m / top  # squares must not underflow
        norm = float(np.sqrt((np.abs(s.data) ** 2).sum()))
        info["hermitian_defect"] = float(np.sqrt((np.abs((s - s.getH()).data) ** 2).sum())) / norm
        if m.dtype.kind == "c":
            info["symmetric_defect"] = float(np.sqrt((np.abs((s - s.T).data) ** 2).sum())) / norm
    else:
        info["hermitian_defect"] = 0.0
    d = m.diagonal().real
    info["diagonal"] = {"positive": int((d > 0).sum()), "negative": int((d < 0).sum()), "zero": int((d == 0).sum())}
    rows = abs(m).max(axis=1).toarray().ravel()
    info["zero_rows"] = int((rows == 0).sum())
    if m.nnz:
        low = float(np.abs(m.data).min())
        middle = float(np.median(rows[rows > 0]))
        info["magnitude"] = {"smallest": low, "median_of_row_maxima": middle, "largest": top}
        info["rows_above_1e6_median"] = int((rows > 1e6 * middle).sum())


def gershgorin(m: Any) -> tuple[float, float]:
    import numpy as np
    d = m.diagonal().real
    r = np.asarray(abs(m).sum(axis=1)).ravel() - np.abs(m.diagonal())
    slack = 8 * EPS * m.shape[0] ** 0.5 * float((np.abs(d) + r).max())
    return float((d - r).min()) - slack, float((d + r).max()) + slack


def ritz(m: Any) -> tuple[Any, Any, bool]:
    """(values, weights, complete): Lanczos from random vectors with full reorthogonalization; the weight of a
    value estimates the share of the eigenvalues near it. For small orders all eigenvalues, complete = True."""
    import numpy as np
    n = m.shape[0]
    if n <= DENSE:
        w = np.linalg.eigvalsh(m.toarray())
        return w, np.full(n, 1.0 / n), True
    rng = np.random.default_rng(1)
    steps = int(max(10, min(STEPS, 1.5e9 / (16 * n))))
    values, weights = [], []
    for _ in range(STARTS):
        v = rng.standard_normal(n) + (1j * rng.standard_normal(n) if m.dtype.kind == "c" else 0)
        q = np.empty((steps, n), dtype=v.dtype)
        a, b = [], []
        v /= np.linalg.norm(v)
        for j in range(steps):
            q[j] = v
            w = m @ v
            a.append(float(np.vdot(v, w).real))
            for _ in range(2):
                w -= (q[: j + 1].conj() @ w) @ q[: j + 1]
            beta = float(np.linalg.norm(w))
            if beta <= 1e-13 * max(1e-300, max(map(abs, a)) + max(b, default=0.0)) or j == steps - 1:
                break
            b.append(beta)
            v = w / beta
        t, s = np.linalg.eigh(np.diag(a) + np.diag(b[: len(a) - 1], 1) + np.diag(b[: len(a) - 1], -1))
        values.append(t)
        weights.append(s[0] ** 2 / STARTS)
    return np.concatenate(values), np.concatenate(weights), False


def scaled(m: Any) -> Any:
    """D M D with D = (row maximum)^-1/2: the signs of the eigenvalues and the null space stay the same."""
    import numpy as np
    import scipy.sparse as sp
    r = abs(m).max(axis=1).toarray().ravel()
    d = sp.diags(1.0 / np.sqrt(np.where(r > 0, r, 1.0)))
    return sp.csr_matrix(d @ m @ d)


def definiteness(b: Any, info: dict) -> tuple[str, str]:
    """("yes" | "looks" | "no" | "ill", sentence)."""
    n, d = b.shape[0], info["diagonal"]
    if info["zero_rows"]:
        return "no", f"B is singular: {info['zero_rows']} rows are zero."
    if d["negative"] or d["zero"]:
        return "no", (f"B is not positive definite: {d['negative']} diagonal entries are negative and {d['zero']} are "
                      "zero.")
    s = scaled(b)
    if gershgorin(s)[0] > 0:
        return "yes", "B is positive definite (its rows are diagonally dominant)."
    w, _, complete = ritz(s)
    low, high = float(w.min()), float(abs(w).max())
    how = "all eigenvalues of the scaled B were computed" if complete else "an estimate from a few random vectors"
    if low < -1e-12 * n ** 0.5 * high:
        return "no", f"B is not positive definite: x^H B x < 0 for a vector that was found ({how})."
    if low < 1e-10 * high:
        return "ill", (f"B is singular or very ill-conditioned (smallest eigenvalue about {fmt(low / high)} of the largest, "
                       f"after scaling; {how}). hsolve will probably treat it as indefinite.")
    info["condition_after_scaling"] = float(f"{high / low:.2g}")
    return "looks", (f"B looks positive definite: smallest eigenvalue about {fmt(low / high)} of the largest after scaling; "
                     f"{how}. hsolve checks this again.")


def share(w: Any, weights: Any, complete: bool, n: int) -> tuple[int, int]:
    """Estimated numbers of (nearly) zero and of negative eigenvalues."""
    top = float(abs(w).max()) or 1.0
    near = abs(w) <= (1e-12 * n ** 0.5 if complete else 1e-4) * top
    return round(n * float(weights[near].sum())), round(n * float(weights[(w < 0) & ~near].sum()))


def inspect(request: dict) -> dict:
    a, ia = load(request["A"], "A")
    describe(a, ia)
    n = a.shape[0]
    b = ib = None
    if request.get("B"):
        b, ib = load(request["B"], "B")
        if b.shape != a.shape:
            raise Refused("invalid_input", f"A has order {n}, B has order {b.shape[0]}: they do not belong together",
                          "One of the two is probably the wrong file.")
        describe(b, ib)
    findings, hints = [], []
    answer = {"answer": "", "A": ia, **({"B": ib} if ib else {}), "findings": findings, "next": hints}

    broken = [(name, i) for name, i in (("A", ia), ("B", ib)) if i and i["hermitian_defect"] > HERMITIAN_TOL]
    for name, i in broken:
        findings.append(f"{name} is NOT Hermitian: ||{name} - {name}^H|| / ||{name}|| = {fmt(i['hermitian_defect'])}.")
        if i.get("symmetric_defect", 1.0) <= HERMITIAN_TOL:
            findings.append(f"{name} is complex symmetric ({name} = {name}^T): typical for losses or absorbing layers.")
        elif i["hermitian_defect"] < 1e-3:
            findings.append(f"The defect of {name} is small: probably an error of the assembly, or numbers rounded in a "
                            "text file. Averaging with the conjugate transpose changes eigenvalues by up to half the "
                            f"norm of the difference (about {fmt(i['hermitian_defect'])} relative to the largest).")
    if broken:
        answer["hermitian"] = False
        answer["answer"] = " and ".join(name for name, _ in broken) + (" is" if len(broken) == 1 else " are") + \
            " not Hermitian: hsolve will refuse this problem."
        hints.append("Use a solver for non-Hermitian problems (scipy.sparse.linalg.eigs with sigma); its result carries no "
                     "proof of completeness. Do not symmetrize without knowing why the matrix is not Hermitian.")
        return answer
    answer["hermitian"] = True

    for name, i in (("A", ia), ("B", ib)):
        if not i:
            continue
        if i["stored_triangle"] in ("lower", "upper"):
            findings.append(f"{name} stores only its {i['stored_triangle']} triangle. hsolve adds the other one as its "
                            "conjugate, as was done here; whether that is meant cannot be seen from the file. SciPy "
                            "does not add it: complete the matrix yourself before calling eigsh.")
        if i["hermitian_defect"] > 0:
            findings.append(f"{name} is Hermitian up to a relative defect of {fmt(i['hermitian_defect'])}; hsolve uses the "
                            "Hermitian part.")
        if i.get("rows_above_1e6_median"):
            m = i["magnitude"]
            findings.append(f"{i['rows_above_1e6_median']} rows of {name} hold entries more than 1e6 times the median "
                            f"(up to {fmt(m['largest'])}; median {fmt(m['median_of_row_maxima'])}): penalty terms or very "
                            "different units.")
            if name == "A":
                hints.append("Penalty terms limit the accuracy: when they are above about 1e11 times the wanted "
                             "eigenvalues, these tools call no answer for 'the k nearest' proved. Better delete the rows "
                             "and columns of the fixed unknowns.")

    kind = "none"
    if ib:
        kind, sentence = definiteness(b, ib)
        findings.append(sentence)
        answer["B_positive_definite"] = {"yes": True, "looks": "probably", "no": False, "ill": "unclear"}[kind]

    # ---- Spectrum: outer bounds hold for all eigenvalues, inner ones are values that the range contains.
    outer = inner = None
    if ib is None:
        outer = gershgorin(a)
        w = ritz(a)[0]
        inner = (float(w.min()), float(w.max()))
    elif kind in ("yes", "looks"):
        q = a.diagonal().real / b.diagonal().real
        inner = (float(q.min()), float(q.max()))
        lo, hi = gershgorin(b)
        if lo > 0:
            ga = gershgorin(a)
            outer = (min(ga[0] / lo, ga[0] / hi), max(ga[1] / lo, ga[1] / hi))
    spectrum: dict = {}
    if outer:
        spectrum["all_eigenvalues_lie_in"] = list(outer)
    if inner:
        spectrum["smallest_eigenvalue_at_most"], spectrum["largest_eigenvalue_at_least"] = inner
    w, weights, complete = ritz(scaled(a))
    zero, negative = share(w, weights, complete, n)
    if kind not in ("no", "ill"):
        spectrum["negative_eigenvalues"] = negative
        spectrum["zero_or_tiny_eigenvalues"] = zero
        spectrum["counts_are"] = "computed from a dense matrix" if complete else \
            "statistical estimates (some percent of the order), not proofs; 'tiny' is relative to the largest"
    if spectrum:
        answer["spectrum"] = spectrum
    null = zero >= max(5, 0.02 * n)
    if null:
        findings.append(f"A has a large null space: about {zero} of {n} eigenvalues are zero or tiny"
                        + (" (computed)" if complete else " (estimate)") + ". Typical for curl-curl operators.")
        hints.append("The zero eigenvalues are usually not physical. To leave them out set zero_filter_tol (for example "
                     "1e-8) and take sigma near the wanted nonzero eigenvalues; 'smallest' and sigma = 0 without the filter "
                     "return only zeros."
                     + (f" 1e-8 leaves out all |lambda| up to about {fmt(1e-8 * max(map(abs, inner)))}." if inner else ""))
        if ia.get("rows_above_1e6_median"):
            hints.append("zero_filter_tol is relative to the largest eigenvalue: with penalty terms it would leave out wanted "
                         "eigenvalues too. Remove the penalized unknowns first.")
    sigma = request.get("sigma")
    if sigma is not None and outer and not outer[0] <= sigma <= outer[1]:
        findings.append(f"sigma = {fmt(sigma)} lies outside the range of all eigenvalues [{fmt(outer[0])}, "
                        f"{fmt(outer[1])}]: check the units.")
    elif sigma is not None and inner and not inner[0] <= sigma <= inner[1]:
        findings.append(f"sigma = {fmt(sigma)} lies outside [{fmt(inner[0])}, {fmt(inner[1])}]. Eigenvalues are known to "
                        "reach that far; whether they reach sigma is not known. Check the units.")

    proof = kind in ("none", "yes", "looks")
    answer["completeness_can_be_proved"] = {"none": True, "yes": True, "looks": "probably"}.get(kind, False)
    if proof:
        hints.append("Targets: sigma and k (nearest), interval (all in a range, number unknown), smallest or largest.")
        if ib and ib.get("condition_after_scaling", 0.0) > 1e8:
            hints.append("B is ill-conditioned. If hsolve takes it for indefinite (target smallest or largest), set config "
                         "{\"problem\": \"generalized_definite\"}; hsolve still has to prove a bound of B.")
        if not outer:
            hints.append("No bound below (above) all eigenvalues is known here: smallest_eigenvalue_at_most is not one. For all "
                         "eigenvalues up to X use interval [null, X], for all from X on [X, null].")
    else:
        hints.append("With this B only sigma and k is possible, and hsolve cannot prove that no eigenvalue is missing. "
                     "Say so in the result; compare several sigma.")
        if definiteness(a, ia)[0] in ("yes", "looks"):
            findings.append("A looks positive definite.")
            hints.append("Because A looks positive definite, the exchanged problem B x = mu A x (call solve with the two files "
                         "exchanged) is one that hsolve can prove. lambda = 1/mu: all lambda in [LO, HI], both of one sign, "
                         "are the mu in [1/HI, 1/LO].")
    what = f"{'complex Hermitian' if ia['scalars'] == 'complex' else 'real symmetric'} problem of order {n}"
    answer["answer"] = f"A {what}{', A x = lambda B x' if ib else ''}. " + (
        "hsolve can solve it and check that no eigenvalue is missing." if proof else
        "hsolve can look for eigenvalues near a sigma, but cannot prove that none is missing, because B is not (clearly) "
        "positive definite.")
    return answer


def main() -> int:
    request = json.load(sys.stdin)
    try:
        import warnings
        warnings.simplefilter("ignore")
        try:
            import numpy  # noqa: F401
            import scipy.sparse  # noqa: F401
        except ImportError as e:
            raise Refused("no_scipy", f"{sys.executable}: {e}")
        answer = inspect(request)
    except Refused as e:
        answer = e.answer
    except MemoryError:
        answer = {"error": "out_of_memory_budget", "message": "not enough memory to look at this matrix"}
    json.dump(answer, sys.stdout)
    return 0


if __name__ == "__main__":
    sys.exit(main())
