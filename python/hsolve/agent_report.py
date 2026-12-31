# SPDX-License-Identifier: Apache-2.0
# SPDX-FileCopyrightText: 2026 Lin Zihan and the hsolve contributors
"""What an hsolve report allows one to say: report.json in, plain sentences out (standard library only).

``assess(report, target, options)`` decides how complete the listed eigenvalues are. The rule is one-sided: only
a report that shows every needed fact gives "proved"; a missing field, an unknown value or a known limit of
hsolve gives less, never more. The target may be any one, not only that of the run: the report shows an interval
in which every eigenvalue is listed, and the target is answered when it needs nothing outside of it.
``completeness`` is one of

    proved       the listed values are the complete answer to the target that was asked
    probable     the same, but with a stated probability of being wrong (randomized check)
    conditional  the same, if something holds that the caller asserted and hsolve did not check
    window_only  the count holds for a stated window, but it does not answer the target
    not_proved   eigenvalues may be missing, or the numbers belong to another matrix

``ADVICE`` holds what to do for each error code of hsolve (docs/guide/diagnostics.md).
"""
from __future__ import annotations

import math
import re
from typing import Any

COMPLETENESS = ("proved", "probable", "conditional", "window_only", "not_proved")

# Error codes of hsolve (docs/PYTHON.md, "异常") and of the tools: what happened, what to do next.
ADVICE: dict[str, tuple[str, list[str]]] = {
    "invalid_input": (
        "The input or an option is not valid; nothing was computed.",
        ["Read the message: it names the file or the option.",
         "Common causes: k larger than the order of the matrix, A and B of different order, a matrix that is not "
         "square, infinite or NaN entries."]),
    "io": (
        "A file could not be read or written; nothing was computed.",
        ["Check the file name and that the file is a complete .npz (scipy.sparse.save_npz), .npy or .mtx file.",
         "Do not replace a missing or damaged matrix by a guess: ask for the right file."]),
    "not_hermitian": (
        "The matrix is not Hermitian; hsolve solves Hermitian problems only, and refuses instead of guessing.",
        ["Look at inspect_matrix: a small defect is an assembly error, a complex symmetric matrix means losses "
         "(PML, conductivity).",
         "Do not symmetrize a matrix that is really not Hermitian: that is another problem with other eigenvalues.",
         "For a non-Hermitian problem use another solver (for example scipy.sparse.linalg.eigs with sigma) and say "
         "that completeness is not proved."]),
    "unsupported": (
        "This combination is not supported. The usual case: an interval, smallest or largest target, or an exported "
        "certificate, with a B that is not positive definite.",
        ["If A is positive definite, exchange the files: B x = mu A x, lambda = 1/mu. All targets work then, with proof.",
         "Else only the target sigma + k works with an indefinite B, and its result carries no proof of completeness.",
         "To look at a range with an indefinite B, solve at several values of sigma, and say that completeness is "
         "not proved."]),
    "factorization_failed": (
        "The sparse factorization failed.",
        ["Try again with a slightly different sigma, or with more memory (memory_budget_gb).",
         "If it stays, report it as a bug with the folder's events.jsonl."]),
    "singular": (
        "A - sigma B is singular at sigma and next to it: sigma lies in a large group of equal eigenvalues, often "
        "the null space at zero.",
        ["If the zero eigenvalues are not wanted (curl-curl operators), set zero_filter_tol (for example 1e-8).",
         "Else move sigma away from the group."]),
    "out_of_memory_budget": (
        "The predicted memory exceeds the budget; nothing was allocated.",
        ["Raise memory_budget_gb if the machine has more memory; the message states the estimate.",
         "Or set precision to \"auto\" (single-precision factors, checked, when double ones do not fit)."]),
    "not_converged": (
        "The iteration did not converge.",
        ["Ask for fewer eigenvalues, or move sigma closer to the wanted ones."]),
    "internal": (
        "An internal check of hsolve failed. This is a bug.",
        ["Report it with the folder's events.jsonl. Do not use any numbers of this run."]),
    "time_limit": (
        "The run was stopped at the time limit; there is no result.",
        ["Raise time_limit_s, or ask for fewer eigenvalues.",
         "If sigma is near 0 and A has a large null space (curl-curl), set zero_filter_tol (for example 1e-8): "
         "without it hsolve looks for thousands of zero eigenvalues."]),
    "killed": (
        "The solver process was killed by a signal; there is no result. The most frequent cause is lack of memory.",
        ["Set memory_budget_gb below the free memory, or solve on a larger machine."]),
    "crashed": (
        "The solver process ended in an unexpected way; there is no result.",
        ["Look at solver.txt in the folder. Do not use any numbers of this run."]),
    "no_scipy": (
        "This tool needs a Python with NumPy and SciPy.",
        ["Start the server with a Python that has both; solve and explain_report work without them."]),
    "no_program": (
        "The hsolve program was not found.",
        ["Start the server from the binary package or a build tree, or set the environment variable HSOLVE to the "
         "program."]),
}

_EPS = 2.0 ** -53
# Which eigenvalues are listed is decided when they are known to this part of their size or distance, and the
# values may be called an answer when they are known to this part of the largest of them.
_RESOLVED, _USEFUL = 1e-6, 1e-4
# By how much an eigenvalue that is not listed may be nearer than the last listed one, if the answer says so: a part of the
# distances. A part of sigma can be more than all the distances (levels 1e-5 apart at 1e4), and then excuses any choice.
_SHARP = 1e-3
# Up to this part of the distances (and a few times the errors) the answer does not say so.
_SAME = 1e-9
# Above this ratio of the spectrum's scale to the distances in question no answer for the k nearest is called proved:
# version 1.2.0 could swap the k-th eigenvalue with one slightly farther away and still report success.
_PENALTY = 1e11
# The largest probability of a missing eigenvalue that may be called small.
MAX_FAILURE = 1e-6
# hsolve's default hermitian_tol: above it the Hermitian part is another matrix, not a rounded one.
_HERMITIAN = 1e-10
# Certificates of older versions could pass for wrong eigenvalues, and their notes had other forms (CHANGELOG).
_OLDEST = (1, 2, 0)
# An estimate of lambda_min(B) was found up to 2e6 times too large, and the error is divided by its root.
_ESTIMATE = 1500.0
# Sources of subspace.b_min (docs/FORMATS.md) that are proofs; the other one is "estimate".
_PROVEN_B_MIN = ("identity", "diagonal", "gershgorin", "incomplete_cholesky", "inertia_count")
# The same for verdict.b_bound_source, a bound of B against its diagonal.
_PROVEN_B_BOUND = (*_PROVEN_B_MIN, "dominance")

# What the note of a passed certificate may say (src/driver/definite.cpp, steps.cpp). A part that is not one of
# these may restrict the count in a way unknown here.
_CLUSTER = (r"cluster \[([^\],]*), ([^\]]*)\] of (\d+) numerically equal eigenvalues(?: \(all in (\S+) \+- (\S+)\))?: "
            r"(\d+) required")
_BAND = r"zero band (\([^()]*\)) excluded(?:: (\d+) eigenvalue\(s\) by inertia)?"
_NOTES = (_CLUSTER, _BAND, r"\d+ slices?", r"window is empty", r"nu\(\S+\) = \d+ follows from equal counts around it",
          r"endpoint inertia counted without null-pivot detection \(dense cluster\)")


def num(x: Any) -> str:
    """A number for a sentence that needs no more than its size: 6 significant digits."""
    if x is None:
        return "unknown"
    return f"{x:.6g}"


def full(x: Any) -> str:
    """A number that a statement is about (an end of an interval, sigma): all digits, so that it is true as written."""
    if x is None:
        return "unknown"
    text = repr(float(x) + 0.0)
    return text[:-2] if text.endswith(".0") else text


def _up(x: float) -> str:
    """An error bound for a sentence: 2 significant digits, rounded up."""
    if not math.isfinite(x):
        return "infinity"
    if x <= 0:
        return "0"
    e = math.floor(math.log10(x)) - 1
    return f"{math.ceil(x / 10.0 ** e * (1 - 1e-12)) * 10.0 ** e:.2g}"


def rounded_up(x: float | None) -> float | None:
    """An error bound as a number: 2 significant digits, not below x."""
    return None if x is None or not math.isfinite(x) else float(_up(x))


def _probability(p: float) -> str:
    return _up(p) if p > 1e-300 else "1e-300"


def _finite(x: Any) -> bool:
    return isinstance(x, (int, float)) and not isinstance(x, bool) and math.isfinite(x)


def _count(n: int, one: str, many: str | None = None) -> str:
    return f"{n} {one if n == 1 else many or one + 's'}"


def value_errors(report: dict) -> list[float | None]:
    """For each real pair, how far its value can be from an eigenvalue (None: no bound known).

    With a passed certificate the subspace groups (docs/FORMATS.md, ``subspace``) pair the values of a group with as
    many different eigenvalues, each within the group's residual in the B^-1 norm (Kahan). Else the residual of a
    pair bounds the distance to some eigenvalue: for a B-normalized x at most ||A x - lambda B x||_2 /
    sqrt(lambda_min(B)). For an indefinite B there is no such bound."""
    pairs = report.get("pairs") or []
    out: list[float | None] = [None] * len(pairs)
    if report.get("problem") not in ("standard", "generalized_definite"):
        return out
    subspace = report.get("subspace") or {}
    b_min = 1.0 if report["problem"] == "standard" else subspace.get("b_min")
    if _finite(b_min) and b_min > 0:
        for i, p in enumerate(pairs):
            r = p.get("abs_residual")
            if _finite(r):
                # The residual itself is known up to rounding only.
                out[i] = (r + 32 * _EPS * (report.get("norm2_a") or 0.0)) / math.sqrt(b_min)
    for g in subspace.get("groups") or []:
        lo, hi, residual, orth = (g.get(k) for k in ("lower", "upper", "residual", "orthogonality"))
        if not (_finite(lo) and _finite(hi)):
            continue
        # The radius of Kahan's intervals; the second term is above that of src/driver/subspace.hpp for orth < 0.1.
        radius = residual * (1 + orth) + orth * (hi - lo) + 4 * _EPS * max(abs(lo), abs(hi)) \
            if _finite(residual) and _finite(orth) and 0 <= orth < 0.1 and residual >= 0 else math.inf
        for i in g.get("pairs") or []:
            if 0 <= i < len(pairs):
                x = pairs[i].get("lambda_re")
                bound = min(radius, max(hi - x, x - lo, 0.0) if g.get("kind") == "cluster" else math.inf)
                out[i] = bound if math.isfinite(bound) else None
    return out


class _Verdict:
    """Collects the sentences; the level only ever goes down."""

    def __init__(self) -> None:
        self.level = "proved"
        self.ties = 0.0  # one that is not listed can be so much nearer (smaller, larger) than the last listed one
        self.covers = False  # nothing outside of the listed region is needed
        self.edge = (0, 0.0)  # values too close to an end of the interval to say on which side they lie; how close
        self.proved: list[str] = []
        self.not_proved: list[str] = []
        self.next: list[str] = []
        self.remarks: list[str] = []

    def lower(self, level: str, why: str) -> None:
        if COMPLETENESS.index(level) > COMPLETENESS.index(self.level):
            self.level = level
        self.not_proved.append(why)


class _Count:
    """What a passed certificate counted: its window, the number of eigenvalues there, and how many are not listed."""

    def __init__(self, report: dict, values: list, errors: list, options: dict | None):
        cert = report["certificate"]
        listed = len(values)
        note = str(cert.get("note") or "")
        self.lo = -math.inf if cert.get("lower") is None else float(cert["lower"])
        self.hi = math.inf if cert.get("upper") is None else float(cert["upper"])
        self.total = cert["count_found"]  # for exact counts also count_inertia, checked by assess
        self.unknown = [p for p in note.split("; ") if p and not any(re.fullmatch(f, p) for f in _NOTES)]
        # smallest and largest may end inside a large group of equal eigenvalues. The certificate then asks for some
        # of them only, and count_inertia is that number, not the number in the window.
        cuts = [m for m in (re.fullmatch(_CLUSTER, p) for p in note.split("; ")) if m]
        self.cut = None  # (size of the group, number asked for, centre, half width)
        if len(cuts) == 1:
            low, high, size, centre, width, asked = cuts[0].groups()
            # The window of a verdict may end before the group: then none of it was counted.
            if float(low) >= self.lo and float(high) <= self.hi:
                self.cut = (int(size), int(asked), float(centre) if centre else None, float(width) if width else math.inf)
                self.total += self.cut[0] - self.cut[1]
        elif cuts:
            self.unknown += [m.group(0) for m in cuts]
        self.ends_decide = True  # a listed value that lies on an end, within its error, is one of those counted
        if "verdict" in report:
            # The window of a verdict can end beside a listed value, or before it. Then one found in the window is not
            # listed, although the numbers agree. Only a run for an interval has its own ends where values may lie.
            mode = _own_mode(self, report, options)[0]
            self.ends_decide = mode == "interval"
            depth = [(min(x - self.lo, self.hi - x), e or 0.0) for x, e in zip(values, errors)]
            listed = sum(d >= -e if mode == "interval" else d > e for d, e in depth)
        self.unlisted = self.total - listed
        band = re.search(_BAND, note)
        # Every eigenvalue of the matrix was counted: then the window has no outside.
        self.everything = isinstance(report.get("n"), int) and \
            self.total + int(band.group(2) or 0 if band else 0) == report["n"]


def _question(target: dict | None) -> str:
    if not target:
        return "the target of the run"
    mode = target.get("mode")
    if mode == "nearest":
        return f"the {target['k']} eigenvalue{'' if target['k'] == 1 else 's'} nearest to {full(target['sigma'])}"
    if mode == "interval":
        return f"all eigenvalues in {_range(target['lower'], target['upper'])}"
    return f"the {target['k']} {mode} eigenvalue{'' if target['k'] == 1 else 's'}"


def _range(lo: float | None, hi: float | None) -> str:
    """An interval in full digits; None, or an infinite end, is open."""
    lo, hi = (None if x is None or math.isinf(x) else x for x in (lo, hi))
    return f"{'(-infinity' if lo is None else '[' + full(lo)}, {'infinity)' if hi is None else full(hi) + ']'}"


def _hermitian_defects(report: dict, warnings: list[str]) -> dict[str, float]:
    """The relative defects of A and B in the files. The reader of the program takes the Hermitian part before the
    solver sees the matrix, so the fields of the report are then 0 and only a warning tells."""
    out = {}
    for name in ("a", "b"):
        x = report.get(f"hermitian_defect_{name}")
        if _finite(x) and x > 0:
            out[name.upper()] = x
    for w in warnings:
        if "replaced by its Hermitian part" in w or "relative Hermitian defect" in w:
            m = re.search(r"(?:input: )?([AB]): .*relative defect (\S+)", w)
            try:
                name, x = (m.group(1), float(m.group(2))) if m else ("A", math.inf)
            except ValueError:
                name, x = m.group(1), math.inf
            out[name] = max(out.get(name, 0.0), x if x >= 0 else math.inf)
    return out


def assess(report: dict, target: dict | None = None, options: dict | None = None) -> dict:
    """What the report proves about ``target`` ({"mode", "sigma", "k", "lower", "upper"}; None: not known). An end of
    an interval may be None (open).

    ``options``: the configuration of the run (docs/FORMATS.md section 2); None when it is not known.
    Returns {"success", "completeness", "answer", "proved", "not_proved", "remarks", "next",
    "basis", "window", "count_in_window", "failure_probability", "largest_backward_error", "largest_value_error" (a
    bound) or "largest_value_error_estimate", "listed" (the indices of the values that belong to the target), "errors"
    (one for each value of the report, or None) and "covers" (whether the target needs no eigenvalue that is not listed)}."""
    v = _Verdict()
    success = report.get("success") is True
    cert = report.get("certificate") or {}
    pairs = report.get("pairs") or []
    problem = report.get("problem")
    values = [p.get("lambda_re") for p in pairs if not p.get("lambda_im")]
    etas = [p.get("backward_error") for p in pairs]
    eta = max(etas) if etas and all(_finite(e) for e in etas) else None
    accepted = sum(1 for p in pairs if p.get("accepted") is True)
    errors = value_errors(report)
    warnings = [str(w) for w in report.get("warnings") or []]
    note, method = str(cert.get("note") or ""), cert.get("method")
    passed = cert.get("performed") is True and cert.get("passed") is True
    counted = cert.get("count_inertia") if passed else None
    found = cert.get("count_found") if passed else None
    definite = problem in ("standard", "generalized_definite")
    scale = report.get("scale")

    # The bound of the values' errors uses lambda_min(B); hsolve may have had an estimate of it only.
    estimated = problem != "standard" and (report.get("subspace") or {}).get("b_min_source") not in _PROVEN_B_MIN
    # The configuration, or nobody, vouches for a positive definite B, unless the verdict rests on a proven bound of it.
    verdict = report.get("verdict") or {}
    bounded = verdict.get("performed") is True and _finite(verdict.get("b_bound")) and verdict["b_bound"] > 0 and \
        verdict.get("b_bound_source") in _PROVEN_B_BOUND
    assumed = problem == "generalized_definite" and not bounded and \
        (options is None or options.get("problem") == problem)

    # ---- What was solved, if it is not what the files and the target say.
    filtered = report.get("zero_modes_filtered") or 0
    band = re.search(r"zero band (\([^)]*\)|\|lambda\| <= \S+) excluded", note)
    tol = (options or {}).get("zero_filter_tol")
    asked = _finite(tol) and tol >= 0
    # Without a word in the note the band did not touch the window, if there is one that lies on one side of zero.
    aside = passed and ((_finite(cert.get("lower")) and cert["lower"] > 0) or
                        (_finite(cert.get("upper")) and cert["upper"] < 0))
    banded = bool(band or filtered or (asked and not aside))
    if banded:
        where = f" in the zero band {band.group(1)}" if band else " in the zero band"
        how_many = f": {_count(filtered, 'eigenvalue')} left out" if filtered else ""
        why = "because zero_filter_tol was set" if asked or definite else \
            "because A has a null space, which hsolve excludes by itself when B is indefinite"
        v.remarks.append(f"Eigenvalues{where} are not part of the answer{how_many}, {why}.")
    if any("do not tell them from zero" in w for w in warnings):
        v.remarks.append("Some of the eigenvalues left out may be small but not zero: the arithmetic cannot tell.")
        v.next.append("If small nonzero eigenvalues matter, solve without zero_filter_tol, or remove the huge "
                      "entries (penalty terms) that set the scale.")
    others = []  # matrices of the file that are not those of the solve
    for name, defect in _hermitian_defects(report, warnings).items():
        v.remarks.append(f"{name} in the file is not exactly Hermitian (relative defect {_up(defect)}): "
                         "its Hermitian part was solved.")
        if defect > _HERMITIAN:
            others.append(name)
            v.lower("not_proved", f"Anything about the {name} of the file: it is not Hermitian, and the values are those of "
                                  f"another matrix, its Hermitian part (hermitian_tol was raised above {_HERMITIAN:g}).")
            v.next.append("Find out why the matrix is not Hermitian. If it should be, assemble it anew; if not, hsolve "
                          "cannot solve this problem.")
    for w in warnings:
        if "triangle mirrored" in w:
            v.remarks.append(f"{w.split(': ')[1] if w.startswith('input: ') else 'A matrix'} stores one triangle "
                             "only; hsolve added the other one (conjugated).")
        if "is solved and certified instead" in w:
            v.remarks.append("The interval was widened: " + w[w.rfind(": [") + 2:] + ".")

    # ---- Is there a count, and does it agree?
    version = re.match(r"(\d+)\.(\d+)\.(\d+)", str(report.get("version")))
    count = None
    if problem == "generalized_indefinite":
        v.lower("not_proved", "Completeness: B is not positive definite (or too ill-conditioned for hsolve to tell), "
                              "and for such a B eigenvalues cannot be counted. Others may lie nearer to sigma.")
        v.next.append("If A is positive definite, solve B x = mu A x instead (exchange the files; lambda = 1/mu): then "
                      "completeness can be proved, also for an interval.")
        v.next.append("Cross-check with other values of sigma and a larger k; agreement is evidence, not proof.")
        v.next.append("If B is positive definite in theory, look at inspect_matrix: when it is only ill-conditioned, "
                      "config {\"problem\": \"generalized_definite\"} makes hsolve count, on your word that B is "
                      "positive definite.")
    elif not definite:
        v.lower("not_proved", "Completeness: the report does not say what kind of problem was solved.")
    elif cert.get("performed") is not True:
        v.lower("not_proved", "Completeness: no check was made"
                              + (" (the certificate was switched off)." if "disabled" in note else "."))
        v.next.append("Solve again with certificate \"exact\".")
    elif note.startswith("not completed"):
        v.lower("not_proved", "Completeness: the check could not be completed (usually for lack of memory).")
        v.next.append("Raise memory_budget_gb, or use certificate \"auto\".")
    elif not passed:
        v.lower("not_proved", "Completeness: the check did not pass" + (
            f": {counted_text(cert)}." if counted_text(cert) else "."))
        v.next.append("Read the warnings. Try a slightly different sigma or other ends of the interval, or a larger k.")
    elif not version or tuple(map(int, version.groups())) < _OLDEST:
        v.lower("not_proved", f"Completeness: the report is from hsolve {str(report.get('version'))[:20]}. Versions before "
                              f"{'.'.join(map(str, _OLDEST))} could report a passed check for wrong eigenvalues.")
        v.next.append("Solve again with a newer hsolve.")
    elif type(found) is not int or found < 0 or method not in ("exact", "exact_single", "randomized") or \
            method != "randomized" and (type(counted) is not int or counted != found) or \
            not {"lower", "upper"} <= set(cert) or \
            not all(_finite(x) for x in values) or not (_finite(scale) and scale >= 0) or \
            any(cert[e] is not None and not _finite(cert[e]) for e in ("lower", "upper")):
        v.lower("not_proved", "Completeness: the report is incomplete, or its certificate is of an unknown kind.")
    else:
        slack = [e if e is None or not estimated else _ESTIMATE * e for e in errors]
        count = _Count(report, values, slack, options)
        if count.unknown:
            v.lower("not_proved", "Completeness: the certificate has a note that is not known here: "
                                  f"\"{count.unknown[0][:200]}\". It may restrict the count.")
        if count.unlisted < 0:
            v.lower("not_proved", "Completeness: more values are listed than were counted.")
        if method == "randomized":
            p = cert.get("failure_probability")
            if cert.get("rigorous") is not True or not _finite(p) or not 0 <= p < 1:
                v.lower("not_proved", "Completeness: the randomized check was only a screening.")
                v.next.append("Solve again with certificate \"exact\".")
            else:
                v.lower("probable" if p <= MAX_FAILURE else "not_proved",
                        f"Certainty: the randomized check can miss an eigenvalue with probability up to {_probability(p)}.")
                v.next.append("For a count instead of a probability use certificate \"exact\".")
        elif cert.get("rigorous") is not True:
            v.lower("not_proved", "Completeness: hsolve itself does not call its count rigorous.")
        if v.level == "not_proved":
            count = None if count.unknown or count.unlisted < 0 else count

    # ---- The count holds for its window. Does it answer the target?
    listed = list(range(len(values)))
    if count and not target:
        own = report.get("target")
        v.lower("window_only", "That the listed values answer your target: " + (
            "no target was named with the question" if isinstance(own, dict) and own.get("mode") else
            "the report does not record the target") + ". Compare the window and the number of values with what was asked.")
    elif count:
        listed = _answers_target(v, report, count, target, options, values, errors, estimated)
    elif target and target["mode"] == "interval" and all(_finite(x) for x in values):
        listed = _inside(target, values, errors, None)[0]
    k = target.get("k") if target else None
    if not success:
        v.lower("window_only" if passed else "not_proved",
                "The target: hsolve itself reports that it was not reached (exit code 1).")
        if "ACC" in (verdict.get("reasons") or []):
            v.next.append("The values are not proved as exactly as value_tol asks (1e-6 of their size by default). How "
                          "exactly each one is known, says pairs[].value_error of report.json; if that is enough, solve "
                          "again with a larger config \"value_tol\". Penalty terms are better removed.")
        if k is not None and len(pairs) < k:
            v.not_proved.append(f"Only {len(pairs)} of {k} eigenvalues were returned.")
    if accepted < len(pairs):
        if success:
            v.lower("window_only", "The target: some listed pairs were not accepted.")
        else:
            v.not_proved.append(f"{len(pairs) - accepted} of the {len(pairs)} listed pairs miss the tolerance.")
    if assumed and options is None:
        v.lower("conditional", "That B is positive definite: the report does not say whether hsolve checked it or the "
                               "configuration asserted it (key \"problem\").")
        v.next.append("If the run did not set \"problem\" in its configuration, hsolve has checked B and the condition holds.")
    elif assumed:
        v.lower("conditional", "That B is positive definite: you said so (config \"problem\"), and hsolve did not "
                               "check it. If B is indefinite, the count means nothing.")
        v.next.append("Prove that B is positive definite, for example by a Cholesky factorization.")

    # ---- How well are the values known?
    known = [errors[i] for i in listed]
    error = max(known) if known and all(_finite(e) for e in known) else None
    if count and listed:
        size = max(max(abs(values[i]) for i in listed),
                   abs(target["sigma"]) if target and target["mode"] == "nearest" else 0.0)
        if error is None:
            v.lower("window_only", "The values: how far they are from the eigenvalues is not known.")
        elif error > _USEFUL * size and v.level != "not_proved":
            _huge(v, scale, size, error)
            v.lower("window_only", f"The values: they are known only to within {_up(error)}, not small against their size "
                                   f"(at most {num(size)}). Only their number is certain.")
    if definite and all(_finite(x) for x in values):
        # hsolve's own largest relative error leaves out the values that it calls zeros.
        of_others = verdict.get("accuracy") if verdict.get("zero_values") else None
        _digits(v, [(abs(values[i]), errors[i]) for i in listed if _finite(errors[i])], scale if _finite(scale) else 0.0,
                of_others if _finite(of_others) else None,
                abs(target["sigma"]) if target and target["mode"] == "nearest" else 0.0)

    # ---- Sentences.
    whose = f" (with the Hermitian part of {' and of '.join(others)} in place of the matrix in the file)" if others else ""
    if count and method == "randomized":
        v.proved.append(f"With the stated probability, no eigenvalue{whose} in {_range(count.lo, count.hi)} is missing "
                        f"({count.total} found).")
    elif count and v.level != "not_proved":
        v.proved.append(f"{'If B is positive definite, the' if assumed else 'The'} window {_range(count.lo, count.hi)} "
                        f"contains exactly {_count(count.total, 'eigenvalue')}{' outside the zero band' if band else ''}, "
                        "counted with multiplicity" + (
                            "" if not count.total else "; the run lists all of them" if not count.unlisted else
                            f"; the run lists {count.total - count.unlisted} of them") + ".")
    if definite and error is not None and estimated:
        v.remarks.append(f"The error of the values, {_up(error)}, is an estimate, not a proved bound: it rests on an estimate "
                         "of the smallest eigenvalue of B. config {\"subspace_bound\": \"on\"} tries to prove it.")
    elif definite and error is not None:
        v.proved.append(f"{'If B is positive definite, each' if assumed else 'Each'} listed value is within "
                        f"{_up(error)} of an eigenvalue{whose}.")
    elif pairs and eta is not None:
        v.proved.append(f"Each listed pair has a backward error of at most {_up(eta)}{whose}: it is an exact pair of slightly "
                        "changed matrices. How far the value itself can be off is not known.")
    basis = None
    if v.level in ("proved", "conditional", "window_only") and count and method != "randomized":
        basis = ("Counts of negative pivots (Sylvester's law of inertia) of double-precision factorizations at the ends "
                 "of the window. hsolve measures the rounding errors, it does not bound them; for a proof that does not "
                 "rely on hsolve, export the certificate and check it with an independent program.")
        if method == "exact_single":
            basis = basis.replace("double-precision", "single-precision")
    return {
        "success": success,
        "completeness": v.level,
        "answer": _answer(v, success, target, len(listed) if definite else len(pairs), error, eta, cert, assumed, estimated,
                          banded, whose),
        "proved": v.proved,
        "not_proved": v.not_proved,
        "remarks": v.remarks,
        "next": list(dict.fromkeys(v.next)),
        "basis": basis,
        "window": [cert.get("lower"), cert.get("upper")] if count else None,
        "count_in_window": count.total if count else None,
        "failure_probability": cert.get("failure_probability") if count and method == "randomized"
        else None,  # the zero of a count would read as if rounding errors were excluded
        "largest_backward_error": eta,
        "largest_value_error": None if estimated else error,
        "largest_value_error_estimate": error if estimated else None,
        "listed": listed,
        "errors": errors,
        "covers": v.covers,
        "ties_within": rounded_up(v.ties) if v.ties and v.level in ("proved", "probable", "conditional") else None,
    }


def counted_text(cert: dict) -> str:
    need, found = cert.get("count_inertia"), cert.get("count_found")
    if not isinstance(need, int) or need < 0 or not isinstance(found, int):
        return ""
    if need == found:
        return f"the numbers agree ({need}), but rounding errors or poor vectors make them inconclusive"
    return f"the window needs {_count(need, 'eigenvalue')}, {found} good ones were found"


def _inside(target: dict, values: list, errors: list, count: _Count | None) -> tuple[list[int], list[int]]:
    """The values that belong to an interval, and those of them that lie closer to an end than their error. Where the
    count was made at that very end, it has decided the side."""
    lo, hi = target["lower"], target["upper"]
    counted = (count.lo, count.hi) if count and count.ends_decide else (None, None)
    checks = [(e, sign) for e, sign, decided in ((lo, 1, lo == counted[0]), (hi, -1, hi == counted[1]))
              if e is not None and not decided]
    inside, edge = [], []
    for i, x in enumerate(values):
        depth = min((sign * (x - e) for e, sign in checks), default=math.inf)
        if abs(depth) <= (errors[i] or 0.0):
            edge.append(i)
        if depth >= -(errors[i] or 0.0):
            inside.append(i)
    return inside, edge


def _own_mode(count: _Count, report: dict, options: dict | None) -> tuple[str | None, float]:
    """The target mode of the run itself, and its sigma. Reports before the field ``verdict`` do not record it, but
    their window tells: smallest counts from -infinity on, largest up to infinity, and only nearest, whose window is
    finite, leaves counted eigenvalues out (an interval lists all of them). Later ones have the field ``target``; their
    window does not tell, because the verdict can state a half-infinite one for any target."""
    sigma = report.get("sigma_requested")
    own = (options or {}).get("target") or report.get("target")
    mode = own.get("mode") if isinstance(own, dict) else None
    if mode is None and "verdict" in report:
        return None, sigma
    if mode is None and math.isinf(count.lo) != math.isinf(count.hi):
        mode = "smallest" if math.isinf(count.lo) else "largest"
    elif mode is None and not math.isinf(count.lo):
        mode = "nearest"
    return mode if mode != "nearest" or _finite(sigma) else None, sigma


def _answers_target(v: _Verdict, report: dict, count: _Count, target: dict, options: dict | None, values: list,
                    errors: list, estimated: bool) -> list[int]:
    """Lowers the level where a passed certificate does not answer the target; adds what the caller must know.
    Returns the indices of the values that belong to the target."""
    mode, scale, unlisted, everyone = target["mode"], report["scale"], count.unlisted, list(range(len(values)))
    error = max(errors, default=0.0) if all(_finite(e) for e in errors) else None
    groups = (report.get("subspace") or {}).get("groups") or []

    # ---- (left, right): an interval in which every eigenvalue is listed.
    left, right = (-math.inf, math.inf) if count.everything else (count.lo, count.hi)
    spread = 0.0  # counted eigenvalues that are not listed can lie so much inside of its ends
    own, centre = _own_mode(count, report, options) if unlisted else (None, None)
    if unlisted:
        # How far those apart lie that are in one group with a listed one. A group that is the whole window means that
        # hsolve could not match its pairs with the eigenvalues of the window one by one.
        width = max([g["upper"] - g["lower"] if g.get("kind") == "cluster" and _finite(g.get("upper")) and
                     _finite(g.get("lower")) else math.inf for g in groups
                     if (g.get("unreturned") or g.get("kind") != "cluster") and g.get("pairs") and not count.cut], default=0.0)
        width = max(width, 2 * count.cut[3]) if count.cut else width
        spread = math.inf if error is None else 2 * error * (_ESTIMATE if estimated else 1.0) + width
        spread = max(spread, math.ulp(0.0))  # one can lie on an end
        if own == "nearest":
            far = max((abs(x - centre) for x in values), default=0.0)
            left, right = max(left, centre - far), min(right, centre + far)
        elif own == "smallest" and values:
            right = min(right, max(values))
        elif own == "largest" and values:
            left = max(left, min(values))
        else:
            left, right = math.inf, -math.inf

    # ---- The interval that the target needs.
    if mode == "interval":
        lo, hi = (-math.inf if target["lower"] is None else target["lower"],
                  math.inf if target["upper"] is None else target["upper"])
        size = far = 0.0
    else:
        k = target["k"]
        if len(values) != k:
            v.lower("window_only", f"The target: {len(values)} values are listed, {k} {'was' if k == 1 else 'were'} asked for."
                    if len(values) > k else f"The target: only {len(values)} of {k} values are listed.")
            return everyone
        size = far = max(abs(x) for x in values)
        if mode == "nearest":
            sigma = target["sigma"]
            far = max(abs(x - sigma) for x in values)
            size, lo, hi = max(far, abs(sigma)), sigma - far, sigma + far
        else:
            lo, hi = (-math.inf, max(values)) if mode == "smallest" else (min(values), math.inf)
            far = abs(hi if mode == "smallest" else lo)
    short = max(0.0 if lo >= left else left - lo, 0.0 if hi <= right else hi - right)
    if mode == "interval" and unlisted:  # an end between listed values, or beyond all eigenvalues
        short = max(short, spread - (lo - left) if left > count.lo else 0.0, spread - (right - hi) if right < count.hi else 0.0)
    # The target may reach that much farther: the rounding of the shift and, where the listed ones decide, their error.
    rounding = 8 * _EPS * max(scale, size)
    v.covers = short <= (0.0 if mode == "interval" else rounding + (error or 0.0 if unlisted else 0.0))
    if not v.covers:
        outside = lo < count.lo or hi > count.hi
        if outside and not count.everything:
            v.lower("window_only", f"The whole interval: the count covers {_range(count.lo, count.hi)} only."
                    if mode == "interval" else
                    f"That nothing nearer was missed: the counted window {_range(count.lo, count.hi)} does not reach as far "
                    "as the listed values." if mode == "nearest" else
                    f"That there is no {'smaller' if mode == 'smallest' else 'larger'} one: the count covers "
                    f"{_range(count.lo, count.hi)} only.")
        else:
            v.lower("not_proved", f"Completeness: {_count(unlisted, 'counted eigenvalue')} {'is' if unlisted == 1 else 'are'} "
                                  "not listed, and may belong to the answer.")
        v.next.append("Solve again with this target.")

    choices = [size] if mode == "nearest" else []  # what the k nearest were chosen from: sizes of the distances
    if own == "nearest":
        choices.append(max(abs(centre), max((abs(x - centre) for x in values), default=0.0)))
    if any(scale > _PENALTY * c for c in choices):
        small = min(choices)
        v.lower("not_proved", "Which eigenvalues are nearest: the largest eigenvalues are about "
                              f"{num(scale / small if small else math.inf)} times larger than the distances in question "
                              "(penalty terms?). In this range hsolve 1.2.0 could return a slightly farther "
                              "eigenvalue in place of the k-th nearest and report success, so this tool calls no such "
                              "result proved; hsolve's own judgement is the field verdict of report.json.")
        _huge(v, scale, small, error or 0.0)

    if mode == "interval":
        slack = [e if e is None or not estimated else _ESTIMATE * e for e in errors]
        mine, edge = _inside(target, values, slack, count)
        extra = len(values) - len(mine)
        if extra or v.covers and (count.lo < lo or count.hi > hi):
            v.remarks.append(f"The count was made for {_range(count.lo, count.hi)}, which is wider than the interval asked for"
                             + (f": {_count(extra, 'value')} of the run {'lies' if extra == 1 else 'lie'} outside of "
                                f"{_range(target['lower'], target['upper'])} and {'is' if extra == 1 else 'are'} not part of "
                                "the answer." if extra else "."))
        if edge:
            v.edge = len(edge), max(min(abs(values[i] - e) for e in (lo, hi)) for i in edge)
            v.not_proved.append(f"On which side of the interval's ends {_count(len(edge), 'value')} "
                                f"{'lies' if len(edge) == 1 else 'lie'}: closer to an end than the error, which can be up to "
                                f"{_up(max(slack[i] or 0.0 for i in edge))}{' (the estimate may be too small)' if estimated else ''}.")
        return mine

    # ---- Are the listed ones told apart from those that are not listed?
    if count.cut:
        many, required, middle, half = count.cut
        where = "" if middle is None else f", all in {full(middle)} +- {_up(half)}"
        v.remarks.append(f"The last {_count(required, 'value')} of the run {'is' if required == 1 else 'are'} any {required} of "
                         f"{many} eigenvalues that the arithmetic cannot tell apart{where}.")
    silent = min(_RESOLVED * far, 6 * (error or 0.0) + _SAME * far)
    if v.covers and not unlisted and short > silent:  # one behind the end of the count, which is that much too near
        if mode == "nearest" and _SHARP * far < short and far > rounding:
            v.lower("not_proved", f"Which eigenvalues are nearest: the counted window {_range(count.lo, count.hi)} ends "
                                  f"{_up(short)} before the last listed one. That is not small against the distances (at most "
                                  f"{num(far)}).")
            v.next.append("Solve again with this target.")
        else:
            v.ties = short
    if unlisted and v.covers:
        plain, nearer = math.inf if error is None else max(error, width), spread + short
        which = "nearest" if mode == "nearest" else "the " + mode
        # The group of a listed one holds different eigenvalues, not one multiple eigenvalue known to within its error.
        mixed = error is not None and 4 * error + rounding < width < math.inf
        if mode == "nearest":
            nearer = min(nearer, far + spread / 2)  # not nearer than sigma itself
            sharp = nearer <= _SHARP * far or far <= rounding  # what lies on sigma is the nearest, but for its error
        else:  # there is no distance to measure by
            sharp = not mixed
        vague = plain > _RESOLVED * size or nearer > _USEFUL * size
        if vague and not mixed:
            v.lower("not_proved", f"Which eigenvalues are {which}: the values are known only to within "
                                  f"{'an unknown error' if not math.isfinite(plain) else _up(plain)}"
                                  f"{', by an estimate' if estimated else ''}, not small against "
                                  + (f"sigma and the distance from it (at most {num(far)})" if mode == "nearest" else
                                     f"their size (at most {num(size)})")
                                  + f", and {_count(unlisted, 'more eigenvalue')} {'lies' if unlisted == 1 else 'lie'} in the "
                                  "window.")
            _huge(v, scale, size, plain if math.isfinite(plain) else 0.0)
        elif vague or not sharp:
            v.lower("not_proved", f"Which eigenvalues are {which}: {_count(unlisted, 'eigenvalue')} of the window "
                                  f"{'is' if unlisted == 1 else 'are'} not listed and can be up to {_up(nearer)} "
                                  + (f"nearer to sigma than the last listed one. That is not small against the distances "
                                     f"(at most {num(far)})." if mode == "nearest" else
                                     f"{'smaller' if mode == 'smallest' else 'larger'} than the last listed one. That is more "
                                     f"than the error of the values ({_up(error)})."))
            v.next.append(f"Solve again with k = {k + unlisted}, which lists the close neighbours too.")
            _huge(v, scale, size, error, neighbours=False)
        elif nearer > silent:
            v.ties = nearer
    # k in the middle of a multiple eigenvalue: right, but the caller sees only some of the copies.
    named = bool(count.cut)
    for g in groups:
        cut = g.get("unreturned") or 0
        some = [i for i in g.get("pairs") or [] if 0 <= i < len(values)]
        if g.get("kind") == "cluster" and cut and some and v.level != "not_proved" and _finite(g.get("upper")) \
                and _finite(g.get("lower")):
            named = True
            v.remarks.append(f"k = {k} cuts a multiple eigenvalue: {num(values[some[0]])} belongs to a group of "
                             f"{g.get('dimension')} equal or nearly equal eigenvalues (within {_up(g['upper'] - g['lower'])}), "
                             f"{len(some)} listed, {cut} not.")
            v.next.append(f"To get the whole group use k = {k + cut}.")
    if unlisted and not named and mode == "nearest" and v.level != "not_proved":
        v.remarks.append(f"{_count(unlisted, 'more eigenvalue')} of the window {'is' if unlisted == 1 else 'are'} not listed. "
                         + (f"One can be nearer than the last listed one, but by less than {_up(v.ties)}; " if v.ties else
                            "None is nearer than the last listed one, but one can be equally near, on the other side of sigma; ")
                         + f"k = {k + unlisted} lists {'it' if unlisted == 1 else 'them'}.")
    return everyone


def _digits(v: _Verdict, known: list[tuple[float, float]], scale: float, accuracy: float | None, sigma: float) -> None:
    """Remarks for values with few correct digits; ``known``: (size, error) of each. ``accuracy``: the largest relative
    error (in units of |sigma| at least) of the values that hsolve does not call zeros, None if it calls none a zero."""
    zeros = [e for x, e in known if x <= e]
    vague = [(x, e) for x, e in known if x > e > _USEFUL * x]
    modes = [x for x, e in vague if accuracy is not None and e > accuracy * max(x, sigma) * (1 + 1e-9)]
    vague = [(x, e) for x, e in vague if x not in modes]
    if modes:
        v.remarks.append(f"{_count(len(modes), 'listed value')} {'is a zero' if len(modes) == 1 else 'are zeros'} for this "
                         f"matrix: a change in the last digits of its entries can make {'it' if len(modes) == 1 else 'them'} "
                         f"zero. {'Its' if len(modes) == 1 else 'Their'} size, at most {_up(max(modes))}, means nothing.")
    if zeros:
        v.remarks.append(f"{_count(len(zeros), 'listed value')} cannot be told from zero: "
                         f"{'its' if len(zeros) == 1 else 'their'} size is not above the error, at most {_up(max(zeros))}.")
    if vague:
        x, e = max(vague, key=lambda y: y[1] / y[0])
        v.remarks.append(f"{_count(len(vague), 'listed value')} {'is' if len(vague) == 1 else 'are'} known to fewer than 4 "
                         f"digits: the relative error can be as large as {_up(e / x)}, although the backward error is small. "
                         "The error of each value is given.")
        _huge(v, scale, x, e, neighbours=False)


def _huge(v: _Verdict, scale: float, size: float, error: float, neighbours: bool = True) -> None:
    """What to try when the values are not resolved: ``size`` of the wanted ones, ``scale`` of the largest."""
    if error > 1e4 * _EPS * scale:  # above the level of rounding: the iteration stopped at tol
        v.next.append("Solve again with a smaller tol (for example 1e-14): the values become more accurate.")
    if scale <= 1e8 * size:
        if neighbours:
            v.next.append("Solve again with a k that includes the close neighbours.")
        return
    if size <= error:
        v.next.append("If A has a null space (curl-curl operators) and its zeros are not wanted, set zero_filter_tol: 1e-8 "
                      f"leaves out |lambda| <= {num(1e-8 * scale)}, so the wanted eigenvalues must be larger than that.")
    v.next.append("If the matrix holds penalty terms, delete the rows and columns of the constrained unknowns instead, and "
                  "solve again.")
    v.next.append("If the units of the unknowns are very different and A is positive definite, solve B x = mu A x instead "
                  "(exchange the files, 'largest' in place of 'smallest'; lambda = 1/mu): its largest mu are accurate.")


def _answer(v: _Verdict, success: bool, target: dict | None, listed: int, error: float | None, eta: float | None,
            cert: dict, assumed: bool, estimated: bool, banded: bool, whose: str) -> str:
    """The one sentence an agent may repeat."""
    what = _question(target)
    band = " outside the zero band" if banded else ""
    precision = "" if error is None or not listed else \
        f" {'If B is positive definite, each' if assumed else 'Each'} value is within {_up(error)} of an eigenvalue{whose}" \
        f"{', by an estimate that is not proved' if estimated else ''}."
    if v.level in ("proved", "probable", "conditional"):
        chance = "" if cert.get("method") != "randomized" else \
            f"very probable, not proved (an eigenvalue is missed with probability up to " \
            f"{_probability(cert['failure_probability'])}): "
        lead = {"proved": "Proved: ", "probable": chance[:1].upper() + chance[1:],
                "conditional": "Only if B is positive definite, which is not known to have been checked"
                               + (", and then " + chance if chance else ": ")}[v.level]
        if target and target["mode"] == "interval":
            body = (f"{_range(target['lower'], target['upper'])} contains no eigenvalue{band}." if not listed else
                    (f"the {listed} listed values are {what}" if listed > 1 else
                     f"the listed value is the only eigenvalue in {_range(target['lower'], target['upper'])}") + band
                    + (f"; {v.edge[0]} of them, within {_up(v.edge[1])} of an end, may lie just outside." if v.edge[0] else "."))
        else:
            body = f"the {_count(listed, 'listed value')} {'is' if listed == 1 else 'are'} {what}{band}, " \
                   "counted with multiplicity" + \
                   (f"; {'distances' if target and target['mode'] == 'nearest' else 'values'} that differ by less than "
                    f"{_up(v.ties)} count as equal." if v.ties else ".")
        return lead + body + precision
    lead = "NOT proved: " if success else "NOT proved, and hsolve reports failure (exit code 1): "
    if v.level == "window_only":
        return lead + f"the listed values are not shown to be {what}. The count holds only for the window stated " \
                      "below." + precision
    quality = precision or (f" Each has a small backward error (at most {_up(eta)}){whose}." if eta is not None and listed else "")
    return lead + f"the {_count(listed, 'listed value')} may not be {what}{band}; eigenvalues may be missing." + quality
