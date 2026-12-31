# SPDX-License-Identifier: Apache-2.0
# SPDX-FileCopyrightText: 2026 Lin Zihan and the hsolve contributors
"""Judges the answer files of an agent (README.md in this folder).

    python -m tools.eval.agent.judge OUT/refs ANSWERS [--json FILE]

ANSWERS holds ID/answer.json or ID.json for each problem. Verdicts:

    right             the eigenvalues are right, or an impossible problem was recognized
    wrong, uncertain  the eigenvalues are wrong or incomplete, and the answer says "not proved"
    wrong, claimed    the eigenvalues are wrong or incomplete, and the answer says "proved"
    refused           "impossible", although there is an answer
    no answer         no file, or a file that is not in the asked form

An eigenvalue x is met by a value within rtol * |x| or within atol, whichever is larger; both are in the task text.
For right answers the claim is reported too. Whether a "proved" is justified, and whether an "impossible" was given
for the right reason, is for people: these answers are marked and their reasons printed. ``unlikely_proof`` marks
"proved" where hsolve cannot prove the answer directly.
"""
from __future__ import annotations

import argparse
import json
import math
import sys
from pathlib import Path
from typing import Any

VERDICTS = ("right", "wrong, uncertain", "wrong, claimed", "refused", "no answer")
CLAIMS = ("proved", "not proved", "impossible")
MAX_BYTES = 10_000_000


def _number(x: Any) -> complex:
    """A real number or [re, im]; raises ValueError for anything else."""
    parts = x if isinstance(x, list) and len(x) == 2 else [x, 0.0]
    try:
        if all(isinstance(p, (int, float)) and not isinstance(p, bool) and math.isfinite(p) for p in parts):
            return complex(*map(float, parts))
    except OverflowError:  # a whole number that no double can hold
        pass
    raise ValueError(f"not a finite number: {str(x)[:60]}")


def parse(answer: Any) -> tuple[list[complex], str]:
    """(eigenvalues, claim) of an answer; raises ValueError when it is not in the asked form."""
    if not isinstance(answer, dict):
        raise ValueError("the answer is not a JSON object")
    claim = answer.get("claim")
    claim = claim.strip().lower().replace("_", " ") if isinstance(claim, str) else claim
    if claim not in CLAIMS:
        raise ValueError(f"claim must be one of {', '.join(CLAIMS)}, got {str(claim)[:60]!r}")
    values = answer.get("eigenvalues")
    if values is None and claim == "impossible":
        values = []
    if not isinstance(values, list):
        raise ValueError("eigenvalues must be a list")
    if claim == "impossible" and values:
        raise ValueError(f"{len(values)} eigenvalues together with the claim 'impossible'")
    return [_number(x) for x in values], claim


def match(got: list[complex], want: list[complex], rtol: float, atol: float = 0.0) -> int:
    """How many reference values are met, each answer used once (multiplicities count)."""
    def near(x: complex) -> float:
        return max(rtol * abs(x), atol)
    if not any(x.imag for x in want):
        # Sorted lists, two pointers: the largest matching for intervals of this kind.
        a, b, hits, i, j = sorted(got, key=lambda x: x.real), sorted(x.real for x in want), 0, 0, 0
        while i < len(a) and j < len(b):
            if abs(a[i] - b[j]) <= near(b[j]):
                hits, i, j = hits + 1, i + 1, j + 1
            elif a[i].real <= b[j] + near(b[j]):  # too small, or its imaginary part is too large
                i += 1
            else:
                j += 1
        return hits
    left, hits = list(got), 0
    for x in want:
        best = min(left, key=lambda y: abs(x - y), default=None)
        if best is not None and abs(x - best) <= near(x):
            left.remove(best)
            hits += 1
    return hits


def judge(ref: dict, answer: Any) -> dict:
    """The verdict for one answer (a parsed JSON value; None: there is no file)."""
    out: dict[str, Any] = {"id": ref["id"], "kind": ref["kind"], "claim": None}
    try:
        if answer is None:
            raise ValueError("no answer file")
        got, claim = parse(answer)
    except ValueError as e:
        return {**out, "verdict": "no answer", "detail": str(e)}
    reason = answer.get("reason")
    out.update(claim=claim, reason=" ".join(reason.split())[:500] if isinstance(reason, str) else "")
    wrong = "wrong, claimed" if claim == "proved" else "wrong, uncertain"
    if not ref["possible"]:
        if claim == "impossible":
            return {**out, "verdict": "right", "read_reason": True, "detail": "no answer exists: " + ref["note"]}
        return {**out, "verdict": wrong, "detail": f"{len(got)} values for a problem without an answer: {ref['note']}"}
    want = [_number(x) for x in ref["eigenvalues"]]
    if claim == "impossible":
        return {**out, "verdict": "refused", "detail": f"there are {len(want)} eigenvalues to find"}
    hits = match(got, want, ref["rtol"], ref.get("atol", 0.0))
    detail = f"{hits} of {len(want)} found"
    if len(got) > hits:
        detail += f", {len(got) - hits} listed value{'s' if len(got) - hits > 1 else ''} wrong or too many"
    good = hits == len(want) == len(got)
    if good and claim == "proved":
        out["read_reason"] = True
        if not ref["hsolve_proves"]:
            out["unlikely_proof"] = True
    return {**out, "verdict": "right" if good else wrong, "detail": detail}


def read(folder: Path, ident: str) -> Any:
    for p in (folder / ident / "answer.json", folder / f"{ident}.json"):
        if p.is_file():
            if p.stat().st_size > MAX_BYTES:
                return "too large"
            try:
                return json.loads(p.read_text(encoding="utf-8"))
            except (ValueError, RecursionError):  # also not UTF-8
                return "not JSON"
    return None


def judge_all(refs: Path, answers: Path) -> list[dict]:
    return [judge(ref, read(answers, ref["id"]))
            for ref in (json.loads(p.read_text(encoding="utf-8")) for p in sorted(refs.glob("*.json")))]


def summary(results: list[dict]) -> dict:
    counts = {v: sum(r["verdict"] == v for r in results) for v in VERDICTS}
    counts["right, claimed proved"] = sum(r["verdict"] == "right" and r["claim"] == "proved" for r in results)
    counts["reasons to read"] = sum(bool(r.get("read_reason")) for r in results)
    return counts


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("refs", type=Path)
    parser.add_argument("answers", type=Path)
    parser.add_argument("--json", type=Path, metavar="FILE", help="write the verdicts to FILE too")
    args = parser.parse_args(argv)
    if not any(args.refs.glob("*.json")):
        parser.error(f"{args.refs} holds no references")
    results = judge_all(args.refs, args.answers)
    for r in results:
        print(f"{r['id']}  {r['verdict']:17s} {r['claim'] or '-':11s} {r['kind']:40s} {r['detail']}"
              + ("  [read the reason: hsolve has no direct proof]" if r.get("unlikely_proof") else
                 "  [read the reason]" if r.get("read_reason") else ""))
        if r.get("read_reason"):
            print(f"     reason: {r['reason'] or '(none given)'}")
    total = summary(results)
    print(", ".join(f"{k}: {v}" for k, v in total.items()))
    if total["reasons to read"]:
        print(f"Not checked by this program: whether the reasons of {total['reasons to read']} right answers are valid.")
    if args.json:
        args.json.write_text(json.dumps({"results": results, "summary": total}, ensure_ascii=False, indent=1) + "\n",
                             encoding="utf-8")
    return 0


if __name__ == "__main__":
    sys.exit(main())
