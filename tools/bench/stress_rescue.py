#!/usr/bin/env python3
# SPDX-License-Identifier: Apache-2.0
# SPDX-FileCopyrightText: 2026 Lin Zihan and the hsolve contributors
"""The 60 residual-correction stress inputs of P33 / P34 (results/p34_measurements.md), regenerated.

Synthetic HEP / GHEP cases, real and complex, built so that the residual correction of the nearest
target meets near-multiple eigenvalues: pairs sigma + delta and sigma + 2 - delta per 2 x 2 block
(exact binary blocks or randomly coupled ones), delta = 2^-22 .. 2^-32, scaled by 2^-16 .. 2^16, the
target asking for the multiplets plus a few separated pairs. Every reference is the prescribed
spectrum (complete). The groups keep the names of the prototype scripts they come from:

  original    4  P33 (results/p33_prototype/accepted_contracts.py): n = 4096, 8 exact complex blocks
  holdout    16  P34 prepare_holdouts.py: n = 2048-6144, 4-16 pairs
  fresh      32  P34 prepare_fresh.py: n = 8192-16384, 3-24 pairs
  validation  8  P34 prepare_validation.py (made after the P34 candidate was fixed): n = 3072-9216

    python tools/bench/stress_rescue.py prepare --root DIR   # DIR/cases, DIR/refs, DIR/stress-inputs.json
    python tools/bench/stress_rescue.py verify --root DIR    # every file against the P34 record's sha256
    python tools/bench/stress_rescue.py list --root DIR      # the case names, for tools/bench/compare.py

The arithmetic is the prototype scripts' own, operation for operation, so that `verify` can hold the
files to the hashes P34 recorded (results/p34_measurements.json, input_hashes).
"""
from __future__ import annotations

import argparse
import hashlib
import json
import sys
from pathlib import Path
from typing import Any

import numpy as np
import scipy.sparse as sp

REPO = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(REPO))

from tools.gen.synthetic import (congruence_cond_bound, congruence_pair, prescribed_hermitian,  # noqa: E402
                                 target_at, write_case)

RECORD = REPO / "results/p34_measurements.json"
INPUTS_FILE = "stress-inputs.json"
# Where the record's paths put each group (the prototypes wrote one data root per group).
RECORD_ROOTS = {"original": "/tmp/os2026-p33/accepted-data", "holdout": "/tmp/os2026-p34/holdout-data",
                "fresh": "/tmp/os2026-p34/fresh-data", "validation": "/tmp/os2026-p34/validation-data"}
REF_NOTE = "Prescribed full spectrum; floating-point congruence/similarity assembly error for coupled cases."


def original_cases(root: Path) -> list[str]:
    """P33's four nonsingular original-shift inputs: 8 exact complex 2 x 2 blocks."""
    names = []
    for ix, (general, power) in enumerate([(False, -12), (False, 12), (True, -12), (True, 12)]):
        name = f'accepted-{"ghep" if general else "hep"}-{"small" if power < 0 else "large"}'
        n = 4096
        sigma = .25 if general else 0.
        delta = 2. ** -28
        scale = 2. ** power
        w = np.r_[np.tile([sigma + delta, sigma + 2 - delta], 8), sigma - np.linspace(.04, 2., (n - 16) // 2),
                  sigma + np.linspace(.05, 2.1, (n - 16) // 2)]
        bd = 2. ** ((np.arange(n) % 9) - 4) if general else np.ones(n)
        for j in range(8):
            bd[2 * j + 1] = bd[2 * j]
        a = sp.diags(w * bd, dtype=np.complex128, format='lil')
        for j in range(8):
            i = 2 * j
            mass = bd[i]
            a[i, i] = a[i + 1, i + 1] = (sigma + 1) * mass
            a[i, i + 1] = 1j * (1 - delta) * mass
            a[i + 1, i] = -1j * (1 - delta) * mass
        perm = np.random.default_rng(3340 + ix).permutation(n)
        a = a.tocsr()[perm, :][:, perm] * scale
        b = sp.diags(bd[perm] * scale, dtype=np.complex128, format='csr') if general else None
        w = w[perm] if general else w[perm] * scale
        write_case(name, a, b,
                   meta={'family': 'synthetic', 'problem': 'GHEP' if general else 'HEP',
                         'description': 'P33 nonsingular original-shift acceptance; exact binary 2x2 blocks',
                         'params': {'scale_power': power, 'delta': delta, 'permutation_seed': 3340 + ix}},
                   targets=[target_at(w, sigma, 12, 'weak null-pivot rejection, original-shift acceptance branch',
                                      cond_b=256 if general else 1)],
                   root=root, eigenvalues=w,
                   ref_note='Exact eigenvalues of binary-valued complex 2x2 blocks and diagonal remainder. '
                            'Matrix and B scaled together for GHEP.')
        names.append(name)
    return names


# The three P34 groups: one generator with the scripts' parameters. coupled(ix) None: bit 8 of ix.
P34_GROUPS: dict[str, dict[str, Any]] = {
    "holdout": dict(count=16, seed=3400, sizes=(2048, 4096, 6144), mults=(4, 8, 12, 16), always_coupled=False,
                    complex_bit=4, general_bit=2, power=lambda ix: 12 if ix & 1 else -12,
                    sigma=lambda general: .25 if general else 0., delta=lambda ix: 2. ** (-26 if ix % 2 else -30),
                    b_cond=16., extra=4, scale_sigma=False),
    "fresh": dict(count=32, seed=3500, sizes=(8192, 12288, 16384), mults=(3, 7, 15, 24), always_coupled=False,
                  complex_bit=4, general_bit=2, power=lambda ix: 16 if ix & 1 else -16,
                  sigma=lambda general: -.375 if general else .125, delta=lambda ix: 2. ** (-22 if ix < 16 else -32),
                  b_cond=64., extra=4, scale_sigma=True),
    "validation": dict(count=8, seed=3600, sizes=(3072, 7168, 9216), mults=(5, 9, 17, 25), always_coupled=True,
                       complex_bit=1, general_bit=2, power=lambda ix: 8 if ix & 4 else -8,
                       sigma=lambda general: -.2 if general else .15, delta=lambda ix: 2. ** (-28 if ix < 4 else -31),
                       b_cond=32., extra=6, scale_sigma=True),
}


def p34_cases(group: str, root: Path) -> list[str]:
    g = P34_GROUPS[group]
    names = []
    for ix in range(g["count"]):
        coupled = True if g["always_coupled"] else bool(ix & 8)
        complex_ = bool(ix & g["complex_bit"])
        general = bool(ix & g["general_bit"])
        power = g["power"](ix)
        n = g["sizes"][ix % 3]
        mult = g["mults"][ix % 4]
        sigma = g["sigma"](general)
        delta = g["delta"](ix)
        scale = 2. ** power
        neg = (n - 2 * mult) // 2
        pos = n - 2 * mult - neg
        w = np.r_[np.tile([sigma + delta, sigma + 2 - delta], mult), sigma - np.linspace(.04, 2., neg),
                  sigma + np.linspace(.05, 2.1, pos)]
        seed = g["seed"] + ix
        name = (f'{group}-{ix:02d}-{"coupled" if coupled else "blocks"}-{"complex" if complex_ else "real"}-'
                f'{"ghep" if general else "hep"}')
        if coupled:
            if general:
                a, b = congruence_pair(w, b_cond=g["b_cond"], bandwidth=2, block=4, complex_=complex_, seed=seed,
                                       grouping='random')
                cond = congruence_cond_bound(g["b_cond"])
            else:
                a = prescribed_hermitian(w, block=4, complex_=complex_, seed=seed, grouping='random')
                b = None
                cond = 1.
        else:
            bd = 2. ** ((np.arange(n) % 7) - 3) if general else np.ones(n)
            for j in range(mult):
                bd[2 * j + 1] = bd[2 * j]
            a = sp.diags(w * bd, dtype=np.complex128 if complex_ else np.float64, format='lil')
            for j in range(mult):
                i = 2 * j
                mass = bd[i]
                a[i, i] = a[i + 1, i + 1] = (sigma + 1) * mass
                z = (1j if complex_ else 1.) * (1 - delta) * mass
                a[i, i + 1] = z
                a[i + 1, i] = np.conj(z)
            perm = np.random.default_rng(seed).permutation(n)
            a = a.tocsr()[perm, :][:, perm]
            b = sp.diags(bd[perm], format='csr') if general else None
            w = w[perm]
            cond = 64. if general else 1.
        a = a * scale
        if general:
            b = b * scale
        else:
            w = w * scale
            if g["scale_sigma"]:
                sigma *= scale
        write_case(name, a, b,
                   meta={'family': 'synthetic', 'problem': 'GHEP' if general else 'HEP',
                         'description': 'P34 independent residual-rescue stress input',
                         'params': {'seed': seed, 'coupled': coupled, 'multiplicity': mult, 'delta': delta,
                                    'scale_power': power}},
                   targets=[target_at(w, sigma, mult + g["extra"], 'near multiplet plus separated additional eigenpairs',
                                      cond_b=cond)],
                   root=root, eigenvalues=w, ref_note=REF_NOTE)
        names.append(name)
    return names


def prepare(root: Path) -> dict[str, list[str]]:
    groups = {"original": original_cases(root)}
    for group in P34_GROUPS:
        groups[group] = p34_cases(group, root)
    (root / INPUTS_FILE).write_text(json.dumps(groups, indent=2) + "\n")
    return groups


def sha256(path: Path) -> str:
    h = hashlib.sha256()
    with open(path, "rb") as f:
        for chunk in iter(lambda: f.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def verify(root: Path, record: Path = RECORD) -> tuple[int, list[str]]:
    """Files compared with the record, and the differences (missing files, other hashes)."""
    hashes = json.loads(record.read_text())["input_hashes"]
    checked, diffs = 0, []
    for recorded, entry in sorted(hashes.items()):
        group = next((g for g, prefix in RECORD_ROOTS.items() if recorded.startswith(prefix + "/")), None)
        if group is None:
            continue  # the record's other inputs (the regular cases of ~/os2026/data)
        rel = recorded[len(RECORD_ROOTS[group]) + 1:]
        path = root / rel
        checked += 1
        if not path.is_file():
            diffs.append(f"missing: {rel}")
        elif path.stat().st_size != entry["size"] or sha256(path) != entry["sha256"]:
            diffs.append(f"differs: {rel} ({path.stat().st_size} bytes, record {entry['size']})")
    return checked, diffs


def main(argv: list[str] | None = None) -> int:
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("cmd", choices=("prepare", "verify", "list"))
    ap.add_argument("--root", type=Path, required=True, help="data root of the stress cases")
    ap.add_argument("--group", action="append", default=None, help="list: only these groups")
    args = ap.parse_args(argv)
    if args.cmd == "prepare":
        args.root.mkdir(parents=True, exist_ok=True)
        groups = prepare(args.root)
        print(json.dumps({g: len(v) for g, v in groups.items()}))
        return 0
    if args.cmd == "list":
        groups = json.loads((args.root / INPUTS_FILE).read_text())
        print(" ".join(n for g, names in groups.items() if not args.group or g in args.group for n in names))
        return 0
    checked, diffs = verify(args.root)
    for d in diffs:
        print(d)
    print(f"{checked - len(diffs)}/{checked} files match the P34 record")
    return 1 if diffs or checked == 0 else 0


if __name__ == "__main__":
    sys.exit(main())
