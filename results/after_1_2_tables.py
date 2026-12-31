#!/usr/bin/env python3
# SPDX-License-Identifier: Apache-2.0
# SPDX-FileCopyrightText: 2026 Lin Zihan and the hsolve contributors
"""Print the tables of results/verdict.md and results/sweep.md from their JSON files.

    python results/after_1_2_tables.py verdict | sweep
"""
from __future__ import annotations

import json
import math
import sys
from pathlib import Path
from statistics import median

HERE = Path(__file__).resolve().parent


def geometric_mean(v: list[float]) -> float:
    return math.exp(sum(map(math.log, v)) / len(v))


def verdict() -> None:
    runs = json.loads((HERE / "verdict_timing.json").read_text())["runs"]
    old, new = "1.2.0", "2c2c6bd"
    print("| 测例 | n | 1.2.0 (s) | 现在 (s) | 比 | 分解次数 | 特征值之差 |\n|---|---:|---:|---:|---:|---|---:|")
    ratios, sums, worst = [], [0.0, 0.0], []
    for case in dict.fromkeys(r["case"] for r in runs):
        of = {v: [r for r in runs if r["case"] == case and r["version"] == v] for v in (old, new)}
        t = [median(r["total_s"] for r in of[v]) for v in (old, new)]
        f = [sorted({r["factorizations"] for r in of[v]}) for v in (old, new)]
        a, b = (sorted(next(r["eigenvalues"] for r in of[v] if "eigenvalues" in r)) for v in (old, new))
        assert len(a) == len(b)
        worst.append(max(abs(x - y) for x, y in zip(a, b)) / max(map(abs, a)))
        ratios.append(t[1] / t[0])
        sums = [s + x for s, x in zip(sums, t)]
        counts = " → ".join("/".join(map(str, x)) for x in f) if f[0] != f[1] else "/".join(map(str, f[0]))
        print(f"| {case} | {of[old][0]['n']} | {t[0]:.3f} | {t[1]:.3f} | {ratios[-1]:.3f} | {counts} | {worst[-1]:.1e} |")
    print(f"\n{len(ratios)} 个测例，{len(runs)} 次运行，成功 {sum(r['success'] for r in runs)} 次；时间比的几何平均 "
          f"{geometric_mean(ratios):.4f}，中位数 {median(ratios):.4f}，最大 {max(ratios):.3f}，最小 {min(ratios):.3f}；"
          f"合计 {sums[0]:.2f} → {sums[1]:.2f} s；特征值之差至多 {max(worst):.1e}")


def sweep() -> None:
    runs = json.loads((HERE / "sweep.json").read_text())["runs"]
    fields = ("problem", "points", "cores", "variant", "processes", "threads")
    print("| 问题 | 点数 | 核 | 做法 | 进程 × 线程 | 次数 | 每点 (s)，中位数 [最小, 最大] | 成功的点 |\n"
          "|---|---:|---:|---|---|---:|---|---|")
    best: dict = {}
    for key in dict.fromkeys(tuple(r[f] for f in fields) for r in runs):
        of = [r for r in runs if tuple(r[f] for f in fields) == key]
        t = [r["wall_per_point_s"] for r in of]
        print(f"| {key[0]} | {key[1]} | {key[2]} | {key[3]} | {key[4]} × {key[5]} | {len(of)} | {median(t):.4f} "
              f"[{min(t):.4f}, {max(t):.4f}] | {min(r['succeeded'] for r in of)}/{key[1]} |")
        best.setdefault(key[:3], {}).setdefault(key[3].split("，")[0], []).append((median(t), key[4], key[5]))
    print("\n| 问题 | 核 | 1.2.0 最好的分法 (s) | `processes=\"auto\"` (s) | 快 |\n|---|---:|---|---|---:|")
    for (problem, _, cores), of in best.items():
        (old, *split), (new, *mine) = min(of["1.2.0"]), min(of["现在"])
        print(f"| {problem} | {cores} | {old:.4f}（{split[0]} × {split[1]}） | {new:.4f}（{mine[0]} × {mine[1]}） | "
              f"{old / new:.2f} 倍 |")
    print(f"\n{len(runs)} 次扫描；特征值与第一次运行之差至多 {max(r['largest_difference'] for r in runs):.1e}（相对）")


if __name__ == "__main__":
    {"verdict": verdict, "sweep": sweep}[sys.argv[1]]()
