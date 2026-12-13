#!/usr/bin/env bash
# A/B re-measurement of the showcase's hsolve rows on one node: A = the main build, B = the 1.1
# residual-correction build. Six passes over all 18 scenarios, one repetition each, interleaved
# A B B A A B (drift cancels); every pass is one guard --exclusive call of the measurement slot and
# every run its own nested guard on the slot's 16 cores (tools/showcase/campaign.py run). Resumable:
# a pass whose 18 records exist is skipped. Run through env/run.sh (tools/dev/cluster_run.sh).
set -euo pipefail
A_DIR=${A_DIR:-$HOME/os2026-wt/resid-base}
B_DIR=${B_DIR:-$HOME/os2026-wt/resid-1.1}
OUT=${OUT:-$HOME/os2026-wt/showcase-ab}
SCENARIOS=(multiplet-cube te-tm-pairs-box sigma-on-eigenvalue sigma-1e-13 lowfreq-null-space zero-cluster
           waveguide-square waveguide-slab interval-box bloch-1e4 bloch-1e5 bloch-interval ss-2cubes-sphere
           ss-qa8fk ss-tem27623 ss-tem152078 pec-box-1e6 waveguide-1e6)
mkdir -p "$OUT"
for pass in A0 B0 B1 A1 A2 B2; do
  side=${pass:0:1} rep=${pass:1:1}
  dir=$A_DIR
  [ "$side" = B ] && dir=$B_DIR
  raw=$OUT/$side-r$rep
  if [ -d "$raw" ] && [ "$(ls "$raw"/*.json 2>/dev/null | wc -l)" -eq ${#SCENARIOS[@]} ]; then
    echo "[ab] pass $pass done already"
    continue
  fi
  echo "[ab] pass $pass: $(cd "$dir" && git log -1 --format="%h %s" | cut -c1-80) ($(date +%T))"
  (cd "$dir" && python3 tools/run/guard.py --exclusive --timeout 2700 --mem-gb 32 -- \
      python3 -m tools.showcase.campaign run --root "$HOME/rb-evidence/data" --solvers hsolve --reps 1 \
      --raw-dir "$raw" --runs-dir "$OUT/runs-$pass" --scenario "${SCENARIOS[@]}")
  rm -rf "$OUT/runs-$pass"
done
echo "[ab] all passes done ($(date +%T))"
