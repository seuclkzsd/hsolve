# Evaluation of regress-main

Run `results/raw/regress-main`, data root `data`; 42 evaluation(s) by tools/eval/sweep.py. Evaluation JSONs (not under version control) are written to each result directory (`<run>/<case>/<solver>/evaluation.json`); the sweep is deterministic for a given raw run, data root and thread count, so this command regenerates them and the table (add the page's --title/--note options to reproduce its text exactly): `python3 tools/run/guard.py --skip-busy-check --cores 8-15 --mem-gb <GiB> -- python -m tools.eval.sweep results/raw/regress-main --out ../regress-out/eval_regress-main.md`.

Verdicts - **hsolve**: 42 pass / 0 fail

Metrics (tools/eval/evaluate.py, recomputed from the case matrices and the returned vectors): ref = reference kind used (discrete-exact / analytic / dense: certified complete; solver: ARPACK shift-invert, uncertified; pooled: accepted pairs of all solvers of this run, uncertified; n/c = not comparable, e.g. continuum-model values; - = none); solve = solver-reported time of the solve proper, like for like: hsolve `time_total_s` (all of hs::solve incl. its residual check and inertia certificate, after the CLI loaded the matrices), SLEPc baseline `time_setup_s + time_solve_s` (EPSSetUp incl. the MUMPS factorization + EPSSolve; without Python case loading, PETSc assembly and pair extraction), scipy baseline `time_total_s` (splu + ARPACK); wall / peak = wall time and peak RSS of the whole process tree measured by tools/run/guard.py, everything included (peak marked * is solver-reported, when no guard summary exists); eta = backward error ||Ax - lambda Bx||_2 / ((||A||_2 + |lambda| ||B||_2) ||x||_2); rel res = ||Ax - lambda Bx||_2 / (|lambda| ||Bx||_2), which stays informative where |lambda| ||B||_2 ||x||_2 dwarfs the residual and eta tells little (e.g. a badly conditioned B); eig err = |lambda - mu|/|mu| / |lambda - mu|/(|mu| + ||A||_2/||B||_2) against the matched reference value (not against a pooled reference, which holds the solvers' own values); angle = largest principal angle between computed and reference eigenspaces per eigenvalue cluster (needs reference eigenvectors); B-orth = ||X^H B X - I||_2 (HEP/GHEP; not part of the verdict); completeness = status (found/expected, + pairs outside the target set): complete/incomplete against a certified reference, consistent/inconsistent against an uncertified one; claim = the solver's own success flag vs the verdict (over = success claimed but the evaluation fails, under = failure reported but the evaluation passes). Verdict pass = every eta <= tol, no duplicate or degenerate vectors, completeness not incomplete/inconsistent, no spurious eigenvalue, and the run was not killed; a run that left no result or one that cannot be evaluated is a fail ('not evaluated'); '(exit N)' marks a run whose guard summary shows a non-zero exit status.

| case | solver | problem | n | k | ref | solve [s] | wall [s] | peak [MiB] | max eta | max rel res | max eig err (rel / scaled) | max angle | B-orth | completeness | claim | verdict |
|---|---|---|---:|---:|---|---:|---:|---:|---:|---:|---:|---:|---:|---|---|---|
| cav2d-rect-pert-1e5 | hsolve | GHEP | 99459 | 6 | solver | 0.238 | 0.491 | 171 | 5.5e-12 | 1.5e-06 | 1.3e-13 / 2.2e-18 | 1.5e-10 | 1.0e-15 | consistent (6/6) | ok | pass |
| cav2d-square-1e4 | hsolve | GHEP | 9976 | 7 | solver | 0.038 | 0.065 | 27 | 4.0e-11 | 3.1e-07 | 1.3e-13 / 3.4e-17 | 2.3e-10 | 1.6e-14 | consistent (7/7) | ok | pass |
| ss-2cubes_sphere | hsolve | HEP | 101492 | 10 | - | 2.21 | 2.41 | 667 | 1.7e-12 | 1.7e-10 | - / - | - | 2.3e-15 | unknown | ok | pass |
| ss-3dspectralwave2 | hsolve | HEP | 292008 | 10 | - | 252 | 253 | 11033 | 6.9e-12 | 1.8e-04 | - / - | - | 1.9e-15 | unknown | ok | pass |
| ss-ge87h76 | hsolve | HEP | 112985 | 10 | - | 49.9 | 50.3 | 6931 | 8.0e-12 | 4.6e-08 | - / - | - | 2.8e-15 | unknown | ok | pass |
| ss-helm3d01 | hsolve | HEP | 32226 | 10 | solver | 0.525 | 0.635 | 137 | 9.6e-12 | 5.3e-08 | 8.4e-13 / 1.8e-17 | 1.1e-09 | 2.0e-15 | consistent (10/10) | ok | pass |
| ss-qa8fk-qa8fm | hsolve | GHEP | 66127 | 10 | solver | 1.4 | 1.97 | 440 | 2.7e-11 | 1.2e-09 | 9.1e-15 / 2.6e-16 | 2.3e-09 | 2.5e-15 | consistent (10/10) | ok | pass |
| ss-si34h36 | hsolve | HEP | 97569 | 10 | - | 35.5 | 35.8 | 5363 | 3.5e-12 | 2.4e-08 | - / - | - | 2.2e-15 | unknown | ok | pass |
| ss-tem152078 | hsolve | GHEP | 152078 | 10 | - | 4.07 | 5.09 | 1157 | 1.4e-15 | 1.3e-06 | - / - | - | 2.3e-15 | unknown | ok | pass |
| ss-tem27623 | hsolve | GHEP | 27623 | 10 | solver | 0.487 | 0.667 | 163 | 4.9e-15 | 1.5e-06 | 2.3e-13 / 2.3e-13 | 2.3e-06 | 2.5e-15 | consistent (10/10) | ok | pass |
| syn-ghep-multiplicity-real-1e4 | hsolve | GHEP | 10000 | 22 | discrete-exact | 0.123 | 0.21 | 52 | 1.6e-11 | 1.1e-09 | 2.4e-15 / 1.1e-15 | - | 2.7e-15 | complete (22/22) | ok | pass |
| syn-ghep-near-singular-real-1e5 | hsolve | GHEP | 100000 | 10 | discrete-exact | 0.88 | 1.21 | 227 | 9.0e-12 | 1.7e-09 | 7.4e-16 / 2.2e-16 | - | 2.8e-15 | complete (10/10) | ok | pass |
| syn-ghep-zero-cluster-complex-1e4 | hsolve | GHEP | 10000 | 26 | discrete-exact | 0.311 | 0.468 | 94 | 2.9e-11 | 9.0e-06 | 2.0e-11 / 1.3e-16 | - | 3.7e-15 | complete (26/26) | ok | pass |
| syn-lap2d-100 | hsolve | HEP | 10000 | 12 | discrete-exact | 0.0511 | 0.121 | 29 | 2.8e-11 | 3.8e-08 | 4.0e-13 / 3.2e-17 | - | 1.8e-15 | complete (12/12) | ok | pass |
| syn-lap3d-22 | hsolve | HEP | 10648 | 12 | discrete-exact | 0.256 | 0.316 | 48 | 3.8e-12 | 3.0e-08 | 6.5e-13 / 5.5e-17 | - | 2.5e-15 | complete (12/12) | ok | pass |
| syn-lap3d-aniso-1e5 | hsolve | HEP | 97200 | 12 | discrete-exact | 1.73 | 1.84 | 496 | 8.4e-12 | 1.1e-06 | 2.0e-11 / 5.1e-17 | - | 2.4e-15 | complete (12/12) | ok | pass |
| syn-mem125-46 | hsolve | HEP | 97336 | 15 | discrete-exact | 10.4 | 10.7 | 2439 | 1.1e-11 | 2.6e-08 | 2.5e-13 / 7.4e-17 | - | 2.2e-15 | complete (15/15) | ok | pass |
| syn-mem27-46 | hsolve | HEP | 97336 | 12 | discrete-exact | 1.99 | 2.17 | 776 | 2.0e-12 | 1.6e-06 | 1.4e-11 / 1.7e-17 | - | 2.4e-15 | complete (12/12) | ok | pass |
| syn-multiplicity-complex-1e4 | hsolve | HEP | 10000 | 14 | discrete-exact | 0.236 | 0.367 | 72 | 2.6e-12 | 8.8e-12 | 2.0e-15 / 5.8e-16 | - | 2.4e-15 | complete (14/14) | ok | pass |
| syn-multiplicity-real-1e4 | hsolve | HEP | 10000 | 14 | discrete-exact | 0.0839 | 0.167 | 34 | 6.4e-12 | 2.2e-11 | 2.0e-15 / 5.8e-16 | - | 2.4e-15 | complete (14/14) | ok | pass |
| syn-near-singular-complex-1e4 | hsolve | HEP | 10000 | 10 | discrete-exact | 0.261 | 0.403 | 68 | 8.7e-11 | 3.8e-10 | 7.4e-16 / 1.7e-16 | - | 1.8e-15 | complete (10/10) | ok | pass |
| syn-near-singular-complex-1e5 | hsolve | HEP | 100000 | 10 | discrete-exact | 2.14 | 3.21 | 537 | 2.4e-11 | 1.1e-10 | 1.1e-15 / 2.6e-16 | - | 2.3e-15 | complete (10/10) | ok | pass |
| syn-near-singular-real-1e4 | hsolve | HEP | 10000 | 10 | discrete-exact | 0.111 | 0.236 | 33 | 7.7e-12 | 3.3e-11 | 1.3e-15 / 3.0e-16 | - | 2.8e-15 | complete (10/10) | ok | pass |
| syn-wide-range-complex-1e4 | hsolve | HEP | 10000 | 10 | discrete-exact | 0.216 | 0.316 | 67 | 3.7e-11 | 3.7e-05 | 2.0e-15 / 2.0e-21 | - | 2.4e-15 | complete (10/10) | ok | pass |
| syn-wide-range-real-1e4 | hsolve | HEP | 10000 | 10 | discrete-exact | 0.0772 | 0.166 | 31 | 2.4e-11 | 2.3e-05 | 1.3e-15 / 1.3e-21 | - | 1.9e-15 | complete (10/10) | ok | pass |
| syn-zero-cluster-complex-1e4 | hsolve | HEP | 10000 | 20 | discrete-exact | 0.346 | 0.467 | 86 | 1.5e-14 | 8.8e-06 | 1.0e-06 / 5.3e-17 | - | 4.4e-15 | complete (20/20) | ok | pass |
| syn-zero-cluster-real-1e4 | hsolve | HEP | 10000 | 20 | discrete-exact | 0.102 | 0.165 | 39 | 1.5e-11 | 6.4e-04 | 1.8e-06 / 5.6e-17 | - | 3.0e-15 | complete (20/20) | ok | pass |
| syn-zero-cluster-real-1e5 | hsolve | HEP | 100000 | 21 | discrete-exact | 0.9 | 1.17 | 242 | 4.8e-13 | 2.7e-05 | 5.0e-08 / 7.8e-17 | - | 3.1e-15 | complete (21/21) | ok | pass |
| wg-halfslab-1e4 | hsolve | GHIEP | 9801 | 23 | solver | 0.129 | 0.202 | 31 | 1.2e-13 | 5.1e-10 | 5.2e-14 / 5.2e-16 | 2.0e-12 | - | consistent (23/23) | ok | pass |
| wg-halfslab-1e5 | hsolve | GHIEP | 99225 | 28 | solver | 0.71 | 1.07 | 257 | 4.7e-13 | 1.5e-06 | 3.1e-11 / 8.9e-16 | 1.0e-09 | - | consistent (28/28) | ok | pass |
| wg-square-1e3 | hsolve | GHIEP | 961 | 18 | dense | 0.191 | 0.266 | 13 | 2.9e-15 | 2.3e-12 | 7.4e-13 / 1.7e-14 | 3.6e-12 | - | complete (18/18) | ok | pass |
| wg-square-1e5 | hsolve | GHIEP | 99225 | 18 | solver | 0.443 | 0.62 | 230 | 3.8e-13 | 1.9e-08 | 6.3e-10 / 2.1e-13 | 5.9e-08 | - | consistent (18/18) | ok | pass |
| wg-square-1e6 | hsolve | GHIEP | 998001 | 18 | partial-analytic (n/c) | 5.66 | 6.34 | 1885 | 2.0e-13 | 1.0e-07 | - / - | - | - | unknown | ok | pass |
| wg-square-n289 | hsolve | GHIEP | 289 | 18 | dense | 0.0417 | 0.181 | 12 | 7.0e-14 | 4.3e-11 | 1.1e-11 / 5.6e-14 | 4.0e-12 | - | complete (18/18) | ok | pass |
| wg-square-pert-1e4 | hsolve | GHIEP | 9801 | 18 | solver | 0.0625 | 0.116 | 28 | 5.7e-13 | 4.5e-09 | 3.4e-13 / 8.3e-16 | 1.3e-11 | - | consistent (18/18) | ok | pass |
| yee-bloch-1e4 | hsolve | HEP | 10080 | 10 | discrete-exact | 0.861 | 0.97 | 231 | 3.8e-11 | 2.2e-09 | 4.4e-15 / 7.3e-17 | - | 2.1e-15 | complete (10/10) | ok | pass |
| yee-pec-box-1e4 | hsolve | GHEP | 10064 | 11 | discrete-exact | 0.248 | 0.316 | 54 | 1.1e-11 | 7.7e-10 | 8.3e-16 / 1.2e-17 | - | 1.8e-15 | complete (11/11) | ok | pass |
| yee-pec-box-1e5 | hsolve | GHEP | 109744 | 10 | discrete-exact | 2.44 | 2.61 | 698 | 1.0e-12 | 6.3e-10 | 2.2e-14 / 2.8e-17 | - | 2.3e-15 | complete (10/10) | ok | pass |
| yee-pec-cube-16 | hsolve | HEP | 10800 | 12 | discrete-exact | 0.3 | 0.403 | 59 | 2.2e-12 | 1.2e-10 | 2.3e-15 / 3.7e-17 | - | 2.2e-15 | complete (12/12) | ok | pass |
| yee-pec-cube-32 | hsolve | HEP | 92256 | 12 | discrete-exact | 1.95 | 2.12 | 629 | 5.1e-12 | 1.1e-09 | 1.3e-15 / 5.2e-18 | - | 2.5e-15 | complete (12/12) | ok | pass |
| yee-photonic-rods-1e4 | hsolve | HEP | 10125 | 10 | solver | 0.897 | 0.97 | 257 | 2.1e-11 | 1.8e-09 | 1.4e-15 / 1.2e-17 | 8.7e-11 | 2.1e-15 | consistent (10/10) | ok | pass |
| yee-photonic-spheres-1e4 | hsolve | GHEP | 10125 | 10 | solver | 0.928 | 1.01 | 260 | 7.1e-12 | 1.1e-10 | 1.2e-15 / 1.6e-16 | 2.1e-11 | 3.3e-15 | consistent (10/10) | ok | pass |
