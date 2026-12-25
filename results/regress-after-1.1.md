# regress-after-1.1

cores `16-31` (16), SLEPc profile `default`, 1 interleaved repetition(s): medians [min-max]. Solver time = hsolve time_total_s / SLEPc -log_view setup+solve+vectors (same scope: no process start-up, loading or output). Peak GiB: guard process tree / solver-reported. Valid = exit 0, success claimed and tools/eval pass at the case tol (completeness: complete = certified by a complete reference, consistent = agrees with an incomplete one); set errors |lambda-mu|/(|mu|+||A||/||B||) of the valid runs.

Build: commit `f1e95aa` (the solver of the branch after 1.1.0), `release` preset, node with 2 × Xeon Silver 4314, a slot of 16 cores shared with other users' jobs: the evaluation is the point here, the times are not comparable with `regress-1.1.md`.

| case | n | type | target | solver | configuration | solver time (s) | wall (s) | analysis | numeric (#) | solves (#/s) | ortho | iterate | verify | peak GiB | valid | evaluation |
|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|
| cav2d-rect-pert-1e5 | 99459 | GHEP | k=6 @ 0.1418 | hsolve |  | 0.35 | 0.71 | 0.03 | 0.10 (3) | 30 / 0.07 | - | 0.12 | 0.07 | 0.24 / 0.25 | yes (1/1) | consistent |
| cav2d-square-1e4 | 9976 | GHEP | k=7 @ 0.3446 | hsolve |  | 0.09 | 0.17 | 0.00 | 0.04 (3) | 30 / 0.01 | - | 0.03 | 0.01 | 0.11 / 0.11 | yes (1/1) | consistent |
| ss-2cubes_sphere | 101492 | HEP | k=10 @ 2.838e+08 | hsolve |  | 3.05 | 3.28 | 0.34 | 1.79 (3) | 88 / 0.61 | - | 0.72 | 0.04 | 0.76 / 0.76 | yes (1/1) | unknown |
| ss-3dspectralwave2 | 292008 | HEP | k=10 @ 0 | hsolve |  | 77.14 | 77.97 | 2.49 | 61.60 (3) | 120 / 10.27 | - | 11.30 | 0.57 | 9.70 / 9.70 | yes (1/1) | unknown |
| ss-ge87h76 | 112985 | HEP | k=10 @ 0 | hsolve |  | 50.76 | 51.15 | 1.77 | 43.23 (3) | 120 / 4.64 | - | 4.77 | 0.06 | 6.92 / 6.92 | yes (1/1) | unknown |
| ss-helm3d01 | 32226 | HEP | k=10 @ 0 | hsolve |  | 0.95 | 1.08 | 0.10 | 0.53 (3) | 72 / 0.15 | - | 0.18 | 0.02 | 0.17 / 0.17 | yes (1/1) | consistent |
| ss-qa8fk-qa8fm | 66127 | GHEP | k=10 @ 12.82 | hsolve |  | 1.41 | 1.61 | 0.21 | 0.54 (3) | 84 / 0.34 | - | 0.44 | 0.05 | 0.51 / 0.51 | yes (1/1) | consistent |
| ss-si34h36 | 97569 | HEP | k=10 @ 0 | hsolve |  | 37.28 | 37.56 | 1.16 | 32.42 (3) | 96 / 2.92 | - | 3.00 | 0.05 | 5.32 / 5.32 | yes (1/1) | unknown |
| ss-tem152078 | 152078 | GHEP | k=10 @ 1.704e+14 | hsolve |  | 4.06 | 4.79 | 0.41 | 2.10 (4) | 60 / 0.61 | - | 0.87 | 0.26 | 1.25 / 1.25 | yes (1/1) | unknown |
| ss-tem27623 | 27623 | GHEP | k=10 @ 5.89e+13 | hsolve |  | 0.54 | 0.77 | 0.08 | 0.25 (4) | 64 / 0.08 | - | 0.11 | 0.02 | 0.23 / 0.23 | yes (1/1) | consistent |
| syn-ghep-multiplicity-real-1e4 | 10000 | GHEP | k=22 @ 0.5067 | hsolve |  | 0.12 | 0.23 | 0.02 | 0.03 (4) | 108 / 0.02 | - | 0.04 | 0.02 | 0.09 / 0.09 | yes (1/1) | complete; ref 1e-15 |
| syn-ghep-near-singular-real-1e5 | 100000 | GHEP | k=10 @ 0.3001 | hsolve |  | 0.92 | 1.21 | 0.16 | 0.26 (5) | 84 / 0.14 | - | 0.26 | 0.10 | 0.32 / 0.32 | yes (1/1) | complete; ref 4e-16 |
| syn-ghep-zero-cluster-complex-1e4 | 10000 | GHEP | k=26 @ 0 | hsolve |  | 0.23 | 0.40 | 0.02 | 0.03 (3) | 92 / 0.03 | - | 0.07 | 0.05 | 0.13 / 0.13 | yes (1/1) | complete; ref 9e-17 |
| syn-lap2d-100 | 10000 | HEP | k=12 @ 0 | hsolve |  | 0.05 | 0.12 | 0.00 | 0.02 (3) | 80 / 0.01 | - | 0.03 | 0.00 | 0.08 / 0.08 | yes (1/1) | complete; ref 3e-17 |
| syn-lap3d-22 | 10648 | HEP | k=12 @ 0 | hsolve |  | 0.23 | 0.32 | 0.03 | 0.14 (3) | 72 / 0.03 | - | 0.04 | 0.00 | 0.11 / 0.11 | yes (1/1) | complete; ref 5e-17 |
| syn-lap3d-aniso-1e5 | 97200 | HEP | k=12 @ 0 | hsolve |  | 2.56 | 2.72 | 0.19 | 1.51 (3) | 88 / 0.58 | - | 0.68 | 0.04 | 0.52 / 0.52 | yes (1/1) | complete; ref 5e-17 |
| syn-mem125-46 | 97336 | HEP | k=15 @ 0 | hsolve |  | 12.59 | 12.90 | 1.31 | 9.00 (3) | 136 / 1.64 | - | 1.78 | 0.09 | 2.47 / 2.47 | yes (1/1) | complete; ref 7e-17 |
| syn-mem27-46 | 97336 | HEP | k=12 @ 0 | hsolve |  | 1.96 | 2.18 | 0.28 | 1.30 (3) | 48 / 0.21 | - | 0.24 | 0.04 | 0.81 / 0.81 | yes (1/1) | complete; ref 2e-17 |
| syn-multiplicity-complex-1e4 | 10000 | HEP | k=14 @ 0.4251 | hsolve |  | 0.20 | 1.52 | 0.01 | 0.05 (3) | 88 / 0.05 | - | 0.09 | 0.03 | 0.13 / 0.13 | yes (1/1) | complete; ref 7e-16 |
| syn-multiplicity-real-1e4 | 10000 | HEP | k=14 @ 0.4251 | hsolve |  | 0.18 | 0.32 | 0.02 | 0.06 (3) | 88 / 0.03 | - | 0.07 | 0.01 | 0.09 / 0.09 | yes (1/1) | complete; ref 7e-16 |
| syn-near-singular-complex-1e4 | 10000 | HEP | k=10 @ 0.3001 | hsolve |  | 0.22 | 4.93 | 0.02 | 0.06 (4) | 76 / 0.03 | - | 0.05 | 0.02 | 0.13 / 0.13 | yes (1/1) | complete; ref 1e-16 |
| syn-near-singular-complex-1e5 | 100000 | HEP | k=10 @ 0.3 | hsolve |  | 1.28 | 1.67 | 0.12 | 0.39 (4) | 76 / 0.24 | - | 0.43 | 0.18 | 0.42 / 0.42 | yes (1/1) | complete; ref 4e-16 |
| syn-near-singular-real-1e4 | 10000 | HEP | k=10 @ 0.3001 | hsolve |  | 0.10 | 0.17 | 0.02 | 0.03 (4) | 76 / 0.01 | - | 0.03 | 0.00 | 0.12 / 0.12 | yes (1/1) | complete; ref 1e-16 |
| syn-wide-range-complex-1e4 | 10000 | HEP | k=10 @ 1 | hsolve |  | 0.19 | 0.32 | 0.03 | 0.04 (3) | 60 / 0.02 | - | 0.05 | 0.02 | 0.13 / 0.13 | yes (1/1) | complete; ref 2e-21 |
| syn-wide-range-real-1e4 | 10000 | HEP | k=10 @ 1 | hsolve |  | 0.09 | 0.32 | 0.01 | 0.03 (3) | 60 / 0.01 | - | 0.03 | 0.01 | 0.09 / 0.09 | yes (1/1) | complete; ref 1e-21 |
| syn-zero-cluster-complex-1e4 | 10000 | HEP | k=20 @ 0 | hsolve |  | 0.25 | 0.43 | 0.01 | 0.08 (7) | 132 / 0.04 | - | 0.07 | 0.02 | 0.15 / 0.15 | yes (1/1) | complete; ref 4e-17 |
| syn-zero-cluster-real-1e4 | 10000 | HEP | k=20 @ 0 | hsolve |  | 0.15 | 0.23 | 0.01 | 0.04 (6) | 132 / 0.03 | - | 0.05 | 0.01 | 0.10 / 0.10 | yes (1/1) | complete; ref 6e-17 |
| syn-zero-cluster-real-1e5 | 100000 | HEP | k=21 @ 0 | hsolve |  | 1.19 | 1.47 | 0.11 | 0.35 (8) | 152 / 0.22 | - | 0.33 | 0.10 | 0.33 / 0.33 | yes (1/1) | complete; ref 8e-17 |
| wg-halfslab-1e4 | 9801 | GHIEP | k=23 @ -1.277 | hsolve |  | 0.14 | 0.21 | 0.01 | 0.02 (1) | 59 / 0.06 | - | 0.08 | 0.01 | 0.08 / 0.08 | yes (1/1) | consistent |
| wg-halfslab-1e5 | 99225 | GHIEP | k=28 @ -1.144 | hsolve |  | 1.08 | 1.21 | 0.05 | 0.23 (1) | 96 / 0.39 | - | 0.65 | 0.10 | 0.36 / 0.36 | yes (1/1) | consistent |
| wg-square-1e3 | 961 | GHIEP | k=18 @ -0.5194 | hsolve |  | 0.19 | 0.27 | 0.00 | 0.09 (1) | 57 / 0.04 | - | 0.06 | 0.00 | 0.04 / 0.04 | yes (1/1) | complete; ref 2e-14 |
| wg-square-1e5 | 99225 | GHIEP | k=18 @ -0.5272 | hsolve |  | 0.64 | 0.84 | 0.05 | 0.17 (1) | 62 / 0.23 | - | 0.34 | 0.05 | 0.31 / 0.31 | yes (1/1) | consistent |
| wg-square-1e6 | 998001 | GHIEP | k=18 @ -0.5275 | hsolve |  | 6.31 | 7.04 | 0.57 | 1.04 (1) | 64 / 2.32 | - | 3.65 | 0.72 | 1.95 / 1.95 | yes (1/1) | unknown |
| wg-square-n289 | 289 | GHIEP | k=18 @ -0.5013 | hsolve |  | 0.18 | 0.23 | 0.01 | 0.04 (1) | 57 / 0.07 | - | 0.11 | 0.00 | 0.04 / 0.04 | yes (1/1) | complete; ref 6e-14 |
| wg-square-pert-1e4 | 9801 | GHIEP | k=18 @ -0.5222 | hsolve |  | 0.06 | 0.12 | 0.00 | 0.01 (1) | 47 / 0.03 | - | 0.04 | 0.01 | 0.08 / 0.08 | yes (1/1) | consistent |
| yee-bloch-1e4 | 10080 | HEP | k=10 @ 44.82 | hsolve |  | 0.54 | 0.80 | 0.08 | 0.24 (3) | 64 / 0.12 | - | 0.14 | 0.01 | 0.26 / 0.26 | yes (1/1) | complete; ref 8e-17 |
| yee-pec-box-1e4 | 10064 | GHEP | k=11 @ 62.95 | hsolve |  | 0.25 | 0.38 | 0.04 | 0.11 (3) | 76 / 0.04 | - | 0.05 | 0.00 | 0.11 / 0.11 | yes (1/1) | complete; ref 4e-17 |
| yee-pec-box-1e5 | 109744 | GHEP | k=10 @ 52.85 | hsolve |  | 2.39 | 2.58 | 0.27 | 1.21 (3) | 84 / 0.63 | - | 0.73 | 0.04 | 0.75 / 0.75 | yes (1/1) | complete; ref 3e-17 |
| yee-pec-cube-16 | 10800 | HEP | k=12 @ 52.75 | hsolve |  | 0.27 | 0.37 | 0.08 | 0.08 (3) | 88 / 0.04 | - | 0.05 | 0.01 | 0.09 / 0.09 | yes (1/1) | complete; ref 2e-17 |
| yee-pec-cube-32 | 92256 | HEP | k=12 @ 53.16 | hsolve |  | 1.86 | 2.08 | 0.23 | 1.09 (3) | 88 / 0.34 | - | 0.41 | 0.04 | 0.70 / 0.70 | yes (1/1) | complete; ref 8e-18 |
| yee-photonic-rods-1e4 | 10125 | HEP | k=10 @ 26.39 | hsolve |  | 1.07 | 1.21 | 0.09 | 0.68 (3) | 72 / 0.21 | - | 0.24 | 0.01 | 0.25 / 0.25 | yes (1/1) | consistent |
| yee-photonic-spheres-1e4 | 10125 | GHEP | k=10 @ 29.23 | hsolve |  | 1.21 | 1.32 | 0.05 | 0.78 (3) | 84 / 0.24 | - | 0.28 | 0.02 | 0.23 / 0.23 | yes (1/1) | consistent |
