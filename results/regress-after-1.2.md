# regress-after-1.2

cores `16-31` (16), SLEPc profile `default`, 1 interleaved repetition(s): medians [min-max]. Solver time = hsolve time_total_s / SLEPc -log_view setup+solve+vectors (same scope: no process start-up, loading or output). Peak GiB: guard process tree / solver-reported. Valid = exit 0, success claimed and tools/eval pass at the case tol (completeness: complete = certified by a complete reference, consistent = agrees with an incomplete one); set errors |lambda-mu|/(|mu|+||A||/||B||) of the valid runs.

| case | n | type | target | solver | configuration | solver time (s) | wall (s) | analysis | numeric (#) | solves (#/s) | ortho | iterate | verify | peak GiB | valid | evaluation |
|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|
| cav2d-rect-pert-1e5 | 99459 | GHEP | k=6 @ 0.1418 | hsolve |  | 0.34 | 0.61 | 0.03 | 0.10 (3) | 30 / 0.05 | - | 0.12 | 0.04 | 0.26 / 0.26 | yes (1/1) | consistent |
| cav2d-square-1e4 | 9976 | GHEP | k=7 @ 0.3446 | hsolve |  | 0.04 | 0.12 | 0.00 | 0.01 (3) | 30 / 0.01 | - | 0.01 | 0.00 | 0.08 / 0.08 | yes (1/1) | consistent |
| ss-2cubes_sphere | 101492 | HEP | k=10 @ 2.838e+08 | hsolve |  | 2.23 | 2.44 | 0.33 | 1.06 (3) | 88 / 0.56 | - | 0.65 | 0.03 | 0.77 / 0.77 | yes (1/1) | unknown |
| ss-3dspectralwave2 | 292008 | HEP | k=10 @ 0 | hsolve |  | 67.18 | 68.00 | 2.44 | 53.85 (3) | 120 / 8.60 | - | 9.43 | 0.27 | 9.69 / 9.69 | yes (1/1) | unknown |
| ss-ge87h76 | 112985 | HEP | k=10 @ 0 | hsolve |  | 47.17 | 47.57 | 1.72 | 39.79 (3) | 120 / 4.55 | - | 4.68 | 0.05 | 6.89 / 6.89 | yes (1/1) | unknown |
| ss-helm3d01 | 32226 | HEP | k=10 @ 0 | hsolve |  | 0.54 | 0.67 | 0.09 | 0.18 (3) | 72 / 0.11 | - | 0.14 | 0.01 | 0.17 / 0.17 | yes (1/1) | consistent |
| ss-qa8fk-qa8fm | 66127 | GHEP | k=10 @ 12.82 | hsolve |  | 1.44 | 1.68 | 0.21 | 0.58 (3) | 84 / 0.34 | - | 0.43 | 0.05 | 0.54 / 0.54 | yes (1/1) | consistent |
| ss-si34h36 | 97569 | HEP | k=10 @ 0 | hsolve |  | 33.54 | 33.79 | 1.14 | 28.77 (3) | 96 / 2.87 | - | 2.95 | 0.04 | 5.33 / 5.33 | yes (1/1) | unknown |
| ss-tem152078 | 152078 | GHEP | k=10 @ 1.704e+14 | hsolve |  | 4.14 | 4.89 | 0.40 | 1.49 (3) | 70 / 0.64 | - | 0.85 | 0.35 | 1.27 / 1.27 | yes (1/1) | unknown |
| ss-tem27623 | 27623 | GHEP | k=10 @ 5.89e+13 | hsolve |  | 0.60 | 0.80 | 0.08 | 0.24 (3) | 64 / 0.08 | - | 0.11 | 0.02 | 0.18 / 0.18 | yes (1/1) | consistent |
| syn-ghep-multiplicity-real-1e4 | 10000 | GHEP | k=22 @ 0.5067 | hsolve |  | 0.12 | 0.20 | 0.02 | 0.02 (3) | 108 / 0.02 | - | 0.04 | 0.02 | 0.10 / 0.10 | yes (1/1) | complete; ref 2e-16 |
| syn-ghep-near-singular-real-1e5 | 100000 | GHEP | k=10 @ 0.3001 | hsolve |  | 0.90 | 1.22 | 0.16 | 0.18 (4) | 84 / 0.14 | - | 0.25 | 0.09 | 0.32 / 0.32 | yes (1/1) | complete; ref 2e-16 |
| syn-ghep-zero-cluster-complex-1e4 | 10000 | GHEP | k=26 @ 0 | hsolve |  | 0.20 | 0.37 | 0.02 | 0.03 (3) | 92 / 0.03 | - | 0.07 | 0.04 | 0.13 / 0.13 | yes (1/1) | complete; ref 1e-16 |
| syn-lap2d-100 | 10000 | HEP | k=12 @ 0 | hsolve |  | 0.06 | 0.12 | 0.01 | 0.02 (3) | 80 / 0.02 | - | 0.03 | 0.00 | 0.08 / 0.08 | yes (1/1) | complete; ref 3e-17 |
| syn-lap3d-22 | 10648 | HEP | k=12 @ 0 | hsolve |  | 0.22 | 0.32 | 0.04 | 0.12 (3) | 72 / 0.03 | - | 0.04 | 0.01 | 0.10 / 0.10 | yes (1/1) | complete; ref 5e-17 |
| syn-lap3d-aniso-1e5 | 97200 | HEP | k=12 @ 0 | hsolve |  | 1.72 | 1.82 | 0.18 | 0.82 (3) | 88 / 0.45 | - | 0.53 | 0.03 | 0.55 / 0.55 | yes (1/1) | complete; ref 5e-17 |
| syn-mem125-46 | 97336 | HEP | k=15 @ 0 | hsolve |  | 9.89 | 10.18 | 1.29 | 6.37 (3) | 136 / 1.62 | - | 1.75 | 0.08 | 2.47 / 2.47 | yes (1/1) | complete; ref 7e-17 |
| syn-mem27-46 | 97336 | HEP | k=12 @ 0 | hsolve |  | 1.95 | 2.13 | 0.29 | 1.25 (3) | 48 / 0.20 | - | 0.23 | 0.04 | 0.83 / 0.83 | yes (1/1) | complete; ref 2e-17 |
| syn-multiplicity-complex-1e4 | 10000 | HEP | k=14 @ 0.4251 | hsolve |  | 0.23 | 0.37 | 0.01 | 0.04 (3) | 88 / 0.04 | - | 0.08 | 0.01 | 0.11 / 0.11 | yes (1/1) | complete; ref 8e-17 |
| syn-multiplicity-real-1e4 | 10000 | HEP | k=14 @ 0.4251 | hsolve |  | 0.10 | 0.17 | 0.02 | 0.02 (3) | 88 / 0.02 | - | 0.03 | 0.01 | 0.09 / 0.09 | yes (1/1) | complete; ref 2e-16 |
| syn-near-singular-complex-1e4 | 10000 | HEP | k=10 @ 0.3001 | hsolve |  | 0.18 | 0.67 | 0.01 | 0.04 (4) | 76 / 0.02 | - | 0.04 | 0.01 | 0.12 / 0.12 | yes (1/1) | complete; ref 1e-16 |
| syn-near-singular-complex-1e5 | 100000 | HEP | k=10 @ 0.3 | hsolve |  | 1.16 | 1.52 | 0.12 | 0.39 (4) | 76 / 0.23 | - | 0.41 | 0.08 | 0.42 / 0.42 | yes (1/1) | complete; ref 3e-16 |
| syn-near-singular-real-1e4 | 10000 | HEP | k=10 @ 0.3001 | hsolve |  | 0.10 | 0.20 | 0.02 | 0.03 (4) | 76 / 0.01 | - | 0.03 | 0.01 | 0.09 / 0.09 | yes (1/1) | complete; ref 1e-16 |
| syn-wide-range-complex-1e4 | 10000 | HEP | k=10 @ 1 | hsolve |  | 0.18 | 0.32 | 0.02 | 0.03 (3) | 70 / 0.02 | - | 0.04 | 0.02 | 0.11 / 0.11 | yes (1/1) | complete; ref 7e-22 |
| syn-wide-range-real-1e4 | 10000 | HEP | k=10 @ 1 | hsolve |  | 0.08 | 0.17 | 0.01 | 0.02 (3) | 70 / 0.01 | - | 0.02 | 0.01 | 0.09 / 0.09 | yes (1/1) | complete; ref 1e-21 |
| syn-zero-cluster-complex-1e4 | 10000 | HEP | k=20 @ 0 | hsolve |  | 0.30 | 0.40 | 0.03 | 0.06 (6) | 152 / 0.04 | - | 0.07 | 0.05 | 0.14 / 0.14 | yes (1/1) | complete; ref 3e-17 |
| syn-zero-cluster-real-1e4 | 10000 | HEP | k=20 @ 0 | hsolve |  | 0.13 | 0.20 | 0.01 | 0.03 (5) | 152 / 0.03 | - | 0.04 | 0.02 | 0.13 / 0.13 | yes (1/1) | complete; ref 4e-17 |
| syn-zero-cluster-real-1e5 | 100000 | HEP | k=21 @ 0 | hsolve |  | 1.00 | 1.24 | 0.11 | 0.20 (5) | 152 / 0.22 | - | 0.32 | 0.09 | 0.33 / 0.33 | yes (1/1) | complete; ref 6e-17 |
| wg-halfslab-1e4 | 9801 | GHIEP | k=23 @ -1.277 | hsolve |  | 0.11 | 0.17 | 0.01 | 0.01 (1) | 59 / 0.05 | - | 0.07 | 0.01 | 0.09 / 0.09 | yes (1/1) | consistent |
| wg-halfslab-1e5 | 99225 | GHIEP | k=28 @ -1.144 | hsolve |  | 0.67 | 0.92 | 0.05 | 0.07 (1) | 94 / 0.27 | - | 0.46 | 0.07 | 0.31 / 0.31 | yes (1/1) | consistent |
| wg-square-1e3 | 961 | GHIEP | k=18 @ -0.5194 | hsolve |  | 0.18 | 0.23 | 0.00 | 0.06 (1) | 57 / 0.07 | - | 0.10 | 0.00 | 0.04 / 0.04 | yes (1/1) | complete; ref 2e-14 |
| wg-square-1e5 | 99225 | GHIEP | k=18 @ -0.5272 | hsolve |  | 0.44 | 0.62 | 0.05 | 0.06 (1) | 62 / 0.18 | - | 0.26 | 0.04 | 0.27 / 0.27 | yes (1/1) | consistent |
| wg-square-1e6 | 998001 | GHIEP | k=18 @ -0.5275 | hsolve |  | 5.35 | 6.05 | 0.54 | 0.66 (1) | 64 / 1.98 | - | 3.14 | 0.69 | 1.91 / 1.91 | yes (1/1) | unknown |
| wg-square-n289 | 289 | GHIEP | k=18 @ -0.5013 | hsolve |  | 0.17 | 0.22 | 0.00 | 0.03 (1) | 57 / 0.08 | - | 0.11 | 0.00 | 0.04 / 0.04 | yes (1/1) | complete; ref 6e-14 |
| wg-square-pert-1e4 | 9801 | GHIEP | k=18 @ -0.5222 | hsolve |  | 0.08 | 0.17 | 0.01 | 0.01 (1) | 47 / 0.04 | - | 0.05 | 0.01 | 0.08 / 0.08 | yes (1/1) | consistent |
| yee-bloch-1e4 | 10080 | HEP | k=10 @ 44.82 | hsolve |  | 0.55 | 0.64 | 0.09 | 0.25 (3) | 64 / 0.12 | - | 0.14 | 0.01 | 0.21 / 0.21 | yes (1/1) | complete; ref 8e-17 |
| yee-pec-box-1e4 | 10064 | GHEP | k=11 @ 62.95 | hsolve |  | 0.30 | 0.37 | 0.07 | 0.08 (3) | 76 / 0.07 | - | 0.09 | 0.01 | 0.11 / 0.11 | yes (1/1) | complete; ref 5e-18 |
| yee-pec-box-1e5 | 109744 | GHEP | k=10 @ 52.85 | hsolve |  | 2.44 | 2.61 | 0.27 | 1.31 (3) | 76 / 0.57 | - | 0.66 | 0.03 | 0.74 / 0.74 | yes (1/1) | complete; ref 3e-17 |
| yee-pec-cube-16 | 10800 | HEP | k=12 @ 52.75 | hsolve |  | 0.28 | 0.37 | 0.08 | 0.08 (3) | 84 / 0.04 | - | 0.05 | 0.01 | 0.09 / 0.09 | yes (1/1) | complete; ref 0e+00 |
| yee-pec-cube-32 | 92256 | HEP | k=12 @ 53.16 | hsolve |  | 1.88 | 2.01 | 0.24 | 1.04 (3) | 88 / 0.35 | - | 0.42 | 0.03 | 0.69 / 0.69 | yes (1/1) | complete; ref 2e-18 |
| yee-photonic-rods-1e4 | 10125 | HEP | k=10 @ 26.39 | hsolve |  | 0.57 | 0.64 | 0.09 | 0.26 (3) | 72 / 0.14 | - | 0.16 | 0.01 | 0.20 / 0.20 | yes (1/1) | consistent |
| yee-photonic-spheres-1e4 | 10125 | GHEP | k=10 @ 29.23 | hsolve |  | 0.59 | 0.67 | 0.08 | 0.25 (3) | 84 / 0.16 | - | 0.19 | 0.01 | 0.20 / 0.20 | yes (1/1) | consistent |
