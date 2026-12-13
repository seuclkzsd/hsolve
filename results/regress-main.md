# regress-main

cores `16-31` (16), SLEPc profile `default`, 1 interleaved repetition(s): medians [min-max]. Solver time = hsolve time_total_s / SLEPc -log_view setup+solve+vectors (same scope: no process start-up, loading or output). Peak GiB: guard process tree / solver-reported. Valid = exit 0, success claimed and tools/eval pass at the case tol (completeness: complete = certified by a complete reference, consistent = agrees with an incomplete one); set errors |lambda-mu|/(|mu|+||A||/||B||) of the valid runs.

| case | n | type | target | solver | configuration | solver time (s) | wall (s) | analysis | numeric (#) | solves (#/s) | ortho | iterate | verify | peak GiB | valid | evaluation |
|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|
| cav2d-rect-pert-1e5 | 99459 | GHEP | k=6 @ 0.1418 | hsolve |  | 0.24 | 0.49 | 0.03 | 0.07 (3) | 30 / 0.05 | - | 0.08 | 0.04 | 0.17 / 0.17 | yes (1/1) | consistent |
| cav2d-square-1e4 | 9976 | GHEP | k=7 @ 0.3446 | hsolve |  | 0.04 | 0.07 | 0.00 | 0.01 (3) | 30 / 0.01 | - | 0.01 | 0.00 | 0.03 / 0.02 | yes (1/1) | consistent |
| ss-2cubes_sphere | 101492 | HEP | k=10 @ 2.838e+08 | hsolve |  | 2.21 | 2.41 | 0.34 | 1.02 (3) | 88 / 0.57 | - | 0.65 | 0.02 | 0.65 / 0.65 | yes (1/1) | unknown |
| ss-3dspectralwave2 | 292008 | HEP | k=10 @ 0 | hsolve |  | 251.80 | 252.71 | 3.49 | 60.21 (1) | 120 / 93.46 | - | 94.96 | 0.44 | 10.77 / 10.77 | yes (1/1) | unknown |
| ss-ge87h76 | 112985 | HEP | k=10 @ 0 | hsolve |  | 49.92 | 50.34 | 1.81 | 41.87 (3) | 120 / 4.74 | - | 4.88 | 0.04 | 6.77 / 6.77 | yes (1/1) | unknown |
| ss-helm3d01 | 32226 | HEP | k=10 @ 0 | hsolve |  | 0.53 | 0.64 | 0.09 | 0.17 (3) | 72 / 0.11 | - | 0.14 | 0.01 | 0.13 / 0.13 | yes (1/1) | consistent |
| ss-qa8fk-qa8fm | 66127 | GHEP | k=10 @ 12.82 | hsolve |  | 1.40 | 1.97 | 0.20 | 0.52 (3) | 84 / 0.34 | - | 0.44 | 0.04 | 0.43 / 0.43 | yes (1/1) | consistent |
| ss-si34h36 | 97569 | HEP | k=10 @ 0 | hsolve |  | 35.47 | 35.76 | 1.19 | 30.32 (3) | 96 / 2.91 | - | 3.00 | 0.03 | 5.24 / 5.24 | yes (1/1) | unknown |
| ss-tem152078 | 152078 | GHEP | k=10 @ 1.704e+14 | hsolve |  | 4.07 | 5.09 | 0.43 | 2.12 (4) | 60 / 0.61 | - | 0.87 | 0.19 | 1.13 / 1.13 | yes (1/1) | unknown |
| ss-tem27623 | 27623 | GHEP | k=10 @ 5.89e+13 | hsolve |  | 0.49 | 0.67 | 0.08 | 0.21 (4) | 64 / 0.08 | - | 0.11 | 0.01 | 0.16 / 0.16 | yes (1/1) | consistent |
| syn-ghep-multiplicity-real-1e4 | 10000 | GHEP | k=22 @ 0.5067 | hsolve |  | 0.12 | 0.21 | 0.02 | 0.03 (4) | 108 / 0.02 | - | 0.04 | 0.02 | 0.05 / 0.05 | yes (1/1) | complete; ref 1e-15 |
| syn-ghep-near-singular-real-1e5 | 100000 | GHEP | k=10 @ 0.3001 | hsolve |  | 0.88 | 1.21 | 0.16 | 0.23 (5) | 84 / 0.14 | - | 0.26 | 0.08 | 0.22 / 0.22 | yes (1/1) | complete; ref 2e-16 |
| syn-ghep-zero-cluster-complex-1e4 | 10000 | GHEP | k=26 @ 0 | hsolve |  | 0.31 | 0.47 | 0.04 | 0.05 (3) | 92 / 0.04 | - | 0.10 | 0.02 | 0.09 / 0.09 | yes (1/1) | complete; ref 1e-16 |
| syn-lap2d-100 | 10000 | HEP | k=12 @ 0 | hsolve |  | 0.05 | 0.12 | 0.00 | 0.02 (3) | 80 / 0.01 | - | 0.03 | 0.00 | 0.03 / 0.03 | yes (1/1) | complete; ref 3e-17 |
| syn-lap3d-22 | 10648 | HEP | k=12 @ 0 | hsolve |  | 0.26 | 0.32 | 0.03 | 0.16 (3) | 72 / 0.03 | - | 0.04 | 0.00 | 0.05 / 0.05 | yes (1/1) | complete; ref 6e-17 |
| syn-lap3d-aniso-1e5 | 97200 | HEP | k=12 @ 0 | hsolve |  | 1.73 | 1.84 | 0.18 | 0.79 (3) | 88 / 0.48 | - | 0.56 | 0.03 | 0.48 / 0.48 | yes (1/1) | complete; ref 5e-17 |
| syn-mem125-46 | 97336 | HEP | k=15 @ 0 | hsolve |  | 10.38 | 10.68 | 1.45 | 6.61 (3) | 136 / 1.61 | - | 1.75 | 0.05 | 2.38 / 2.38 | yes (1/1) | complete; ref 7e-17 |
| syn-mem27-46 | 97336 | HEP | k=12 @ 0 | hsolve |  | 1.99 | 2.17 | 0.29 | 1.27 (3) | 48 / 0.21 | - | 0.24 | 0.03 | 0.76 / 0.76 | yes (1/1) | complete; ref 2e-17 |
| syn-multiplicity-complex-1e4 | 10000 | HEP | k=14 @ 0.4251 | hsolve |  | 0.24 | 0.37 | 0.03 | 0.04 (3) | 88 / 0.04 | - | 0.07 | 0.01 | 0.07 / 0.07 | yes (1/1) | complete; ref 6e-16 |
| syn-multiplicity-real-1e4 | 10000 | HEP | k=14 @ 0.4251 | hsolve |  | 0.08 | 0.17 | 0.01 | 0.02 (3) | 88 / 0.02 | - | 0.03 | 0.00 | 0.03 / 0.03 | yes (1/1) | complete; ref 6e-16 |
| syn-near-singular-complex-1e4 | 10000 | HEP | k=10 @ 0.3001 | hsolve |  | 0.26 | 0.40 | 0.03 | 0.05 (4) | 97 / 0.05 | - | 0.07 | 0.02 | 0.07 / 0.07 | yes (1/1) | complete; ref 2e-16 |
| syn-near-singular-complex-1e5 | 100000 | HEP | k=10 @ 0.3 | hsolve |  | 2.14 | 3.21 | 0.42 | 0.61 (4) | 76 / 0.33 | - | 0.59 | 0.09 | 0.52 / 0.52 | yes (1/1) | complete; ref 3e-16 |
| syn-near-singular-real-1e4 | 10000 | HEP | k=10 @ 0.3001 | hsolve |  | 0.11 | 0.24 | 0.02 | 0.03 (4) | 76 / 0.02 | - | 0.03 | 0.00 | 0.03 / 0.03 | yes (1/1) | complete; ref 3e-16 |
| syn-wide-range-complex-1e4 | 10000 | HEP | k=10 @ 1 | hsolve |  | 0.22 | 0.32 | 0.03 | 0.04 (3) | 60 / 0.02 | - | 0.05 | 0.01 | 0.07 / 0.07 | yes (1/1) | complete; ref 2e-21 |
| syn-wide-range-real-1e4 | 10000 | HEP | k=10 @ 1 | hsolve |  | 0.08 | 0.17 | 0.02 | 0.02 (3) | 60 / 0.01 | - | 0.02 | 0.00 | 0.03 / 0.03 | yes (1/1) | complete; ref 1e-21 |
| syn-zero-cluster-complex-1e4 | 10000 | HEP | k=20 @ 0 | hsolve |  | 0.35 | 0.47 | 0.04 | 0.06 (5) | 148 / 0.08 | - | 0.12 | 0.05 | 0.08 / 0.08 | yes (1/1) | complete; ref 5e-17 |
| syn-zero-cluster-real-1e4 | 10000 | HEP | k=20 @ 0 | hsolve |  | 0.10 | 0.17 | 0.01 | 0.03 (5) | 108 / 0.02 | - | 0.04 | 0.01 | 0.04 / 0.04 | yes (1/1) | complete; ref 6e-17 |
| syn-zero-cluster-real-1e5 | 100000 | HEP | k=21 @ 0 | hsolve |  | 0.90 | 1.17 | 0.13 | 0.23 (6) | 104 / 0.17 | - | 0.33 | 0.07 | 0.24 / 0.24 | yes (1/1) | complete; ref 8e-17 |
| wg-halfslab-1e4 | 9801 | GHIEP | k=23 @ -1.277 | hsolve |  | 0.13 | 0.20 | 0.02 | 0.01 (1) | 59 / 0.06 | - | 0.08 | 0.01 | 0.03 / 0.03 | yes (1/1) | consistent |
| wg-halfslab-1e5 | 99225 | GHIEP | k=28 @ -1.144 | hsolve |  | 0.71 | 1.07 | 0.05 | 0.06 (1) | 96 / 0.28 | - | 0.49 | 0.08 | 0.25 / 0.25 | yes (1/1) | consistent |
| wg-square-1e3 | 961 | GHIEP | k=18 @ -0.5194 | hsolve |  | 0.19 | 0.27 | 0.00 | 0.06 (1) | 57 / 0.06 | - | 0.10 | 0.00 | 0.01 / 0.01 | yes (1/1) | complete; ref 2e-14 |
| wg-square-1e5 | 99225 | GHIEP | k=18 @ -0.5272 | hsolve |  | 0.44 | 0.62 | 0.05 | 0.06 (1) | 62 / 0.18 | - | 0.27 | 0.04 | 0.23 / 0.22 | yes (1/1) | consistent |
| wg-square-1e6 | 998001 | GHIEP | k=18 @ -0.5275 | hsolve |  | 5.66 | 6.34 | 0.59 | 0.66 (1) | 64 / 2.01 | - | 3.27 | 0.79 | 1.84 / 1.84 | yes (1/1) | unknown |
| wg-square-n289 | 289 | GHIEP | k=18 @ -0.5013 | hsolve |  | 0.04 | 0.18 | 0.01 | 0.01 (1) | 57 / 0.00 | - | 0.01 | 0.00 | 0.01 / 0.01 | yes (1/1) | complete; ref 6e-14 |
| wg-square-pert-1e4 | 9801 | GHIEP | k=18 @ -0.5222 | hsolve |  | 0.06 | 0.12 | 0.00 | 0.01 (1) | 47 / 0.03 | - | 0.04 | 0.01 | 0.03 / 0.03 | yes (1/1) | consistent |
| yee-bloch-1e4 | 10080 | HEP | k=10 @ 44.82 | hsolve |  | 0.86 | 0.97 | 0.09 | 0.45 (3) | 104 / 0.16 | - | 0.20 | 0.01 | 0.23 / 0.23 | yes (1/1) | complete; ref 7e-17 |
| yee-pec-box-1e4 | 10064 | GHEP | k=11 @ 62.95 | hsolve |  | 0.25 | 0.32 | 0.06 | 0.08 (3) | 76 / 0.04 | - | 0.05 | 0.00 | 0.05 / 0.05 | yes (1/1) | complete; ref 1e-17 |
| yee-pec-box-1e5 | 109744 | GHEP | k=10 @ 52.85 | hsolve |  | 2.44 | 2.61 | 0.28 | 1.23 (3) | 84 / 0.64 | - | 0.74 | 0.02 | 0.68 / 0.68 | yes (1/1) | complete; ref 3e-17 |
| yee-pec-cube-16 | 10800 | HEP | k=12 @ 52.75 | hsolve |  | 0.30 | 0.40 | 0.05 | 0.13 (3) | 88 / 0.05 | - | 0.07 | 0.00 | 0.06 / 0.06 | yes (1/1) | complete; ref 4e-17 |
| yee-pec-cube-32 | 92256 | HEP | k=12 @ 53.16 | hsolve |  | 1.95 | 2.12 | 0.23 | 1.10 (3) | 88 / 0.37 | - | 0.44 | 0.02 | 0.61 / 0.61 | yes (1/1) | complete; ref 5e-18 |
| yee-photonic-rods-1e4 | 10125 | HEP | k=10 @ 26.39 | hsolve |  | 0.90 | 0.97 | 0.13 | 0.44 (3) | 112 / 0.16 | - | 0.20 | 0.01 | 0.25 / 0.25 | yes (1/1) | consistent |
| yee-photonic-spheres-1e4 | 10125 | GHEP | k=10 @ 29.23 | hsolve |  | 0.93 | 1.01 | 0.10 | 0.45 (3) | 144 / 0.21 | - | 0.27 | 0.01 | 0.25 / 0.25 | yes (1/1) | consistent |
