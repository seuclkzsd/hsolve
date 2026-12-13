# stress-rescue-new

cores `8-15` (8), SLEPc profile `default`, 1 interleaved repetition(s): medians [min-max]. Solver time = hsolve time_total_s / SLEPc -log_view setup+solve+vectors (same scope: no process start-up, loading or output). Peak GiB: guard process tree / solver-reported. Valid = exit 0, success claimed and tools/eval pass at the case tol (completeness: complete = certified by a complete reference, consistent = agrees with an incomplete one); set errors |lambda-mu|/(|mu|+||A||/||B||) of the valid runs.

| case | n | type | target | solver | configuration | solver time (s) | wall (s) | analysis | numeric (#) | solves (#/s) | ortho | iterate | verify | peak GiB | valid | evaluation |
|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|
| accepted-hep-small | 4096 | HEP | k=12 @ 0 | hsolve |  | 0.51 | 0.61 | 0.19 | 0.04 (4) | 232 / 0.21 | - | 0.24 | 0.02 | 0.05 / 0.05 | yes (1/1) | complete; ref 3e-17 |
| accepted-hep-large | 4096 | HEP | k=12 @ 0 | hsolve |  | 0.42 | 0.47 | 0.01 | 0.13 (4) | 228 / 0.18 | - | 0.22 | 0.02 | 0.05 / 0.05 | yes (1/1) | complete; ref 3e-17 |
| accepted-ghep-small | 4096 | GHEP | k=12 @ 0.25 | hsolve |  | 0.50 | 0.57 | 0.17 | 0.03 (4) | 242 / 0.20 | - | 0.25 | 0.01 | 0.07 / 0.07 | yes (1/1) | complete; ref 1e-16 |
| accepted-ghep-large | 4096 | GHEP | k=12 @ 0.25 | hsolve |  | 0.50 | 0.57 | 0.18 | 0.04 (4) | 230 / 0.20 | - | 0.25 | 0.01 | 0.07 / 0.06 | yes (1/1) | complete; ref 2e-16 |
| holdout-00-blocks-real-hep | 2048 | HEP | k=8 @ 0 | hsolve |  | 0.21 | 0.27 | 0.01 | 0.13 (4) | 177 / 0.04 | - | 0.04 | 0.01 | 0.03 / 0.03 | yes (1/1) | complete; ref 3e-17 |
| holdout-01-blocks-real-hep | 4096 | HEP | k=12 @ 0 | hsolve |  | 0.13 | 0.17 | 0.00 | 0.01 (3) | 232 / 0.09 | - | 0.11 | 0.00 | 0.03 / 0.03 | yes (1/1) | complete; ref 3e-17 |
| holdout-02-blocks-real-ghep | 6144 | GHEP | k=16 @ 0.25 | hsolve |  | 0.25 | 0.32 | 0.01 | 0.03 (4) | 251 / 0.17 | - | 0.18 | 0.03 | 0.06 / 0.06 | yes (1/1) | complete; ref 2e-16 |
| holdout-03-blocks-real-ghep | 2048 | GHEP | k=20 @ 0.25 | hsolve |  | 0.09 | 0.12 | 0.01 | 0.01 (3) | 172 / 0.04 | - | 0.06 | 0.00 | 0.03 / 0.03 | yes (1/1) | complete; ref 2e-16 |
| holdout-04-blocks-complex-hep | 4096 | HEP | k=8 @ 0 | hsolve |  | 0.39 | 2.41 | 0.02 | 0.14 (4) | 232 / 0.17 | - | 0.20 | 0.02 | 0.05 / 0.05 | yes (1/1) | complete; ref 3e-17 |
| holdout-05-blocks-complex-hep | 6144 | HEP | k=12 @ 0 | hsolve |  | 0.68 | 0.77 | 0.15 | 0.04 (3) | 256 / 0.30 | - | 0.37 | 0.00 | 0.06 / 0.06 | yes (1/1) | complete; ref 3e-17 |
| holdout-06-blocks-complex-ghep | 2048 | GHEP | k=16 @ 0.25 | hsolve |  | 0.25 | 0.32 | 0.03 | 0.07 (4) | 174 / 0.08 | - | 0.10 | 0.02 | 0.07 / 0.06 | yes (1/1) | complete; ref 3e-16 |
| holdout-07-blocks-complex-ghep | 4096 | GHEP | k=20 @ 0.25 | hsolve |  | 0.44 | 0.52 | 0.03 | 0.02 (3) | 216 / 0.16 | - | 0.23 | 0.00 | 0.07 / 0.07 | yes (1/1) | complete; ref 2e-16 |
| holdout-08-coupled-real-hep | 6144 | HEP | k=8 @ 0 | hsolve |  | 0.10 | 0.17 | 0.01 | 0.02 (5) | 276 / 0.04 | - | 0.07 | 0.00 | 0.04 / 0.03 | yes (1/1) | complete; ref 9e-17 |
| holdout-09-coupled-real-hep | 2048 | HEP | k=12 @ 0 | hsolve |  | 0.09 | 0.17 | 0.01 | 0.04 (5) | 171 / 0.01 | - | 0.02 | 0.00 | 0.04 / 0.04 | yes (1/1) | complete; ref 5e-17 |
| holdout-10-coupled-real-ghep | 4096 | GHEP | k=16 @ 0.25 | hsolve |  | 0.09 | 0.17 | 0.01 | 0.02 (5) | 212 / 0.02 | - | 0.05 | 0.01 | 0.05 / 0.05 | yes (1/1) | complete; ref 3e-16 |
| holdout-11-coupled-real-ghep | 6144 | GHEP | k=20 @ 0.25 | hsolve |  | 0.11 | 0.17 | 0.01 | 0.01 (3) | 208 / 0.03 | - | 0.07 | 0.01 | 0.04 / 0.04 | yes (1/1) | complete; ref 4e-16 |
| holdout-12-coupled-complex-hep | 2048 | HEP | k=8 @ 0 | hsolve |  | 0.23 | 0.32 | 0.01 | 0.06 (8) | 372 / 0.09 | - | 0.12 | 0.03 | 0.05 / 0.05 | yes (1/1) | complete; ref 3e-17 |
| holdout-13-coupled-complex-hep | 4096 | HEP | k=12 @ 0 | hsolve |  | 0.54 | 0.60 | 0.01 | 0.13 (7) | 482 / 0.23 | - | 0.34 | 0.06 | 0.08 / 0.08 | yes (1/1) | complete; ref 3e-17 |
| holdout-14-coupled-complex-ghep | 6144 | GHEP | k=16 @ 0.25 | hsolve |  | 0.99 | 1.08 | 0.04 | 0.13 (9) | 630 / 0.44 | - | 0.60 | 0.17 | 0.08 / 0.08 | yes (1/1) | complete; ref 4e-16 |
| holdout-15-coupled-complex-ghep | 2048 | GHEP | k=20 @ 0.25 | hsolve |  | 0.28 | 0.37 | 0.01 | 0.04 (8) | 392 / 0.10 | - | 0.15 | 0.05 | 0.06 / 0.06 | yes (1/1) | complete; ref 3e-16 |
| fresh-00-blocks-real-hep | 8192 | HEP | k=7 @ 1.907e-06 | hsolve |  | 0.29 | 0.32 | 0.00 | 0.04 (5) | 160 / 0.22 | - | 0.24 | 0.00 | 0.04 / 0.04 | yes (1/1) | complete; ref 4e-17 |
| fresh-01-blocks-real-hep | 12288 | HEP | k=11 @ 8192 | hsolve |  | 0.56 | 0.62 | 0.03 | 0.08 (3) | 336 / 0.37 | - | 0.41 | 0.00 | 0.04 / 0.04 | yes (1/1) | complete; ref 1e-16 |
| fresh-02-blocks-real-ghep | 16384 | GHEP | k=19 @ -0.375 | hsolve |  | 0.82 | 0.92 | 0.18 | 0.04 (3) | 312 / 0.46 | - | 0.54 | 0.01 | 0.07 / 0.07 | yes (1/1) | complete; ref 3e-16 |
| fresh-03-blocks-real-ghep | 8192 | GHEP | k=28 @ -0.375 | hsolve |  | 0.55 | 0.61 | 0.13 | 0.03 (3) | 224 / 0.20 | - | 0.25 | 0.01 | 0.06 / 0.06 | yes (1/1) | complete; ref 3e-16 |
| fresh-04-blocks-complex-hep | 12288 | HEP | k=7 @ 1.907e-06 | hsolve |  | 1.10 | 1.17 | 0.05 | 0.14 (5) | 190 / 0.76 | - | 0.84 | 0.01 | 0.06 / 0.06 | yes (1/1) | complete; ref 6e-17 |
| fresh-05-blocks-complex-hep | 16384 | HEP | k=11 @ 8192 | hsolve |  | 2.83 | 2.92 | 1.30 | 0.09 (3) | 376 / 1.16 | - | 1.36 | 0.01 | 0.10 / 0.10 | yes (1/1) | complete; ref 9e-17 |
| fresh-06-blocks-complex-ghep | 8192 | GHEP | k=19 @ -0.375 | hsolve |  | 0.86 | 0.92 | 0.01 | 0.04 (3) | 248 / 0.36 | - | 0.47 | 0.01 | 0.08 / 0.08 | yes (1/1) | complete; ref 3e-16 |
| fresh-07-blocks-complex-ghep | 12288 | GHEP | k=28 @ -0.375 | hsolve |  | 2.28 | 2.37 | 0.82 | 0.07 (3) | 264 / 0.65 | - | 0.87 | 0.03 | 0.10 / 0.10 | yes (1/1) | complete; ref 4e-16 |
| fresh-08-coupled-real-hep | 16384 | HEP | k=7 @ 1.907e-06 | hsolve |  | 0.34 | 0.40 | 0.06 | 0.03 (3) | 240 / 0.16 | - | 0.20 | 0.00 | 0.04 / 0.04 | yes (1/1) | complete; ref 8e-17 |
| fresh-09-coupled-real-hep | 8192 | HEP | k=11 @ 8192 | hsolve |  | 0.13 | 0.20 | 0.01 | 0.03 (5) | 248 / 0.06 | - | 0.09 | 0.00 | 0.03 / 0.03 | yes (1/1) | complete; ref 1e-16 |
| fresh-10-coupled-real-ghep | 12288 | GHEP | k=19 @ -0.375 | hsolve |  | 0.30 | 0.40 | 0.03 | 0.04 (6) | 280 / 0.09 | - | 0.15 | 0.01 | 0.09 / 0.09 | yes (1/1) | complete; ref 4e-16 |
| fresh-11-coupled-real-ghep | 16384 | GHEP | k=28 @ -0.375 | hsolve |  | 0.35 | 1.13 | 0.02 | 0.04 (4) | 312 / 0.13 | - | 0.24 | 0.03 | 0.09 / 0.09 | yes (1/1) | complete; ref 5e-16 |
| fresh-12-coupled-complex-hep | 8192 | HEP | k=7 @ 1.907e-06 | hsolve |  | 0.92 | 1.00 | 0.04 | 0.12 (6) | 510 / 0.50 | - | 0.64 | 0.10 | 0.07 / 0.07 | yes (1/1) | complete; ref 9e-17 |
| fresh-13-coupled-complex-hep | 12288 | HEP | k=11 @ 8192 | hsolve |  | 1.59 | 1.67 | 0.08 | 0.17 (8) | 720 / 0.89 | - | 1.14 | 0.15 | 0.09 / 0.09 | yes (1/1) | complete; ref 7e-17 |
| fresh-14-coupled-complex-ghep | 16384 | GHEP | k=19 @ -0.375 | hsolve |  | 2.60 | 2.79 | 0.05 | 0.25 (8) | 816 / 1.37 | - | 1.98 | 0.25 | 0.17 / 0.17 | yes (1/1) | complete; ref 5e-16 |
| fresh-15-coupled-complex-ghep | 8192 | GHEP | k=28 @ -0.375 | hsolve |  | 1.13 | 1.22 | 0.05 | 0.11 (7) | 576 / 0.51 | - | 0.76 | 0.16 | 0.11 / 0.11 | yes (1/1) | complete; ref 6e-16 |
| fresh-16-blocks-real-hep | 12288 | HEP | k=7 @ 1.907e-06 | hsolve |  | 0.70 | 0.77 | 0.04 | 0.09 (4) | 230 / 0.51 | - | 0.48 | 0.06 | 0.05 / 0.05 | yes (1/1) | complete; ref 5e-17 |
| fresh-17-blocks-real-hep | 16384 | HEP | k=11 @ 8192 | hsolve |  | 1.69 | 1.77 | 0.05 | 0.14 (7) | 820 / 1.33 | - | 1.21 | 0.26 | 0.07 / 0.07 | yes (1/1) | complete; ref 9e-17 |
| fresh-18-blocks-real-ghep | 8192 | GHEP | k=19 @ -0.375 | hsolve |  | 1.04 | 1.07 | 0.23 | 0.06 (7) | 532 / 0.64 | - | 0.59 | 0.14 | 0.06 / 0.06 | yes (1/1) | complete; ref 3e-16 |
| fresh-19-blocks-real-ghep | 12288 | GHEP | k=28 @ -0.375 | hsolve |  | 1.59 | 1.67 | 0.37 | 0.08 (7) | 581 / 0.89 | - | 0.91 | 0.13 | 0.08 / 0.08 | yes (1/1) | complete; ref 4e-16 |
| fresh-20-blocks-complex-hep | 16384 | HEP | k=7 @ 1.907e-06 | hsolve |  | 1.73 | 1.80 | 0.06 | 0.10 (4) | 257 / 1.36 | - | 1.44 | 0.06 | 0.07 / 0.07 | yes (1/1) | complete; ref 6e-17 |
| fresh-21-blocks-complex-hep | 8192 | HEP | k=11 @ 8192 | hsolve |  | 1.93 | 2.00 | 0.42 | 0.11 (7) | 573 / 1.12 | - | 1.08 | 0.27 | 0.08 / 0.08 | yes (1/1) | complete; ref 8e-17 |
| fresh-22-blocks-complex-ghep | 12288 | GHEP | k=19 @ -0.375 | hsolve |  | 3.04 | 3.12 | 0.12 | 0.15 (9) | 659 / 1.79 | - | 1.78 | 0.48 | 0.12 / 0.12 | yes (1/1) | complete; ref 3e-16 |
| fresh-23-blocks-complex-ghep | 16384 | GHEP | k=28 @ -0.375 | hsolve |  | 3.00 | 3.08 | 0.02 | 0.16 (7) | 673 / 1.94 | - | 2.48 | 0.24 | 0.17 / 0.17 | yes (1/1) | complete; ref 4e-16 |
| fresh-24-coupled-real-hep | 8192 | HEP | k=7 @ 1.907e-06 | hsolve |  | 0.13 | 0.17 | 0.01 | 0.02 (5) | 178 / 0.06 | - | 0.08 | 0.01 | 0.04 / 0.04 | yes (1/1) | complete; ref 9e-17 |
| fresh-25-coupled-real-hep | 12288 | HEP | k=11 @ 8192 | hsolve |  | 0.29 | 0.37 | 0.04 | 0.04 (4) | 355 / 0.12 | - | 0.15 | 0.02 | 0.06 / 0.06 | yes (1/1) | complete; ref 9e-17 |
| fresh-26-coupled-real-ghep | 16384 | GHEP | k=19 @ -0.375 | hsolve |  | 0.45 | 0.57 | 0.02 | 0.05 (5) | 392 / 0.16 | - | 0.27 | 0.03 | 0.09 / 0.09 | yes (1/1) | complete; ref 3e-16 |
| fresh-27-coupled-real-ghep | 8192 | GHEP | k=28 @ -0.375 | hsolve |  | 0.22 | 0.32 | 0.01 | 0.02 (4) | 267 / 0.06 | - | 0.12 | 0.02 | 0.07 / 0.07 | yes (1/1) | complete; ref 6e-16 |
| fresh-28-coupled-complex-hep | 12288 | HEP | k=7 @ 1.907e-06 | hsolve |  | 1.38 | 1.47 | 0.06 | 0.15 (7) | 577 / 0.80 | - | 0.99 | 0.15 | 0.10 / 0.10 | yes (1/1) | complete; ref 9e-17 |
| fresh-29-coupled-complex-hep | 16384 | HEP | k=11 @ 8192 | hsolve |  | 3.68 | 3.78 | 0.06 | 0.27 (10) | 1012 / 1.68 | - | 2.94 | 0.37 | 0.18 / 0.18 | yes (1/1) | complete; ref 1e-16 |
| fresh-30-coupled-complex-ghep | 8192 | GHEP | k=19 @ -0.375 | hsolve |  | 1.17 | 1.27 | 0.04 | 0.13 (8) | 619 / 0.57 | - | 0.77 | 0.18 | 0.10 / 0.10 | yes (1/1) | complete; ref 4e-16 |
| fresh-31-coupled-complex-ghep | 12288 | GHEP | k=28 @ -0.375 | hsolve |  | 2.26 | 2.37 | 0.03 | 0.19 (8) | 788 / 1.21 | - | 1.42 | 0.55 | 0.16 / 0.16 | yes (1/1) | complete; ref 6e-16 |
| validation-00-coupled-real-hep | 3072 | HEP | k=11 @ 0.0005859 | hsolve |  | 0.06 | 0.12 | 0.00 | 0.02 (5) | 218 / 0.02 | - | 0.03 | 0.00 | 0.03 / 0.03 | yes (1/1) | complete; ref 1e-16 |
| validation-01-coupled-complex-hep | 7168 | HEP | k=15 @ 0.0005859 | hsolve |  | 0.93 | 1.00 | 0.04 | 0.14 (7) | 631 / 0.48 | - | 0.59 | 0.15 | 0.08 / 0.08 | yes (1/1) | complete; ref 1e-16 |
| validation-02-coupled-real-ghep | 9216 | GHEP | k=23 @ -0.2 | hsolve |  | 0.22 | 0.27 | 0.02 | 0.03 (5) | 295 / 0.07 | - | 0.13 | 0.02 | 0.08 / 0.08 | yes (1/1) | complete; ref 3e-16 |
| validation-03-coupled-complex-ghep | 3072 | GHEP | k=31 @ -0.2 | hsolve |  | 0.45 | 0.52 | 0.01 | 0.05 (7) | 491 / 0.19 | - | 0.27 | 0.11 | 0.09 / 0.08 | yes (1/1) | complete; ref 4e-16 |
| validation-04-coupled-real-hep | 7168 | HEP | k=11 @ 38.4 | hsolve |  | 0.12 | 0.17 | 0.01 | 0.02 (4) | 298 / 0.06 | - | 0.08 | 0.01 | 0.04 / 0.04 | yes (1/1) | complete; ref 1e-16 |
| validation-05-coupled-complex-hep | 9216 | HEP | k=15 @ 38.4 | hsolve |  | 1.25 | 1.32 | 0.04 | 0.17 (9) | 688 / 0.67 | - | 0.79 | 0.23 | 0.11 / 0.11 | yes (1/1) | complete; ref 1e-16 |
| validation-06-coupled-real-ghep | 3072 | GHEP | k=23 @ -0.2 | hsolve |  | 0.08 | 0.12 | 0.01 | 0.01 (4) | 211 / 0.02 | - | 0.04 | 0.01 | 0.04 / 0.04 | yes (1/1) | complete; ref 2e-16 |
| validation-07-coupled-complex-ghep | 7168 | GHEP | k=31 @ -0.2 | hsolve |  | 1.64 | 1.72 | 0.05 | 0.11 (8) | 764 / 0.73 | - | 0.97 | 0.46 | 0.14 / 0.14 | yes (1/1) | complete; ref 5e-16 |
