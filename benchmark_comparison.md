# Python vs C++ on the same case (fault, 5 surfaces, 1200 seeds, 80 L-BFGS iterations)

Weights: lam=10, mu=1000, nu=30, tau=0.6.  Machine: 2-core cloud VM, nothing else running.

| | Python (SciPy/Qhull) | C++ 1 thread | C++ 2 threads |
|---|---|---|---|
| Whole run (PLY surfaces -> final seeds + metrics) | 6006 s (100 min) | 117.5 s | 60.5 s |
| Seed generation | 150 s | 6.6 s | 4.7 s |
| L-BFGS (80 iterations) | 5624 s (246 evaluations) | 85.7 s (280 evaluations) | 42.5 s (280 evaluations) |
| One energy + gradient evaluation | 22.9 s | 0.31 s | 0.15 s |
| Speed-up on the whole run | 1x | 51x | 99x |
| Speed-up per evaluation | 1x | 75x | 150x |

Result quality (random numbers differ, so the starting seeds differ)

| | Python | C++ |
|---|---|---|
| Cut volume (local-plane estimate) | 1.118 % | 1.114 % |
| Monte-Carlo wrong-region fraction | 0.806 % | 0.813 % |
| Aspect ratio, maximum | 3.10 | 3.10 |
| Faces < 5 % of the median area | 685 / 7495 | 724 / 7598 |

The C++ evaluation itself is identical to the Python one (energy, cut, aspect, faces: ~1e-14; gradient on free seeds: 1e-13).
Part of the C++ whole-run time is the final 1M-point Monte-Carlo check and the PLY sampling (~10 s), not the optimisation.
