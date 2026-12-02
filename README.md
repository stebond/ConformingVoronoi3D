# Conforming Voronoi 3D

[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.24745954.svg)](https://doi.org/10.5281/zenodo.24745954)

Open-source ParaView plugin with a C++ engine (based on Voro++) that generates 3D Voronoi grids
approximately conforming to a set of triangulated geological surfaces (horizons, faults), with
automatic region labels and controlled cell quality. Companion of
[Voronoi3D](https://github.com/stebond/Voronoi3D-ParaView).

## Install (ready-made)
Download the archive for your system from the latest [Release](../../releases/latest), unpack it, then in ParaView:
`Tools > Manage Plugins > Load New...` and select `ConformingVoronoiPlugin.py`
(keep `confeng.py`, the engine library and the `examples/` folder next to it).
Then use `Sources > Conforming Voronoi Example` or `Filters > Conforming Voronoi`. See `Docs/` for the manual.

## Build the engine yourself
- Windows (MSVC): open "x64 Native Tools Command Prompt for VS", run `build_conforming.bat`
- Linux / macOS: `sh build_conforming.sh` (needs g++ and OpenMP)

## Command line
    pip install numpy
    N=1200 MAXIT=80 python run_pipeline.py examples/fault fault out/fault

## Benchmarks
`benchmark_paraview.py` and `benchmark_cartesian.py` (run with `pvpython`) reproduce the timing and
wrong-region results of the paper.

## Releases
Pushing a tag `vX.Y.Z` (or publishing a release) builds the engine for Windows, Linux and macOS, runs a
smoke test and attaches the ready-to-use archives to the release (`.github/workflows/build-release.yml`).

## Licence
MIT (see `LICENSE`); the bundled Voro++ sources keep their modified BSD licence (`voro/LICENSE`).

## Citation
If you use this software, please cite it via the Zenodo record (all versions: https://doi.org/10.5281/zenodo.24745954) or use the *Cite this repository* button (`CITATION.cff`).
