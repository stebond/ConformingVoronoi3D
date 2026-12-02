Conforming Voronoi engine (C++)
===============================
C++ port of the Python prototypes (proto3/6/8/9/10): Voronoi grids conforming to PLY surfaces in the unit box,
with region labels, optimised seed positions and controlled cell quality.

Files
  conforming_engine.cpp   whole engine (plain C interface, ctypes/ParaView compatible), uses Voro++ (voro/, patched copy of the plugin)
  build_conforming.sh / build_conforming.bat   g++ / MSVC build (OpenMP)
  confeng.py              ctypes wrapper (Engine = energy/gradient/metrics, Pipeline = everything from PLY files)
  run_pipeline.py         example: python run_pipeline.py <folder with surface_*.ply> fault|ms <output prefix>
                          (env N, MAXIT, SEED, THREADS) e.g. the input/ folder of example_fault (5 surfaces) or example_multi_surface (3)

What is in C++
  * PLY reader (ascii / binary little+big endian, polygons triangulated), area-uniform surface sampling with smooth normals
  * kd-tree (nearest, k-nearest, radius), smooth Gaussian local planes, region labels with 'not applicable' surfaces (pieces ending on a fault)
  * seeds: blue-noise frozen pairs on every surface, free seeds with a forbidden band, Lloyd on the free seeds (Voro++)
  * energy E = E_CVT + lam*V_cut + mu*P_face + nu*P_vol and its analytic gradient (CVT, volume uniformity, small faces,
    cut volume with frozen local planes), OpenMP over cells and faces
  * bound-constrained L-BFGS (frozen pair seeds are not variables)
  * metrics: cut volume, Monte-Carlo wrong-region fraction, aspect ratio, small faces, cell volume CV
  Open (still Python): ParaView/VTK output of the cells, curvature-adaptive spacing (not useful), collapse of small faces.

Validation against the Python prototypes (same seeds and labels, 1200 seeds)
  energy, cut fraction, aspect, face counts: agree to ~1e-14; gradient on free seeds: 1e-13 (1e-9 with degenerate vertices)
  (the gradient on frozen pair seeds is a one-sided derivative at a kink and is not used)
Timing: see benchmark_comparison.md (Python 100 min -> C++ 60 s on 2 cores, same case and same quality)


=== VTK / ParaView link ===
* pipeline.export_vtk(P,S,fixed,res,"prefix") writes prefix_cells.vtu (VTK_POLYHEDRON cells; arrays region, seed_id, on_surface,
  volume, wrong_volume, aspect_ratio, n_faces, label_k) and prefix_seeds.vtp (seeds, fixed/free).  Open directly in ParaView.
* paraview_show.py:  pvpython paraview_show.py prefix_cells.vtu out.png   (cutaway coloured by region; cells are removed whole,
  not geometrically clipped, because Clip on polyhedra is unreliable).
* ConformingVoronoiPlugin.py: Tools > Manage Plugins > Load New..., then Sources > Conforming Voronoi.  Surfaces = one PLY per line
  as  path[,vref,vsign].  Keep confeng.py and the compiled library in the same folder.  example_output/ holds a sample result.
* After every run the plugin writes a calculation report to the ParaView Output Messages window (View > Output Messages):
  processor and threads, timings, cut / wrong-region fractions, aspect ratio, small faces, volume check, cells per region, warnings.
* OutputFolder / BaseName (plugin): the run writes <BaseName>_cells.vtu, <BaseName>_seeds.vtp and <BaseName>_report.txt (same text as the
  Output Messages window, plus date, seed and samples) into OutputFolder; if empty, a temporary folder is used (its path is in the report).
* Sources > Conforming Voronoi Example (plugin): runs a bundled test case with default parameters.  Choose Case (multi-surface with 3 PLY,
  or fault with 5 PLY, both in examples/), Cells, Threads, OutputFolder, press Apply.  Output files are example_<case>_cells.vtu / _seeds.vtp / _report.txt.
  Keep the examples/ folder next to ConformingVoronoiPlugin.py.

=== Domain, pipeline surfaces (version 2) ===
* The domain can be any box (engine normalises it to volume 1, isotropic): DomainMode = "Bounds of the surfaces" (union of the surface bounds)
  or "Custom box" with Bounds = xmin,xmax,ymin,ymax,zmin,zmax.  Output cells are in world coordinates (volume arrays in world units).
* Filters > Conforming Voronoi takes the PolyData objects of the pipeline: select them (Ctrl-click) before applying, or Edit > Change Input...
  (check-box list of all pipeline objects).  Surface i = i-th input (0-based, same index as label_i in the output).
  FaultLimits: lines "i, j, s" = surface i exists only where surface j has side s (+1/-1), e.g. fault example: 0,4,-1 / 1,4,-1 / 2,4,1 / 3,4,1.
* Sources > Conforming Voronoi (PLY files) = same calculation with PLY paths (path[,vref,vsign]).
* Engine API additions: ce_set_box, ce_load_surface_mesh (triangle arrays instead of PLY files).  Rebuild the DLL with build_conforming.bat.
* Progress: the ParaView progress bar shows the stage (reading surfaces, surface seeds, Lloyd, L-BFGS iteration n / max with the current energy,
  final metrics, Monte-Carlo check, writing files).  The Abort button of ParaView stops the calculation at the next step (no output is produced).
  The engine library must be rebuilt (ce_run reports more stages).

=== Benchmark ===
* benchmark_paraview.py runs the engine for an increasing number of cells (default 1000, 2000, 5000, 10000, 15000, 20000) on the fault example,
  writes benchmark_results/benchmark_results.csv, benchmark_report.txt (table, scaling exponents, machine) and benchmark_plot.png.
  ParaView GUI: Tools > Python Shell > Run Script (the GUI is blocked meanwhile; progress goes to Output Messages / benchmark_log.txt).
  Command line: pvpython benchmark_paraview.py --sizes 1000,5000,20000 --case fault|multi --maxit 80 --threads 1,4,0 --max-seconds 3600
  Columns: seeds (surface seeds + Lloyd), setup (reference energy, initial check), optim (L-BFGS), metrics (final quality + Monte-Carlo), export (VTK).
* 3D screenshot of every run (cutaway coloured by region, legend, title): benchmark_screenshot_N<cells>.png, default 1800x1500 px; --shot-size 3600x3000 for
  print, --no-shots to skip.  The rendering code is pv_render.py (render_cells), also used by paraview_show.py (pvpython paraview_show.py cells.vtu out.png [w h]).
* benchmark_results_sandbox/: example run (2 cores, Linux sandbox) up to 10000 cells with the screenshots (2400x2000): 66 s at 1000, 148 s at 5000, 202 s at 10000.

=== Windows / OneDrive / ParaView GUI robustness (version 3) ===
* All file work of the C++ engine and of the VTK readers/writers is done in an ASCII temporary folder and the result is then moved to the destination:
  folders with accents (Università), spaces, OneDrive or very long paths now work.  Input PLY files with such paths are copied to a temporary ASCII file.
* 3D screenshots are rendered by a separate pvbatch/pvpython process (found next to paraview.exe, or set PARAVIEW_BIN to the ParaView bin folder), so that the
  ParaView GUI is not used for rendering (black images / crashes in the GUI).  If that fails a plain-VTK offscreen renderer is used.  benchmark_log.txt says which one was used
  and, if the program crashes inside a library, contains the Python stack (faulthandler).


AUTOMATIC SURFACE LIMITS (v. 27 Oct)
-------------------------------------
The user does not have to give labels any more. With the property AutomaticLimits (default on) the plugin detects which surfaces END ON another
surface (e.g. horizons cut by a fault): if a sizeable part of the open boundary of surface i lies on surface j (and not the reverse), surface i is
limited by j and is kept on the side where its interior lies. The result is listed in the report ("Surface limits").
The text field FaultLimits is only a manual override, one line per surface "i, j, s" (0-based; surface i exists only where surface j has side s = +1/-1);
it is normally left empty. In the PLY-files source the optional "path, vref, vsign" suffix is also an override.
Limitation: a surface can end on only one other surface; surfaces touching each other mutually are reported and left unlimited.

FILTER INPUT (single Apply)
---------------------------
Change Input... is only enabled after a first Apply, so a new filter first runs on one surface. To avoid this: open all the surfaces, select them (Ctrl-click),
apply Filters > Group Datasets, then apply Conforming Voronoi to the group (every block is one surface). The order of the blocks is the order of the surfaces
(it defines the region numbering; the legend in the report tells the side of every surface for each region).


=== ConformingVoronoi3D (27 Oct) ===
This folder is the release layout of the plugin (copy of cpp_engine, which is kept unchanged as a backup).
* Docs/ConformingVoronoi3D_Manual.docx   extended user and technical manual (Docs/build_manual.py regenerates it; needs python-docx).
* Docs/figures/                          figures of the manual: FigGUI##_*.png (snapshots made by hand, list in Appendix A of the manual) and
                                         FigBench##_*.png (written by benchmark_paraview.py: the same files are used in the manual and in the paper).
* benchmark_paraview.py now copies the numbered figures to Docs/figures (option --fig-dir): FigBench01..07 = 3D views for 1000, 2000, 5000, 10000, 20000, 50000,
  100000 cells, FigBench08 = time/quality plot.  After running the benchmark and adding the FigGUI files run:  python Docs\build_manual.py
* Build the engine here with build_conforming.bat and keep the DLL next to ConformingVoronoiPlugin.py and confeng.py.

=== Regular Cartesian grid comparison (28 Oct) ===
benchmark_cartesian.py : wrong-region volume of a regular n x n x n grid (n = round(N^(1/3))), no optimisation, same engine functions as the conforming benchmark;
  writes benchmark_cartesian_results/ (csv, report, screenshots) and Docs/figures/FigCart01..07 (cut-away views) and FigCart08_comparison.png
  (wrong-region % versus number of cells, Cartesian and conforming Voronoi on the same axes; reads benchmark_results/benchmark_results.csv).
  pvpython benchmark_cartesian.py   (run the conforming benchmark first)
