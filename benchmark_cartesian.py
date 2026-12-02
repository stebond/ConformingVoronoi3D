# -*- coding: utf-8 -*-
"""
Comparison with a REGULAR CARTESIAN grid: volume assigned to the wrong region, same measure as for the conforming Voronoi grids.

For every target number of cells N the script builds the regular grid of n x n x n cubes, n = round(N^(1/3)) (1000 -> 10^3, 10000 -> 22^3, ...), puts one seed at the centre of every cube
(the Voronoi cells of such seeds are exactly the cubes), gives every cube the region of its centre (labels of all the surfaces, with the same limits / 'not applicable' rules as the
conforming grids) and measures, with the SAME engine functions used for the conforming grids,
    * wrong-region fraction (Monte Carlo, 10^6 points)  = fraction of the volume whose region differs from the true region (the quantity called wrong% in the benchmark),
    * cut-volume fraction (local-plane estimate), cell aspect ratio, number of faces.
There is NO optimisation: the seeds are fixed on the regular lattice.  The result is compared with the conforming Voronoi benchmark (benchmark_results/benchmark_results.csv)
and written to  benchmark_cartesian_results/ :  cartesian_results.csv, cartesian_report.txt, 3D screenshots (same cut-away view as the conforming grids) and the comparison plot.

Run with the Python of ParaView (as the other benchmark) or with any Python having numpy + the compiled engine:
    pvpython benchmark_cartesian.py [--case fault|multi] [--sizes 1000,2000,5000,10000,20000,50000,100000] [--compare path/to/benchmark_results.csv]
                                    [--mc 1000000] [--threads 0] [--no-shots] [--shot-size 1800x1500] [--out folder] [--fig-dir folder]
Numbered figures (also copied to --fig-dir, default Docs/figures if present, like the Voronoi benchmark):
    FigCart01_N1000.png ... FigCart07_N100000.png   cut-away views of the Cartesian grids   |   FigCart08_comparison.png   wrong-region fraction versus number of cells, Cartesian and conforming Voronoi
"""
import os, sys, time, csv, argparse, datetime, platform, builtins, shutil
_max, _min, _sum, _abs, _round = builtins.max, builtins.min, builtins.sum, builtins.abs, builtins.round
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE)
CASES = {"fault": ("fault", 5, {0: 4, 1: 4, 2: 4, 3: 4}, {0: -1, 1: -1, 2: 1, 3: 1}), "multi": ("multi_surface", 3, {}, {})}
FIG_SIZES = [1000, 2000, 5000, 10000, 20000, 50000, 100000]


def _read_vtu(path):
    from vtkmodules.vtkIOXML import vtkXMLUnstructuredGridReader
    rd = vtkXMLUnstructuredGridReader(); rd.SetFileName(path); rd.Update(); return rd.GetOutput()


def region_map_from(ref_vtu, K):
    """{(label_0..label_K-1): region id} of a conforming-Voronoi cells file, so that the Cartesian figures use the SAME region numbers (and colours) as the Voronoi ones"""
    import numpy as np
    from vtkmodules.util.numpy_support import vtk_to_numpy as v2n
    g = _read_vtu(ref_vtu); cd = g.GetCellData(); reg = v2n(cd.GetArray("region")); L = np.stack([v2n(cd.GetArray("label_%d" % k)) for k in range(K)], 1); m = {}
    for t, rr in zip(map(tuple, L.tolist()), reg.tolist()): m.setdefault(t, int(rr))
    return m


def renumber_regions(vtu, K, mapping):
    """rewrites the array 'region' of a cells file with the numbering in mapping (label combination -> id); unknown combinations get new ids"""
    import numpy as np
    from vtkmodules.util.numpy_support import vtk_to_numpy as v2n, numpy_to_vtk as n2v
    from vtkmodules.vtkIOXML import vtkXMLUnstructuredGridWriter
    g = _read_vtu(vtu); cd = g.GetCellData(); L = np.stack([v2n(cd.GetArray("label_%d" % k)) for k in range(K)], 1); m = dict(mapping); nxt = (max(m.values()) + 1) if m else 0; new = np.zeros(len(L), dtype=np.intc)
    for i, t in enumerate(map(tuple, L.tolist())):
        if t not in m: m[t] = nxt; nxt += 1
        new[i] = m[t]
    arr = n2v(new, deep=True); arr.SetName("region"); cd.RemoveArray("region"); cd.AddArray(arr)
    wr = vtkXMLUnstructuredGridWriter(); wr.SetFileName(vtu); wr.SetInputData(g); wr.SetDataModeToBinary(); wr.Write()


def main(argv=None):
    ap = argparse.ArgumentParser(description="Regular Cartesian grid: wrong-region volume (comparison with the conforming Voronoi grids)")
    ap.add_argument("--case", default="fault"); ap.add_argument("--sizes", default=",".join(str(x) for x in FIG_SIZES)); ap.add_argument("--mc", type=int, default=1000000)
    ap.add_argument("--threads", type=int, default=0); ap.add_argument("--out", default=os.path.join(HERE, "benchmark_cartesian_results")); ap.add_argument("--no-shots", action="store_true")
    ap.add_argument("--shot-size", default="1800x1500"); ap.add_argument("--fig-dir", default=""); ap.add_argument("--compare", default=os.path.join(HERE, "benchmark_results", "benchmark_results.csv"))
    ap.add_argument("--keep-vtu", action="store_true"); ap.add_argument("--ref-vtu", default="", help="conforming-Voronoi cells file (default: the .vtu kept in the folder of --compare); its region numbering is used for the figures")
    a, _ = ap.parse_known_args(argv if argv is not None else sys.argv[1:])
    import numpy as np, confeng
    figdir = a.fig_dir or (os.path.join(HERE, "Docs", "figures") if os.path.isdir(os.path.join(HERE, "Docs")) else "")
    if figdir: os.makedirs(figdir, exist_ok=True)
    os.makedirs(a.out, exist_ok=True)
    sizes = [int(x) for x in a.sizes.replace(";", ",").split(",") if x.strip()]
    folder, ns, vref, vsg = CASES[a.case]; exdir = os.path.join(HERE, "examples", folder)
    plys = [os.path.join(exdir, "surface_%d.ply" % k) for k in range(ns)]
    print("=" * 70); print("Cartesian grid benchmark   %s   case %s (%d surfaces)" % (datetime.datetime.now().isoformat(timespec="seconds"), a.case, ns))
    print("Machine: %s, %d logical cores, %s" % (confeng.cpu_name(), os.cpu_count() or 1, platform.platform())); print("=" * 70)
    refmap = None; ref = a.ref_vtu
    if not ref:
        import glob; fl = sorted(glob.glob(os.path.join(os.path.dirname(a.compare), "*_cells.vtu"))); ref = fl[-1] if fl else ""
    if ref and os.path.isfile(ref):
        try: refmap = region_map_from(ref, ns); print("Region numbering taken from", ref)
        except Exception as ex: print("(cannot read the reference region numbering: %s)" % ex)
    rows = []
    for N in sizes:
        n = _max(2, int(_round(N ** (1.0 / 3.0)))); Nc = n ** 3; t0 = time.time()
        try:
            pl = confeng.Pipeline(plys, vref, vsg, M=_max(30000, int(2.5 * N)), threads=a.threads, seed=0)
            pl.set_sigma(N)                                         # same smoothing of the local surface planes as the conforming grid of the same nominal size
            g = (np.arange(n) + 0.5) / n; X, Y, Z = np.meshgrid(g, g, g, indexing="ij"); P = np.stack([X.ravel(), Y.ravel(), Z.ravel()], 1)
            S = pl.sides(P)                                         # region labels of the cube centres (limits of the surfaces included)
            t1 = time.time(); mc = pl.mc_cut(P, S, M=a.mc, seed=5); t_mc = time.time() - t1
            Aref = (1.0 / n) ** 2; w = np.array([1.0, 0.0, 0.0, 0.6], float)
            t1 = time.time(); r = pl.eval(P, S, w, Aref, grad=False, cells=True, areas_cap=0); t_ev = time.time() - t1
            regs = {}
            for row in S: regs[tuple(row)] = regs.get(tuple(row), 0) + 1
            row = dict(N_target=N, n=n, N_cart=Nc, mc_wrong=float(mc), cut=float(r["Vcut"]), aspect_max=float(np.max(r["asp"])), aspect_mean=float(np.mean(r["asp"])), n_faces=int(r["nf"]), n_regions=len(regs),
                       cv_volume=float(np.std(r["vol"]) / np.mean(r["vol"])), t_mc=t_mc, t_eval=t_ev, t_total=time.time() - t0, status="ok")
            print("N=%-7d -> %d^3 = %-7d cells: wrong-region %.3f %%  (cut-volume estimate %.3f %%, aspect %.2f, %d regions, %.1f s)" % (N, n, Nc, 100 * row["mc_wrong"], 100 * row["cut"], row["aspect_max"], row["n_regions"], row["t_total"]))
            if not a.no_shots:
                try:
                    import pv_render
                    v = os.path.join(a.out, "cartesian_N%d_cells.vtu" % N)
                    E0 = float(r["Ecvt"]); res = dict(E_cvt0=E0 if E0 > 0 else 1.0, Aref=Aref); pl.last = dict(lam=1.0, mu=0.0, nu=0.0, tau=0.6)
                    v, s_ = pl.export_vtk(P, S, np.zeros(len(P), bool), res, os.path.join(a.out, "cartesian_N%d" % N))
                    if refmap: renumber_regions(v, ns, refmap)
                    w_, h_ = [int(x) for x in a.shot_size.lower().split("x")]
                    png = pv_render.render_cells(v, os.path.join(a.out, "cartesian_screenshot_N%d.png" % N), size=(w_, h_), title="%s case, regular Cartesian grid %d x %d x %d = %d cells" % (a.case, n, n, n, Nc))
                    print("   screenshot: %s (via %s)" % (png, pv_render.render_cells.method))
                    if figdir:
                        fn = os.path.join(figdir, "FigCart%02d_N%d.png" % ((FIG_SIZES.index(N) + 1) if N in FIG_SIZES else 9 + len(rows), N)); shutil.copyfile(png, fn)
                    if not a.keep_vtu:
                        for f in (v, s_):
                            try: os.remove(f)
                            except OSError: pass
                except Exception as ex: print("   (screenshot failed: %s)" % ex)
        except Exception as ex:
            print("N=%d FAILED: %s" % (N, ex)); row = dict(N_target=N, n=n, N_cart=Nc, status="error: %s" % ex)
        rows.append(row)
    ok = [r for r in rows if r.get("status") == "ok"]
    cols = ["N_target", "n", "N_cart", "mc_wrong", "cut", "aspect_max", "aspect_mean", "n_faces", "n_regions", "cv_volume", "t_mc", "t_eval", "t_total", "status"]
    with open(os.path.join(a.out, "cartesian_results.csv"), "w", newline="") as f:
        w = csv.writer(f); w.writerow(cols)
        for r in rows: w.writerow([("%.6g" % r[c] if isinstance(r.get(c), float) else r.get(c, "")) for c in cols])
    vor = {}
    if os.path.isfile(a.compare):
        for r in csv.DictReader(open(a.compare)):
            if r.get("status") == "ok": vor[int(r["N"])] = (float(r["mc_end"]), float(r["cut_end"]))
    L = ["", "WRONG-REGION VOLUME: regular Cartesian grid versus conforming Voronoi grid (fraction of the model volume, %)",
         "%8s %10s %12s %12s %10s %10s" % ("N", "Cartesian", "Cart. cells", "Cart. wrong%", "Voronoi%", "ratio")]
    for r in ok:
        v = vor.get(r["N_target"]); L.append("%8d %10s %12d %12.3f %10s %10s" % (r["N_target"], "%d^3" % r["n"], r["N_cart"], 100 * r["mc_wrong"], ("%.3f" % (100 * v[0])) if v else "-", ("%.1f" % (r["mc_wrong"] / v[0])) if v and v[0] > 0 else "-"))
    if len(ok) >= 2:
        lg = np.log([r["N_cart"] for r in ok]); k = np.polyfit(lg, np.log([r["mc_wrong"] for r in ok]), 1)[0]; L.append("Cartesian grid: wrong-region fraction ~ N^%.2f (theory for a staircase approximation of a surface: N^-1/3)" % k)
        vv = [(N, vor[N][0]) for N in sorted(vor)]
        if len(vv) >= 2: L.append("Conforming Voronoi: wrong-region fraction ~ N^%.2f" % np.polyfit(np.log([x[0] for x in vv]), np.log([x[1] for x in vv]), 1)[0])
    L.append("The Cartesian grid uses n^3 cells, n = round(N^(1/3)); no optimisation, seeds fixed on the lattice; same engine functions, same Monte-Carlo points and surface samples as the conforming benchmark.")
    print("\n".join(L))
    with open(os.path.join(a.out, "cartesian_report.txt"), "w", encoding="utf-8") as f:
        f.write("Cartesian grid benchmark %s\nCase %s\nMachine: %s, %d logical cores, %s\n" % (datetime.datetime.now().isoformat(timespec="seconds"), a.case, confeng.cpu_name(), os.cpu_count() or 1, platform.platform())); f.write("\n".join(L) + "\n")
    try:
        import matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
        fig, ax = plt.subplots(figsize=(6.2, 4.4))
        ax.loglog([r["N_cart"] for r in ok], [100 * r["mc_wrong"] for r in ok], "s-", color="#c0392b", label="regular Cartesian grid")
        if vor: ax.loglog(sorted(vor), [100 * vor[N][0] for N in sorted(vor)], "o-", color="#1f5fa8", label="conforming Voronoi grid")
        ax.set_xlabel("number of cells"); ax.set_ylabel("volume in the wrong region (%)"); ax.grid(True, which="both", alpha=.3); ax.legend(); ax.set_title("Volume error with respect to the surfaces"); fig.tight_layout()
        p = os.path.join(a.out, "cartesian_comparison.png"); fig.savefig(p, dpi=150); print("plot:", p)
        if figdir and len(ok) >= 3: shutil.copyfile(p, os.path.join(figdir, "FigCart08_comparison.png"))
    except Exception as ex: print("(no plot: %s)" % ex)
    confeng.cleanup_tmp(); return rows


if __name__ == "__main__" or "paraview" in sys.modules:
    main()
