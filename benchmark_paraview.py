# -*- coding: utf-8 -*-
"""
Benchmark of the conforming Voronoi engine for an increasing number of cells (default 1000 ... 100000).

Run it with the Python of ParaView, so that the same interpreter / libraries used by the plugin are measured:
    * ParaView GUI :  Tools > Python Shell > Run Script... > benchmark_paraview.py     (the GUI is blocked while it runs; progress is written to the
                      Output Messages window and to benchmark_results/benchmark_log.txt)
    * command line :  "C:\\Program Files\\ParaView 5.10.1-Windows-Python3.9-msvc2017-AMD64\\bin\\pvpython.exe" benchmark_paraview.py [options]
Options (command line or the BENCH_* environment variables):
    --case fault|multi      test case (default fault: 5 surfaces, 6 regions)           BENCH_CASE
    --sizes 1000,2000,...   numbers of cells                                            BENCH_SIZES
    --maxit 80              maximum L-BFGS iterations                                   BENCH_MAXIT
    --threads 0             threads (0 = all cores); a list "1,2,4,0" repeats the sizes for each value   BENCH_THREADS
    --max-seconds 7200      a run exceeding this time is cancelled and the benchmark goes on   BENCH_MAXSEC
    --out folder            output folder (default: benchmark_results next to this script)    BENCH_OUT
    --keep-vtu              keep the .vtu/.vtp of every run (default: only the largest)
    --no-shots              do not make the 3D ParaView screenshot of each run (default: benchmark_screenshot_N<cells>.png, cutaway coloured by region)
    --shot-size 1800x1500   screenshot size in pixels (use e.g. 3600x3000 for print)
    --fig-dir folder        numbered figures of the manual / paper are also copied here (default: Docs/figures next to this script, if it exists)    BENCH_FIGDIR
Results: benchmark_results.csv, benchmark_report.txt (table + scaling exponents + machine), benchmark_plot.png (if matplotlib is available).
NUMBERED FIGURES (identical to the ones used in Docs/ConformingVoronoi3D_Manual.docx and in the paper, so that nothing is duplicated):
    FigBench01_N1000.png ... FigBench07_N100000.png   3D cutaway of the fault case for N = 1000, 2000, 5000, 10000, 20000, 50000, 100000 cells
    FigBench08_timing_quality.png                     computation time and quality versus number of cells
    (a size not in this list gets the next free number from FigBench09 on.)  The plain benchmark_screenshot_N*.png / benchmark_plot.png are still written to --out.
"""
import os, sys, time, csv, argparse, datetime, platform, builtins
_max, _min, _sum, _abs, _round, _all, _any = builtins.max, builtins.min, builtins.sum, builtins.abs, builtins.round, builtins.all, builtins.any   # pvpython may shadow these names with numpy versions


def _here():
    try: return os.path.dirname(os.path.abspath(__file__))
    except NameError:
        for p in (os.getcwd(), os.path.join(os.getcwd(), "cpp_engine")):
            if os.path.isfile(os.path.join(p, "confeng.py")): return p
        raise RuntimeError("cannot locate confeng.py: set the ParaView working directory to the cpp_engine folder or run the script with pvpython")


HERE = _here(); sys.path.insert(0, HERE)
CASES = {"fault": ("fault", 5, {0: 4, 1: 4, 2: 4, 3: 4}, {0: -1, 1: -1, 2: 1, 3: 1}), "multi": ("multi_surface", 3, {}, {})}
_logfile = None
FIG_SIZES = [1000, 2000, 5000, 10000, 20000, 50000, 100000]       # figure number = position in this list (FigBench01 ...); FigBench08 = plot


def fig_name(N, extra):
    i = FIG_SIZES.index(N) + 1 if N in FIG_SIZES else 8 + 1 + _sum(1 for k in extra if k not in FIG_SIZES)
    return "FigBench%02d_N%d.png" % (i, N)


def blog(text=""):
    print(text); sys.stdout.flush()
    try:
        from vtkmodules.vtkCommonCore import vtkOutputWindow
        vtkOutputWindow.GetInstance().DisplayText(text + "\n")
    except Exception: pass
    if _logfile:
        _logfile.write(text + "\n"); _logfile.flush()


def rss_mb():
    try:
        import psutil; return psutil.Process().memory_info().rss / 1e6
    except Exception: pass
    try:
        if os.name == "nt":
            import ctypes, ctypes.wintypes as w
            class PMC(ctypes.Structure): _fields_ = [("cb", w.DWORD), ("PageFaultCount", w.DWORD), ("PeakWorkingSetSize", ctypes.c_size_t), ("WorkingSetSize", ctypes.c_size_t),
                                                       ("QuotaPeakPagedPoolUsage", ctypes.c_size_t), ("QuotaPagedPoolUsage", ctypes.c_size_t), ("QuotaPeakNonPagedPoolUsage", ctypes.c_size_t),
                                                       ("QuotaNonPagedPoolUsage", ctypes.c_size_t), ("PagefileUsage", ctypes.c_size_t), ("PeakPagefileUsage", ctypes.c_size_t)]
            k32 = ctypes.WinDLL("kernel32", use_last_error=True); ps = ctypes.WinDLL("psapi", use_last_error=True)
            k32.GetCurrentProcess.restype = ctypes.c_void_p; ps.GetProcessMemoryInfo.argtypes = [ctypes.c_void_p, ctypes.POINTER(PMC), w.DWORD]; ps.GetProcessMemoryInfo.restype = w.BOOL
            pmc = PMC(); pmc.cb = ctypes.sizeof(pmc)
            if not ps.GetProcessMemoryInfo(k32.GetCurrentProcess(), ctypes.byref(pmc), pmc.cb): return float("nan")
            return pmc.PeakWorkingSetSize / 1e6
        import resource; return resource.getrusage(resource.RUSAGE_SELF).ru_maxrss / 1e3
    except Exception: return float("nan")


def total_ram_gb():
    """installed physical memory in GB (nan if unknown)"""
    try:
        import psutil; return psutil.virtual_memory().total / 2**30
    except Exception: pass
    try:
        if os.name == "nt":
            import ctypes
            class MS(ctypes.Structure): _fields_ = [("l", ctypes.c_ulong), ("ml", ctypes.c_ulong), ("tp", ctypes.c_ulonglong), ("ap", ctypes.c_ulonglong), ("tpf", ctypes.c_ulonglong), ("apf", ctypes.c_ulonglong), ("tv", ctypes.c_ulonglong), ("av", ctypes.c_ulonglong), ("ae", ctypes.c_ulonglong)]
            m = MS(); m.l = ctypes.sizeof(m); ctypes.windll.kernel32.GlobalMemoryStatusEx(ctypes.byref(m)); return m.tp / 2**30
        for ln in open("/proc/meminfo"):
            if ln.startswith("MemTotal"): return int(ln.split()[1]) / 2**20
    except Exception: pass
    return float("nan")


def paraview_version():
    try:
        import paraview; return paraview.__version__
    except Exception: pass
    try:
        from paraview.modules.vtkRemotingCore import vtkPVVersion; return "%d.%d.%d" % (vtkPVVersion.GetVersionMajor(), vtkPVVersion.GetVersionMinor(), vtkPVVersion.GetVersionPatch())
    except Exception: return "unknown"


def main(argv=None):
    ap = argparse.ArgumentParser(description="Conforming Voronoi benchmark")
    ap.add_argument("--case", default=os.environ.get("BENCH_CASE", "fault")); ap.add_argument("--sizes", default=os.environ.get("BENCH_SIZES", "1000,2000,5000,10000,20000,50000,100000"))
    ap.add_argument("--maxit", type=int, default=int(os.environ.get("BENCH_MAXIT", 80))); ap.add_argument("--threads", default=os.environ.get("BENCH_THREADS", "0"))
    ap.add_argument("--max-seconds", type=float, default=float(os.environ.get("BENCH_MAXSEC", 7200))); ap.add_argument("--out", default=os.environ.get("BENCH_OUT", os.path.join(HERE, "benchmark_results")))
    ap.add_argument("--keep-vtu", action="store_true"); ap.add_argument("--no-shots", action="store_true"); ap.add_argument("--fig-dir", default=os.environ.get("BENCH_FIGDIR", "")); ap.add_argument("--shot-size", default=os.environ.get("BENCH_SHOTSIZE", "1800x1500")); a, _ = ap.parse_known_args(argv if argv is not None else sys.argv[1:])
    global _logfile
    import numpy as np, confeng
    figdir = a.fig_dir or (os.path.join(HERE, "Docs", "figures") if os.path.isdir(os.path.join(HERE, "Docs")) else "")
    if figdir: os.makedirs(figdir, exist_ok=True)
    import shutil
    os.makedirs(a.out, exist_ok=True); _logfile = open(os.path.join(a.out, "benchmark_log.txt"), "w", encoding="utf-8")
    try:
        import faulthandler; faulthandler.enable(_logfile)          # a crash inside a library leaves its Python stack in benchmark_log.txt
    except Exception: pass
    sizes = [int(x) for x in a.sizes.replace(";", ",").split(",") if x.strip()]; thr_list = [int(x) for x in a.threads.split(",") if x.strip()]
    folder, ns, vref, vsg = CASES[a.case]; exdir = os.path.join(HERE, "examples", folder)
    plys = [os.path.join(exdir, "surface_%d.ply" % k) for k in range(ns)]
    for p in plys:
        if not os.path.isfile(p): raise RuntimeError("missing example surface " + p)
    ncpu = os.cpu_count() or 1
    blog("=" * 70); blog("Conforming Voronoi benchmark   %s" % datetime.datetime.now().isoformat(timespec="seconds"))
    blog("Case %s (%d surfaces)   sizes %s   max iterations %d   threads %s   limit %g s/run" % (a.case, ns, sizes, a.maxit, thr_list, a.max_seconds))
    ram = total_ram_gb(); pvv = paraview_version()
    blog("Machine: %s, %d logical cores, RAM %.1f GB, %s, Python %s" % (confeng.cpu_name(), ncpu, ram, platform.platform(), platform.python_version()))
    blog("ParaView %s" % pvv)
    blog("=" * 70)
    rows = []
    for thr in thr_list:
        for N in sizes:
            keep = a.keep_vtu or (N == _max(sizes) and thr == thr_list[-1]); t_run0 = time.time(); status = "ok"; row = None
            tag = "N%d_t%d" % (N, thr)
            try:
                t0 = time.time(); pl = confeng.Pipeline(plys, vref, vsg, M=_max(30000, int(2.5 * N)), threads=thr, seed=0); tload = time.time() - t0
                last = [0.0]
                def prog(f, t, N=N):
                    if time.time() - t_run0 > a.max_seconds: return False
                    if f - last[0] >= 0.1 or f >= 0.999: last[0] = f; blog("   N=%-6d %5.1f%%  %s" % (N, 100 * f, t))
                    return True
                P, S, fx, res = pl.run(N=N, mu=1000, tau=0.6, lam=10, nu=30, maxit=a.maxit, seed=1, progress=prog)
                t1 = time.time(); v, s = pl.export_vtk(P, S, fx, res, os.path.join(a.out, "benchmark_" + tag)); texp = time.time() - t1; size_mb = os.path.getsize(v) / 1e6
                shot = ""; t_shot = 0.0
                if not a.no_shots:
                    try:
                        import pv_render; t2 = time.time(); w_, h_ = [int(x) for x in a.shot_size.lower().split("x")]
                        shot = pv_render.render_cells(v, os.path.join(a.out, "benchmark_screenshot_N%d%s.png" % (N, ("_t%d" % thr if len(thr_list) > 1 else ""))), size=(w_, h_),
                                                      title="%s case, %d cells" % (a.case, N)); t_shot = time.time() - t2
                        if figdir and shot and os.path.isfile(shot):
                            fn = os.path.join(figdir, fig_name(N, sizes) if len(thr_list) == 1 else fig_name(N, sizes).replace(".png", "_t%d.png" % thr)); shutil.copyfile(shot, fn); blog("   figure: " + fn)
                        blog("   screenshot: %s (%.1f s, via %s)" % (shot, t_shot, pv_render.render_cells.method))
                        for m_ in getattr(pv_render.render_cells, "errors", []): blog("   (renderer note: %s)" % m_.replace("\n", " ")[:300])
                    except Exception as ex: blog("   (screenshot failed: %s)" % ex)
                if not keep:
                    for f in (v, s):
                        try: os.remove(f)
                        except OSError: pass
                row = dict(N=N, threads=(thr if thr > 0 else ncpu), fixed=int(res["n_fixed"]), free=int(res["n_free"]), t_load=tload, t_seeds=res["t_seeds"], t_ref=res["t_ref"], t_opt=res["t_opt"], t_metrics=res["t_metrics"], t_export=texp,
                           t_total=time.time() - t_run0, nit=int(res["nit"]), nfev=int(res["nfev"]), t_per_eval=res["t_opt"] / _max(res["nfev"], 1), cut_start=res["cut_start"], cut_end=res["cut_fraction"],
                           mc_start=res["mc_start"], mc_end=res["mc_cut"], aspect_max=res["aspect_max"], aspect_mean=res["aspect_mean"],
                           small_pct=100.0 * res["faces_below_5pct"] / _max(res["n_faces"], 1), cv_volume=res["cv_volume"], vtu_mb=size_mb, t_shot=t_shot, rss_mb=rss_mb(), status=status)
            except confeng.Cancelled:
                status = "time limit"; blog("   N=%d cancelled: exceeded %g s" % (N, a.max_seconds))
                row = dict(N=N, threads=(thr if thr > 0 else ncpu), t_total=time.time() - t_run0, status=status)
            except Exception as ex:
                status = "error"; blog("   N=%d FAILED: %s" % (N, ex)); row = dict(N=N, threads=(thr if thr > 0 else ncpu), t_total=time.time() - t_run0, status="error: %s" % ex)
            rows.append(row)
            if status == "ok": blog("N=%d  threads=%d  seeds %.1fs + setup %.1fs + optimisation %.1fs (%d it, %d evals) + metrics %.1fs + export %.2fs = %.1fs;  wrong-region %.3f%%, aspect max %.2f, small faces %.1f%%" %
                                    (N, row["threads"], row["t_seeds"], row["t_ref"], row["t_opt"], row["nit"], row["nfev"], row["t_metrics"], row["t_export"], row["t_total"], 100 * row["mc_end"], row["aspect_max"], row["small_pct"]))
    cols = ["N", "threads", "fixed", "free", "t_load", "t_seeds", "t_ref", "t_opt", "t_metrics", "t_export", "t_total", "nit", "nfev", "t_per_eval", "cut_start", "cut_end", "mc_start", "mc_end", "aspect_max", "aspect_mean", "small_pct", "cv_volume", "vtu_mb", "t_shot", "rss_mb", "status"]
    with open(os.path.join(a.out, "benchmark_results.csv"), "w", newline="") as f:
        w = csv.writer(f); w.writerow(cols)
        for r in rows: w.writerow([("%.6g" % r[c] if isinstance(r.get(c), float) else r.get(c, "")) for c in cols])
    ok = [r for r in rows if r.get("status") == "ok"]
    L = ["", "RESULTS (seconds)", "%7s %4s %6s %7s %7s %8s %7s %7s %8s %5s %5s %8s %7s %7s %6s %7s" % ("N", "thr", "fixed", "seeds", "setup", "optim", "metrics", "export", "TOTAL", "nit", "nfev", "s/eval", "wrong%", "aspMax", "small%", "memMB")]
    for r in rows:
        if r.get("status") == "ok": L.append("%7d %4d %6d %7.1f %7.1f %8.1f %7.1f %7.2f %8.1f %5d %5d %8.3f %7.3f %7.2f %6.1f %7.0f" % (r["N"], r["threads"], r["fixed"], r["t_seeds"], r["t_ref"], r["t_opt"], r["t_metrics"], r["t_export"], r["t_total"], r["nit"], r["nfev"], r["t_per_eval"], 100 * r["mc_end"], r["aspect_max"], r["small_pct"], r["rss_mb"]))
        else: L.append("%7d %4d   %s after %.0f s" % (r["N"], r["threads"], r["status"], r["t_total"]))
    for thr in sorted({r["threads"] for r in ok}):
        sel = [r for r in ok if r["threads"] == thr]
        if len(sel) >= 2:
            n = np.log([r["N"] for r in sel]); fit = lambda key: np.polyfit(n, np.log([_max(r[key], 1e-9) for r in sel]), 1)[0]
            L.append("Scaling (threads=%d): total time ~ N^%.2f, time per energy evaluation ~ N^%.2f, seed placement ~ N^%.2f" % (thr, fit("t_total"), fit("t_per_eval"), fit("t_seeds")))
    L.append("Note: the number of L-BFGS iterations (and so the total time) also depends on the case; compare t_per_eval for the pure cost of the engine.")
    blog("\n".join(L))
    with open(os.path.join(a.out, "benchmark_report.txt"), "w", encoding="utf-8") as f:
        f.write("Conforming Voronoi benchmark %s\nCase %s, max iterations %d\nMachine: %s, %d logical cores, %s\nRAM: %.1f GB\nParaView: %s\nPython: %s\n" % (datetime.datetime.now().isoformat(timespec="seconds"), a.case, a.maxit, confeng.cpu_name(), ncpu, platform.platform(), ram, pvv, platform.python_version()))
        f.write("\n".join(L) + "\n")
    try:
        import matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
        fig, ax = plt.subplots(1, 2, figsize=(11, 4.2))
        for thr in sorted({r["threads"] for r in ok}):
            sel = [r for r in ok if r["threads"] == thr]; x = [r["N"] for r in sel]
            ax[0].loglog(x, [r["t_total"] for r in sel], "o-", label="total, %d thr" % thr); ax[0].loglog(x, [r["t_opt"] for r in sel], "s--", label="optimisation, %d thr" % thr)
            ax[1].semilogx(x, [100 * r["mc_end"] for r in sel], "o-", label="wrong-region %"); ax[1].semilogx(x, [r["small_pct"] for r in sel], "s--", label="faces < 5% median (%)")
        ax[0].set_xlabel("number of cells"); ax[0].set_ylabel("time (s)"); ax[0].grid(True, which="both", alpha=.3); ax[0].legend(); ax[0].set_title("Computation time")
        ax[1].set_xlabel("number of cells"); ax[1].set_ylabel("%"); ax[1].grid(True, alpha=.3); ax[1].legend(); ax[1].set_title("Quality")
        fig.tight_layout(); fig.savefig(os.path.join(a.out, "benchmark_plot.png"), dpi=130); blog("plot: " + os.path.join(a.out, "benchmark_plot.png"))
        if figdir and len({r["N"] for r in ok}) >= 3:          # the summary figure is only written for a real series, so that re-running a single size does not overwrite it
            fn = os.path.join(figdir, "FigBench08_timing_quality.png"); shutil.copyfile(os.path.join(a.out, "benchmark_plot.png"), fn); blog("figure: " + fn)
    except Exception as ex:
        blog("(no plot: %s)" % ex)
    confeng.cleanup_tmp(); blog("Results saved in " + a.out); _logfile.close(); _logfile = None
    return rows


if __name__ == "__main__" or "paraview" in sys.modules:
    main()
