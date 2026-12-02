# ctypes wrapper of libconforming_engine
import ctypes as C, os, sys, numpy as np
_lib = None
def load(path=None):
    global _lib
    if _lib is None:
        here = os.path.dirname(os.path.abspath(__file__))
        names = ["conforming_engine.dll"] if os.name == "nt" else (["libconforming_engine.dylib", "libconforming_engine.so"] if sys.platform == "darwin" else ["libconforming_engine.so"])
        cands = [path] if path else [os.path.join(here, n) for n in names]
        path = next((p for p in cands if os.path.isfile(p)), None)
        if path is None:
            raise RuntimeError("Engine library not found. Expected: %s\nBuild it first (Windows: x64 Native Tools Command Prompt for VS, run build_conforming.bat in %s)." % (" or ".join(cands), here))
        if os.name == "nt" and hasattr(os, "add_dll_directory"): os.add_dll_directory(os.path.dirname(path))
        L = C.CDLL(path); dp = C.POINTER(C.c_double); ip = C.POINTER(C.c_int)
        L.ce_create.restype = C.c_void_p; L.ce_create.argtypes = [C.c_int]
        L.ce_free.argtypes = [C.c_void_p]
        L.ce_set_surface.argtypes = [C.c_void_p, C.c_int, C.c_int64, dp, dp, C.c_double, C.c_int, C.c_int]
        L.ce_eval.argtypes = [C.c_void_p, C.c_int, dp, ip, dp, C.c_double, C.c_int, dp, dp, dp, dp, C.c_int, ip]
        L.ce_mc_cut.restype = C.c_double; L.ce_mc_cut.argtypes = [C.c_void_p, C.c_int, dp, ip, C.c_int64, C.c_uint64, C.c_int]
        L.ce_load_surface_ply.argtypes = [C.c_void_p, C.c_int, C.c_char_p, C.c_int64, C.c_double, C.c_int, C.c_int, C.c_uint64, dp]
        L.ce_run.argtypes = [C.c_void_p, dp, dp, ip, ip, dp, C.c_void_p]
        L.ce_set_box.argtypes = [C.c_void_p, C.c_double, C.c_double, C.c_double]
        L.ce_load_surface_mesh.argtypes = [C.c_void_p, C.c_int, C.c_int64, dp, C.c_int64, ip, C.c_int64, C.c_double, C.c_int, C.c_int, C.c_uint64, dp]
        L.ce_set_sigma.argtypes = [C.c_void_p, C.c_int, C.c_double]
        L.ce_last_error.restype = C.c_char_p
        L.ce_export_vtu.argtypes = [C.c_void_p, C.c_int, dp, ip, ip, dp, C.c_double, C.c_char_p, C.c_int]
        L.ce_export_seeds_vtp.argtypes = [C.c_void_p, C.c_int, dp, ip, ip, C.c_char_p]
        L.ce_sides.argtypes = [C.c_void_p, C.c_int64, dp, ip]
        L.ce_sdist.argtypes = [C.c_void_p, C.c_int, C.c_int64, dp, dp, ip]
        _lib = L
    return _lib
def is_ascii(p):
    try: p.encode("ascii"); return True
    except UnicodeEncodeError: return False


_tmpdirs = []
def ascii_tmpdir():
    """A temporary folder with a pure-ASCII path (the C++ engine uses narrow-char file APIs: accents / OneDrive folders / very long paths break them)."""
    import tempfile
    for base in (None, os.environ.get("SystemDrive", "C:") + "\\" if os.name == "nt" else "/tmp"):
        try:
            d = tempfile.mkdtemp(prefix="cvor_", dir=base)
            if is_ascii(d): _tmpdirs.append(d); return d
        except Exception: pass
    raise RuntimeError("cannot create a temporary folder with an ASCII path")


def ascii_copy(p):
    """Returns p itself when it is ASCII and short, otherwise a temporary ASCII copy of the file."""
    import shutil
    if is_ascii(p) and len(os.path.abspath(p)) < 200: return p
    d = ascii_tmpdir(); q = os.path.join(d, "in_%d%s" % (len(_tmpdirs), os.path.splitext(p)[1])); shutil.copyfile(p, q); return q


def cleanup_tmp():
    import shutil
    while _tmpdirs: shutil.rmtree(_tmpdirs.pop(), ignore_errors=True)


def _d(a): return a.ctypes.data_as(C.POINTER(C.c_double))
def _i(a): return a.ctypes.data_as(C.POINTER(C.c_int))
class Cancelled(RuntimeError):
    pass


class Engine:
    def __init__(self, surfaces, threads=0, K=None):
        """surfaces: list of dict(pts, nr, sigma, vref=-1, vsign=0)"""
        self.L = load(); self.K = K if K else len(surfaces); self.h = self.L.ce_create(self.K); self.threads = threads; self.keep = []
        for k, s in enumerate(surfaces):
            p = np.ascontiguousarray(s["pts"], float); n = np.ascontiguousarray(s["nr"], float); self.keep += [p, n]
            if self.L.ce_set_surface(self.h, k, len(p), _d(p), _d(n), float(s["sigma"]), int(s.get("vref", -1)), int(s.get("vsign", 0))): raise RuntimeError("set_surface")
    def __del__(self):
        try: self.L.ce_free(self.h)
        except Exception: pass
    def eval(self, P, S, w, Aref, grad=True, cells=False, areas_cap=0):
        P = np.ascontiguousarray(P, float).reshape(-1, 3); n = len(P); S = np.ascontiguousarray(S, dtype=np.intc).reshape(n, self.K)
        w = np.ascontiguousarray(w, float); g = np.zeros((n, 3)) if grad else None; info = np.zeros(8)
        cell = np.zeros((n, 5)) if cells else None; ar = np.zeros(max(areas_cap, 1)) if areas_cap else None; na = C.c_int(0)
        rc = self.L.ce_eval(self.h, n, _d(P), _i(S), _d(w), float(Aref), self.threads, _d(g) if grad else None, _d(info),
                            _d(cell) if cells else None, _d(ar) if areas_cap else None, areas_cap, C.byref(na))
        if rc: raise RuntimeError("ce_eval failed (%d)" % rc)
        out = dict(E=info[0], Ecvt=info[1], Vcut=info[2], Pface=info[3], Pvol=info[4], nf=int(info[5]), t_cells=info[6], t_faces=info[7])
        if grad: out["grad"] = g
        if cells: out.update(vol=cell[:, 0], wv=cell[:, 1], asp=cell[:, 2], nfaces=cell[:, 3])
        if areas_cap: out["areas"] = ar[:min(na.value, areas_cap)]
        return out
    def mc_cut(self, P, S, M=1000000, seed=5):
        P = np.ascontiguousarray(P, float).reshape(-1, 3); n = len(P); S = np.ascontiguousarray(S, dtype=np.intc).reshape(n, self.K)
        return self.L.ce_mc_cut(self.h, n, _d(P), _i(S), M, seed, self.threads)
    def sides(self, X):
        X = np.ascontiguousarray(X, float).reshape(-1, 3); out = np.zeros((len(X), self.K), dtype=np.intc); self.L.ce_sides(self.h, len(X), _d(X), _i(out)); return out
def from_ms(ms):
    return Engine([dict(pts=s.pts, nr=s.nr, sigma=s.sigma, vref=getattr(ms, "vref", {}).get(k, -1), vsign=getattr(ms, "vsign", {}).get(k, 0)) for k, s in enumerate(ms.surfs)])

class Pipeline(Engine):
    """Surfaces read from PLY files; the whole workflow (seeds, Lloyd, L-BFGS) runs in C++."""
    def __init__(self, plys, vrefs=None, vsigns=None, M=30000, threads=0, seed=0, box=(1.0, 1.0, 1.0)):
        """plys: list of PLY paths and/or (vertices (n,3), triangles (m,3)) tuples in NORMALISED coordinates (domain = [0,bx]x[0,by]x[0,bz], bx*by*bz = 1)."""
        super().__init__([], threads=threads, K=len(plys)); self.areas = []; self.box = tuple(float(b) for b in box)
        if self.L.ce_set_box(self.h, *self.box): raise RuntimeError("bad box %s" % (self.box,))
        for k, p in enumerate(plys):
            a = C.c_double(0.0); Mk = (M[k] if hasattr(M, '__len__') else M)
            if isinstance(p, str):
                rc = self.L.ce_load_surface_ply(self.h, k, ascii_copy(p).encode(), Mk, 0.05, (vrefs or {}).get(k, -1), (vsigns or {}).get(k, 0), seed, C.byref(a))
            else:
                V = np.ascontiguousarray(p[0], float).reshape(-1, 3); T = np.ascontiguousarray(p[1], dtype=np.intc).reshape(-1, 3)
                rc = self.L.ce_load_surface_mesh(self.h, k, len(V), _d(V), len(T), _i(T), Mk, 0.05, (vrefs or {}).get(k, -1), (vsigns or {}).get(k, 0), seed, C.byref(a))
            if rc: raise RuntimeError("cannot load surface %d (%s) (rc=%d)" % (k, p if isinstance(p, str) else "mesh", rc))
            self.areas.append(a.value)
    def set_sigma(self, N, factor=0.6):
        for k in range(self.K): self.L.ce_set_sigma(self.h, k, factor * (1.0 / N) ** (1 / 3))
    def run(self, N=1200, SF=1.2, AF=0.3, RF=0.8, BF=0.5, lloyd=40, lam=10.0, mu=100.0, nu=30.0, tau=0.4, maxit=80, seed=1, sigma_factor=0.6, bn_iter=60, progress=None):
        """progress(fraction, stage_text) -> True to continue / False to cancel (raises Cancelled)."""
        par = np.array([N, SF, AF, RF, BF, lloyd, lam, mu, nu, tau, maxit, seed, self.threads, sigma_factor, bn_iter], float)
        P = np.zeros((N, 3)); S = np.zeros((N, self.K), dtype=np.intc); fx = np.zeros(N, dtype=np.intc); info = np.zeros(64)
        cb = None
        if progress is not None:
            CB = C.CFUNCTYPE(C.c_int, C.c_double, C.c_char_p)
            def _cb(f, t):
                try: return 0 if progress(float(f), t.decode() if t else "") is not False else 1
                except Exception: return 1
            cb = CB(_cb)
        for attempt in range(4):                      # degenerate seed configurations (Voro++ cell failure): retry with another random seed
            par[11] = seed + 7919 * attempt
            rc = self.L.ce_run(self.h, _d(par), _d(P), _i(S), _i(fx), _d(info), C.cast(cb, C.c_void_p) if cb is not None else None)
            if rc != 2 or b"cell computation failed" not in self.L.ce_last_error(): break
            self.retries = attempt + 1
        if rc == 4: raise Cancelled("calculation cancelled by the user")
        if rc: raise RuntimeError("ce_run failed (%d): %s" % (rc, self.L.ce_last_error().decode()))
        names = ["n_fixed","n_free","nfev","nit","E","Aref","E_cvt0","cut_fraction","mc_cut","aspect_max","aspect_mean","faces_below_5pct","n_faces","cv_volume","t_seeds","t_opt"]
        self.last = dict(lam=lam, mu=mu, nu=nu, tau=tau)
        res = {n: info[i] for i, n in enumerate(names)}; res["pairs"] = info[16:16 + self.K].astype(int).tolist(); res["cut_start"] = info[32]; res["mc_start"] = info[33]; res["t_ref"] = info[35]; res["t_metrics"] = info[36]
        return P, S, fx.astype(bool), res

    def export_vtk(self, P, S, fixed, res, prefix, params=None):
        """Writes <prefix>_cells.vtu (polyhedral Voronoi cells with region / quality arrays) and <prefix>_seeds.vtp."""
        p = params or self.last; E0 = res["E_cvt0"]; w = np.array([p["lam"], p["mu"] * E0, p["nu"] * E0, p["tau"]], float)
        P = np.ascontiguousarray(P, float).reshape(-1, 3); n = len(P); S = np.ascontiguousarray(S, dtype=np.intc).reshape(n, self.K); fx = np.ascontiguousarray(fixed, dtype=np.intc)
        import shutil
        d = ascii_tmpdir(); tv = os.path.join(d, "g_cells.vtu"); ts = os.path.join(d, "g_seeds.vtp")       # written in an ASCII folder, then moved to the real destination
        rc = self.L.ce_export_vtu(self.h, n, _d(P), _i(S), _i(fx), _d(w), float(res["Aref"]), tv.encode(), self.threads)
        if rc: raise RuntimeError("export failed: " + self.L.ce_last_error().decode())
        self.L.ce_export_seeds_vtp(self.h, n, _d(P), _i(S), _i(fx), ts.encode())
        os.makedirs(os.path.dirname(os.path.abspath(prefix + "_cells.vtu")), exist_ok=True)
        shutil.move(tv, prefix + "_cells.vtu"); shutil.move(ts, prefix + "_seeds.vtp")
        return prefix + "_cells.vtu", prefix + "_seeds.vtp"


def auto_limits(meshes, box, M=6000, frac_min=0.10, tol_factor=3.0):
    """Detects automatically which surfaces END ON another surface (a horizon cut by a fault) and on which side they exist.
    meshes: list of (V, T) in normalised coordinates.  Returns (vref, vsign, messages) with vref[i] = j and vsign[i] = s (+1/-1) meaning
    'surface i exists only where surface j has side s' (the same convention as the manual 'Fault limits').
    Rule: if a sizeable part of the open boundary of surface i lies on surface j (and not the other way round), i is limited by j;
    the side is the one where the interior of i lies."""
    K = len(meshes); vref, vsign, msg = {}, {}, []
    if K < 2: return vref, vsign, msg
    tmp = Pipeline(meshes, {}, {}, M=M, threads=1, box=box)
    L, h = tmp.L, tmp.h
    def sdist(j, X):
        X = np.ascontiguousarray(X, float).reshape(-1, 3); d = np.zeros(len(X)); L.ce_sdist(h, j, len(X), _d(X), _d(d), None); return d
    tol = [tol_factor * max(np.sqrt(tmp.areas[j] / M), 1e-6) for j in range(K)]
    bpts, cpts = [], []
    for V, T in meshes:
        V = np.asarray(V, float); T = np.asarray(T, dtype=np.int64)
        e = np.sort(np.concatenate([T[:, [0, 1]], T[:, [1, 2]], T[:, [2, 0]]]), axis=1)
        u, c = np.unique(e, axis=0, return_counts=True); b = u[c == 1]
        bpts.append(0.5 * (V[b[:, 0]] + V[b[:, 1]]) if len(b) else np.zeros((0, 3)))
        cc = V[T].mean(axis=1); step = max(1, len(cc) // 3000); cpts.append(cc[::step])
    frac = np.zeros((K, K))                                                    # frac[i, j]: fraction of the boundary of i lying on j
    for i in range(K):
        if len(bpts[i]) == 0: continue
        for j in range(K):
            if j != i: frac[i, j] = float(np.mean(np.abs(sdist(j, bpts[i])) < tol[j]))
    for i in range(K):
        j = int(np.argmax(frac[i]))
        if frac[i, j] < frac_min: continue
        if frac[j, i] >= frac[i, j]:
            msg.append("surfaces %d and %d touch each other along their boundaries: no automatic limit set (give it in Fault limits if needed)" % (i, j)); continue
        d = sdist(j, cpts[i]); far = np.abs(d) > tol[j]
        if far.sum() < 5: continue
        pos = float(np.mean(d[far] > 0))
        if 0.1 < pos < 0.9:
            msg.append("surface %d touches surface %d but lies on both sides of it: no automatic limit set" % (i, j)); continue
        vref[i] = j; vsign[i] = 1 if pos >= 0.5 else -1
        msg.append("surface %d ends on surface %d: kept on side %+d (%.0f%% of its boundary lies on surface %d)" % (i, j, vsign[i], 100 * frac[i, j], j))
    return vref, vsign, msg


def cpu_name():
    """Processor model string (Windows registry, /proc/cpuinfo, sysctl, or platform fallback)."""
    import platform, subprocess
    try:
        if os.name == "nt":
            import winreg
            k = winreg.OpenKey(winreg.HKEY_LOCAL_MACHINE, r"HARDWARE\DESCRIPTION\System\CentralProcessor\0")
            return " ".join(winreg.QueryValueEx(k, "ProcessorNameString")[0].split())
        if os.path.exists("/proc/cpuinfo"):
            for l in open("/proc/cpuinfo"):
                if l.lower().startswith("model name"): return " ".join(l.split(":", 1)[1].split())
        if platform.system() == "Darwin":
            return subprocess.check_output(["sysctl", "-n", "machdep.cpu.brand_string"]).decode().strip()
    except Exception:
        pass
    return platform.processor() or platform.machine()


def format_report(res, N, surfaces, threads, timings, params, region_counts=None, vol_sum=None, vol_err=None, domain=None, surf_info=None):
    """Human-readable summary of a run for the ParaView Output Messages window."""
    ncpu = os.cpu_count() or 1; nth = threads if threads > 0 else ncpu
    L = ["=" * 62, "Conforming Voronoi - calculation report", "=" * 62,
         "Processor : %s (%d logical cores)" % (cpu_name(), ncpu), "Threads   : %d" % nth,
         "Cells     : %d  (%d fixed on surfaces, %d free)" % (N, res["n_fixed"], res["n_free"]),
         "Surfaces  : %d" % len(surfaces)]
    for k, p in enumerate(surfaces):
        extra = ""
        if surf_info: nv, nt_, lo, hi = surf_info[k]; extra = "%d vertices, %d triangles; " % (nv, nt_)
        L.append("   [%d] %s   %sarea %.4g, frozen pair seeds %d" % (k, os.path.basename(str(p)), extra, res["areas"][k] if "areas" in res else 0.0, res["pairs"][k]))
    if domain is not None:
        x0 = domain.x0; x1 = domain.x0 + domain.L
        L += ["Domain    : x [%.6g, %.6g]  y [%.6g, %.6g]  z [%.6g, %.6g]   (size %.6g x %.6g x %.6g)" % (x0[0], x1[0], x0[1], x1[1], x0[2], x1[2], domain.L[0], domain.L[1], domain.L[2]),
              "            mean cell size h = %.4g (cell volume %.4g)" % ((domain.L.prod() / N) ** (1.0 / 3.0), domain.L.prod() / N)]
        if domain.flatness > 20: L.append("   WARNING: very flat/elongated domain (ratio %.0f): cells stay isotropic, so very few cells fit across the thin direction" % domain.flatness)
    L += ["-" * 62, "Parameters: lambda=%g  mu=%g  nu=%g  tau=%g  max iterations=%d" % (params["lam"], params["mu"], params["nu"], params["tau"], params["maxit"]),
          "-" * 62, "Timing (s)",
          "   read surfaces + kd-tree : %8.2f" % timings.get("load", 0.0),
          "   seed placement + Lloyd  : %8.2f" % res["t_seeds"],
          "   L-BFGS optimisation     : %8.2f   (%d iterations, %d energy evaluations)" % (res["t_opt"], res["nit"], res["nfev"]),
          "   reference energy + checks: %7.2f   (initial energy, weights, initial conformity check)" % res.get("t_ref", 0.0),
          "   final metrics + MC check: %8.2f" % res.get("t_metrics", 0.0),
          "   VTK export              : %8.2f" % timings.get("export", 0.0),
          "   total (incl. final metrics): %5.2f" % timings.get("total", 0.0),
          "-" * 62, "Conformity to the surfaces (smaller is better)",
          "   cut volume fraction     : %.4f  ->  %.4f   (start -> end, energy functional)" % (res["cut_start"], res["cut_fraction"]),
          "   wrong-region fraction   : %.4f  ->  %.4f   (independent Monte-Carlo check)" % (res["mc_start"], res["mc_cut"]),
          "   (= fraction of the box volume lying in a cell labelled with the wrong region)",
          "-" * 62, "Cell quality",
          "   aspect ratio            : max %.2f, mean %.2f" % (res["aspect_max"], res["aspect_mean"]),
          "   faces < 5%% of median    : %d of %d faces (%.1f%%)" % (res["faces_below_5pct"], res["n_faces"], 100.0 * res["faces_below_5pct"] / max(res["n_faces"], 1)),
          "   cell volume CV          : %.3f   (std/mean of cell volumes)" % res["cv_volume"],
          "   final energy            : %.6g   (CVT reference %.6g)" % (res["E"], res["E_cvt0"])]
    if vol_sum is not None: L.append("   sum of cell volumes     : %.8f x box volume  (error %.1e)" % (vol_sum, abs(vol_sum - 1.0)))
    if region_counts:
        L += ["-" * 62, "Regions (id: cells)", "   " + ",  ".join("%d: %d" % (k, v) for k, v in sorted(region_counts.items()))]
    warn = []
    if res["mc_cut"] > 0.05: warn.append("wrong-region fraction above 5%: increase the number of cells or the cut weight lambda")
    if res["aspect_max"] > 4.0: warn.append("some cells are elongated (aspect > 4)")
    if res["faces_below_5pct"] > 0.15 * res["n_faces"]: warn.append("many small faces: increase mu or tau, or reduce the cells")
    if res["nit"] >= params["maxit"]: warn.append("maximum iterations reached before convergence")
    if warn: L += ["-" * 62, "Warnings"] + ["   * " + w for w in warn]
    L.append("=" * 62)
    return "\n".join(L)


class Domain:
    """Maps a world-coordinate box (xmin,xmax,ymin,ymax,zmin,zmax) to the engine's normalised box [0,bx]x[0,by]x[0,bz] with bx*by*bz = 1 (isotropic scaling)."""
    def __init__(self, bounds):
        b = [float(x) for x in bounds]; L = np.array([b[1] - b[0], b[3] - b[2], b[5] - b[4]])
        if np.any(L <= 0): raise RuntimeError("empty domain: max <= min in bounds %s" % (b,))
        self.x0 = np.array([b[0], b[2], b[4]]); self.s = float(np.prod(L) ** (1.0 / 3.0)); self.box = tuple(L / self.s); self.L = L
        self.flatness = float(L.max() / L.min())
    def to_unit(self, X): return (np.asarray(X, float) - self.x0) / self.s
    def to_world(self, X): return np.asarray(X, float) * self.s + self.x0
