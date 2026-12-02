# ParaView Python plugin: Voronoi grid conforming to geological surfaces.
# Load via Tools > Manage Plugins > Load New... (needs confeng.py + conforming_engine.dll/.so next to this file;
# the bundled example surfaces live in the "examples" folder next to this file).
#
#   Filters > Conforming Voronoi            : the surfaces are the PolyData objects of the pipeline.  Easiest: open the surfaces, select them all
#                                             (Ctrl-click), apply Filters > Group Datasets, then apply Conforming Voronoi to the group (one block = one surface;
#                                             a single Apply).  Alternative: Edit > Change Input... (only enabled after a first Apply) ticks the surfaces.
#   Sources > Conforming Voronoi (PLY files): same calculation, surfaces given as PLY files (one per line: path[,vref,vsign]).
#   Sources > Conforming Voronoi Example    : ready-made test cases (multi-surface, fault) - choose one, press Apply.
#
# Domain: "Bounds of the surfaces" (union of the surface bounds) or a custom box (Xmin,Xmax,Ymin,Ymax,Zmin,Zmax).
# Surfaces that end on a fault: Fault limits, one line per surface  "i, j, s"  (0-based): surface i exists only where surface j has side s (+1/-1).
import os, sys, time, tempfile, datetime
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import numpy as np
from paraview.util.vtkAlgorithm import VTKPythonAlgorithmBase, smproxy, smproperty, smdomain
from vtkmodules.vtkCommonDataModel import vtkUnstructuredGrid, vtkPolyData, vtkDataObject, vtkCompositeDataSet
from vtkmodules.vtkIOXML import vtkXMLUnstructuredGridReader, vtkXMLUnstructuredGridWriter, vtkXMLPolyDataReader, vtkXMLPolyDataWriter
from vtkmodules.vtkIOPLY import vtkPLYReader
from vtkmodules.vtkFiltersCore import vtkTriangleFilter, vtkCleanPolyData
from vtkmodules.util.numpy_support import vtk_to_numpy as _v2n, numpy_to_vtk as _n2v

HERE = os.path.dirname(os.path.abspath(__file__))
# built-in cases: name -> (folder under examples/, number of surfaces, {surface: vref}, {surface: vsign})
EXAMPLES = {
    "Multi-surface: 2 horizons + inclined fault (3 PLY, 6 regions)": ("multi_surface", 3, {}, {}),
    "Fault: horizons displaced by the fault (5 PLY, 6 regions)": ("fault", 5, {0: 4, 1: 4, 2: 4, 3: 4}, {0: -1, 1: -1, 2: 1, 3: 1}),
}


def _doc(text):
    """Tooltip (property documentation) shown by ParaView when the mouse rests on the property."""
    from xml.sax.saxutils import escape
    return smdomain.xml("<Documentation>%s</Documentation>" % escape(text))


def _log(text):
    """Write to the ParaView Output Messages window (and to stdout)."""
    try:
        from vtkmodules.vtkCommonCore import vtkOutputWindow
        vtkOutputWindow.GetInstance().DisplayText(text + "\n")
    except Exception:
        pass
    print(text)


def _resolve(p):
    """Accepts quoted paths; a relative path is searched in the working folder, the plugin folder and the bundled examples."""
    p = p.strip().strip('"').strip("'"); cands = [p] if os.path.isabs(p) else [os.path.abspath(p), os.path.join(HERE, p)]
    ex = os.path.join(HERE, "examples")
    if not os.path.isabs(p) and os.path.isdir(ex): cands += [os.path.join(ex, e, p) for e in sorted(os.listdir(ex))]
    for c in cands:
        if os.path.isfile(c): return c
    raise RuntimeError("PLY file not found: %s\nGive the full path (one file per line). Searched:\n  %s" % (p, "\n  ".join(cands)))


def _mesh_arrays(poly):
    """vtkPolyData -> (vertices (n,3), triangles (m,3)); polygons and strips are triangulated, duplicate points merged."""
    tf = vtkTriangleFilter(); tf.SetInputData(poly); tf.PassLinesOff(); tf.PassVertsOff(); tf.Update()
    cl = vtkCleanPolyData(); cl.SetInputData(tf.GetOutput()); cl.ConvertPolysToLinesOff(); cl.Update(); out = cl.GetOutput()
    V = _v2n(out.GetPoints().GetData()).astype(float).copy() if out.GetNumberOfPoints() else np.zeros((0, 3))
    conn = _v2n(out.GetPolys().GetConnectivityArray()) if hasattr(out.GetPolys(), "GetConnectivityArray") else _v2n(out.GetPolys().GetData()).reshape(-1, 4)[:, 1:].ravel()
    T = np.asarray(conn, dtype=np.int64).reshape(-1, 3).astype(np.intc)
    return V, T


def _parse_limits(text):
    vref, vsg = {}, {}
    for line in [l.strip() for l in (text or "").splitlines() if l.strip() and not l.strip().startswith("#")]:
        p = [x.strip() for x in line.replace(";", ",").split(",")]
        if len(p) != 3: raise RuntimeError("Fault limits: each line must be  i, j, s  (got '%s')" % line)
        i, j, sg = int(p[0]), int(p[1]), int(float(p[2])); vref[i] = j; vsg[i] = 1 if sg > 0 else -1
    return vref, vsg


def _write_world(path_in, path_out, dom, kind):
    """Reads an engine file (normalised coordinates), moves it to world coordinates, scales volume arrays, writes it and returns the vtk object."""
    rd = vtkXMLUnstructuredGridReader() if kind == "vtu" else vtkXMLPolyDataReader(); rd.SetFileName(path_in); rd.Update(); g = rd.GetOutput()
    pts = _v2n(g.GetPoints().GetData()).astype(float); g.GetPoints().SetData(_n2v(dom.to_world(pts), deep=True))
    for name in ("volume", "wrong_volume"):
        a = g.GetCellData().GetArray(name)
        if a is not None:
            v = _v2n(a).astype(float) * dom.s ** 3; na = _n2v(v, deep=True); na.SetName(name); g.GetCellData().RemoveArray(name); g.GetCellData().AddArray(na)
    wr = vtkXMLUnstructuredGridWriter() if kind == "vtu" else vtkXMLPolyDataWriter(); wr.SetFileName(path_out); wr.SetInputData(g); wr.SetDataModeToBinary(); wr.Write()
    return g


def _generate(out_data, surfaces, names, vref, vsg, bounds, N, lam, mu, nu, tau, maxit, M, threads, seed, outdir, base, extra_title="", prog=None, auto_limits=True):
    """surfaces: list of (V, T) in world coordinates.  bounds: (xmin,xmax,ymin,ymax,zmin,zmax) or None = bounds of the surfaces."""
    import confeng
    prog = prog or (lambda f, t: True)
    if not prog(0.0, "reading surfaces"): return False
    if not surfaces: raise RuntimeError("no surface given: select the surfaces (PolyData) in the pipeline or list PLY files")
    for k, (V, T) in enumerate(surfaces):
        if len(V) < 3 or len(T) < 1: raise RuntimeError("surface %d (%s) has no triangles" % (k, names[k]))
    if bounds is None:
        allv = np.vstack([V for V, _ in surfaces]); bounds = [allv[:, 0].min(), allv[:, 0].max(), allv[:, 1].min(), allv[:, 1].max(), allv[:, 2].min(), allv[:, 2].max()]
        for a in range(3):                                                  # a flat set of surfaces (single horizontal plane...) still needs a thickness
            if bounds[2 * a + 1] - bounds[2 * a] < 1e-9 * max(1.0, abs(bounds[2 * a])): raise RuntimeError("the surfaces have zero extent along axis %d: define the domain explicitly" % a)
    dom = confeng.Domain(bounds)
    t0 = time.time(); un = [(dom.to_unit(V), T) for V, T in surfaces]
    vref = dict(vref); vsg = dict(vsg); manual = set(vref); lim_msg = []
    if auto_limits and len(un) > 1:
        if not prog(0.02, "detecting surface limits"): return False
        avr, avs, lim_msg = confeng.auto_limits(un, dom.box)
        for k in avr:
            if k not in vref: vref[k] = avr[k]; vsg[k] = avs[k]
    pl = confeng.Pipeline(un, vref, vsg, M=M, threads=threads, seed=0, box=dom.box); tload = time.time() - t0
    prm = dict(lam=lam, mu=mu, nu=nu, tau=tau, maxit=maxit)
    if not prog(0.03, "building surface search trees"): return False
    try:
        P, S, fx, res = pl.run(N=N, mu=mu, nu=nu, tau=tau, lam=lam, maxit=maxit, seed=seed, progress=lambda f, t: prog(0.05 + 0.85 * f, t))
    except confeng.Cancelled:
        _log("Conforming Voronoi: calculation cancelled by the user."); return False
    res["areas"] = [a * dom.s ** 2 for a in pl.areas]
    d = (outdir or "").strip() or tempfile.mkdtemp(prefix="cvor_"); os.makedirs(d, exist_ok=True); base = (base or "").strip() or "conforming_voronoi"
    prog(0.91, "writing VTK files"); t1 = time.time()
    work = confeng.ascii_tmpdir()                                               # all VTK/C++ file work in an ASCII-only folder (OneDrive / accents / long paths)
    v, s = pl.export_vtk(P, S, fx, res, os.path.join(work, "g")); texp = time.time() - t1
    out = _write_world(v, v, dom, "vtu"); _write_world(s, s, dom, "vtp")
    out_data.ShallowCopy(out); prog(0.99, "report")
    import shutil
    vf = os.path.join(d, base + "_cells.vtu"); sf = os.path.join(d, base + "_seeds.vtp"); shutil.move(v, vf); shutil.move(s, sf); v, s = vf, sf
    reg = _v2n(out.GetCellData().GetArray("region")); vol = _v2n(out.GetCellData().GetArray("volume")); u, c = np.unique(reg, return_counts=True)
    rep = confeng.format_report(res, N, names, threads, dict(load=tload, export=texp, total=time.time() - t0), prm, dict(zip(u.tolist(), c.tolist())), float(vol.sum() / dom.L.prod()),
                                domain=dom, surf_info=[(len(V), len(T), V.min(0), V.max(0)) for V, T in surfaces])
    try:                                                                       # legend: which side of each surface every region lies on
        K = len(surfaces); labs = [_v2n(out.GetCellData().GetArray("label_%d" % k)) for k in range(K)]
        leg = ["   region %d: %s   (%d cells)" % (r, "  ".join("S%d%s" % (k, {1: "+", -1: "-", 0: "."}[int(labs[k][int(np.where(reg == r)[0][0])])]) for k in range(K)), n) for r, n in zip(u.tolist(), c.tolist())]
        rep += "\nRegion legend (S<k>+ / S<k>- = side of surface k, S<k>. = surface k not applicable there; the + side follows the normals of the PLY triangles)\n" + "\n".join(leg) + "\n"
    except Exception as e:
        rep += "\n(region legend not available: %s)\n" % e
    lines = []
    for k in sorted(vref): lines.append("   surface %d (%s) exists only on side %+d of surface %d   [%s]" % (k, names[k], vsg[k], vref[k], "manual" if k in manual else "automatic"))
    lines += ["   " + m for m in lim_msg if not m.startswith("surface") or "no automatic" in m]
    rep += "\nSurface limits (surfaces ending on other surfaces)\n" + ("\n".join(lines) if lines else "   none") + "\n"
    rep += "\nFiles written to %s\n   %s\n   %s\n   %s_report.txt\n" % (d, os.path.basename(v), os.path.basename(s), base)
    try:
        hdr = "Created %s by Conforming Voronoi plugin%s\nSeed %d, samples per surface %d\n\n" % (datetime.datetime.now().isoformat(timespec="seconds"), extra_title, seed, M)
        open(os.path.join(d, base + "_report.txt"), "w", encoding="utf-8").write(hdr + rep)
    except Exception as e:
        rep += "WARNING: cannot write the report file: %s\n" % e
    _log(rep)
    try:
        _log("Output grid handed to ParaView: %d cells, %d points, bounds %s" % (out_data.GetNumberOfCells(), out_data.GetNumberOfPoints(), tuple(round(x, 4) for x in out_data.GetBounds())))
    except Exception as e:
        _log("Output grid check failed: %s" % e)
    prog(1.0, "done"); return True


class _Common(VTKPythonAlgorithmBase):
    """Properties shared by the filter and the PLY-file source."""
    def _init_common(self):
        self._N = 1200; self._mu = 1000.0; self._tau = 0.6; self._nu = 30.0; self._lam = 10.0; self._outdir = ""; self._base = "conforming_voronoi"
        self._maxit = 80; self._M = 30000; self._threads = 0; self._seed = 1; self._mode = 0; self._bounds = [0.0, 1.0, 0.0, 1.0, 0.0, 1.0]; self._limits = ""; self._auto = 1

    @smproperty.intvector(name="Cells", label="Cells", default_values=1200)
    @_doc('Total number of Voronoi cells (seeds) of the grid, including the pairs of seeds frozen on the surfaces. More cells give a finer grid and a longer computation.')
    def SetN(self, v):
        """Total number of Voronoi cells (seeds) of the grid, including the pairs of seeds frozen on the surfaces. More cells give a finer grid and a longer computation."""
        self._N = v; self.Modified()

    @smproperty.intvector(name="DomainMode", label="DomainMode", default_values=0)
    @smdomain.xml('<EnumerationDomain name="enum"><Entry value="0" text="Bounds of the surfaces"/><Entry value="1" text="Custom box"/></EnumerationDomain>')
    @_doc('Volume to be discretised. Bounds of the surfaces: the box is the bounding box of all the surfaces. Custom box: use the six values of Bounds.')
    def SetMode(self, v):
        """Volume to be discretised. Bounds of the surfaces: the box is the bounding box of all the surfaces. Custom box: use the six values of Bounds."""
        self._mode = v; self.Modified()

    @smproperty.doublevector(name="Bounds", label="Bounds", number_of_elements=6, default_values=[0.0, 1.0, 0.0, 1.0, 0.0, 1.0])
    @_doc('Custom box xmin, xmax, ymin, ymax, zmin, zmax in model units. Used only when DomainMode is Custom box. The surfaces may extend beyond it: the grid is cut at the box walls.')
    def SetBounds(self, a, b, c, d, e, f):
        """Custom box xmin, xmax, ymin, ymax, zmin, zmax in model units. Used only when DomainMode is Custom box. The surfaces may extend beyond it: the grid is cut at the box walls."""
        self._bounds = [a, b, c, d, e, f]; self.Modified()

    @smproperty.intvector(name="AutomaticLimits", label="AutomaticLimits", default_values=1)
    @smdomain.xml('<BooleanDomain name="bool"/>')
    @_doc('Detect automatically which surfaces end on another surface (e.g. horizons cut by a fault) and on which side they exist.')
    def SetAuto(self, v):
        """Detect automatically which surfaces end on another surface (e.g. horizons cut by a fault) and on which side they exist."""
        self._auto = v; self.Modified()

    @smproperty.stringvector(name="FaultLimits", label="FaultLimits", number_of_elements=1, default_values="")
    @smdomain.xml('<Hints><Widget type="multi_line"/></Hints>')
    @_doc("Optional manual override, one line per surface: 'i, j, s' (0-based) = surface i exists only where surface j has side s (+1/-1). Normally not needed: leave empty with AutomaticLimits on.")
    def SetLimits(self, v):
        """Optional manual override, one line per surface: 'i, j, s' (0-based) = surface i exists only where surface j has side s (+1/-1). Normally not needed: leave empty with AutomaticLimits on."""
        self._limits = v; self.Modified()

    @smproperty.doublevector(name="FaceWeight", label="FaceWeight", default_values=1000.0)
    @_doc('Weight of the penalty on very small Voronoi faces (relative to the CVT energy). Larger values give more regular cells with fewer tiny faces, but make the surfaces slightly less sharp.')
    def SetMu(self, v):
        """Weight of the penalty on very small Voronoi faces (relative to the CVT energy). Larger values give more regular cells with fewer tiny faces, but make the surfaces slightly less sharp."""
        self._mu = v; self.Modified()

    @smproperty.doublevector(name="FaceTau", label="FaceTau", default_values=0.6)
    @_doc('Faces smaller than this fraction of the median face area are penalised (see FaceWeight). Typical values 0.4 to 0.8; 0 disables the control.')
    def SetTau(self, v):
        """Faces smaller than this fraction of the median face area are penalised (see FaceWeight). Typical values 0.4 to 0.8; 0 disables the control."""
        self._tau = v; self.Modified()

    @smproperty.doublevector(name="CutWeight", label="CutWeight", default_values=10.0)
    @_doc('Weight of the penalty on cell volume that is cut by a surface (cells crossing a surface). Larger values make the cell faces follow the surfaces more closely.')
    def SetLam(self, v):
        """Weight of the penalty on cell volume that is cut by a surface (cells crossing a surface). Larger values make the cell faces follow the surfaces more closely."""
        self._lam = v; self.Modified()

    @smproperty.intvector(name="MaxIterations", label="MaxIterations", default_values=80)
    @_doc('Maximum number of L-BFGS iterations of the optimisation of the seed positions. The calculation stops earlier when it converges. More iterations improve conformity and cell quality.')
    def SetMaxit(self, v):
        """Maximum number of L-BFGS iterations of the optimisation of the seed positions. The calculation stops earlier when it converges. More iterations improve conformity and cell quality."""
        self._maxit = v; self.Modified()

    @smproperty.intvector(name="SurfaceSamples", label="SurfaceSamples", default_values=30000)
    @_doc('Number of sample points generated on each surface to measure distances and sides. Larger values follow rough or finely detailed surfaces better but use more memory and time.')
    def SetM(self, v):
        """Number of sample points generated on each surface to measure distances and sides. Larger values follow rough or finely detailed surfaces better but use more memory and time."""
        self._M = v; self.Modified()

    @smproperty.intvector(name="Threads", label="Threads", default_values=0)
    @_doc('Number of CPU threads used by the engine. 0 = all the logical cores of the computer.')
    def SetThreads(self, v):
        """Number of CPU threads used by the engine. 0 = all the logical cores of the computer."""
        self._threads = v; self.Modified()

    @smproperty.stringvector(name="OutputFolder", label="OutputFolder", number_of_elements=1, default_values="")
    @smdomain.xml('<Hints><UseDirectoryName/></Hints>')
    @_doc('Folder where the results are written: cells (VTU), seeds (VTP) and the calculation report (TXT). Empty = a new temporary folder; its path is printed in the Output Messages.')
    def SetOutdir(self, v):
        """Folder where the results are written: cells (VTU), seeds (VTP) and the calculation report (TXT). Empty = a new temporary folder; its path is printed in the Output Messages."""
        self._outdir = v; self.Modified()

    @smproperty.stringvector(name="BaseName", label="BaseName", number_of_elements=1, default_values="conforming_voronoi")
    @_doc('Name (without extension) of the output files, e.g. conforming_voronoi gives conforming_voronoi_cells.vtu, _seeds.vtp and _report.txt.')
    def SetBase(self, v):
        """Name (without extension) of the output files, e.g. conforming_voronoi gives conforming_voronoi_cells.vtu, _seeds.vtp and _report.txt."""
        self._base = v; self.Modified()

    @smproperty.intvector(name="Seed", label="Seed", default_values=1)
    @_doc('Seed of the random number generator that places the free cells. The same value gives the same result; change it to obtain a different random realisation.')
    def SetSeed(self, v):
        """Seed of the random number generator that places the free cells. The same value gives the same result; change it to obtain a different random realisation."""
        self._seed = v; self.Modified()

    def _bounds_or_none(self): return None if self._mode == 0 else list(self._bounds)

    def _progress(self, f, text):
        """Drives the ParaView progress bar; returns False when the user pressed Abort."""
        try:
            self.SetProgressText(text); self.UpdateProgress(min(max(f, 0.0), 1.0))
            return not self.GetAbortExecute()
        except Exception:
            return True

    def _run(self, outInfo, surfaces, names, vref, vsg, title=""):
        vr, vs = _parse_limits(self._limits); vref = dict(vref); vsg = dict(vsg); vref.update(vr); vsg.update(vs)
        _generate(vtkUnstructuredGrid.GetData(outInfo), surfaces, names, vref, vsg, self._bounds_or_none(), self._N, self._lam, self._mu, self._nu, self._tau,
                  self._maxit, self._M, self._threads, self._seed, self._outdir, self._base, title, self._progress, bool(self._auto))


# the proxy generator only scans the class being decorated, so the shared property setters are copied into each concrete class body
_SHARED = {k: v for k, v in _Common.__dict__.items() if k.startswith("Set")}


def _collect_surfaces(obj, surfaces, names, label):
    """Appends the surface(s) held by obj: a vtkPolyData, or every vtkPolyData leaf of a composite dataset (Group Datasets / Merge Blocks output)."""
    if isinstance(obj, vtkPolyData):
        surfaces.append(_mesh_arrays(obj)); names.append(label); return
    if isinstance(obj, vtkCompositeDataSet):
        it = obj.NewIterator(); it.InitTraversal()
        while not it.IsDoneWithTraversal():
            b = it.GetCurrentDataObject(); nm = ""
            try:
                md = it.GetCurrentMetaData(); nm = md.Get(vtkCompositeDataSet.NAME()) or ""
            except Exception: pass
            if isinstance(b, vtkPolyData): surfaces.append(_mesh_arrays(b)); names.append(nm or "%s block %d" % (label, len(surfaces) - 1))
            it.GoToNextItem()


@smproxy.filter(name="ConformingVoronoi", label="Conforming Voronoi")
@smproperty.input(name="Surfaces", port_index=0, multiple_input=True)
@smdomain.datatype(dataTypes=["vtkPolyData", "vtkCompositeDataSet"], composite_data_supported=True)
class ConformingVoronoi(_Common):
    """Voronoi grid whose cell faces conform to the surfaces given as input; regions between surfaces are labelled. Easiest use: select all the surface readers, apply Group Datasets, then apply this filter to the group (every block is one surface). Alternatively select the surfaces with Change Input."""
    locals().update(_SHARED)
    def __init__(self):
        VTKPythonAlgorithmBase.__init__(self, nInputPorts=1, nOutputPorts=1, outputType="vtkUnstructuredGrid"); self._init_common()

    def FillInputPortInformation(self, port, info):
        info.Remove(self.INPUT_REQUIRED_DATA_TYPE()); info.Append(self.INPUT_REQUIRED_DATA_TYPE(), "vtkPolyData"); info.Append(self.INPUT_REQUIRED_DATA_TYPE(), "vtkCompositeDataSet")
        info.Set(self.INPUT_IS_REPEATABLE(), 1); return 1

    def RequestData(self, request, inInfo, outInfo):
        n = inInfo[0].GetNumberOfInformationObjects(); surfaces, names = [], []
        for k in range(n):
            _collect_surfaces(inInfo[0].GetInformationObject(k).Get(vtkDataObject.DATA_OBJECT()), surfaces, names, "input %d" % k)
        self._run(outInfo, surfaces, names, {}, {}); return 1


@smproxy.source(name="ConformingVoronoiFiles", label="Conforming Voronoi (PLY files)")
class ConformingVoronoiFiles(_Common):
    locals().update(_SHARED)
    def __init__(self):
        VTKPythonAlgorithmBase.__init__(self, nInputPorts=0, nOutputPorts=1, outputType="vtkUnstructuredGrid"); self._init_common(); self._plys = ""; self._mode = 1

    @smproperty.stringvector(name="Surfaces", label="Surfaces", number_of_elements=1, default_values="")
    @smdomain.xml('<Hints><Widget type="multi_line"/></Hints>')
    @_doc('One PLY file per line, full path. Optional manual limit: path, i, s (surface exists only on side s of surface i). Normally leave only the path: the limits are detected automatically.')
    def SetSurfaces(self, v):
        """One PLY file per line, full path. Optional manual limit: path, i, s (surface exists only on side s of surface i). Normally leave only the path: the limits are detected automatically."""
        self._plys = v; self.Modified()

    def RequestData(self, request, inInfo, outInfo):
        paths, vref, vsg = [], {}, {}
        for k, line in enumerate([l.strip() for l in self._plys.splitlines() if l.strip()]):
            p = [x.strip() for x in line.split(",")]; paths.append(_resolve(p[0]))
            if len(p) == 3: vref[k] = int(p[1]); vsg[k] = int(p[2])
        surfaces = []
        for p in paths:
            r = vtkPLYReader(); r.SetFileName(p); r.Update(); surfaces.append(_mesh_arrays(r.GetOutput()))
        self._run(outInfo, surfaces, [os.path.basename(p) for p in paths], vref, vsg); return 1


@smproxy.source(name="ConformingVoronoiExample", label="Conforming Voronoi Example")
class ConformingVoronoiExample(VTKPythonAlgorithmBase):
    _progress = _Common._progress
    """Runs one of the bundled test cases with the default parameters; only the case, the number of cells and the output folder are asked."""
    def __init__(self):
        VTKPythonAlgorithmBase.__init__(self, nInputPorts=0, nOutputPorts=1, outputType="vtkUnstructuredGrid")
        self._case = 0; self._N = 1200; self._outdir = ""; self._threads = 0

    @smproperty.intvector(name="Case", label="Case", default_values=0)
    @smdomain.xml('<EnumerationDomain name="enum">' + "".join('<Entry value="%d" text="%s"/>' % (i, k) for i, k in enumerate(EXAMPLES)) + '</EnumerationDomain>')
    @_doc('Predefined example to run. Multi-surface: 2 horizons and an inclined fault (3 PLY surfaces, 6 regions). Fault: horizons displaced by the fault (5 PLY surfaces, 6 regions).')
    def SetCase(self, v):
        """Predefined example to run. Multi-surface: 2 horizons and an inclined fault (3 PLY surfaces, 6 regions). Fault: horizons displaced by the fault (5 PLY surfaces, 6 regions)."""
        self._case = v; self.Modified()

    @smproperty.intvector(name="Cells", label="Cells", default_values=1200)
    @_doc('Total number of Voronoi cells (seeds) of the grid, including the pairs of seeds frozen on the surfaces. More cells give a finer grid and a longer computation.')
    def SetN(self, v):
        """Total number of Voronoi cells (seeds) of the grid, including the pairs of seeds frozen on the surfaces. More cells give a finer grid and a longer computation."""
        self._N = v; self.Modified()

    @smproperty.intvector(name="Threads", label="Threads", default_values=0)
    @_doc('Number of CPU threads used by the engine. 0 = all the logical cores of the computer.')
    def SetThreads(self, v):
        """Number of CPU threads used by the engine. 0 = all the logical cores of the computer."""
        self._threads = v; self.Modified()

    @smproperty.stringvector(name="OutputFolder", label="OutputFolder", number_of_elements=1, default_values="")
    @smdomain.xml('<Hints><UseDirectoryName/></Hints>')
    @_doc('Folder where the results are written: cells (VTU), seeds (VTP) and the calculation report (TXT). Empty = a new temporary folder; its path is printed in the Output Messages.')
    def SetOutdir(self, v):
        """Folder where the results are written: cells (VTU), seeds (VTP) and the calculation report (TXT). Empty = a new temporary folder; its path is printed in the Output Messages."""
        self._outdir = v; self.Modified()

    def RequestData(self, request, inInfo, outInfo):
        name = list(EXAMPLES)[self._case]; folder, ns, vref, vsg = EXAMPLES[name]; surfaces, names = [], []
        for k in range(ns):
            p = _resolve(os.path.join(HERE, "examples", folder, "surface_%d.ply" % k)); r = vtkPLYReader(); r.SetFileName(p); r.Update()
            surfaces.append(_mesh_arrays(r.GetOutput())); names.append(os.path.basename(p))
        _generate(vtkUnstructuredGrid.GetData(outInfo), surfaces, names, vref, vsg, [0, 1, 0, 1, 0, 1], self._N, 10.0, 1000.0, 30.0, 0.6, 80, 30000, self._threads, 1,
                  self._outdir, "example_" + folder, "\nExample case: " + name, self._progress)
        return 1
