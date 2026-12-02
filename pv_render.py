# -*- coding: utf-8 -*-
"""3D snapshot of a conforming Voronoi grid (.vtu): cells coloured by region, one quadrant cut away to show the interior.
render_cells() runs the rendering in a separate pvbatch/pvpython process (robust inside the ParaView GUI: no black images, a crash cannot take ParaView down),
and falls back to a plain-VTK offscreen renderer.  Files are handled in an ASCII temporary folder (OneDrive / accented / long paths).
Used by benchmark_paraview.py and paraview_show.py; can be imported from the ParaView Python shell:
    import pv_render; pv_render.render_cells("grid_cells.vtu", "snapshot.png", size=(1800, 1500))
The pipeline objects and the view it creates are deleted at the end, so the GUI pipeline is left untouched."""
import os, sys, builtins
_max, _min, _sum, _abs, _round, _all, _any = builtins.max, builtins.min, builtins.sum, builtins.abs, builtins.round, builtins.all, builtins.any   # pvpython/pvbatch may shadow these names with numpy versions in __main__
PALETTE = [[0.45, 0.65, 0.85], [0.30, 0.55, 0.35], [0.65, 0.50, 0.80], [0.85, 0.75, 0.45], [0.90, 0.45, 0.35], [0.95, 0.70, 0.80],
           [0.60, 0.60, 0.60], [0.30, 0.70, 0.70], [0.90, 0.60, 0.20], [0.50, 0.40, 0.20]]


def _render_pvsimple(vtu, png, size=(1800, 1500), cutaway=True, cut_fraction=(0.5, 0.5, 0.65), legend=True, title=None, edges=True, camera_dir=(1.0, -1.3, 0.85)):
    """paraview.simple implementation (runs in pvbatch/pvpython).  cut_fraction: the cells whose centre has x > fx*size, y < fy*size, z < fz*size (fractions of the bounding box) are removed."""
    from paraview.simple import (XMLUnstructuredGridReader, ProgrammableFilter, Threshold, CreateView, Show, Hide, ColorBy, GetColorTransferFunction,
                                 Render, SaveScreenshot, Delete, Text)
    view = CreateView('RenderView'); view.ViewSize = list(size); view.OrientationAxesVisibility = 0; view.UseColorPaletteForBackground = 0; view.Background = [1, 1, 1]
    r = XMLUnstructuredGridReader(FileName=[vtu]); r.UpdatePipeline(); src = r; objs = [r]
    b = r.GetDataInformation().GetBounds(); lo = [b[0], b[2], b[4]]; sz = [b[1] - b[0], b[3] - b[2], b[5] - b[4]]
    if cutaway:
        pf = ProgrammableFilter(Input=r); objs.append(pf)
        pf.Script = ("import numpy as np\nfrom vtkmodules.numpy_interface import dataset_adapter as dsa\nfrom vtkmodules.vtkFiltersCore import vtkCellCenters\n"
                     "from vtkmodules.util.numpy_support import vtk_to_numpy as v2n\n"
                     "inp = self.GetInputDataObject(0, 0); out = self.GetOutputDataObject(0); out.ShallowCopy(inp)\n"
                     "cc = vtkCellCenters(); cc.SetInputData(inp); cc.Update(); c = v2n(cc.GetOutput().GetPoints().GetData())\n"
                     "lo = %r; sz = %r; f = %r\n"
                     "keep = ~((c[:, 0] > lo[0] + f[0] * sz[0]) & (c[:, 1] < lo[1] + f[1] * sz[1]) & (c[:, 2] < lo[2] + f[2] * sz[2]))\n"
                     "dsa.WrapDataObject(out).CellData.append(keep.astype(np.int32), 'keep')\n") % (lo, sz, tuple(cut_fraction))
        th = Threshold(Input=pf); th.Scalars = ['CELLS', 'keep']; th.LowerThreshold = 0.5; th.UpperThreshold = 1.5; objs.append(th); src = th
        try: th.ThresholdMethod = 'Between'
        except Exception: pass
    d = Show(src, view); d.SetRepresentationType('Surface With Edges' if edges else 'Surface'); d.EdgeColor = [0.2, 0.2, 0.2]; d.Ambient = 0.3; d.Diffuse = 0.8; d.LineWidth = 1.0
    ColorBy(d, ('CELLS', 'region')); lut = GetColorTransferFunction('region'); lut.AutomaticRescaleRangeMode = 'Never'; lut.ColorSpace = 'RGB'; lut.Discretize = 0
    rng = r.CellData['region'].GetRange(); nreg = int(rng[1]) + 1; pts = []
    for k in range(nreg): pts += [float(k)] + PALETTE[k % len(PALETTE)]
    lut.RGBPoints = pts if nreg > 1 else [0.0] + PALETTE[0] + [1.0] + PALETTE[0]; lut.RescaleTransferFunction(0.0, float(nreg - 1 if nreg > 1 else 1)); d.LookupTable = lut
    try:
        ann = []
        for k in range(nreg): ann += [str(k), "region %d" % k]
        lut.Annotations = ann; lut.InterpretValuesAsCategories = 1
    except Exception: pass
    d.SetScalarBarVisibility(view, bool(legend))
    if legend:
        try:
            from paraview.simple import GetScalarBar
            sb = GetScalarBar(lut, view); sb.Title = "Region"; sb.ComponentTitle = ""; sb.TitleColor = [0, 0, 0]; sb.LabelColor = [0, 0, 0]
            sb.WindowLocation = 'Any Location'; sb.Position = [0.90, 0.25]; sb.ScalarBarLength = 0.45; sb.TitleFontSize = 22; sb.LabelFontSize = 20; sb.DrawAnnotations = 1
        except Exception: pass
    ctr = [lo[i] + 0.5 * sz[i] for i in range(3)]; dist = 2.6 * _max(sz); cd = camera_dir; n = (cd[0] ** 2 + cd[1] ** 2 + cd[2] ** 2) ** 0.5
    view.CameraFocalPoint = ctr; view.CameraPosition = [ctr[i] + dist * cd[i] / n for i in range(3)]; view.CameraViewUp = [0, 0, 1]; view.CameraViewAngle = 22
    Render(view); view.ResetCamera(False); Render(view)
    try:
        from paraview.simple import GetActiveCamera; GetActiveCamera().Dolly(0.92)      # same framing for every call, whatever the previous view did
    except Exception: pass
    if title:
        t = Text(Text=title); objs.append(t); td = Show(t, view); td.Color = [0, 0, 0]; td.FontSize = 26; td.WindowLocation = 'Upper Center'
    Render(view); SaveScreenshot(png, view, ImageResolution=list(size))
    try:
        for o in reversed(objs): Delete(o)
        Delete(view)
    except Exception: pass
    return png


# ------------------------------------------------------------------------------------------------ plain-VTK fallback
def _render_vtk(vtu, png, size=(1800, 1500), cutaway=True, cut_fraction=(0.5, 0.5, 0.65), legend=True, title=None, edges=True, camera_dir=(1.0, -1.3, 0.85)):
    import numpy as np
    from vtkmodules.vtkIOXML import vtkXMLUnstructuredGridReader
    from vtkmodules.vtkFiltersCore import vtkCellCenters
    try: from vtkmodules.vtkFiltersExtraction import vtkExtractCells
    except ImportError:
        try: from vtkmodules.vtkFiltersCore import vtkExtractCells
        except ImportError: from vtkmodules.vtkFiltersGeneral import vtkExtractCells
    from vtkmodules.vtkFiltersGeometry import vtkDataSetSurfaceFilter
    from vtkmodules.vtkCommonCore import vtkIdList, vtkLookupTable
    from vtkmodules.util.numpy_support import vtk_to_numpy as v2n
    from vtkmodules.vtkRenderingCore import (vtkRenderer, vtkRenderWindow, vtkActor, vtkPolyDataMapper, vtkTextActor, vtkWindowToImageFilter)
    from vtkmodules.vtkRenderingAnnotation import vtkLegendBoxActor
    from vtkmodules.vtkFiltersSources import vtkGlyphSource2D
    from vtkmodules.vtkIOImage import vtkPNGWriter
    import vtkmodules.vtkRenderingOpenGL2, vtkmodules.vtkInteractionStyle, vtkmodules.vtkRenderingFreeType                                  # noqa: F401  (object factories)
    rd = vtkXMLUnstructuredGridReader(); rd.SetFileName(vtu); rd.Update(); g = rd.GetOutput(); b = g.GetBounds(); lo = np.array([b[0], b[2], b[4]]); sz = np.array([b[1] - b[0], b[3] - b[2], b[5] - b[4]])
    cc = vtkCellCenters(); cc.SetInputData(g); cc.Update(); c = v2n(cc.GetOutput().GetPoints().GetData())
    keep = np.ones(len(c), bool)
    if cutaway: keep = ~((c[:, 0] > lo[0] + cut_fraction[0] * sz[0]) & (c[:, 1] < lo[1] + cut_fraction[1] * sz[1]) & (c[:, 2] < lo[2] + cut_fraction[2] * sz[2]))
    ids = vtkIdList()
    for i in np.nonzero(keep)[0]: ids.InsertNextId(int(i))
    ex = vtkExtractCells(); ex.SetInputData(g); ex.SetCellList(ids); ex.Update()
    sf = vtkDataSetSurfaceFilter(); sf.SetInputConnection(ex.GetOutputPort()); sf.PassThroughCellIdsOff(); sf.Update(); poly = sf.GetOutput()
    reg = v2n(g.GetCellData().GetArray("region")); nreg = int(reg.max()) + 1
    lut = vtkLookupTable(); lut.SetNumberOfTableValues(nreg); lut.SetRange(-0.5, nreg - 0.5)
    for k in range(nreg): lut.SetTableValue(k, PALETTE[k % len(PALETTE)][0], PALETTE[k % len(PALETTE)][1], PALETTE[k % len(PALETTE)][2], 1.0)
    lut.Build()
    m = vtkPolyDataMapper(); m.SetInputData(poly); m.SetLookupTable(lut); m.SetScalarModeToUseCellFieldData(); m.SelectColorArray("region"); m.SetScalarRange(-0.5, nreg - 0.5); m.UseLookupTableScalarRangeOff(); m.SetColorModeToMapScalars()
    a = vtkActor(); a.SetMapper(m); pr = a.GetProperty(); pr.SetAmbient(0.3); pr.SetDiffuse(0.8)
    if edges: pr.EdgeVisibilityOn(); pr.SetEdgeColor(0.2, 0.2, 0.2); pr.SetLineWidth(1.0)
    ren = vtkRenderer(); ren.SetBackground(1, 1, 1); ren.AddActor(a)
    if legend:
        lg = vtkLegendBoxActor(); lg.SetNumberOfEntries(nreg); sym = vtkGlyphSource2D(); sym.SetGlyphTypeToSquare(); sym.FilledOn(); sym.Update()
        for k in range(nreg): lg.SetEntry(k, sym.GetOutput(), "region %d" % k, PALETTE[k % len(PALETTE)])
        lg.GetEntryTextProperty().SetColor(0, 0, 0); lg.GetEntryTextProperty().SetFontSize(18); lg.UseBackgroundOff(); lg.BorderOff()
        lg.GetPositionCoordinate().SetCoordinateSystemToNormalizedViewport(); lg.GetPositionCoordinate().SetValue(0.85, 0.25); lg.GetPosition2Coordinate().SetCoordinateSystemToNormalizedViewport(); lg.GetPosition2Coordinate().SetValue(0.13, 0.04 * nreg + 0.02)
        ren.AddViewProp(lg)
    if title:
        t = vtkTextActor(); t.SetInput(title); tp = t.GetTextProperty(); tp.SetColor(0, 0, 0); tp.SetFontSize(_max(14, size[1] // 45)); tp.SetJustificationToCentered(); t.GetPositionCoordinate().SetCoordinateSystemToNormalizedViewport(); t.SetPosition(0.5, 0.95); ren.AddViewProp(t)
    ctr = lo + 0.5 * sz; dist = 2.6 * sz.max(); cd = np.array(camera_dir, float); cd /= np.linalg.norm(cd)
    cam = ren.GetActiveCamera(); cam.SetFocalPoint(*ctr); cam.SetPosition(*(ctr + dist * cd)); cam.SetViewUp(0, 0, 1); cam.SetViewAngle(22); ren.ResetCamera(); cam.Dolly(0.92); ren.ResetCameraClippingRange()
    win = vtkRenderWindow(); win.SetOffScreenRendering(1); win.SetMultiSamples(0); win.AddRenderer(ren); win.SetSize(int(size[0]), int(size[1])); win.Render()
    w2i = vtkWindowToImageFilter(); w2i.SetInput(win); w2i.ReadFrontBufferOff(); w2i.Update()
    wr = vtkPNGWriter(); wr.SetFileName(png); wr.SetInputConnection(w2i.GetOutputPort()); wr.Write()
    return png


def _png_dims(png):
    """(width, height) from the PNG header, or None"""
    try:
        import struct
        with open(png, "rb") as f: h = f.read(24)
        return struct.unpack(">II", h[16:24]) if h[:8] == b"\x89PNG\r\n\x1a\n" else None
    except Exception: return None


def _png_ok(png, size=None):
    """True if the file is a readable PNG of the requested size (pvpython in a window can silently clamp the image to the screen) that is not (almost) uniformly black."""
    if size is not None and os.path.isfile(png):
        d = _png_dims(png)
        if d is not None and tuple(d) != (int(size[0]), int(size[1])): return False
    try:
        import numpy as np
        from vtkmodules.vtkIOImage import vtkPNGReader
        from vtkmodules.util.numpy_support import vtk_to_numpy as v2n
        if not os.path.isfile(png) or os.path.getsize(png) < 500: return False
        r = vtkPNGReader(); r.SetFileName(png); r.Update(); im = r.GetOutput(); a = v2n(im.GetPointData().GetScalars()).astype(float)
        return a.mean() > 20.0 and a.std() > 5.0
    except Exception:
        return True


def _find_pv_exe():
    import shutil
    cands = []
    here = os.path.dirname(os.path.abspath(sys.executable)) if sys.executable else ""
    ext = ".exe" if os.name == "nt" else ""
    for n in ("pvbatch", "pvpython"):
        if os.environ.get("PARAVIEW_BIN"): cands.append(os.path.join(os.environ["PARAVIEW_BIN"], n + ext))
        cands.append(os.path.join(here, n + ext)); w = shutil.which(n)
        if w: cands.append(w)
    out = []
    for c in cands:
        if c and os.path.isfile(c) and os.path.normcase(os.path.abspath(c)) not in [os.path.normcase(os.path.abspath(o)) for o in out]: out.append(c)
    return out


def render_cells(vtu, png, size=(1800, 1500), cutaway=True, cut_fraction=(0.5, 0.5, 0.65), legend=True, title=None, edges=True, camera_dir=(1.0, -1.3, 0.85), timeout=900):
    """Renders vtu -> png.  Order: (1) pvbatch/pvpython subprocess, (2) plain VTK offscreen.  Returns png; render_cells.method tells which one worked."""
    import shutil, subprocess, tempfile
    tmp = None
    for base in (None, os.environ.get("SystemDrive", "C:") + "\\" if os.name == "nt" else "/tmp"):
        try:
            d = tempfile.mkdtemp(prefix="cvr_", dir=base)
            d.encode("ascii"); tmp = d; break
        except Exception: continue
    if tmp is None: raise RuntimeError("no ASCII temporary folder available for rendering")
    cv = os.path.join(tmp, "cells.vtu"); op = os.path.join(tmp, "out.png"); shutil.copyfile(vtu, cv); err = []
    try:
        worker = os.path.join(tmp, "pv_render_worker.py"); shutil.copyfile(os.path.abspath(__file__), worker)
        args = ["--worker", cv, op, str(int(size[0])), str(int(size[1])), title or "", "1" if cutaway else "0", "1" if legend else "0", "1" if edges else "0", repr(tuple(cut_fraction)), repr(tuple(camera_dir))]
        render_cells.method = None
        for exe in _find_pv_exe():
            isbatch = os.path.basename(exe).lower().startswith("pvbatch")
            for attempt in (1, 2):                                                                              # a first attempt can fail on a heavy grid: try once more
                try:
                    kw = dict(creationflags=0x08000000) if os.name == "nt" else {}                              # no console window
                    cmd = [exe] + ([] if isbatch else ["--force-offscreen-rendering"]) + [worker] + args
                    p = subprocess.run(cmd, capture_output=True, timeout=timeout, **kw)
                    if _png_ok(op, size): render_cells.method = os.path.basename(exe); break
                    d = _png_dims(op) if os.path.isfile(op) else None
                    err.append("%s (attempt %d): %s%s" % (os.path.basename(exe), attempt, ("image %dx%d instead of %dx%d; " % (d[0], d[1], size[0], size[1])) if d and tuple(d) != (int(size[0]), int(size[1])) else "",
                                                          (p.stderr or p.stdout or b"")[-300:].decode("utf-8", "replace")))
                except Exception as ex: err.append("%s (attempt %d): %s" % (exe, attempt, ex))
                if os.path.isfile(op): os.remove(op)
            if render_cells.method: break
        render_cells.errors = err
        if render_cells.method is None or not _png_ok(op, size):
            try:
                _render_vtk(cv, op, size, cutaway, cut_fraction, legend, title, edges, camera_dir)
                if _png_ok(op, size): render_cells.method = "vtk"
                else: raise RuntimeError("black image")
            except Exception as ex:
                err.append("vtk: %s" % ex); raise RuntimeError("screenshot failed (%s)" % " | ".join(err))
        os.makedirs(os.path.dirname(os.path.abspath(png)), exist_ok=True); shutil.copyfile(op, png)
    finally:
        shutil.rmtree(tmp, ignore_errors=True)
    return png


render_cells.method = None; render_cells.errors = []

if __name__ == "__main__" and len(sys.argv) > 1 and sys.argv[1] == "--worker":
    a = sys.argv[2:]
    _render_pvsimple(a[0], a[1], size=(int(a[2]), int(a[3])), title=(a[4] or None), cutaway=a[5] == "1", legend=a[6] == "1", edges=a[7] == "1",
                     cut_fraction=eval(a[8]), camera_dir=eval(a[9]))
