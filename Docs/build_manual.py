# -*- coding: utf-8 -*-
"""Builds ConformingVoronoi3D_Manual.docx.
Every figure is a file in Docs/figures/.  If the file exists it is inserted, otherwise a grey placeholder box with the expected file name is written.
  FigGUI##_*.png    snapshots of the ParaView GUI (made by hand by the author, same names as listed in the figure captions)
  FigBench##_*.png  produced by benchmark_paraview.py (identical to the figures of the paper)
Re-run after adding images:   python build_manual.py            (needs python-docx)
"""
import os, sys
from docx import Document
from docx.shared import Pt, Cm, RGBColor
from docx.enum.text import WD_ALIGN_PARAGRAPH
from docx.enum.table import WD_TABLE_ALIGNMENT
from docx.oxml.ns import qn
from docx.oxml import OxmlElement

HERE = os.path.dirname(os.path.abspath(__file__)); FIG = os.path.join(HERE, "figures")
VERSION = "1.0"; TITLE = "Conforming Voronoi 3D"; SUB = "A ParaView plugin for Voronoi grids conforming to geological surfaces"
doc = Document()
sec = doc.sections[0]; sec.page_width = Cm(21); sec.page_height = Cm(29.7)
for m in ("left_margin", "right_margin"): setattr(sec, m, Cm(2.3))
sec.top_margin = Cm(2.2); sec.bottom_margin = Cm(2.2)
st = doc.styles["Normal"]; st.font.name = "Calibri"; st.font.size = Pt(10.5); st.element.rPr.rFonts.set(qn("w:eastAsia"), "Calibri")
st.paragraph_format.space_after = Pt(6); st.paragraph_format.line_spacing = 1.12
for n, sz, col in (("Heading 1", 17, "1F3864"), ("Heading 2", 13, "2E5597"), ("Heading 3", 11, "2E5597")):
    h = doc.styles[n]; h.font.name = "Calibri"; h.font.size = Pt(sz); h.font.bold = True; h.font.color.rgb = RGBColor.from_string(col)
    h.element.rPr.rFonts.set(qn("w:eastAsia"), "Calibri"); h.paragraph_format.space_before = Pt(14 if n == "Heading 1" else 10); h.paragraph_format.keep_with_next = True
_cap = [0, 0]; missing = []


def shade(cell, hexcol):
    tcPr = cell._tc.get_or_add_tcPr(); sh = OxmlElement("w:shd"); sh.set(qn("w:val"), "clear"); sh.set(qn("w:color"), "auto"); sh.set(qn("w:fill"), hexcol); tcPr.append(sh)


def P(text="", bold=False, italic=False, style=None, align=None, size=None, after=None):
    p = doc.add_paragraph(style=style)
    _runs(p, text, bold, italic, size)
    if align: p.alignment = align
    if after is not None: p.paragraph_format.space_after = Pt(after)
    return p


def _runs(p, text, bold=False, italic=False, size=None):
    """**bold**, `code` inline markup"""
    import re
    for tok in re.split(r"(\*\*.+?\*\*|`.+?`)", text):
        if not tok: continue
        if tok.startswith("**"): r = p.add_run(tok[2:-2]); r.bold = True
        elif tok.startswith("`"): r = p.add_run(tok[1:-1]); r.font.name = "Consolas"; r._element.rPr.rFonts.set(qn("w:eastAsia"), "Consolas"); r.font.size = Pt(9.5)
        else: r = p.add_run(tok); r.bold = bold
        if italic: r.italic = True
        if size and not tok.startswith("`"): r.font.size = Pt(size)


_num = [0]
def H(t, l=1):
    _num[0] = 0; return doc.add_heading(t, level=l)
def B(t, lvl=0):
    p = doc.add_paragraph(style="List Bullet"); _runs(p, t); p.paragraph_format.space_after = Pt(2)
    if lvl: p.paragraph_format.left_indent = Cm(1.2 + 0.6 * lvl)
    return p
def N(t):
    _num[0] += 1; p = doc.add_paragraph(); p.paragraph_format.left_indent = Cm(1.0); p.paragraph_format.first_line_indent = Cm(-0.6)
    _runs(p, "%d.  " % _num[0] + t); p.paragraph_format.space_after = Pt(2); return p


def CODE(text):
    t = doc.add_table(rows=1, cols=1); t.alignment = WD_TABLE_ALIGNMENT.CENTER; c = t.rows[0].cells[0]; shade(c, "F2F2F2")
    c.paragraphs[0].text = ""
    for i, line in enumerate(text.strip("\n").split("\n")):
        p = c.paragraphs[0] if i == 0 else c.add_paragraph(); p.paragraph_format.space_after = Pt(0); p.paragraph_format.line_spacing = 1.0
        r = p.add_run(line); r.font.name = "Consolas"; r.font.size = Pt(9); r._element.rPr.rFonts.set(qn("w:eastAsia"), "Consolas")
    doc.add_paragraph().paragraph_format.space_after = Pt(2)


_eq = [0]
M_NS = 'xmlns:m="http://schemas.openxmlformats.org/officeDocument/2006/math" xmlns:w="http://schemas.openxmlformats.org/wordprocessingml/2006/main"'


def EQ(src, numbered=True):
    """display equation as a native Word equation (OMML, editable with the Word equation editor); src in a small LaTeX-like syntax (see omml.py); numbered at the right"""
    from omml import omml
    from docx.oxml import parse_xml
    t = doc.add_table(rows=1, cols=3); t.alignment = WD_TABLE_ALIGNMENT.CENTER; t.autofit = False
    for c, w in zip(t.rows[0].cells, (1.2, 14.0, 1.2)): c.width = Cm(w)
    c = t.rows[0].cells[1]; p = c.paragraphs[0]; p.alignment = WD_ALIGN_PARAGRAPH.CENTER; p.paragraph_format.space_after = Pt(2)
    p._p.append(parse_xml('<m:oMathPara %s><m:oMath>%s</m:oMath></m:oMathPara>' % (M_NS, omml(src))))
    if numbered:
        _eq[0] += 1; q = t.rows[0].cells[2].paragraphs[0]; q.alignment = WD_ALIGN_PARAGRAPH.RIGHT; q.add_run("(%d)" % _eq[0]).font.size = Pt(10.5)
    doc.add_paragraph().paragraph_format.space_after = Pt(0)


def NOTE(text, kind="Note"):
    t = doc.add_table(rows=1, cols=1); t.alignment = WD_TABLE_ALIGNMENT.CENTER; c = t.rows[0].cells[0]; shade(c, "E8F0FA" if kind == "Note" else "FDF1E0")
    p = c.paragraphs[0]; r = p.add_run(kind + ".  "); r.bold = True; _runs(p, text); p.paragraph_format.space_after = Pt(2)
    doc.add_paragraph().paragraph_format.space_after = Pt(2)


def TABLE(head, rows, widths=None, size=9):
    t = doc.add_table(rows=1, cols=len(head)); t.style = "Table Grid"; t.alignment = WD_TABLE_ALIGNMENT.CENTER
    for i, h in enumerate(head):
        c = t.rows[0].cells[i]; c.text = ""; r = c.paragraphs[0].add_run(h); r.bold = True; r.font.size = Pt(size); shade(c, "D9E2F3")
    for row in rows:
        cs = t.add_row().cells
        for i, v in enumerate(row):
            cs[i].text = ""; p = cs[i].paragraphs[0]; _runs(p, str(v), size=size); p.paragraph_format.space_after = Pt(1)
    if widths:
        for row in t.rows:
            for i, w in enumerate(widths): row.cells[i].width = Cm(w)
    doc.add_paragraph().paragraph_format.space_after = Pt(2)


def FIGURE(fname, caption, width=14.0, prefix="Figure"):
    """inserts figures/<fname> if present, otherwise a placeholder; caption numbered automatically (Figure 1, 2, ...)"""
    _cap[0] += 1; path = os.path.join(FIG, fname)
    if os.path.isfile(path):
        p = doc.add_paragraph(); p.alignment = WD_ALIGN_PARAGRAPH.CENTER; p.add_run().add_picture(path, width=Cm(width)); p.paragraph_format.keep_with_next = True
    else:
        missing.append(fname)
        t = doc.add_table(rows=1, cols=1); t.alignment = WD_TABLE_ALIGNMENT.CENTER; t.style = "Table Grid"; c = t.rows[0].cells[0]; shade(c, "EDEDED")
        c.paragraphs[0].alignment = WD_ALIGN_PARAGRAPH.CENTER; r = c.paragraphs[0].add_run("\n[ IMAGE PLACEHOLDER ]\n"); r.bold = True; r.font.color.rgb = RGBColor(0x80, 0x80, 0x80)
        p2 = c.add_paragraph(); p2.alignment = WD_ALIGN_PARAGRAPH.CENTER; r2 = p2.add_run("Docs/figures/" + fname + "\n"); r2.font.name = "Consolas"; r2.font.size = Pt(9)
        t.rows[0].height = Cm(5.5)
    cp = doc.add_paragraph(); cp.alignment = WD_ALIGN_PARAGRAPH.CENTER; cp.paragraph_format.space_after = Pt(10)
    r = cp.add_run("Figure %d. " % _cap[0]); r.bold = True; r.font.size = Pt(9.5); r2 = cp.add_run(caption); r2.font.size = Pt(9.5)
    return _cap[0]


# ------------------------------------------------------------------------------------------------------------------------ title page
for _ in range(5): doc.add_paragraph()
P(TITLE, bold=True, align=WD_ALIGN_PARAGRAPH.CENTER, size=32, after=4)
P(SUB, align=WD_ALIGN_PARAGRAPH.CENTER, size=14, after=30)
P("User and technical manual", align=WD_ALIGN_PARAGRAPH.CENTER, size=14, after=6)
P("Version %s" % VERSION, align=WD_ALIGN_PARAGRAPH.CENTER, size=12, after=60)
P("Stefano Bonduà", bold=True, align=WD_ALIGN_PARAGRAPH.CENTER, size=12, after=2)
P("Department of Civil, Chemical, Environmental and Materials Engineering (DICAM), University of Bologna", align=WD_ALIGN_PARAGRAPH.CENTER, size=10.5, after=2)
P("stefano.bondua@unibo.it", align=WD_ALIGN_PARAGRAPH.CENTER, size=10.5)
doc.add_page_break()

# TOC field
H("Contents", 1)
p = doc.add_paragraph(); r = p.add_run()
for typ, txt in (("begin", None), (None, 'TOC \\o "1-2" \\h \\z \\u'), ("separate", None), ("t", "Right-click and choose Update field to build the table of contents."), ("end", None)):
    if typ in ("begin", "separate", "end"):
        e = OxmlElement("w:fldChar"); e.set(qn("w:fldCharType"), typ); r._r.append(e)
    elif typ is None:
        e = OxmlElement("w:instrText"); e.set(qn("xml:space"), "preserve"); e.text = txt; r._r.append(e)
    else:
        e = OxmlElement("w:t"); e.text = txt; r._r.append(e)
doc.add_page_break()

# ------------------------------------------------------------------------------------------------------------------------ 1
H("1  Introduction")
H("1.1  Purpose", 2)
P("Numerical simulators of heat, fluid and gas flow in the subsurface (finite-volume codes of the TOUGH family, for instance) work on grids made of polyhedral cells. "
  "Geological models, on the other hand, are described by surfaces: horizons, unconformities, faults. A grid is useful only if the cells follow these surfaces, "
  "so that every cell belongs to one rock type and the interfaces between rock types are represented without staircases.")
P("**Conforming Voronoi 3D** builds Voronoi grids with this property. The user supplies the geological surfaces as triangulated meshes (PLY files, or PolyData objects already "
  "loaded in ParaView) and a box; the plugin returns an unstructured grid of polyhedral Voronoi cells in which")
B("the faces between cells follow the surfaces as closely as the requested number of cells allows;")
B("every cell carries an integer **region** identifier (rock type 0, 1, 2 ...), computed automatically from the position of the cell with respect to all the surfaces, including surfaces that stop on a fault;")
B("the cells are compact: elongated cells, tiny faces and tiny edges, which spoil finite-volume discretisations, are explicitly penalised during the optimisation;")
B("the cell quality and the geometric error are measured and written in a report.")
P("The plugin is the companion of the **Voronoi3D** plugin (Voronoi grids generated from the points of a ParaView object or random points; SoftwareX paper). "
  "It uses the same interface conventions: the grid is produced as a normal ParaView data set, a calculation report is written to the Output Messages window and to a text file, "
  "and ready-made examples are available under the Sources menu.")
H("1.2  How it works in one paragraph", 2)
P("A Voronoi cell is the region of space closest to its generating point (seed). Two seeds that are very close to each other, one on each side of a surface, produce a cell face that lies exactly "
  "midway between them. The plugin therefore places **pairs of frozen seeds** ±δ on every surface, so that the Voronoi faces between the pairs reproduce the surface, and then moves all the other (free) seeds "
  "with a quasi-Newton optimiser (L-BFGS) that minimises an energy made of four terms: centroidal Voronoi energy (compact cells), volume of cells cut by surfaces (conformity), penalty on small faces and penalty on non-uniform volumes (quality). "
  "The cells are finally computed with Voro++ and exported as VTK polyhedra. The calculation engine is written in C++ (OpenMP); ParaView provides the interface.")
H("1.3  What is in the package", 2)
TABLE(["File / folder", "Content"], [
    ["`ConformingVoronoiPlugin.py`", "ParaView Python plugin: filter, source from PLY files, example source"],
    ["`confeng.py`", "ctypes wrapper of the engine; automatic limits; report; coordinate normalisation"],
    ["`conforming_engine.dll` / `.so`", "compiled engine (built from `conforming_engine.cpp` and `voro/`)"],
    ["`conforming_engine.cpp`, `voro/`", "C++ source of the engine and the patched Voro++ library"],
    ["`build_conforming.bat` / `.sh`", "build scripts (MSVC / g++)"],
    ["`examples/`", "`multi_surface` (3 PLY) and `fault` (5 PLY) test cases"],
    ["`benchmark_paraview.py`, `pv_render.py`, `paraview_show.py`", "benchmark with numbered figures, off-screen renderer, single-file snapshot"],
    ["`example_output/`, `benchmark_results_sandbox/`", "a stored result and a stored benchmark run"],
    ["`Docs/`", "this manual (`build_manual.py` regenerates it) and `Docs/figures/`"]], widths=[5.8, 10.6])

# ------------------------------------------------------------------------------------------------------------------------ 2
H("2  Installation")
H("2.1  Requirements", 2)
B("**ParaView 5.10 or later** with Python support (the standard binaries from paraview.org). The plugin was developed with ParaView 5.10.1 on Windows and the benchmark of chapter 10 was run with ParaView 6.2.0 on Windows 11.")
B("**A compiled engine**: `conforming_engine.dll` (Windows) or `libconforming_engine.so` (Linux). It is built once from the source in this folder (section 2.2).")
B("The Python packages **numpy** (included in ParaView). `matplotlib` is optional and only used by the benchmark plot.")
B("No other libraries: Voro++ is included (patched copy in `voro/`, original licence in `voro/LICENSE`).")
H("2.2  Building the engine", 2)
P("**Windows (MSVC).** Install Visual Studio (Community edition is enough, workload “Desktop development with C++”). Open **x64 Native Tools Command Prompt for VS**, go to the plugin folder and run")
CODE("cd C:\\Dev\\ConformingVoronoi3D\nbuild_conforming.bat")
P("The script compiles with `/O2 /openmp /MT` and produces `conforming_engine.dll` in the same folder. If it stops with an error, the message is printed on the console; the most frequent cause is starting the script from a normal command prompt, where `cl.exe` is not available.")
P("**Linux / macOS (g++).**")
CODE("cd ConformingVoronoi3D\n./build_conforming.sh        # produces libconforming_engine.so")
H("2.3  Folder layout", 2)
P("Keep these items **in the same folder**: `ConformingVoronoiPlugin.py`, `confeng.py`, the compiled library, and the folder `examples/` (needed by the example source). A path without accents or spaces is not required "
  "(the engine copies its working files into an ASCII temporary folder, so OneDrive or “Università” folders work), but a short path such as `C:\\Dev\\ConformingVoronoi3D` is the simplest.")
H("2.4  Loading the plugin in ParaView", 2)
N("Start ParaView and open **Tools ▸ Manage Plugins…**")
N("Press **Load New…** and select `ConformingVoronoiPlugin.py`.")
N("Expand the entry and tick **Auto Load** so that the plugin is available at every start.")
N("Check that **Sources** now contains *Conforming Voronoi (PLY files)* and *Conforming Voronoi Example*, and **Filters ▸ Alphabetical** contains *Conforming Voronoi*.")
FIGURE("FigGUI01_plugin_manager.png", "Tools ▸ Manage Plugins… with the Conforming Voronoi plugin loaded and Auto Load enabled.", 12)
FIGURE("FigGUI02_menus.png", "The three entry points of the plugin: Sources ▸ Conforming Voronoi Example, Sources ▸ Conforming Voronoi (PLY files), Filters ▸ Conforming Voronoi.", 12)
NOTE("If ParaView reports “engine library not found”, the compiled library is not in the folder of `ConformingVoronoiPlugin.py`; if it reports a DLL load error, the DLL was built for a different architecture (use the x64 tools) "
     "or the Visual C++ runtime is missing (the DLL is linked statically with `/MT`, so this should not happen).", "Note")

# ------------------------------------------------------------------------------------------------------------------------ 3
H("3  Quick start: the built-in example")
P("The fastest way to see the result is the example source.")
N("**Sources ▸ Conforming Voronoi Example.**")
N("In the Properties panel choose **Case** = *Fault: horizons displaced by the fault (5 PLY surfaces, 6 regions)* and leave **Cells** = 1200. Press **Apply**.")
N("The progress bar shows the stages (reading surfaces, surface seeds, Lloyd, L-BFGS iteration n / max, final metrics). A 1200-cell grid takes about one minute on two cores.")
N("When the calculation ends, colour the grid by **region** (toolbar colour selector) and set the representation to *Surface With Edges*.")
N("Open **View ▸ Output Messages** to read the calculation report.")
FIGURE("FigGUI03_example_panel.png", "Properties panel of Sources ▸ Conforming Voronoi Example before pressing Apply.", 9)
FIGURE("FigGUI04_example_result.png", "Fault example, 1200 cells, coloured by region (six regions). Surface With Edges representation.", 13)
P("To look inside the model use **Filters ▸ Threshold** on the array `region` (to isolate one rock type) or **Clip** with a plane. Clip on polyhedral cells is not always reliable in ParaView: "
  "Threshold, which removes whole cells, is the robust choice, and is what the benchmark renderer uses for the cut-away views.")
FIGURE("FigGUI05_threshold.png", "Threshold on the array region: single regions can be displayed or exported separately.", 13)

# ------------------------------------------------------------------------------------------------------------------------ 4
H("4  Concepts")
H("4.1  Surfaces", 2)
P("A surface is a triangulated mesh. Surfaces may be open (a horizon crossing the box from side to side), partial (a fault of limited extent), or may extend outside the box; "
  "the grid is cut at the box walls. Surfaces may intersect each other (a fault cutting horizons). The surface order matters only for the numbering of the regions (section 4.3).")
H("4.2  Domain and normalisation", 2)
P("The domain is a box. With **DomainMode = Bounds of the surfaces** the box is the bounding box of all surfaces; with **Custom box** the six values xmin, xmax, ymin, ymax, zmin, zmax are used. "
  "Internally the engine maps the box into the unit cube [0,1]³ with an isotropic scaling (the same factor on x, y, z; the longest side becomes 1), so that the quality measures do not depend on the units. "
  "The output cells and the arrays `volume` are given back in **world units**.")
H("4.3  Regions and labels", 2)
P("Each surface divides the space into a positive side (the side towards which the normals of its triangles point) and a negative side. "
  "A cell is labelled, for every surface k, with +1, −1 or 0 (surface not applicable there, see below): these are the arrays `label_0`, `label_1`, … of the output. "
  "The integer array **`region`** is the number assigned to each distinct combination of labels, in the order in which the combinations are met, scanning the surfaces in input order. "
  "The report contains a **region legend** that tells, for every region, the sign of every surface (for example *region 3: S0+ S1− S2+ S3. S4+*).")
NOTE("The region numbers depend on the order of the surfaces. The geometry does not: if you need a specific numbering (1 = basement, 2 = ...), order the surfaces accordingly, or "
     "renumber after the calculation using the `label_k` arrays and the legend.", "Note")
H("4.4  Surfaces that end on other surfaces (limits)", 2)
P("In a faulted model the horizons do not continue through the fault: the horizon on the left side of the fault is a different surface from the one on the right side, and each exists only on its side of the fault. "
  "In the plugin a surface i can therefore be **limited** by another surface j: surface i exists only where surface j has side s = ±1. Where it does not exist, its label is 0 and it does not split regions.")
P("With **AutomaticLimits** enabled (default) the plugin finds the limits by itself. For each surface it samples the midpoints of the edges of the open boundary of the mesh and measures how many of them lie on another surface "
  "(within a tolerance of three times the mean sample spacing). If at least 10 % of the boundary of surface i lies on surface j, and not the reverse, surface i is limited by j and is kept on the side where its interior lies. "
  "The decisions are listed in the report under *Surface limits*.")
P("The field **FaultLimits** is only a manual override, one line per limited surface, `i, j, s` (indices 0-based, in input order). For the fault example it would read:")
CODE("0, 4, -1\n1, 4, -1\n2, 4, 1\n3, 4, 1")
P("Limitation: a surface can end on only one other surface; surfaces that touch each other mutually are reported and left unlimited.")
H("4.5  Frozen seed pairs and free seeds", 2)
P("A fraction of the seeds is placed on the surfaces with blue-noise spacing, as **pairs** at ±δ from the surface along the local normal. They are frozen: the optimiser does not move them, and the Voronoi faces between the two members of "
  "each pair therefore reproduce the surface locally. The remaining seeds (**free seeds**) fill the volume; they are initialised randomly outside a forbidden band around the surfaces, relaxed with a few Lloyd iterations and then optimised. "
  "In the cell arrays, `on_surface` flags the cells generated by frozen seeds and `seed_id` is the seed index.")
P("The number of cells N of the property **Cells** is the total number of seeds, frozen ones included. Frozen seeds are a sizeable fraction of N (see the column *fixed* of the benchmark): "
  "for the fault example at 1000 cells 438 seeds are frozen, at 10000 cells 2254.")
FIGURE("FigGUI06_seeds.png", "Seeds of the fault example: frozen pairs on the surfaces (output file *_seeds.vtp, array fixed) and free seeds in the volume.", 12)

# ------------------------------------------------------------------------------------------------------------------------ 5
H("5  Preparing the input surfaces")
B("**Format.** PLY, ASCII or binary (little or big endian). Polygons are triangulated on reading. Only vertices and faces are used; colours and other properties are ignored.")
B("**Coordinates.** All surfaces must be in the **same coordinate system and units**. Using depth or elevation, metres or kilometres is irrelevant, but it must be consistent.")
B("**Normals.** The sign convention of the regions follows the orientation of the triangles. Consistent orientation inside one surface is recommended; otherwise the side + / − can flip on part of the surface. "
  "The plugin uses smooth local planes obtained from the sampled points, so a few flipped triangles are tolerated, but a clean orientation avoids surprises.")
B("**Quality of the mesh.** The surface is sampled with area-uniform random points (property **SurfaceSamples**), so long thin triangles are not a problem. Holes and self-intersections are tolerated; duplicated surfaces are not.")
B("**Faults.** Model a fault as one surface and the horizons displaced by it as separate surfaces, one per block, each ending on the fault (the `fault` example has this structure: surface 4 is the fault, surfaces 0–3 the four horizon pieces).")
B("**Size.** Surfaces are reduced to M sample points, so the number of triangles affects only the reading and sampling time, not the cost of the optimisation.")
H("5.1  Example: the fault case", 2)
TABLE(["Surface", "Description", "Automatic limit"],
      [["0", "upper horizon, left block", "exists only where surface 4 has side −1"],
       ["1", "lower horizon, left block", "exists only where surface 4 has side −1"],
       ["2", "upper horizon, right block", "exists only where surface 4 has side +1"],
       ["3", "lower horizon, right block", "exists only where surface 4 has side +1"],
       ["4", "the fault", "none"]], widths=[2, 7, 7.4])
FIGURE("FigGUI07_input_surfaces.png", "The five PLY surfaces of the fault example loaded in ParaView (one colour per surface).", 13)

# ------------------------------------------------------------------------------------------------------------------------ 6
H("6  Using the plugin")
P("The same calculation is available through three entry points. They differ only in how the surfaces are supplied.")
TABLE(["Entry point", "Surfaces come from", "Typical use"], [
    ["**Filters ▸ Conforming Voronoi**", "PolyData objects already loaded in the pipeline", "interactive work: surfaces read with any ParaView reader, processed, then gridded"],
    ["**Sources ▸ Conforming Voronoi (PLY files)**", "a list of PLY paths typed in the panel", "batch / scripted use, no pipeline objects needed"],
    ["**Sources ▸ Conforming Voronoi Example**", "the bundled examples", "test of the installation, demonstrations, benchmarks"]], widths=[5.2, 5.2, 6])
H("6.1  The filter on pipeline objects", 2)
P("The filter takes **one or several PolyData** and treats the *i*-th input as surface *i* (0-based, the same index as `label_i` in the output). "
  "Because ParaView enables **Edit ▸ Change Input…** only after the first Apply, the recommended single-Apply procedure is the following.")
N("Open all the surfaces (File ▸ Open, one .ply each) and press Apply for each of them.")
N("Select them all in the Pipeline Browser (Ctrl-click) in the order you want the surfaces numbered.")
N("**Filters ▸ Alphabetical ▸ Group Datasets** and Apply. Every block of the group is one surface; the order of the blocks is the order of the surfaces.")
N("With the group selected, **Filters ▸ Conforming Voronoi**, set the parameters (section 7) and press **Apply**.")
FIGURE("FigGUI08_group_datasets.png", "Pipeline Browser: five PLY readers, Group Datasets and the Conforming Voronoi filter.", 9)
FIGURE("FigGUI09_filter_panel.png", "Properties panel of the Conforming Voronoi filter (advanced properties shown).", 9)
P("Alternatively select the surfaces directly (Ctrl-click) and add the filter; if the filter was created on a single surface, use Change Input… afterwards and press Apply again.")
H("6.2  The source from PLY files", 2)
P("Type one PLY file per line in the **Surfaces** field, with the **full path** (a path starting with `/` or `./` is interpreted relative to the drive or to the ParaView working directory, which is a frequent source of “file not found”).")
CODE("C:\\data\\model\\horizon_top.ply\nC:\\data\\model\\horizon_base.ply\nC:\\data\\model\\fault.ply")
P("An optional manual limit can be appended to a line, `path, i, s`: this surface exists only on side *s* of the surface with index *i*. Normally it is left out because the limits are detected automatically.")
FIGURE("FigGUI10_ply_source_panel.png", "Properties panel of Sources ▸ Conforming Voronoi (PLY files).", 9)
H("6.3  Output and files", 2)
P("The result is an unstructured grid of polyhedra (VTK_POLYHEDRON) in world coordinates. Cell data arrays:")
TABLE(["Array", "Meaning"], [
    ["`region`", "integer rock-type identifier (section 4.3)"],
    ["`label_0`, `label_1`, …", "side of surface k for the cell: +1, −1, or 0 if surface k is not applicable there"],
    ["`seed_id`", "index of the generating seed"],
    ["`on_surface`", "1 if the seed is one of the frozen pairs on a surface"],
    ["`volume`", "cell volume in world units"],
    ["`wrong_volume`", "volume of the cell lying on the wrong side of a surface, local-plane estimate"],
    ["`aspect_ratio`", "cell elongation (1 = compact)"],
    ["`n_faces`", "number of faces of the cell"]], widths=[4, 12.4])
P("Files written to **OutputFolder** (if empty a temporary folder is created and its path is printed in the report): `<BaseName>_cells.vtu`, `<BaseName>_seeds.vtp` (all seeds with the array *fixed*) "
  "and `<BaseName>_report.txt` (the same text as the Output Messages window, plus date, random seed and number of surface samples). The cells file can be re-opened in ParaView at any time and used directly by the downstream codes that read VTU.")
H("6.4  The calculation report", 2)
P("After every run the report is written to **View ▸ Output Messages**. It contains: processor and threads, timings of the stages, domain and normalisation, surfaces with number of vertices/triangles and bounds, "
  "**surface limits** detected, parameters, quality metrics (section 8), cells per region, volume check (sum of the cell volumes against the volume of the box) and the **region legend**.")
FIGURE("FigGUI11_report.png", "Calculation report in the ParaView Output Messages window (fault example).", 13)
H("6.5  Stopping a calculation", 2)
P("The **Abort** button of ParaView stops the calculation at the next iteration step; no output is produced. The progress bar shows the stage and, during the optimisation, the iteration number and the current energy.")

# ------------------------------------------------------------------------------------------------------------------------ 7
H("7  Parameter reference")
P("The same text appears as tooltip when the mouse is held over the name of the property in the Properties panel. Properties marked (adv) are visible after pressing the gear icon.")
TABLE(["Property", "Default", "Meaning and guidance"], [
    ["**Cells**", "1200", "Total number of seeds (cells), frozen pairs included. The computing time grows approximately as N^0.7 (section 10). Rule of thumb: the cell size is (1/N)^(1/3) of the box side."],
    ["**DomainMode**", "Bounds of the surfaces", "*Bounds of the surfaces*: bounding box of all the surfaces. *Custom box*: the six values of Bounds."],
    ["**Bounds**", "0,1,0,1,0,1", "xmin, xmax, ymin, ymax, zmin, zmax in model units; used only with Custom box. Surfaces may extend beyond the box."],
    ["**AutomaticLimits**", "on", "Detects which surfaces end on another surface (section 4.4). Switch off only to reproduce a manual set-up."],
    ["**FaultLimits** (adv)", "empty", "Manual override: lines `i, j, s`. Empty = automatic only. Manual lines win over the automatic result for that surface."],
    ["**FaceWeight** (adv)", "1000", "Weight μ of the small-face penalty, relative to the initial CVT energy. Larger: fewer tiny faces and more regular cells, slightly less sharp surfaces."],
    ["**FaceTau** (adv)", "0.6", "Faces smaller than τ × (median face area) are penalised. Typical 0.4–0.8; 0 disables."],
    ["**CutWeight** (adv)", "10", "Weight λ of the volume of cells cut by a surface. Larger: faces follow the surfaces more closely, possibly at the expense of cell shape."],
    ["**MaxIterations** (adv)", "80", "Maximum L-BFGS iterations. The optimisation stops earlier if it converges. Increase (150–300) for the final high-quality grid."],
    ["**SurfaceSamples** (adv)", "30000", "Sample points per surface used for distances and sides. The benchmark uses max(30000, 2.5 N). Increase for rough surfaces."],
    ["**Threads**", "0", "CPU threads, 0 = all logical cores."],
    ["**OutputFolder**", "empty", "Where VTU, VTP and report are written. Empty = temporary folder."],
    ["**BaseName**", "conforming_voronoi", "Prefix of the output files."],
    ["**Seed** (adv)", "1", "Random seed of the free seeds; same value = same starting seeds (the optimisation can differ slightly with a different number of threads)."],
    ["**Surfaces** (PLY source)", "empty", "One path per line, optionally `path, i, s`."],
    ["**Case** (example source)", "Multi-surface", "Multi-surface (3 PLY, 6 regions) or Fault (5 PLY, 6 regions)."]], widths=[3.6, 2.8, 10])
NOTE("The weights of the energy are not independent of the problem size: μ and ν are multiplied by the initial CVT energy of the grid so that the defaults are meaningful from 10³ to 10⁵ cells.", "Note")
H("7.1  Tuning advice", 2)
TABLE(["Symptom", "What to change"], [
    ["Cells cross the surface visibly (wrong-region fraction too high)", "Increase CutWeight (×3), MaxIterations, and Cells (the surface is resolved with cells of size h)."],
    ["Many tiny faces / thin cells", "Increase FaceWeight (×2–3) and FaceTau up to 0.8."],
    ["Elongated cells (aspect ratio > 5)", "Increase MaxIterations; check that the surfaces are not closer than ~2 cell sizes (two surfaces at distance < h cannot both be resolved)."],
    ["Run is too long", "Reduce MaxIterations to 30–50 for a preview; the first 20–30 iterations give most of the gain."],
    ["Result different at each run", "Change **Seed** for another realisation. With the same Seed the starting seeds are the same; the number of threads can change the summation order and slightly the result."]], widths=[6.4, 10])

# ------------------------------------------------------------------------------------------------------------------------ 8
H("8  Quality metrics")
P("The report lists the following measures, computed after the optimisation.")
TABLE(["Metric", "Definition and interpretation"], [
    ["Cut volume fraction", "Fraction of the total volume lying in cells cut by a surface, estimated with locally planar surfaces. Target: below ~1–2 %."],
    ["Wrong-region fraction (Monte Carlo)", "10⁶ random points are classified by their cell and by the surfaces; the fraction with different labels is the volume error of the conformity (ideal 0). It decreases with N (0.80 % at 1000 cells, 0.14 % at 10 000 and 0.034 % at 100 000 in the benchmark)."],
    ["Aspect ratio", "Square root of the ratio between the largest and the smallest eigenvalue of the covariance matrix of the cell vertices (1 = isotropic cell). The mean is about 1.5 in the examples; the maximum depends on the geometry (3.7–5.1 in the benchmark from 1000 to 100 000 cells)."],
    ["Small faces", "Percentage of faces smaller than 5 % of the median face area (5–10 % in the benchmark). They are penalised but not forbidden: a tiny face means a very weak flow connection."],
    ["Volume CV", "Coefficient of variation (standard deviation / mean) of the cell volumes (0.16–0.22 at 1000–2000 cells in the examples)."],
    ["Volume check", "Sum of the cell volumes against the volume of the box (should be 1 to numerical precision)."]], widths=[4.5, 11.9])
P("The aspect ratio of a cell is computed from the eigenvalues λ_min ≤ λ_mid ≤ λ_max of the covariance matrix of its vertices:")
EQ(r"\mathrm{AR}=\sqrt{\frac{\lambda_{\mathrm{max}}}{\lambda_{\mathrm{min}}}}")

# ------------------------------------------------------------------------------------------------------------------------ 9
H("9  Algorithm")
P("This section summarises the method for readers who want to understand or extend the engine. All formulae refer to the normalised unit box.")
H("9.1  Surface representation", 2)
P("Each surface is sampled with M area-uniform points; for each sample a normal is obtained from the mesh and the points are stored in a kd-tree. The local geometry at a position x is a **smooth Gaussian plane**: "
  "the weighted mean point q(x) and the weighted mean normal n(x) of the samples within 3σ, with Gaussian weights of width σ = 0.6 h (h = N^(−1/3)). "
  "The signed distance of x from the surface is then")
EQ(r"d(x)=n(x)\cdot(x-q(x)),\quad q(x)=\frac{\sum_{j}w_{j}p_{j}}{\sum_{j}w_{j}},\quad w_{j}=\mathrm{exp}\paren{-\frac{\norm{x-p_{j}}^{2}}{2\sigma^{2}}}")
P("where p_j are the sample points within 3σ of x, and the sign of d(x) defines the label of a point with respect to the surface. The width of the Gaussian is")
EQ(r"\sigma=0.6\,h,\quad h=N^{-1/3}")
H("9.2  Seeds", 2)
P("Frozen pairs are generated on every surface with blue-noise (Poisson-disc) spacing s = 1.2 h and offset δ = 0.3 s along the normal; around every surface a forbidden band of 0.8 h and, near other surfaces, a keep-out distance of 0.5 h are respected. "
  "Free seeds are generated randomly outside the band, then relaxed with 40 Lloyd iterations (Voro++ centroids), with the frozen pairs held fixed. Coincident seeds, which make Voro++ fail, are automatically spread.")
H("9.3  Energy", 2)
EQ(r"E=E_{\mathrm{CVT}}+\lambda V_{\mathrm{cut}}+\mu P_{\mathrm{face}}+\nu P_{\mathrm{vol}}")
P("**E_CVT** is the centroidal Voronoi energy, the sum over the cells V_i of the integral of the squared distance from the seed s_i,"); EQ(r"E_{\mathrm{CVT}}=\sum_{i}\int_{V_{i}}\norm{x-s_{i}}^{2}\,dx")
P("which favours compact, round cells. "
  "**V_cut** is the volume of the parts of the cells lying on the wrong side of the surfaces (smooth local planes) with respect to the seed of the cell: it measures how much a cell crosses a surface. "
  "**P_face** and **P_vol** are quality penalties:")
EQ(r"P_{\mathrm{face}}=\frac{1}{N_{f}}\sum_{f}\paren{\frac{\max\paren{0,\tau A_{\mathrm{ref}}-A_{f}}}{A_{\mathrm{ref}}}}^{2}")
EQ(r"P_{\mathrm{vol}}=\frac{1}{N}\sum_{i}\paren{\frac{m_{i}}{\bar{m}}-1}^{2}")
P("where A_f is the area of face f, A_ref the median face area, m_i the volume of cell i and m̄ the mean cell volume. The weights μ and ν are expressed in units of the initial CVT energy. "
  "Defaults: λ = 10 (CutWeight), μ = 1000 (FaceWeight), ν = 30, τ = 0.6 (FaceTau).")
H("9.4  Gradient and optimiser", 2)
P("The analytic gradient of E with respect to the positions of the free seeds is computed on the Voronoi diagram obtained with Voro++ (shape derivatives of the faces and chain rule from the vertices to the generating seeds); "
  "it is parallelised with OpenMP over the cells and the faces. It is exact for E_CVT, P_vol and P_face, and exact for V_cut with frozen local planes. "
  "The gradient was validated against finite differences and against an independent Python implementation (agreement to 10⁻¹³ on the free seeds). "
  "The frozen seeds are not variables. The energy is minimised with a bound-constrained **L-BFGS** (active variables frozen, Armijo backtracking along the projected path); one evaluation of energy and gradient costs 0.03 s at 1000 cells, 0.09 s at 10 000 and 1.5 s at 100 000 cells on 20 threads (0.18 s and 0.52 s at 1000 and 10 000 cells on 2 cores).")
H("9.5  Cell export", 2)
P("The final Voronoi cells are computed with Voro++ in the unit box (walls) and exported as VTK_POLYHEDRON cells with face lists, then scaled back to world coordinates. "
  "The Monte-Carlo error is evaluated with 10⁶ random points and the nearest-seed rule.")
H("9.6  Comparison with the Python prototype", 2)
TABLE(["", "Python (SciPy / Qhull)", "C++ 1 thread", "C++ 2 threads"], [
    ["Whole run (fault, 1200 seeds, 80 iterations)", "6006 s (100 min)", "117.5 s", "60.5 s"],
    ["One energy + gradient evaluation", "22.9 s", "0.31 s", "0.15 s"],
    ["Speed-up of the whole run", "1×", "51×", "99×"]], widths=[6.4, 3.8, 3, 3.2])
P("The quality of the result is the same (cut volume 1.12 % vs 1.11 %, wrong-region fraction 0.81 % vs 0.81 %, maximum aspect 3.10 in both).")

# ------------------------------------------------------------------------------------------------------------------------ 10
H("10  Benchmark")
P("The script `benchmark_paraview.py` runs the engine on the fault example for an increasing number of cells and writes the table, the scaling exponents and the figures. "
  "It must be run with the Python of ParaView so that the same interpreter and libraries are measured.")
CODE('"C:\\Program Files\\ParaView 5.10.1-Windows-Python3.9-msvc2017-AMD64\\bin\\pvpython.exe" benchmark_paraview.py\n'
     '  (options)  --sizes 1000,2000,5000,10000,20000,50000,100000   --maxit 80   --threads 0   --max-seconds 7200   --shot-size 1800x1500')
P("Inside ParaView the script can be started from **Tools ▸ Python Shell ▸ Run Script**; the GUI is blocked while it runs and the progress goes to Output Messages and to `benchmark_log.txt`. "
  "The default time limit of a single run is 2 hours; a run that exceeds it is cancelled and the benchmark goes on.")
P("The figures of this chapter are written by the script itself into `Docs/figures/` (or the folder given with `--fig-dir`), with the names shown in the captions, so that the manual and the paper use exactly the same files. "
  "Each screenshot is a 3D view of the model with a cut-away that shows the interior, cells coloured by region, legend and title; it is rendered in a separate pvbatch/pvpython process so that a rendering problem cannot affect the ParaView GUI.")
sizes = [1000, 2000, 5000, 10000, 20000, 50000, 100000]
t = doc.add_table(rows=0, cols=2); t.alignment = WD_TABLE_ALIGNMENT.CENTER
_start = _cap[0]
for i in range(0, len(sizes), 2):
    row = t.add_row().cells
    for j in range(2):
        if i + j >= len(sizes): continue
        n = sizes[i + j]; fn = "FigBench%02d_N%d.png" % (i + j + 1, n); path = os.path.join(FIG, fn); c = row[j]; c.text = ""
        if os.path.isfile(path): c.paragraphs[0].alignment = WD_ALIGN_PARAGRAPH.CENTER; c.paragraphs[0].add_run().add_picture(path, width=Cm(7.8))
        else:
            missing.append(fn); shade(c, "EDEDED"); c.paragraphs[0].alignment = WD_ALIGN_PARAGRAPH.CENTER; r = c.paragraphs[0].add_run("\n[ IMAGE PLACEHOLDER ]\nDocs/figures/" + fn + "\n"); r.font.size = Pt(8.5)
        p = c.add_paragraph(); p.alignment = WD_ALIGN_PARAGRAPH.CENTER; r = p.add_run("(%s) N = %d cells" % ("abcdefg"[i + j], n)); r.font.size = Pt(9)
_cap[0] += 1
cp = doc.add_paragraph(); cp.alignment = WD_ALIGN_PARAGRAPH.CENTER; r = cp.add_run("Figure %d. " % _cap[0]); r.bold = True; r.font.size = Pt(9.5)
r = cp.add_run("Fault example gridded with an increasing number of cells (FigBench01–07); cut-away view coloured by region."); r.font.size = Pt(9.5)
FIGURE("FigBench08_timing_quality.png", "Computation time (left) and quality (right) versus number of cells: total time and optimisation time; wrong-region fraction and faces smaller than 5 % of the median area.", 15)
H("10.1  Results", 2)
import csv, numpy as np
_csv = [os.path.join(HERE, "..", "benchmark_results", "benchmark_results.csv"), os.path.join(HERE, "..", "benchmark_results.csv")]
_csv = [c for c in _csv if os.path.isfile(c)]
if not _csv:
    P("[Run benchmark_paraview.py and rebuild the manual: the results table is read from benchmark_results/benchmark_results.csv.]")
else:
    R = [r for r in csv.DictReader(open(_csv[0])) if r.get("status") == "ok"]; f = lambda r, k: float(r[k])
    rows = [[r["N"], r["fixed"], "%.1f" % f(r, "t_seeds"), "%.1f" % f(r, "t_ref"), "%.1f" % f(r, "t_opt"), "%.1f" % f(r, "t_metrics"), "%.1f" % f(r, "t_total"), r["nit"], r["nfev"],
             "%.3f" % f(r, "t_per_eval"), "%.3f" % (100 * f(r, "mc_end")), "%.1f" % f(r, "aspect_max"), "%.1f" % f(r, "small_pct"), "%.0f" % f(r, "rss_mb")] for r in R]
    lg = np.log([f(r, "N") for r in R]); ex = lambda k: np.polyfit(lg, np.log([f(r, k) for r in R]), 1)[0]
    a, b = R[0], R[-1]; thr = int(f(a, "threads"))
    info = {}
    _rep = os.path.join(os.path.dirname(_csv[0]), "benchmark_report.txt")
    if os.path.isfile(_rep):
        for ln in open(_rep, encoding="utf-8", errors="replace"):
            for k in ("Machine", "RAM", "ParaView", "Python"):
                if ln.startswith(k + ":"): info[k] = ln.split(":", 1)[1].strip()
    mach = info.get("Machine", "[add the CPU model]"); ram = info.get("RAM", "[add RAM]"); pvv = info.get("ParaView", "[add the ParaView version]")
    P("The table reports the benchmark run on the production machine (%s; RAM %s; ParaView %s; %d threads, maximum 80 L-BFGS iterations, fault example; file `benchmark_results.csv`). "
      "A reference run on a 2-core Linux sandbox gave 66 s at 1000 cells, 148 s at 5000 and 202 s at 10000." % (mach, ram, pvv, thr))
    TABLE(["N", "fixed seeds", "seeds (s)", "setup (s)", "optimisation (s)", "metrics (s)", "total (s)", "L-BFGS it.", "evals", "s / eval", "wrong region %", "aspect max", "faces < 5 %", "memory (MB)"], rows, size=7.5)
    P("The total time grows as N^%.2f (from %.0f s at %s cells to %.1f min at %s), the cost of one energy evaluation as N^%.2f and the placement of the seeds as N^%.2f. "
      "The runs that reach the 80 iterations allowed did not converge; the smaller ones stop earlier, so the time per evaluation is the cleanest measure of the engine cost. "
      "The wrong-region fraction decreases from %.2f %% at %s cells to %.3f %% at %s, the maximum aspect ratio stays between %.1f and %.1f, the faces smaller than 5 %% of the median area "
      "decrease from %.1f %% to %.1f %%, and the memory grows slowly (%.1f GB to %.1f GB). The output file is %.0f MB at %s cells." %
      (ex("t_total"), f(a, "t_total"), a["N"], f(b, "t_total") / 60, b["N"], ex("t_per_eval"), ex("t_seeds"), 100 * f(a, "mc_end"), a["N"], 100 * f(b, "mc_end"), b["N"],
       min(f(r, "aspect_max") for r in R), max(f(r, "aspect_max") for r in R), f(a, "small_pct"), f(b, "small_pct"), f(a, "rss_mb") / 1e3, f(b, "rss_mb") / 1e3, f(b, "vtu_mb"), b["N"]))

# ------------------------------------------------------------------------------------------------------------------------ 11
H("10.2  Comparison with a regular Cartesian grid", 2)
P("To quantify the advantage of conforming grids, the same fault model was discretised with a **regular Cartesian grid** of n × n × n cubes, with n the integer closest to the cubic root of the number of cells (1000 → 10³, 10 000 → 22³, 100 000 → 46³), "
  "so that the number of cells is similar to, but not exactly equal to, that of the Voronoi grids. The script `benchmark_cartesian.py` places one seed at the centre of every cube (the Voronoi cells of these seeds are exactly the cubes), "
  "gives every cube the region of its centre and measures the volume in the wrong region with the **same engine functions, the same Monte-Carlo points and the same surface samples** used for the conforming grids. "
  "No optimisation is performed: the seeds stay on the lattice. The error is therefore only the geometric error of representing the surfaces with cubes (staircase approximation).")
_cc = os.path.join(HERE, "..", "benchmark_cartesian_results", "cartesian_results.csv")
if os.path.isfile(_cc) and _csv:
    C_ = [r for r in csv.DictReader(open(_cc)) if r.get("status") == "ok"]; V_ = {int(r["N"]): r for r in R}
    rows_c = []
    for r in C_:
        v = V_.get(int(r["N_target"])); rows_c.append([r["N_target"], "%s³" % r["n"], r["N_cart"], "%.3f" % (100 * float(r["mc_wrong"])), ("%.3f" % (100 * float(v["mc_end"]))) if v else "-",
                                                      ("%.0f" % (float(r["mc_wrong"]) / float(v["mc_end"]))) if v else "-", ("%.3f" % (100 * float(r["cut"])))])
    TABLE(["Target N", "Cartesian grid", "Cartesian cells", "Cartesian wrong region %", "Conforming Voronoi wrong region %", "ratio", "Cartesian cut-volume estimate %"], rows_c, size=8)
    lc = np.log([float(r["N_cart"]) for r in C_]); ec = np.polyfit(lc, np.log([float(r["mc_wrong"]) for r in C_]), 1)
    lv = np.log([float(r["N"]) for r in R]); ev = np.polyfit(lv, np.log([float(r["mc_end"]) for r in R]), 1)
    n_eq = float(np.exp((np.log(float(R[0]["mc_end"])) - ec[1]) / ec[0]))
    P("The volume in the wrong region of the Cartesian grid decreases as N^-%.2f, the exponent expected for a staircase approximation of a surface (N^-1/3, the error being proportional to the cube size), "
      "whereas the conforming Voronoi grid decreases as N^-%.2f. The conforming grid is %.0f times more accurate at %s cells and %.0f times at %s cells. Put differently, the conforming grid with only %s cells (error %.2f %%) "
      "is more accurate than the Cartesian grid with %s cells (%.2f %%); a Cartesian grid would need about %s cells to reach the same error as the %s-cell conforming grid. "
      "The independent local-plane estimate of the cut volume agrees with the Monte-Carlo result to within 1 %%, which confirms the measurement." %
      (-ec[0], -ev[0], float(C_[0]["mc_wrong"]) / float(R[0]["mc_end"]), R[0]["N"], float(C_[-1]["mc_wrong"]) / float(R[-1]["mc_end"]), R[-1]["N"], R[0]["N"], 100 * float(R[0]["mc_end"]), C_[-1]["N_cart"], 100 * float(C_[-1]["mc_wrong"]), "%.1f × 10^%d" % (n_eq / 10 ** int(np.floor(np.log10(n_eq))), int(np.floor(np.log10(n_eq)))), R[0]["N"]))
FIGURE("FigCart08_comparison.png", "Volume in the wrong region versus number of cells for the regular Cartesian grid and for the conforming Voronoi grid (fault example, same measure and same surface samples).", 13)
t = doc.add_table(rows=0, cols=2); t.alignment = WD_TABLE_ALIGNMENT.CENTER
for i in range(0, len(sizes), 2):
    row = t.add_row().cells
    for j in range(2):
        if i + j >= len(sizes): continue
        n = sizes[i + j]; fn = "FigCart%02d_N%d.png" % (i + j + 1, n); path = os.path.join(FIG, fn); c = row[j]; c.text = ""
        if os.path.isfile(path): c.paragraphs[0].alignment = WD_ALIGN_PARAGRAPH.CENTER; c.paragraphs[0].add_run().add_picture(path, width=Cm(7.8))
        else:
            missing.append(fn); shade(c, "EDEDED"); c.paragraphs[0].alignment = WD_ALIGN_PARAGRAPH.CENTER; r = c.paragraphs[0].add_run("\n[ IMAGE PLACEHOLDER ]\nDocs/figures/" + fn + "\n"); r.font.size = Pt(8.5)
        p = c.add_paragraph(); p.alignment = WD_ALIGN_PARAGRAPH.CENTER; r = p.add_run("(%s) N = %d cells" % ("abcdefg"[i + j], n)); r.font.size = Pt(9)
_cap[0] += 1
cp = doc.add_paragraph(); cp.alignment = WD_ALIGN_PARAGRAPH.CENTER; r = cp.add_run("Figure %d. " % _cap[0]); r.bold = True; r.font.size = Pt(9.5)
r = cp.add_run("Regular Cartesian grids of the fault example (FigCart01–07), same cut-away view and region colours as the conforming grids of Figure %d." % (_cap[0] - 3)); r.font.size = Pt(9.5)
P("The comparison measures the geometric error in the assignment of the rock type to the volume. It does not measure the numerical accuracy of a flow or transport simulation, which also depends on the connectivity "
  "(a cube has 6 neighbours, a Voronoi cell typically 14–15) and on the orthogonality of the cell faces. The Cartesian grid is, however, practically free to build (about 1.6 s at 1000 cells against 12 s for the conforming grid "
  "on the same machine, mostly the optimisation), so the gain in accuracy has a computing cost that should be weighed against the simulation cost.")

H("11  Scripting and command-line use")
H("11.1  From the ParaView Python shell", 2)
CODE("from paraview.simple import *\n"
     "LoadPlugin(r'C:\\Dev\\ConformingVoronoi3D\\ConformingVoronoiPlugin.py', remote=False, ns=globals())\n"
     "src = ConformingVoronoiPLYfiles()\n"
     "src.Surfaces = '\\n'.join([r'C:\\data\\s0.ply', r'C:\\data\\s1.ply', r'C:\\data\\fault.ply'])\n"
     "src.Cells = 5000\n"
     "src.OutputFolder = r'C:\\data\\out'\n"
     "src.UpdatePipeline()\n"
     "Show(src); Render()")
H("11.2  Without ParaView: the Python wrapper", 2)
P("`confeng.py` can be used from any Python with numpy. `run_pipeline.py` shows the complete sequence for a folder of PLY files:")
CODE("python run_pipeline.py <folder with surface_*.ply> fault <output prefix>      # environment variables: N, MAXIT, SEED, THREADS\n"
     "pvpython paraview_show.py <prefix>_cells.vtu snapshot.png [width height]")
H("11.3  Low-level API", 2)
P("The engine exports a plain C interface (`conforming_engine.cpp`): `ce_create`, `ce_load_surface_ply`, `ce_load_surface_mesh` (triangle arrays instead of files), `ce_set_box`, `ce_run`, `ce_eval`, `ce_sdist` and others. "
  "On Windows every exported function needs explicit `argtypes` in ctypes (pointers are 64-bit); `confeng.load()` does this.")

# ------------------------------------------------------------------------------------------------------------------------ 12
H("12  Troubleshooting")
TABLE(["Message / symptom", "Cause and remedy"], [
    ["*PLY file not found: /examples/…*", "Relative path interpreted from the drive root. Type the full path (`C:\\Dev\\ConformingVoronoi3D\\examples\\fault\\surface_0.ply`)."],
    ["*ce_run failed (2): cell computation failed*", "Two seeds coincided. Fixed in the present version (coincident seeds are spread, and the run is retried with a different seed up to four times). If it appears, change **Seed**."],
    ["*ctypes.ArgumentError: … int too long to convert*", "Old copy of `confeng.py` without argtypes for all the exported functions. Update `confeng.py` and rebuild the DLL."],
    ["No tooltips", "Old plugin file; reload the plugin (Tools ▸ Manage Plugins) after replacing `ConformingVoronoiPlugin.py`. ParaView must be restarted."],
    ["Calculation ends but nothing is shown", "Press the eye icon; check the Information tab (cells, bounds). The log line *Output grid handed to ParaView …* in Output Messages gives the number of cells."],
    ["Change Input… is greyed out", "It is enabled only after the first Apply. Use Group Datasets (section 6.1)."],
    ["Only two regions, the others missing", "The filter ran on a single surface (first Apply). Change the input or use Group Datasets and apply again."],
    ["A horizon crosses the fault", "Automatic limits did not recognise the junction (surface does not touch the fault within 3× the sample spacing). Raise SurfaceSamples, extend the horizon slightly into the fault or enter the limit in FaultLimits."],
    ["Black or empty benchmark screenshots", "Set the environment variable `PARAVIEW_BIN` to the bin folder of ParaView (the renderer runs in a separate pvbatch process); see `benchmark_log.txt`."],
    ["Calculation very slow", "Check Threads = 0, reduce MaxIterations, remove other loads. Memory is ~0.9 GB at 10 000 cells and 1.3 GB at 100 000."]], widths=[5.6, 10.8])

# ------------------------------------------------------------------------------------------------------------------------ 13
H("13  Limitations")
B("The grid is **approximately** conforming: the faces follow the surfaces with a residual error that decreases with N (fraction of the volume with a wrong region: 0.80 % at 1000 cells, 0.034 % at 100 000). Exact conformity is not guaranteed and not intended.")
B("Two surfaces closer than about one cell size cannot be resolved separately.")
B("A surface can be limited by only one other surface; chains and mutual contacts are reported but not resolved.")
B("The region numbers depend on the surface order.")
B("Very sharp features (edges, corners of the surfaces) are smoothed by the local-plane model with σ ≈ 0.6 h.")
B("The Voro++ cells are convex polyhedra: concave regions are approximated by several cells.")
B("Fixed-pair seeds are a sizeable fraction of N (≈ 40 % at 1000 cells with five surfaces), so very small N with many surfaces leaves few free seeds.")

# ------------------------------------------------------------------------------------------------------------------------ 14
H("14  Licence, citation and credits")
P("The plugin is intended to be open source. [Add the licence of the plugin here.] The Voro++ library by Chris H. Rycroft is distributed under a modified BSD licence (a patched copy is included in `voro/`, see `voro/LICENSE`).")
P("If you use the plugin in a publication please cite [reference of the paper in preparation] and the companion plugin: S. Bonduà et al., *Voronoi3D*, SoftwareX [reference to complete].")
P("The work was inspired by the literature on Voronoi grids for geological models, in particular the papers by Merland, Caumon, Lévy and co-workers and by Collon-Drouaillet et al. (Computers & Geosciences, 2014).")
H("Appendix A  List of figures to supply", 1)
P("Figures named `FigBench…` are produced by the benchmark script; figures named `FigGUI…` are screenshots to be taken in ParaView and saved with exactly the following names in `Docs/figures/`. Run `python build_manual.py` again to insert them.")
TABLE(["File name", "Content"], [
    ["`FigGUI01_plugin_manager.png`", "Manage Plugins dialog with the plugin loaded"],
    ["`FigGUI02_menus.png`", "Sources and Filters menus showing the three entries"],
    ["`FigGUI03_example_panel.png`", "Properties panel of the example source"],
    ["`FigGUI04_example_result.png`", "Fault example 1200 cells, coloured by region"],
    ["`FigGUI05_threshold.png`", "Threshold on region (single region)"],
    ["`FigGUI06_seeds.png`", "Seeds (frozen pairs and free seeds)"],
    ["`FigGUI07_input_surfaces.png`", "The five PLY surfaces loaded"],
    ["`FigGUI08_group_datasets.png`", "Pipeline Browser with Group Datasets and the filter"],
    ["`FigGUI09_filter_panel.png`", "Properties panel of the filter"],
    ["`FigGUI10_ply_source_panel.png`", "Properties panel of the PLY source"],
    ["`FigGUI11_report.png`", "Output Messages with the calculation report"],
    ["`FigBench01…07_N*.png`", "created by benchmark_paraview.py (N = 1000 … 100000)"],
    ["`FigBench08_timing_quality.png`", "created by benchmark_paraview.py"],
    ["`FigCart01…07_N*.png`", "created by benchmark_cartesian.py (regular Cartesian grids)"],
    ["`FigCart08_comparison.png`", "created by benchmark_cartesian.py (wrong volume, Cartesian versus Voronoi)"]], widths=[6.4, 10])

# footer page numbers
fp = sec.footer.paragraphs[0]; fp.alignment = WD_ALIGN_PARAGRAPH.CENTER
r = fp.add_run("Conforming Voronoi 3D – manual v%s – page " % VERSION); r.font.size = Pt(8.5)
r2 = fp.add_run(); r2.font.size = Pt(8.5)
for typ, txt in (("begin", None), (None, "PAGE"), ("end", None)):
    if typ: e = OxmlElement("w:fldChar"); e.set(qn("w:fldCharType"), typ)
    else: e = OxmlElement("w:instrText"); e.set(qn("xml:space"), "preserve"); e.text = txt
    r2._r.append(e)
out = os.path.join(HERE, sys.argv[1] if len(sys.argv) > 1 else "ConformingVoronoi3D_Manual.docx")     # optional argument: output name (use another name if the file is open in Word)
doc.save(out)
print("saved", out); print("placeholders:", len(missing)); [print("  ", m) for m in missing]
