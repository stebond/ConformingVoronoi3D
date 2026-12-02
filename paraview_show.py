# pvpython paraview_show.py cells.vtu [out.png] [width height]
# Colours the polyhedral Voronoi cells by region and cuts away one quadrant (whole cells) to show the interior.  Uses pv_render.py.
import sys, os
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import pv_render
f = sys.argv[1]; out = sys.argv[2] if len(sys.argv) > 2 else os.path.splitext(f)[0] + "_3d.png"
size = (int(sys.argv[3]), int(sys.argv[4])) if len(sys.argv) > 4 else (1800, 1500)
print(pv_render.render_cells(f, out, size=size))
