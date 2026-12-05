#!/usr/bin/env python3
"""
render_3d.py -- off-screen VTK picture of the wing coloured by the pressure coefficient, with the
sonic surface (Mach 1) of the volume solution drawn translucent above it.

    python3 render_3d.py RUN_DIRECTORY [cp_3d.png]

Uses the last SURF_*.vtu and OUT_*.vtu of the run directory.  Needs the python package vtk.
"""
import sys, os, glob
import numpy as np
import vtk
from vtk.util.numpy_support import vtk_to_numpy as v2n, numpy_to_vtk as n2v

run = sys.argv[1] if len(sys.argv) > 1 else "../case"
out = sys.argv[2] if len(sys.argv) > 2 else "cp_3d.png"
MACH, GAMMA = 0.8395, 1.4
P_INF, Q_INF = 1.0 / GAMMA, 0.5 * MACH ** 2
SCALE = 2                       # the picture is 1500 x 900 pixels times this factor


def last(pattern):
    return sorted(glob.glob(os.path.join(run, pattern)), key=lambda s: int(s.split("_")[-1].split(".")[0]))[-1]


def read(fn):
    r = vtk.vtkXMLUnstructuredGridReader(); r.SetFileName(fn); r.Update(); return r.GetOutput()


ren = vtk.vtkRenderer(); ren.SetBackground(1, 1, 1)

# wing surface, Cp as cell data
s = read(last("SURF_*.vtu"))
cp = (v2n(s.GetCellData().GetArray("pressure")) - P_INF) / Q_INF
a = n2v(cp, deep=True); a.SetName("Cp"); s.GetCellData().AddArray(a)
lut = vtk.vtkLookupTable(); lut.SetNumberOfTableValues(256); lut.SetHueRange(0.667, 0.0); lut.SetRange(-1.2, 0.6); lut.Build()
geo = vtk.vtkGeometryFilter(); geo.SetInputData(s)
for mirror in (1.0, -1.0):
    t = vtk.vtkTransform(); t.Scale(1, mirror, 1)
    tf = vtk.vtkTransformFilter(); tf.SetTransform(t); tf.SetInputConnection(geo.GetOutputPort())
    m = vtk.vtkPolyDataMapper(); m.SetInputConnection(tf.GetOutputPort())
    m.SetScalarModeToUseCellFieldData(); m.SelectColorArray("Cp"); m.SetLookupTable(lut); m.SetScalarRange(-1.2, 0.6)
    act = vtk.vtkActor(); act.SetMapper(m); act.GetProperty().SetInterpolationToFlat(); act.GetProperty().LightingOff()
    ren.AddActor(act)

# sonic surface from the volume solution
v = read(last("OUT_*.vtu")); cd = v.GetCellData()
rho, p = v2n(cd.GetArray("density")), v2n(cd.GetArray("pressure"))
q2 = sum(v2n(cd.GetArray(n)) ** 2 for n in ("u", "v", "w"))
mach = np.sqrt(q2 * rho / (GAMMA * np.maximum(p, 1e-12)))
a = n2v(mach, deep=True); a.SetName("Mach"); cd.AddArray(a)
c2p = vtk.vtkCellDataToPointData(); c2p.SetInputData(v); c2p.Update()
grid = c2p.GetOutput(); grid.GetPointData().SetActiveScalars("Mach")
iso = vtk.vtkContourFilter(); iso.SetInputData(grid); iso.SetValue(0, 1.0); iso.Update()
if iso.GetOutput().GetNumberOfCells():
    m = vtk.vtkPolyDataMapper(); m.SetInputConnection(iso.GetOutputPort()); m.ScalarVisibilityOff()
    act = vtk.vtkActor(); act.SetMapper(m); act.GetProperty().SetColor(0.45, 0.45, 0.5); act.GetProperty().SetOpacity(0.28)
    ren.AddActor(act)

bar = vtk.vtkScalarBarActor(); bar.SetLookupTable(lut); bar.SetTitle("Cp"); bar.SetNumberOfLabels(7); bar.SetLabelFormat("%.1f"); bar.UnconstrainedFontSizeOn()
bar.GetLabelTextProperty().SetFontSize(22 * SCALE); bar.GetTitleTextProperty().SetFontSize(26 * SCALE)
bar.GetLabelTextProperty().ItalicOff(); bar.GetTitleTextProperty().ItalicOff(); bar.GetLabelTextProperty().BoldOff()
bar.GetLabelTextProperty().SetColor(0, 0, 0); bar.GetTitleTextProperty().SetColor(0, 0, 0)
bar.SetWidth(0.05); bar.SetHeight(0.55); bar.SetPosition(0.92, 0.22); ren.AddViewProp(bar)

win = vtk.vtkRenderWindow(); win.SetOffScreenRendering(1); win.AddRenderer(ren); win.SetSize(1500 * SCALE, 900 * SCALE)
cam = ren.GetActiveCamera(); cam.SetFocalPoint(0.62, 0.0, -0.1); cam.SetPosition(-1.9, -2.3, 2.6); cam.SetViewUp(0, 0, 1)
ren.ResetCameraClippingRange(); cam.SetViewAngle(30); cam.Zoom(1.0)
win.Render()
w2i = vtk.vtkWindowToImageFilter(); w2i.SetInput(win); w2i.Update()
pw = vtk.vtkPNGWriter(); pw.SetFileName(out); pw.SetInputConnection(w2i.GetOutputPort()); pw.Write()
try:                                    # smaller file, same pixels
    from PIL import Image; Image.open(out).save(out, optimize=True)
except ImportError: pass
print("wrote", out)
