#!/usr/bin/env python3
"""
Off-screen 3D picture for Tutorial 11: isosurface of the helium volume fraction (default 0.5),
coloured by the streamwise velocity u, inside the outline of the channel, with the density on the
mid-plane z = 0.05 behind it (grey scale).  Several files are placed in a grid of views.

  python3 render_iso.py OUT_a.vtu [OUT_b.vtu ...] -o iso.png [--value 0.5] [--cols 2]

Needs the vtk python package (pip install vtk).  No display is needed: VTK renders off-screen.
"""
import argparse
import vtk
from vtk.util.numpy_support import vtk_to_numpy as v2n

ap = argparse.ArgumentParser(); ap.add_argument("vtu", nargs="+"); ap.add_argument("-o", "--out", default="iso.png")
ap.add_argument("--value", type=float, default=0.5); ap.add_argument("--cols", type=int, default=2)
ap.add_argument("--size", type=int, nargs=2, default=[900, 430], help="pixels of one view (before --scale)")
ap.add_argument("--scale", type=float, default=1.5, help="resolution factor applied to the view size, text and lines (default 1.5)")
A = ap.parse_args(); S = A.scale; A.size = [int(round(x * S)) for x in A.size]

lut = vtk.vtkLookupTable(); lut.SetHueRange(0.667, 0.0); lut.Build()                       # blue -> red for u
grey = vtk.vtkLookupTable(); grey.SetHueRange(0, 0); grey.SetSaturationRange(0, 0); grey.SetValueRange(0.25, 1.0); grey.Build()


def view(fn, with_bar):
    r = vtk.vtkXMLUnstructuredGridReader(); r.SetFileName(fn); r.Update(); g = r.GetOutput()
    t = float(v2n(g.GetFieldData().GetArray("TimeValue"))[0])
    c2p = vtk.vtkCellDataToPointData(); c2p.SetInputData(g); c2p.Update()                  # isosurfaces need nodal values
    iso = vtk.vtkContourFilter(); iso.SetInputConnection(c2p.GetOutputPort())
    iso.SetInputArrayToProcess(0, 0, 0, vtk.vtkDataObject.FIELD_ASSOCIATION_POINTS, "volume_fraction")
    iso.SetValue(0, A.value)
    nrm = vtk.vtkPolyDataNormals(); nrm.SetInputConnection(iso.GetOutputPort()); nrm.SetFeatureAngle(80)
    m = vtk.vtkPolyDataMapper(); m.SetInputConnection(nrm.GetOutputPort()); m.SetScalarModeToUsePointFieldData()
    m.SelectColorArray("u"); m.SetScalarRange(0, 250); m.SetLookupTable(lut)
    a = vtk.vtkActor(); a.SetMapper(m); a.GetProperty().SetSpecular(0.3); a.GetProperty().SetSpecularPower(20)
    pl = vtk.vtkPlane(); pl.SetOrigin(0, 0, 0.05); pl.SetNormal(0, 0, 1)                    # density on the mid-plane
    cut = vtk.vtkCutter(); cut.SetCutFunction(pl); cut.SetInputData(g)
    mc = vtk.vtkPolyDataMapper(); mc.SetInputConnection(cut.GetOutputPort()); mc.SetScalarModeToUseCellFieldData()
    mc.SelectColorArray("density"); mc.SetScalarRange(1.0, 1.9); mc.SetLookupTable(grey)
    ac = vtk.vtkActor(); ac.SetMapper(mc); ac.GetProperty().SetOpacity(0.6); ac.GetProperty().LightingOff()
    out = vtk.vtkOutlineFilter(); out.SetInputData(g)
    mo = vtk.vtkPolyDataMapper(); mo.SetInputConnection(out.GetOutputPort())
    ao = vtk.vtkActor(); ao.SetMapper(mo); ao.GetProperty().SetColor(0, 0, 0); ao.GetProperty().SetLineWidth(S)
    txt = vtk.vtkTextActor(); txt.SetInput(f"t = {t*1e6:.0f} microseconds")
    txt.GetTextProperty().SetColor(0, 0, 0); txt.GetTextProperty().SetFontSize(int(round(22 * S))); txt.SetPosition(15 * S, 12 * S)
    ren = vtk.vtkRenderer(); ren.SetBackground(1, 1, 1)
    for x in (ac, a, ao): ren.AddActor(x)
    ren.AddViewProp(txt)
    if with_bar:
        bar = vtk.vtkScalarBarActor(); bar.SetLookupTable(lut); bar.SetTitle("u [m/s]"); bar.SetNumberOfLabels(6)
        bar.SetWidth(0.07); bar.SetHeight(0.6); bar.SetPosition(0.91, 0.25)
        for p in (bar.GetTitleTextProperty(), bar.GetLabelTextProperty()):
            p.SetColor(0, 0, 0); p.ItalicOff(); p.BoldOff(); p.ShadowOff()
        ren.AddViewProp(bar)
    cam = ren.GetActiveCamera(); cam.SetFocalPoint(0.0, 0.05, 0.05); cam.SetPosition(-0.20, 0.20, 0.50); cam.SetViewUp(0, 1, 0)
    ren.ResetCamera(); cam.Zoom(2.1); ren.ResetCameraClippingRange()
    print(f"{fn}: t = {t*1e6:.1f} us, isosurface triangles {iso.GetOutput().GetNumberOfCells()}")
    return ren


n = len(A.vtu); cols = min(A.cols, n); rows = (n + cols - 1) // cols
win = vtk.vtkRenderWindow(); win.SetOffScreenRendering(1); win.SetSize(A.size[0] * cols, A.size[1] * rows)
for k, fn in enumerate(A.vtu):
    ren = view(fn, with_bar=(k % cols == cols - 1))
    i, j = k % cols, rows - 1 - k // cols
    ren.SetViewport(i / cols, j / rows, (i + 1) / cols, (j + 1) / rows); win.AddRenderer(ren)
win.Render()
w2i = vtk.vtkWindowToImageFilter(); w2i.SetInput(win); w2i.Update()
wr = vtk.vtkPNGWriter(); wr.SetFileName(A.out); wr.SetInputConnection(w2i.GetOutputPort()); wr.Write()
try:                                    # smaller file, same pixels
    from PIL import Image; Image.open(A.out).save(A.out, optimize=True)
except ImportError: pass
print("wrote", A.out)
