# UCNS3D tutorials

Eleven step-by-step cases for the [UCNS3D](https://github.com/ucns3d-team/UCNS3D) compressible flow solver. Each one runs on a workstation in a few seconds to about half an hour, and each has its own page with the problem description, the mesh, the input file, the commands to type and the results you should get.

**Version 1.0, 5 December 2026.** The solver version used and the licence are given in the last section of this page.

**Dataset:** the meshes and the full results of all eleven tutorials are archived on Zenodo as *UCNS3D Tutorials (v1.0)*, [doi:10.5281/zenodo.24867499](https://doi.org/10.5281/zenodo.24867499).

Most tutorials use the finite-volume schemes (MUSCL, WENO, CWENO). Tutorials 2, 4 and 9 also use the Discontinuous Galerkin (DG) method.

## The tutorials

| # | Case | Dim | Equations | Method | Main topic |
|---:|---|---|---|---|---|
| 1 | [Linear advection, order of accuracy and limiters](T01_linear_advection_fv/README.md) | 2D | Linear advection | FV: MUSCL, WENO | First run, periodic mesh, measuring the order; MUSCL limiters at face points and at vertices on a smooth and a discontinuous profile |
| 2 | [Linear advection with DG](T02_linear_advection_dg/README.md) | 2D | Linear advection | DG P1–P3 | Switching from FV to DG, cost against accuracy |
| 3 | [Double Mach reflection](T03_double_mach_reflection/README.md) | 2D | Euler | FV: WENO | Strong shocks, choice of Riemann solver |
| 4 | [Kelvin–Helmholtz instability](T04_kelvin_helmholtz/README.md) | 2D | Euler | FV: MUSCL, CWENOZ, and hybrid DG–FV | Effect of the scheme on small scales |
| 5 | [Laminar cylinder, Re = 100](T05_laminar_cylinder/README.md) | 2D | Navier–Stokes | FV, implicit dual time | Viscous walls, far field, forces, shedding frequency |
| 6 | [NACA 0012 aerofoil](T06_naca0012_rans/README.md) | 2D | RANS (Spalart–Allmaras) | FV: MUSCL, WENO, implicit | Steady turbulent flow, Cp, restart |
| 7 | [Shock–helium bubble](T07_shock_helium_bubble_2d/README.md) | 2D | Multicomponent Euler | FV: CWENO | Two species, interface capturing |
| 8 | [Turbulent shock / boundary-layer interaction](T08_turbulent_swbli/README.md) | 2D | RANS (Spalart–Allmaras) | FV: MUSCL, WENO, implicit | Mach 2.85 compression ramp, separation |
| 9 | [Taylor–Green vortex, Re = 1600](T09_taylor_green_vortex/README.md) | 3D | Navier–Stokes (implicit LES) | FV: MUSCL, WENO, and DG P2 | 3D periodic box, dissipation rate, low-Mach correction |
| 10 | [ONERA M6 wing](T10_onera_m6/README.md) | 3D | RANS (Spalart–Allmaras) | FV, implicit | 3D hybrid mesh, transonic wing |
| 11 | [Shock–helium bubble in 3D](T11_shock_helium_bubble_3d/README.md) | 3D | Multicomponent Euler | FV: CWENO | 3D version of Tutorial 7 |

Start with Tutorial 1: it explains the workflow that all the others reuse.

## What you need

| Item | Used for |
|---|---|
| The UCNS3D executable `ucns3d_p` | Running the cases. It is assumed to be built already; see the main [README](https://github.com/ucns3d-team/UCNS3D) for the build |
| An MPI runtime (`mpirun`) | Launching the executable |
| [Gmsh](https://gmsh.info) 4.x | Regenerating the meshes (optional: all meshes are provided) |
| Python 3 with `numpy` | The mesh converter `tools/gmsh2ucns3d.py` |
| [ParaView](https://www.paraview.org) | Looking at the `.vtu` results |
| Python packages `matplotlib` and `vtk` | Optional: the plotting scripts in `tools/` and in each `reference/` folder |

All the timings quoted in the tutorials were measured with **2 MPI processes × 5 OpenMP threads** (10 cores) on a 16-core workstation.

## Layout of a tutorial folder

```text
Txx_name/
  README.md     the tutorial page
  mesh/         Gmsh script (.geo), Gmsh mesh (.msh, format 2.2) and, for some cases, the native mesh
  case/         ready-to-run folder: native mesh (GRID.cel, GRID.vrt, GRID.bnd), UCNS3D.DAT and any companion .DAT file
  reference/    small result files (errors, forces, profiles) and the scripts that draw the figures
  figures/      pictures used on the page
  results/      full output of our own runs: logs, text outputs and .vtu solution files
```

The files are split in two sets:

| Set | Content | Where |
|---|---|---|
| Text files | pages, `.geo` scripts, `UCNS3D.DAT`, `reference/`, `figures/`, `tools/`, `docs/` | the git repository |
| Dataset | `.msh` meshes, native `GRID.*` files, `results/` | Zenodo, *UCNS3D Tutorials (v1.0)*: [https://doi.org/10.5281/zenodo.24867499](https://doi.org/10.5281/zenodo.24867499) |

If you have only the text files, either download the dataset from Zenodo and unpack it over this `Tutorials` folder, so that the `mesh/`, `case/` and `results/` folders of each tutorial are filled in, or regenerate the meshes with the commands in each tutorial. The `results/` folders are there for comparison; no tutorial needs them to run.

## The workflow in five steps

**1. Make the mesh with Gmsh** and save it in format 2.2:

```bash
gmsh -2 case.geo -format msh2 -o case.msh
```

Use `-3` for a 3D mesh.

**2. Convert it to the UCNS3D native format:**

```bash
python3 tools/gmsh2ucns3d.py case.msh -o run_folder
```

This writes `GRID.cel`, `GRID.vrt` and `GRID.bnd`. The boundary condition of each boundary is taken from the **name** of its Gmsh physical group:

| Name starts with | Code | Boundary condition |
|---|---:|---|
| `inflow`, `inlet` | 1 | Inflow: the free-stream state of `UCNS3D.DAT` is imposed |
| `outflow`, `outlet` | 2 | Outflow |
| `symmetry`, `slip` | 3 | Symmetry plane or inviscid (slip) wall |
| `wall` | 4 | Solid wall: no-slip for viscous flow, slip for Euler |
| `periodic` | 5 | Periodic |
| `farfield` | 6 | Pressure far field (characteristic) |

Solver versions that include the Gmsh reader (see `docs/BIGMESH.md` in the UCNS3D repository) can skip this step: put the Gmsh file in the run folder as `grid.msh` and the solver converts it itself, with the same naming rules. The tutorials were run with the converter above. UCNS3D can also read an ANSYS Fluent `grid.msh` directly.

**3. Write `UCNS3D.DAT`.** The file is read by line number, so change values but never add or remove lines. Each tutorial lists the lines that matter; the full reference is `docs/inputs.md` in the UCNS3D repository.

**4. Run** from the folder that holds the mesh and `UCNS3D.DAT`:

```bash
export OMP_NUM_THREADS=5
```

```bash
mpirun -np 2 ./ucns3d_p
```

The code partitions the mesh itself, so nothing changes when you use a different number of processes.

**5. Look at the results.** `history.txt` logs the run, `OUT_*.vtu` are the solution files for ParaView (the number is the iteration), and `SURF_*.vtu` hold the wall surface solution when it is requested. For a quick picture without ParaView:

```bash
python3 tools/ucns3d_post.py contour OUT_100.vtu --var density --lines 30 -o density.png
```

## Things that catch people out

- **Restart files.** If `RESTART.dat` is in the run folder, the code restarts from it. Delete it before a fresh run.
- **Periodic meshes** need matching nodes on opposite sides (`Periodic Curve` / `Periodic Surface` in Gmsh) and a domain whose lower corner is at the origin. Set the periodic flag on line 39 of `UCNS3D.DAT`.
- **Initial conditions are numbered profiles** defined in `profile.f90`. Each test case has its own number on line 8; profile `4` means "free stream everywhere" and is used for all inflow/outflow and far-field problems.
- **Line count.** If a run stops while reading `UCNS3D.DAT`, check that the file still has the values on the right lines (5, 8, 11, 18, 21, 24, 30, 33, 36, 39, 42, 48, 51, 54, 57, 60, 66).
- **Mesh units.** Coordinates are divided by the scaling factor on line 39. Keep it at 1 unless the mesh is in other units.

## Tools

| File | Purpose |
|---|---|
| `tools/gmsh2ucns3d.py` | Gmsh `.msh` (format 2.2) to native `GRID.*`; triangles, quadrilaterals, tetrahedra, hexahedra, prisms and pyramids |
| `tools/ucns3d_post.py` | Lists the variables of a `.vtu` file, draws 2D contour plots (or plane cuts of 3D files) and pictures of 2D meshes |
| `docs/build_tex.py` | Rebuilds the LaTeX guide `docs/UCNS3D_tutorials.pdf` from these pages (needs `pdflatex`) |

## Version, solver version and licence

| | |
|---|---|
| **Tutorials version** | 1.0 |
| **Date** | 5 December 2026 |
| **Solver version used** | UCNS3D `master` of 1 December 2026 (commit `a025944`) with the correction to the characteristic-variable reconstruction (`src/reconstruct_p.f90`) of 5 December 2026 |
| **Dataset** | *UCNS3D Tutorials (v1.0)*, Zenodo, [doi:10.5281/zenodo.24867499](https://doi.org/10.5281/zenodo.24867499) |
| **Licence** | GNU General Public License, version 3 (the same as UCNS3D); see [LICENSE](LICENSE) |

All numbers and figures in the tutorials were produced with the solver version above. Results with reconstruction in characteristic variables (Tutorials 3 and 4) need a solver that includes the correction; everything else is unaffected by it. The version number and date are also in the file `VERSION` and on the title page of the PDF guide.

Copyright (C) 2026 the UCNS3D team. The tutorial pages, input files, meshes, scripts and reference results are free software: you can redistribute them and/or modify them under the terms of the GNU General Public License as published by the Free Software Foundation, either version 3 of the License, or (at your option) any later version. They are distributed in the hope that they will be useful, but WITHOUT ANY WARRANTY; without even the implied warranty of MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE. See the GNU General Public License for more details.
