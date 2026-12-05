# Tutorial 10 — ONERA M6 wing: 3D transonic RANS on a hybrid mesh (finite volume)

| | |
|---|---|
| **Equations** | Reynolds-averaged Navier–Stokes with the Spalart–Allmaras model, 3D |
| **Method** | Finite volume: MUSCL (2nd order), HLLC, implicit backward Euler (steady state) |
| **Mesh** | Hybrid, made with Gmsh: 304,771 cells (245,520 prisms in the boundary layer, 59,251 tetrahedra outside) |
| **Boundaries** | No-slip wall (code 4), symmetry plane (code 3), far field (code 6) |
| **Run time** | 29 minutes (2 MPI processes × 5 OpenMP threads) |
| **You will learn** | Boundary-layer meshes in Gmsh for a 3D wing, mesh checks, a steady implicit RANS run, force coefficients, reading the surface solution |

## 1. Goal

The ONERA M6 wing at Mach 0.84 and 3.06° incidence is the classic 3D validation case for transonic flow solvers. Two shocks form on the upper side and merge towards the tip: seen from above they draw the letter λ. In this tutorial you build a hybrid mesh for the wing with Gmsh, run a steady RANS computation with the Spalart–Allmaras model and compare the pressure distribution and the force coefficients with reference values.

The mesh is small enough for a workstation. It is not a grid-converged solution, and section 7 says plainly where it falls short.

## 2. Files

```text
T10_onera_m6/
  mesh/m6.geo                  Gmsh script: wing, boundary layer, outer domain
  mesh/section.geo             ONERA D section (table of points), included by m6.geo
  mesh/make_section.py         writes section.geo from section_old_grid_nodes.txt
  mesh/check_mesh.py           checks of the converted grid (volumes, first cell height, ...)
  mesh/m6.msh                  the Gmsh mesh (format 2.2)
  case/                        ready-to-run case: GRID.cel, GRID.vrt, GRID.bnd, UCNS3D.DAT
  reference/                   numbers of the run described here (forces, residuals, Cp sections, y+)
                               and the scripts plot_mesh.py, plot_results.py, render_3d.py
  figures/                     pictures used on this page
  results/main/                reference output of our run (part of the download pack, not in the git repository)
```

## 3. Problem description

**Equations.** Compressible RANS equations for a perfect gas (γ = 1.4, Prandtl number 0.72, turbulent Prandtl number 0.9), closed with the one-equation Spalart–Allmaras model. The flow is treated as fully turbulent.

**Geometry.** The ONERA M6 is a swept, tapered half wing without twist. All sections are the symmetric ONERA "D" profile scaled by the local chord.

| Quantity | Value |
|---|---|
| Semi-span b | 1.1963 m |
| Root chord | 0.8059 m |
| Taper ratio | 0.5625 (tip chord 0.4533 m) |
| Leading-edge sweep | 30° |
| Trailing-edge sweep | 15.8° |
| Mean aerodynamic chord | 0.64607 m |
| Reference area of the half wing | 0.7532 m² |

Axes: x in the flow direction, y along the span, z up. The symmetry plane is y = 0 and the leading edge of the root section is at the origin.

**Flow conditions** (test 2308 of Schmitt and Charpin [1]).

| Quantity | Value |
|---|---|
| Mach number | 0.8395 |
| Angle of attack | 3.06° (in the x–z plane) |
| Reynolds number | 11.72 × 10⁶, based on the mean aerodynamic chord |

**Non-dimensional form.** The free-stream density is 1 and the pressure is 1/γ, so the speed of sound is 1 and the free-stream speed equals the Mach number. The mesh is in metres. The viscosity follows from μ = ρ U L / Re with L = 0.64607 m.

**Initial condition.** Free stream everywhere (profile 4).

**Boundary conditions.**

| Boundary | Code | Where |
|---|---:|---|
| No-slip adiabatic wall | 4 | wing surface, including the flat tip and the blunt trailing edge |
| Symmetry | 3 | plane y = 0 |
| Far field | 6 | the other five faces of the box, about 10 m (15 mean chords) from the wing |

## 4. Mesh

![surface mesh](figures/mesh_surface.png)

![symmetry plane](figures/mesh_symmetry.png)

The Gmsh script is [mesh/m6.geo](mesh/m6.geo). It uses only the built-in geometry kernel. The steps are:

1. **Section.** `section.geo` holds 61 points of the upper side of the ONERA D profile. The lower side is the mirror image. The points are joined by splines; the nose is one spline that runs round the leading edge, so the surface is smooth there.
2. **Wing surface.** The root and tip sections are joined by straight lines, which gives eight four-sided patches round the section (nose, three on each side, blunt trailing edge). Each patch is a `Transfinite Surface`, so the wing is covered by structured triangles: fine across the chord (142 intervals round the section), coarse along the span (36 intervals).
3. **Tip.** The tip is closed by a flat cap (the real wing has a rounded tip). The thin rear part of the cap is structured, the rest is triangulated freely.
4. **Boundary layer.** One `Extrude { Surface{...}; Layers{...}; Recombine; }` command without a direction extrudes all wall surfaces along their normals. Every surface triangle becomes a column of 22 prisms.
5. **Outer domain.** A box, with a hole in the symmetry plane where the boundary layer meets it. Gmsh fills it with tetrahedra, which are then improved by the two optimisers of Gmsh (`Mesh.Optimize` and `Mesh.OptimizeNetgen`).

Four details are worth knowing if you write your own script:

- **The extrusion direction at the symmetry plane.** Gmsh averages the normals of the faces around a node. At the root this average would point slightly out of the plane y = 0, because the wing is tapered. The script therefore adds a short mirror-image stub of the wing at y < 0 and extrudes it together with the wing. The normals at the root are then in the plane. The cells of the stub are not saved, because they are not in a physical group.
- **Sharp convex edges.** At the edge of the flat tip and at the corners of the blunt trailing edge the extrusion direction is the bisector of the two faces, and the layer fans out (bottom right picture above). Free triangles in the thin rear part of the tip are turned inside out by this fan, which is why that part is structured.
- **Triangles, not quadrilaterals, on the wing.** With `QUAD = 1` the script recombines the wing triangles into quadrilaterals, which gives hexahedra in the boundary layer and half the number of cells there. Gmsh then puts a pyramid on every quadrilateral at the top of the layer. We could not use that mesh: with the optimiser switched on Gmsh 4.15 left overlapping tetrahedra next to the pyramids, and with it switched off the tetrahedra were poor and the run diverged after about 70 iterations at CFL 20 (it was not tried at a lower CFL number).
- **Always check.** `check_mesh.py` looks for cells with negative or zero volume, for faces shared by more than two cells and for holes in the boundary. Run it after every change of the script.

The main parameters are at the top of the script:

| Parameter | Value | Meaning |
|---|---|---|
| `H1` | 1.0e-5 m | height of the first cell on the wall |
| `GR`, `NLAY` | 1.35, 22 | growth ratio and number of layers (total thickness 21 mm) |
| `NSPAN`, `RSPAN` | 36, 1.05 | intervals along the span, growing from 12 mm at the tip to 69 mm at the root |
| `F` | 1 | chordwise coarsening factor; `F = 2` halves the number of intervals round the section |
| `HNEAR`, `HFAR` | 0.03 m, 2.5 m | tetrahedron size next to the boundary layer and at the far field |
| `HTIP` | 0.006 m | triangle size on the flat tip |

Generate the mesh (about 5 seconds), convert it and check it. Skip this if you use the files in `case/`.

```bash
cd mesh
```

```bash
gmsh -3 m6.geo -format msh2 -o m6.msh
```

```bash
python3 ../../tools/gmsh2ucns3d.py m6.msh -o grid
```

```bash
python3 check_mesh.py grid
```

The converter reports the cell types and the boundary codes, and warns if a boundary face has no physical group:

```text
m6.msh: 3D, 137847 nodes, 304771 cells (59251 tetrahedra, 245520 prisms)
  extent: x [-10, 11.2]  y [-6.11878e-13, 11.2]  z [-10, 10]
  boundary wall_wing                -> code 4 (wall    )  11160 faces
  boundary symmetry                 -> code 3 (symmetry)  2010 faces
  boundary farfield                 -> code 6 (farfield)  580 faces
  boundary symmetry                 -> code 3 (symmetry)  3124 faces
  written grid/GRID.vrt, GRID.cel, GRID.bnd
```

`check_mesh.py` must report no cell with negative volume, no flat cell and no face shared by more than two cells:

```text
137847 nodes, 304771 cells: 245520 prisms, 59251 tetrahedra
cell volume: min 1.513e-12  max 6.894e+00  total 4748.77   negative or zero: 0
   prisms     min volume 1.513e-12   min volume/diagonal^3 4.43e-07
   tetrahedra min volume 1.271e-08   min volume/diagonal^3 2.05e-03
flat tetrahedra/pyramids (volume/diagonal^3 < 1e-7): 0
faces: 723865 interior, 16874 on the boundary (16874 boundary faces in GRID.bnd), 0 shared by more than two cells
boundary code 3 (symmetry): 5134 faces (3124 quadrilaterals), x [-10, 11.2]  y [-6.11878e-13, 2.82209e-13]  z [-10, 10]
boundary code 4 (wall): 11160 faces (0 quadrilaterals), x [4.73841e-19, 1.144]  y [0, 1.1963]  z [-0.0394266, 0.0394323]
boundary code 6 (far field): 580 faces (0 quadrilaterals), x [-10, 11.2]  y [0, 11.2]  z [-10, 10]
wall faces: 11160, wetted area 1.5512 m2, faces without a cell: 0
first cell height on the wall: min 5.013e-06  median 1.000e-05  max 1.000e-05 m
```

The wall is covered by 11,160 triangles. Copy `grid/GRID.*` to the run folder. The pictures of this section are made with `python3 ../reference/plot_mesh.py grid`.

**How fine is this mesh?** With a first cell of 0.01 mm the centre of the first cell is at y+ ≈ 3 (measured in section 7), not at y+ ≈ 1 as a wall-resolved RANS mesh should have, and the layers grow by 35 % from one to the next. The surface triangles are about 1.8 % of the chord long in the shock region. The published UCNS3D results for this wing [3] use meshes of the order of a million cells or more (the exact cell counts were not checked against the paper for this page); this mesh has 0.3 million so that the run fits in half an hour on ten cores.

**Where the section comes from.** The profile was not typed in from the published table. It was recovered from the wall nodes that an older UCNS3D grid of this wing has on the symmetry plane (42 points per side, `mesh/section_old_grid_nodes.txt`). `make_section.py` passes a spline through them and cuts the curve at the blunt trailing edge of the original wing, which gives the root chord of 0.8059 m and a trailing-edge thickness of 1.1 mm at the root. The resulting thickness is 9.8 % of the chord. Because the old grid has only these 42 points, the section is an approximation of the ONERA D profile, not the published table. The first of those nodes is at 1.35 % of the chord, so the exact shape of the nose in front of it is an interpolation.

## 5. Setting up `UCNS3D.DAT`

The lines that matter for this case are:

| Line | Value in `case/UCNS3D.DAT` | Meaning |
|---:|---|---|
| 5 | `3 0 9` | 3D, no statistics, **code profile 9**: robust RANS settings, Spalart–Allmaras, block-Jacobi implicit solver |
| 8 | `1 4` | Navier–Stokes, free-stream initial condition |
| 11 | `1 0 0` | turbulence model on, solved decoupled from the mean flow |
| 18 | `1.0 0.8395 0.0 0.0 -1` | density 1, speed 0.8395, pressure 1/γ (so the speed is the Mach number) |
| 21 | `3.06 1.0 0.0 1.0` | angle of attack 3.06° in the x–z plane |
| 24 | `1.4 0.72 11720000 0.64607` | γ, Prandtl number, Reynolds number, reference length |
| 30 | `2 1 2 1 1` | MUSCL, HLLC, 2nd order, **limiter 1** (Barth–Jespersen) |
| 36 | `10 10 0.02 30 0.00000001` | implicit backward Euler (local time steps), **CFL 10**; the last value is the residual at which the run would stop |
| 39 | `0 0 1.0` | no periodic boundaries, mesh already in metres |
| 42 | `1 0` | Green–Gauss gradients for the viscous fluxes |
| 48 | `1000.0 3234 86000` | stop after 3,234 iterations |
| 51 | `5 100000 100000 500000 0` | `.vtu` output, written only at the end of the run |
| 57 | `1 10 1` | surface output on, forces every 10 iterations, wall shear stress in the surface file |

Notes:

- **Reynolds number.** The code sets the viscosity from `reynolds` and `charlength` together (μ = ρ U L / Re), so the two must belong to the same length. The experiment quotes 11.72 × 10⁶ for the mean aerodynamic chord of 0.64607 m. The value 14.6 × 10⁶ that is sometimes seen belongs to the root chord.
- **Angle of attack.** The three numbers after the angle select the plane. `1 0 1` turns the free stream in the x–z plane; lift is then the force along z turned by the angle of attack.
- **Code profile.** Profile 9 uses the block-Jacobi relaxation. Profile 91 (matrix-free LU-SGS) did not change the solution at all with the version of the code used for this tutorial (the residual stayed at its first value), so it is not used here.
- **CFL number.** CFL 8 and 10 ran without trouble on this mesh. The time step of each cell is based on its shortest edge, so in the boundary layer it is set by the wall-normal spacing.
- **Run length.** Our run was stopped by a wall-clock limit of 1,740 seconds (third value of line 48) and reached iteration 3,234. The file in `case/` asks for the same number of iterations instead, so that the result does not depend on the speed of your machine.

## 6. Running

1. Go to the case folder and copy (or link) the executable into it:

```bash
cd case
```

```bash
cp /path/to/ucns3d_p .
```

2. Run on 2 MPI processes with 5 OpenMP threads each:

```bash
export OMP_NUM_THREADS=5
```

```bash
mpirun -np 2 ./ucns3d_p
```

The run takes 29 minutes (0.54 seconds per iteration). Delete `RESTART.dat`, `FORCE.dat` and `residual.dat` before a fresh start; if `RESTART.dat` is present the code continues from it.

3. Files written:

| File | Content |
|---|---|
| `history.txt` | set-up log and one line per iteration |
| `residual.dat` | iteration, then the residuals of ρ, ρu, ρv, ρw, ρE and the turbulence variable, each divided by its first value |
| `FORCE.dat` | iteration, pseudo-time, lift and drag force divided by ½ρU² (see section 7) |
| `OUT_*.vtu` | volume solution (density, velocity, pressure, turbulence variable) |
| `SURF_*.vtu` | solution on the wall faces: density, velocity, pressure and the wall shear stress `ssx`, `ssy`, `ssz` |
| `RESTART.dat` | checkpoint |

4. Make the figures of the next section:

```bash
python3 ../reference/plot_results.py . .
```

```bash
python3 ../reference/render_3d.py . cp_3d.png
```

## 7. Results

All numbers and pictures below come from the run in `results/main/` (3,234 iterations, 29 minutes).

### Convergence

![convergence](figures/convergence.png)

The residuals fall by about three orders of magnitude in the first 1,500 iterations and then stay at that level with a small regular oscillation, which is usual for a limited MUSCL scheme with the Barth–Jespersen limiter. The residual of the turbulence variable rises slowly again after iteration 1,500, to 4 % of its first value at the end. The forces are close to steady but not fully converged: over the last 10 % of the iterations the lift coefficient still falls from 0.2791 to 0.2776, and the drag coefficient stays between 0.0202 and 0.0203.

### Force coefficients

`FORCE.dat` holds the forces divided by ½ρU² only, so the two columns have to be divided by the reference area, 0.7532 m² for the half wing.

| | CL | CD |
|---|---:|---:|
| This run, last iteration | 0.278 | 0.0203 |
| Values commonly quoted for Spalart–Allmaras RANS on fine grids (approximate, unverified) | 0.27 | 0.017 to 0.018 |

The lift is within about 3 % of the usual value. The drag is 13 to 19 % higher, which is what a coarse mesh and a dissipative limiter do. The reference values are approximate numbers typed from memory, not from a run of ours, and they could not be confirmed in a source that we read: treat them as an indication of the level only.

### Surface pressure

![surface Cp](figures/cp_surface.png)

The pressure coefficient is Cp = (p − p∞) / (½ρ∞U∞²) with p∞ = 1/γ and ½ρ∞U∞² = 0.3524. On the upper side the λ pattern is clear: a weak swept shock that starts at the root leading edge, a stronger rear shock at 60 to 65 % of the chord near the root, and the single strong shock outboard of about 85 % of the span where the two meet. The dotted lines are the six stations of the next figure.

![3D view](figures/cp_3d.png)

The same solution in a 3D view (wing mirrored for the picture). The grey surface is the sonic surface, Mach = 1, above the computed half.

### Pressure sections

![Cp sections](figures/cp_sections.png)

The sections are cut at the first six of the seven span stations of the experiment [1], as listed in [2] (y/b = 0.20, 0.44, 0.65, 0.80, 0.90, 0.95; the seventh, 0.99, is not used). The curves show the expected behaviour: two pressure jumps at y/b = 0.44, 0.65 and 0.80 that move towards each other, and one jump at 0.90 and 0.95. The shocks are spread over a few surface cells, and the small steps in the curves are the cells of the coarse surface mesh. The spikes at x/c = 1 are the two cells on the blunt trailing edge.

**No experimental points are drawn.** The measured pressures of Schmitt and Charpin are not distributed with this tutorial. They can be downloaded from the NASA archive [2] (files `cp1u.ex`, `cp1l.ex` … `cp6u.ex`, `cp6l.ex` for the six stations used here; the archive also has `cp7u.ex`, `cp7l.ex` for y/b = 0.99. The script assumes the columns x/c and −Cp; we did not open the files to check this). If you put them in `reference/exp/`, `plot_results.py` draws them on top of the curves. This comparison was not done for this page, so the agreement with the experiment is not verified here. The computed sections are in `reference/cp_section_*.dat`.

### y+

![y+](figures/yplus.png)

`SURF_*.vtu` holds the wall shear stress divided by ½ρ∞U∞² (`ssx`, `ssy`, `ssz`). From it, y+ of the first cell centre is y+ = (h/2) · √(½ cf ρw/ρ∞) · Re / L, with h the height of the first cell and the viscosity taken constant. On the wing (flat tip excluded) the mean is 2.8, 95 % of the faces are below 4.0 and the maximum is 4.9. The mean skin friction coefficient is 0.0027. The first cell is therefore inside the viscous sublayer, but the mesh is not at the y+ ≈ 1 that is recommended for this turbulence model.

### Limitations

- The mesh is coarse (0.3 million cells, y+ ≈ 3, growth ratio 1.35). Expect the drag in particular to change on a finer mesh.
- The run is stopped after half an hour, before the lift has completely settled.
- The tip is flat, not rounded, and the nose of the section in front of 1.35 % of the chord is an interpolation (section 4).
- The comparison with the experiment is left to the reader, as explained above.


## 8. Things to try

None of the following was run for this page; the two mesh variants were generated and passed `check_mesh.py`.

- Continue the run: keep `RESTART.dat`, set the four values of line 60 to `1 0 0 1` (the restart file comes from a steady run with the Spalart–Allmaras model), raise the iteration limit on line 48 and run again. Watch the lift in `FORCE.dat`.
- Change the limiter on line 30 from `1` (Barth–Jespersen) to `7` (Venkatakrishnan) and compare the drag and the sharpness of the shocks.
- Refine the wall spacing: `gmsh -3 m6.geo -setnumber H1 4e-6 -setnumber NLAY 25 -format msh2 -o m6_fine.msh` gives a first cell centre near y+ = 1 with 279,000 prisms. Run `check_mesh.py` on the result; the run will need more iterations.
- Coarsen the mesh with `-setnumber F 2` for a quick look at the workflow.
- Download the experimental pressures [2] and add them to the section plots.


## References

1. V. Schmitt, F. Charpin, "Pressure distributions on the ONERA-M6-wing at transonic Mach numbers", in "Experimental data base for computer program assessment", Report of the Fluid Dynamics Panel Working Group 04, AGARD AR-138, May 1979 (citation as given in [2]; the report itself was not read for this page).
2. NPARC Alliance validation archive, "ONERA M6 wing", NASA Glenn Research Center, https://www.grc.nasa.gov/www/wind/valid/m6wing/m6wing.html
3. A.F. Antoniadis, P. Tsoutsanis, D. Drikakis, "Assessment of high-order finite volume methods on unstructured meshes for RANS solutions of aeronautical configurations", Computers & Fluids 146 (2017) 86–104, doi:10.1016/j.compfluid.2017.01.002.
