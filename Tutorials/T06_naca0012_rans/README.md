# Tutorial 6 — Turbulent flow over the NACA 0012 aerofoil (RANS, Spalart–Allmaras)

| | |
|---|---|
| **Equations** | Reynolds-averaged Navier–Stokes, 2D, Spalart–Allmaras turbulence model |
| **Method** | Finite volume, MUSCL 2nd order then WENO 3rd order, steady implicit (backward Euler) |
| **Mesh** | Structured C-mesh of quadrilaterals, 26,208 cells, first cell height 5·10⁻⁶ chords (y⁺ below 1 on average) |
| **Boundaries** | No-slip wall (code 4), subsonic far field 100 chords away (code 6) |
| **Run time** | About 10 minutes for the MUSCL run and 12 minutes for the WENO restart (2 MPI processes × 5 OpenMP threads) |
| **You will learn** | RANS set-up, code profiles, a C-mesh in Gmsh, residual and force convergence, surface output and Cp, restarting with a higher-order scheme |

## 1. Goal

This is the NACA 0012 validation case of the NASA Turbulence Modeling Resource (TMR): Mach 0.15, Reynolds number 6 million per chord, fully turbulent, here at 10° angle of attack. Many codes have been run on it with the Spalart–Allmaras (SA) model, so there are reference values for the lift and drag coefficients. You will converge a steady solution with the 2nd-order MUSCL scheme, restart from it with the 3rd-order WENO scheme, and compare the forces and the surface pressure of the two.

## 2. Files

```text
T06_naca0012_rans/
  mesh/naca0012_c.geo          Gmsh script of the C-mesh
  mesh/naca0012_c.msh          Gmsh mesh (format 2.2)
  mesh/grid/GRID.*             the same mesh in UCNS3D native format
  case/                        ready-to-run case: step 1, MUSCL 2nd order
  case/UCNS3D.DAT.weno3        input file of step 2, the WENO 3rd-order restart
  reference/FORCE.dat, residual.dat      force and residual histories of both steps
  reference/cp_muscl2.txt, cp_weno3.txt  surface distributions (x, y, Cp, Cf, side)
  reference/results_summary.txt          the numbers quoted on this page
  reference/surface.py         Cp and Cf from SURF_*.vtu, and a check of the forces
  reference/plot_convergence.py, plot_mesh.py
  figures/                     pictures used on this page (line plots and mesh pictures also as PDF)
  results/                     reference output of our runs (part of the download pack, not in the git repository):
                               step1_muscl2/, step2_weno3/ and extra_muscl2_lmach/ with history.txt, log.txt, FORCE.dat,
                               residual.dat, the last OUT_*.vtu and SURF_*.vtu
```

## 3. Problem description

**Equations.** The compressible Reynolds-averaged Navier–Stokes equations for an ideal gas (γ = 1.4, Prandtl number 0.72, turbulent Prandtl number 0.9) with the one-equation Spalart–Allmaras model.

**Geometry.** The NACA 0012 aerofoil in the form used by the TMR, which is scaled so that the trailing edge is sharp at x = 1:

y = ± 0.594689181 (0.298222773 √x − 0.127125232 x − 0.357907906 x² + 0.291984971 x³ − 0.105174606 x⁴)

The chord is c = 1 and the leading edge is at the origin.

**Free stream.** ρ = 1, velocity 0.15, pressure ρ/γ, so the speed of sound is 1 and the Mach number is 0.15. The angle of attack is 10°: the code turns the velocity vector, the mesh stays as it is.

**Reynolds number.** Re = ρ U c / μ = 6·10⁶.

**Turbulence.** The SA working variable ν̃ is set to 3 times the laminar kinematic viscosity in the initial field and at the far field. This is the fully-turbulent free-stream value recommended for the SA model and is the default of the code (`turbinit = 3.0` in `parameters.f90`). At the wall ν̃ = 0.

**Initial condition** (profile `4`): the free stream everywhere.

**Boundary conditions.**

| Boundary | Code | Condition |
|---|---:|---|
| Aerofoil | 4 | no-slip, adiabatic wall |
| Outer boundary | 6 | far field; with `boundtype = 1` (subsonic) the code decides locally between inflow and outflow |

**Reference values** (NASA TMR, SA model results page, https://turbmodels.larc.nasa.gov/naca0012_val_sa.html: CFL3D on the 897 × 257 grid, the second finest of the five TMR grids, with the far field almost 500 chords away):

| Angle of attack | CL | CD |
|---:|---:|---:|
| 0° | 0 | 0.00819 |
| 10° | 1.0909 | 0.01231 |

## 4. Mesh

![mesh](figures/mesh.png)

The Gmsh script is [mesh/naca0012_c.geo](mesh/naca0012_c.geo). It builds a C-mesh from four transfinite blocks: one above and one below the aerofoil, and two behind the trailing edge.

| | |
|---|---|
| Cells along each side of the aerofoil | 100 (0.0014 c long at the leading edge, 0.0024 c at the trailing edge, at most 0.017 c) |
| Cells along the wake line | 56, growing by a factor 1.198 from 0.002 c |
| Cells from the wall to the far field | 84, growing by a factor 1.2115 from 5·10⁻⁶ c |
| Far-field distance | 100 c |
| Total | 2 × (100 + 56) × 84 = 26,208 quadrilaterals |

Three points of the script are worth a look:

- **The aerofoil is given by the mesh nodes themselves.** A loop creates 101 points on each side and joins them with straight segments of one cell each. A cubic stretching function puts short cells at the leading and trailing edges.
- **The grid lines leave the wall at right angles.** For every aerofoil node the loop also creates a far-field node at distance R along the local normal. A transfinite block places its interior nodes on the straight lines between the two, so the lines are normal to the wall and cannot cross (the aerofoil is convex). Simply connecting the aerofoil to a circle would give cells that are sheared by up to 45° at the wall.
- **The growth ratios are computed in the script** from the first cell size, the number of cells and the length, with a short fixed-point iteration, and printed by Gmsh.

![wall mesh](figures/mesh_wall.png)

The wall-normal growth ratio of 1.21 and the 100 cells per side make this a coarse mesh by the standards of the TMR (its grids range from 113 × 33 to 1793 × 513 points and the reference values are quoted for 897 × 257 points, with the far field at almost 500 chords). It was chosen so that both steps of the tutorial run in minutes.

Generate and convert the mesh (skip this if you use the files provided):

```bash
gmsh -2 naca0012_c.geo -format msh2 -o naca0012_c.msh
```

```bash
python3 ../../tools/gmsh2ucns3d.py naca0012_c.msh -o grid
```

```text
naca0012_c.msh: 2D, 26548 nodes, 26208 cells (26208 quadrilaterals)
  extent: x [-100, 101]  y [-100.059, 100.059]
  boundary wall_aerofoil            -> code 4 (wall    )  200 faces
  boundary farfield                 -> code 6 (farfield)  480 faces
```

The parameters can be changed from the command line, for example `-setnumber Na 200 -setnumber Nn 120 -setnumber R 500`.

## 5. Setting up `UCNS3D.DAT`

| Line | Value in `case/UCNS3D.DAT` | Meaning |
|---:|---|---|
| 5 | `2 0 9` | 2D, no statistics, **code profile 9** (robust RANS settings, block-Jacobi implicit solver) |
| 8 | `1 4` | Navier–Stokes, initial profile 4 (free stream) |
| 11 | `1 0 0` | **turbulence model on**, solved decoupled from the mean flow, no passive scalar |
| 18 | `1.0 0.15 0.0 0.0 -1` | ρ = 1, velocity 0.15, pressure = ρ/γ (Mach 0.15) |
| 21 | `10.0 1.0 1.0 0.0` | **angle of attack 10°** in the x–y plane |
| 24 | `1.4 0.72 6000000 1.0` | γ, Prandtl number, **Reynolds number**, chord |
| 30 | `2 1 2 7 1` | MUSCL, HLLC, 2nd order, Venkatakrishnan limiter |
| 36 | `10 30.0 1.0 30 0.0000001` | **implicit backward Euler** for steady flow, CFL 30, stop when all residuals are below 10⁻⁷ |
| 39 | `0 1 1.0` | no periodic boundaries, subsonic far field, mesh scale 1 |
| 42 | `1 0` | Green–Gauss gradients for the viscous fluxes, no low-Mach-number correction |
| 48 | `1.0 40000 81000` | stop after 40,000 iterations |
| 51 | `5 100000 20000 50000 0` | `.vtu` output; only the first and the last solution are written |
| 57 | `1 10 1` | surface output on, forces every 10 iterations, wall shear stress in the surface file |
| 60 | `0 0 0 0` | restart information; not used in step 1 |

**The velocity on line 18 with an angle of attack.** Give the magnitude of the velocity as the x component and leave the others at zero. The code sets u = U cos α and v = U sin α itself, and it uses the value on line 18 to make the force coefficients dimensionless and to compute the viscosity from the Reynolds number.

**Turbulence model (lines 11 and 5).** Line 11 only switches the model on. Which model is used is part of the code profile: the profiles listed in the input reference all select Spalart–Allmaras. Profile `9` is the robust RANS profile with the block-Jacobi implicit solver, profile `91` is the same with the matrix-free LU-SGS solver, and profile `0` (default) also works for this case. The free-stream value of ν̃ is not in `UCNS3D.DAT`; it is the `turbinit` parameter mentioned in section 3.

**Steady implicit runs (line 36).** With `temporder = 10` every iteration is one implicit step with a local time step given by the CFL number. The time printed in `history.txt` and in the second column of `FORCE.dat` has no physical meaning. The run stops when the largest normalised residual is below `reslimit`, or at the iteration limit on line 48.

**Forces (line 57).** In `FORCE.dat` the columns are iteration, time, CL, CD. The coefficients are 2F/(ρU²) per unit span with no division by a reference length, so they are the usual coefficients because the chord is 1. Lift and drag are taken normal to and along the free-stream direction given by the angle of attack.

## 6. Running

### Step 1: MUSCL, 2nd order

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

The 40,000 iterations take about 10 minutes (611 s measured). Follow the convergence with

```bash
tail -n 2 residual.dat FORCE.dat
```

3. Files written:

| File | Content |
|---|---|
| `residual.dat` | every 10 iterations: iteration, then the residuals of ρ, ρu, ρv, ρE and the SA variable, each divided by its largest value so far |
| `FORCE.dat` | iteration, time, CL, CD |
| `OUT_40000.vtu` | flow field: density, u, v, pressure, and `turb` (the SA variable ρν̃) |
| `SURF_40000.vtu` | the wall faces with density, pressure and the wall shear stress `ssx`, `ssy` |
| `RESTART.dat` | checkpoint, used by step 2 |

4. Extract the surface distributions and check the forces:

```bash
python3 ../reference/surface.py SURF_40000.vtu --labels "MUSCL 2" -o cp.png
```

```text
MUSCL 2: 200 wall faces, CL = 1.0830, CD = 0.02127 (pressure 0.01498 + friction 0.00629)
```

### Step 2: restart with WENO, 3rd order

5. Keep `RESTART.dat`, `FORCE.dat` and `residual.dat` in the folder and replace the input file:

```bash
cp UCNS3D.DAT.weno3 UCNS3D.DAT
```

Three lines differ from step 1:

| Line | Step 1 | Step 2 | Meaning |
|---:|---|---|---|
| 30 | `2 1 2 7 1` | `3 1 3 7 1` | WENO scheme, 3rd order |
| 48 | `1.0 40000 81000` | `1.0 60000 81000` | the iteration counter continues from 40,000, so the limit must be larger |
| 60 | `0 0 0 0` | `1 0 0 1` | **the restart file contains a turbulence variable, comes from a steady run, has no passive scalar, and the model was Spalart–Allmaras** |

Line 60 describes the file that is read, not the new run. With `0 0 0 0` the code would read `RESTART.dat` as a laminar solution. (Line 33, `1 0 0 1000`, holds the WENO parameters: conserved variables, default stencils and weights, central-stencil weight 1000.)

6. Run again:

```bash
mpirun -np 2 ./ucns3d_p
```

The 20,000 further iterations take about 12 minutes (710 s measured). The code appends to `FORCE.dat` and `residual.dat` and writes `OUT_60000.vtu` and `SURF_60000.vtu`.

7. Compare the two surface solutions:

```bash
python3 ../reference/surface.py SURF_40000.vtu SURF_60000.vtu --labels "MUSCL 2" "WENO 3" -o cp.png
```

## 7. How to read `SURF_*.vtu`

With `outsurf = 1` the code writes the wall boundary as a separate unstructured grid whose cells are the wall faces (line segments in 2D). Each face carries the values of the cell next to the wall: `density`, `u`, `v`, `pressure`, and the two components of the wall shear stress `ssx` and `ssy`, which are already divided by ½ρU². In ParaView open the file and use *Plot Data* or *Plot Over Line*. In Python the file can be read with the `vtk` module; `tools/ucns3d_post.py` has a small reader (`read_vtu`) and [reference/surface.py](reference/surface.py) uses it:

- face centre and length from the two points of each face;
- Cp = (p − p∞) / (½ρ∞U∞²) with p∞ = 1/γ, ρ∞ = 1 and U∞ = 0.15;
- Cf = the shear stress along the surface, counted positive in the downstream direction;
- the pressure and friction forces are summed over the faces as a check: the result must agree with the last line of `FORCE.dat`.

The script also writes a text table next to each file (`SURF_40000.cp.txt`: x, y, Cp, Cf, upper/lower flag).

## 8. Results

### Convergence

![convergence](figures/convergence.png)

The dashed line marks the restart. In step 1 the residuals of the mean flow fall by seven to eight orders of magnitude and the forces stop changing after about 15,000 iterations: between iterations 20,000 and 40,000 CL changes by less than 0.0001 and CD by 0.00001. The residual of the SA variable falls much more slowly, by less than three orders. After the restart the residuals jump because the scheme has changed, the drag settles within about 2,000 iterations, and the lift moves more slowly: over the last 10,000 iterations CL still drifts by 0.0006 (from 1.0741 to 1.0735) while CD changes by 0.00001. Neither step reaches the 10⁻⁷ limit of line 36 for all variables; both stop at the iteration limit.

### Forces

The values are the last line of `FORCE.dat` of each step.

| | CL | CD | CL − reference | CD − reference |
|---|---:|---:|---:|---:|
| Step 1, MUSCL 2nd order | 1.0831 | 0.02127 | −0.7 % | +73 % |
| Step 2, WENO 3rd order | 1.0735 | 0.01188 | −1.6 % | −3.5 % |
| Extra run: MUSCL 2nd order with the low-Mach-number correction (line 42: `1 1`) | 1.0709 | 0.01673 | −1.8 % | +36 % |
| NASA TMR, SA, CFL3D (897 × 257 grid) | 1.0909 | 0.01231 | | |

The extra run is step 1 repeated from the free stream with the low-Mach-number correction switched on (40,000 iterations, 664 s). The correction removes about half of the excess drag of the 2nd-order scheme, but not all of it. Its output is in `results/extra_muscl2_lmach/` (pressure drag 0.01059, friction drag 0.00614 from its surface file).

The lift of all runs is within 2 % of the reference. The drag is very different. `surface.py` splits it into pressure and friction:

| | Pressure drag | Friction drag | Source |
|---|---:|---:|---|
| MUSCL 2nd order | 0.01498 | 0.00629 | integration of `SURF_40000.vtu` (total 0.02127, the same as `FORCE.dat`) |
| WENO 3rd order | 0.00616 | 0.00572 | pressure from `SURF_60000.vtu`; friction = CD of `FORCE.dat` minus the pressure part |

The friction drag hardly changes. The pressure drag of the 2nd-order scheme is more than twice that of the 3rd-order scheme. On this coarse mesh the limited 2nd-order reconstruction is too dissipative at Mach 0.15: it produces spurious total-pressure losses, mostly round the leading edge where the flow accelerates to a suction peak of Cp ≈ −5.5, and these appear as pressure drag. The 3rd-order WENO scheme on the same mesh brings the drag to within 4 % of the reference. Mesh refinement would reduce the error of both schemes; this was not done here.

Keep in mind that this mesh is coarser than the grid of the reference and has its far field at 100 chords instead of almost 500, without a point-vortex correction. Part of the remaining lift deficit is expected to come from that.

### Surface pressure and skin friction

![cp](figures/cp.png)

The pressure distributions of the two schemes lie on top of each other except at the suction peak (Cp minimum −5.46 with MUSCL, −5.58 with WENO) and at the stagnation point, where MUSCL overshoots to Cp = 1.06 and WENO gives 0.99 (the exact value at Mach 0.15 is 1.006). The stagnation point is on the lower side, which is why Cf, counted positive towards the trailing edge, is negative there. The flow is attached up to the trailing edge.

The first cell centre is at y⁺ = 0.7 on average (largest value 1.9, near the leading edge) in the MUSCL solution.

**The skin friction is shown for the MUSCL solution only.** In the WENO run the shear stress written to `SURF_60000.vtu` is about half of what it should be: integrating it gives a friction drag of 0.00301, while `FORCE.dat` implies 0.00572, and an independent estimate from the velocity in the first cell (τ = μ u / y, valid because y⁺ < 1) gives 0.00553 for WENO and 0.00578 for MUSCL. The pressure in the surface file and the forces in `FORCE.dat` are consistent with each other in both runs. Until this is resolved in the code, take the forces from `FORCE.dat` and do not use `ssx`, `ssy` from the surface file of a WENO run.

All numbers of this section are collected in [reference/results_summary.txt](reference/results_summary.txt).

## 9. Things to try

- Run the case at 0° angle of attack (line 21) and compare the drag with the reference value 0.00819. This was not run for this tutorial.
- Refine the mesh, for example `-setnumber Na 200 -setnumber Nw 80 -setnumber Nn 120`, and see how the MUSCL drag approaches the WENO value.
- Move the far field to 500 chords (`-setnumber R 500`) and look at the change of the lift.
- Use code profile `91` (matrix-free LU-SGS) or `0` on line 5, or change the CFL number on line 36, and compare the convergence.
- Repeat step 2 with the low-Mach-number correction on (line 42, second value `1`); the input reference says it mainly helps schemes up to 3rd order. This combination was not run here.
- Try another limiter in step 1 (line 30, fourth value) or the Roe solver (second value `3`).
- Open `OUT_60000.vtu` in ParaView and colour by `turb` to see the turbulent boundary layer and the wake.
