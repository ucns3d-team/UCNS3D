# Tutorial 8 — Turbulent shock-wave / boundary-layer interaction on a compression ramp (RANS, Spalart–Allmaras)

| | |
|---|---|
| **Equations** | Compressible Reynolds-averaged Navier–Stokes, 2D, Spalart–Allmaras turbulence model |
| **Method** | Finite volume, MUSCL 2nd order (optional WENO 3rd-order restart), HLLC, implicit backward Euler to steady state |
| **Mesh** | Structured quadrilaterals made with Gmsh, 62,118 cells, y+ below 1.2 |
| **Boundaries** | Supersonic inflow (1), outflow (2), slip strip (3), adiabatic no-slip wall (4) |
| **Run time** | 21 minutes for the main run (2 MPI processes × 5 OpenMP threads) |
| **You will learn** | Dimensional free-stream input, a RANS mesh with y+ ≈ 1, the robust RANS code profile, reading wall pressure and skin friction from `SURF_*.vtu`, restarting with a higher-order scheme |

## 1. Goal

A Mach 2.85 turbulent boundary layer grows along a flat plate and meets a 20° compression ramp. The ramp turns the supersonic flow and creates an oblique shock. Inside the boundary layer the pressure rise travels upstream through the subsonic part of the layer, the layer thickens and, if the ramp is steep enough, the flow separates at the corner.

You will compute the steady flow with the Spalart–Allmaras model and then answer three questions from the output files:

- Does the wall pressure reach the value given by inviscid oblique-shock theory?
- Does the boundary layer separate, and where are the separation and reattachment points?
- How does the answer change with the ramp angle (16°, 20°, 24°)?

A compression ramp was chosen instead of an impinging shock because it needs one simple geometry and only the standard boundary conditions: the shock is produced by the wall itself, so no shock generator and no special inflow are required, and the final pressure is known exactly from the oblique-shock relations.

## 2. Files

```text
T08_turbulent_swbli/
  mesh/ramp.geo                 Gmsh script (parameters: ramp angle ALPHA, plate length L, spacings)
  mesh/ramp_20.msh              Gmsh mesh of the 20° ramp (format 2.2)
  mesh/grid_{16,20,24}/GRID.*   meshes of the 16°, 20° and 24° ramps in UCNS3D native format
  case/                         ready-to-run case: 20° ramp, MUSCL, 30,000 iterations
  reference/                    wall distributions, profiles, residuals and summaries of our runs,
                                and the python scripts that make the figures
  figures/                      pictures used on this page (line plots and mesh pictures also as PDF)
  results/                      reference output of our runs (part of the download pack, not in the git repository):
                                muscl_20/ (the run of case/), weno3_20_restart/, muscl_16/, muscl_24/
```

## 3. Problem description

**Equations.** The 2D compressible Reynolds-averaged Navier–Stokes equations for a perfect gas (γ = 1.4, Prandtl number 0.72, turbulent Prandtl number 0.9), closed with the one-equation Spalart–Allmaras model. The laminar viscosity follows Sutherland's law.

**Geometry.** All lengths are in metres. The plate leading edge is at x = 0 and the ramp corner at x = L = 2.4. The ramp is 0.2 long (measured along its surface) and inclined at α = 20°. The domain starts 0.1 ahead of the leading edge and is 0.25 high.

The plate is long because the boundary layer has to grow naturally from the leading edge to the thickness wanted at the corner. With L = 2.4 the computed boundary layer just ahead of the interaction is δ0 = 24.4 mm thick, close to the 23 to 26 mm of the experiment described below.

**Free stream.** The conditions are dimensional (SI units):

| Quantity | Value |
|---|---|
| Mach number | 2.85 |
| Static temperature | 100 K |
| Static pressure | 23,500 Pa |
| Density | 0.818665 kg/m³ |
| Velocity | 571.335 m/s |
| Reynolds number per metre | 6.3 × 10⁷ |
| Free-stream viscosity (set by the code from the Reynolds number) | 7.424 × 10⁻⁶ Pa s |

These are representative of the Mach 2.85 compression-ramp experiments of G.S. Settles, T.J. Fitzpatrick, S.M. Bogdonoff, "Detailed study of attached and separated compression corner flowfields in high Reynolds number supersonic flow", AIAA Journal 17 (1979) 579–585, doi:10.2514/3.61180, which were run at a unit Reynolds number of about 6.3 × 10⁷ per metre with an incoming boundary layer nominally 26 mm thick (between 23 and 26 mm, depending on the ramp) and ramp angles of 8°, 16°, 20° and 24°. The experiment found attached flow at 8°, a flow near incipient separation at 16° and separated flow at 20° and 24°. The Reynolds number and the thicknesses were not read in the journal paper itself: they come from the summary of the experiment in A.B. Oliver, R.P. Lillard, A.M. Schwing, G.A. Blaisdell, A.S. Lyrintzis, "Assessment of turbulent shock-boundary layer interaction computations using the OVERFLOW code" (NASA NTRS document 20070003681, https://ntrs.nasa.gov/citations/20070003681), whose table of the individual ramps gives Mach 2.84 to 2.87, 61 to 70 million per metre and 23 mm for the 24° ramp, 25 mm for 20°, 26 mm for 8° and 16°. The measured data are not distributed with this tutorial, so the quantitative comparison below is made with inviscid theory only.

**How the code uses these numbers.** When the free-stream velocity on line 18 is larger than 10, UCNS3D treats the input as dimensional air (gas constant 287.05 J/(kg K)). The free-stream temperature is then p/(ρR) = 100 K, and it is used as the reference of Sutherland's law. The viscosity is not typed in: it is computed from line 24 as μ = ρ U L_ref / Re. With L_ref = 1 the Reynolds number on line 24 is the Reynolds number per metre.

**Initial condition** (profile `4`): the free-stream state everywhere.

**Boundary conditions.**

| Boundary | Code | What the code does here |
|---|---:|---|
| Left side (x = −0.1) | 1 inflow | Supersonic: the free-stream state is imposed. The Spalart–Allmaras variable is set to 3 times the laminar viscosity, so the boundary layer is turbulent from the leading edge |
| Bottom, −0.1 ≤ x ≤ 0 | 3 symmetry | Slip wall. It lets the flow reach the plate leading edge undisturbed |
| Plate and ramp | 4 wall | No-slip, adiabatic (no `THERMAL.DAT` file is present) |
| Top and right side | 2 outflow | Supersonic: all variables are extrapolated from the inside. The weak leading-edge wave leaves through the top; the ramp shock leaves through the right side |

Line 39 of `UCNS3D.DAT` has the far-field type set to `0` (supersonic), which is what makes the inflow a pure Dirichlet condition and the outflow a pure extrapolation.

**Inviscid reference.** For Mach 2.85 and γ = 1.4 the oblique-shock relations give:

| Ramp angle | Shock angle | Pressure ratio p2/p1 | Mach number behind the shock |
|---:|---:|---:|---:|
| 16° | 34.49° | 2.871 | 2.095 |
| 20° | 39.03° | 3.590 | 1.895 |
| 24° | 44.16° | 4.432 | 1.683 |

## 4. Mesh

![mesh of the whole domain](figures/mesh_domain.png)

![mesh in the interaction region](figures/mesh_interaction.png)

![mesh at the corner](figures/mesh_corner.png)

The Gmsh script is [mesh/ramp.geo](mesh/ramp.geo). The domain is split into 6 blocks in the streamwise direction and 2 layers in the wall-normal direction; every block is a transfinite (structured) surface recombined into quadrilaterals.

| Direction | Region | Cells | Spacing |
|---|---|---:|---|
| Streamwise | slip strip, −0.1 to 0 | 25 | 10 mm at the inlet to 1 mm at the leading edge |
| | leading edge, 0 to 0.25 | 39 | 1 mm growing to 20 mm |
| | middle of the plate, 0.25 to 2.05 | 90 | 20 mm |
| | approach, 2.05 to 2.3 | 39 | 20 mm shrinking to 1 mm |
| | ahead of the corner, 2.3 to 2.4 | 100 | 1 mm |
| | ramp, 0.2 long | 200 | 1 mm |
| Wall-normal | inner layer, 0 to 2 mm | 43 | 2.5 µm at the wall, growth ratio 1.11 |
| | outer layer, 2 mm to the top | 83 | 0.22 mm growing to 12 mm, growth ratio 1.05 |

This gives 493 × 126 = 62,118 cells. Three points matter:

- **First cell height.** The first cell is 2.5 µm high, so its centre is 1.25 µm from the wall. In the solution this is y+ = 0.54 ahead of the interaction and at most 1.13 anywhere on the wall, as needed by a model that is integrated to the wall without wall functions.
- **Streamwise refinement where the flow changes.** The 1 mm spacing (δ0/24) covers 4 boundary-layer thicknesses ahead of the corner and the whole ramp. The middle of the plate, where nothing changes quickly, uses 20 mm cells. The cells there have an aspect ratio of 8,000; the implicit solver handles this.
- **Boundary names.** The physical groups are called `inflow`, `slip`, `wall` and `outflow`; the converter turns the names into the boundary codes 1, 3, 4 and 2.

Generate the mesh and convert it (skip this if you use the files provided):

```bash
gmsh -2 ramp.geo -setnumber ALPHA 20 -format msh2 -o ramp_20.msh
```

```bash
python3 ../../tools/gmsh2ucns3d.py ramp_20.msh -o grid_20
```

```text
ramp_20.msh: 2D, 62738 nodes, 62118 cells (62118 quadrilaterals)
  extent: x [-0.1, 2.58794]  y [0, 0.25]
  boundary inflow                   -> code 1 (inflow  )  126 faces
  boundary slip                     -> code 3 (symmetry)  25 faces
  boundary wall                     -> code 4 (wall    )  468 faces
  boundary outflow                  -> code 2 (outflow )  619 faces
```

The mesh pictures are drawn by `reference/plot_mesh.py`.

## 5. Setting up `UCNS3D.DAT`

The lines that matter for this case are:

| Line | Value in `case/UCNS3D.DAT` | Meaning |
|---:|---|---|
| 5 | `2 0 9` | 2D, no statistics, **code profile 9**: robust RANS settings with the block-Jacobi implicit solver and the Spalart–Allmaras model |
| 8 | `1 4` | Navier–Stokes, free-stream initial condition |
| 11 | `1 0 0` | **turbulence model on**, solved decoupled from the mean flow, no passive scalar |
| 18 | `0.818665 571.335 0.0 0.0 23500.0` | free-stream density, velocity components and pressure (SI units) |
| 24 | `1.4 0.72 6.3e7 1.0` | γ, Prandtl number, **Reynolds number per metre**, reference length 1 m |
| 30 | `2 1 2 27 1` | MUSCL, HLLC, 2nd order, Venkatakrishnan limiter evaluated at the cell vertices |
| 36 | `10 30.0 1.0 30 1.0e-9` | **implicit backward Euler** with local time steps, CFL 30; the residual threshold is set so low that the iteration limit stops the run |
| 39 | `0 0 1.0` | no periodic boundaries, **supersonic** inflow / outflow, mesh already in metres |
| 42 | `1 0` | Green–Gauss gradients for the viscous terms (the safe choice on very thin cells), no low-Mach correction |
| 48 | `1.0e9 30000 81000` | stop after **30,000 iterations** |
| 51 | `5 100000 100000 500000 0` | `.vtu` output; the large intervals mean only the first and the last solution are written |
| 57 | `1 100 1` | **write the wall surface file**, forces every 100 iterations, **include the wall shear stress** |
| 60 | `0 0 0 0` | fresh start (see section 8 for the restart values) |

No companion file is needed. To make the wall isothermal you would add a `THERMAL.DAT` file with a flag and the wall temperature in kelvin; without it the wall is adiabatic.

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

The run takes about 21 minutes (1,276 s on our workstation, 23.5 iterations per second).

3. Follow the convergence while it runs. `residual.dat` gets one line every 10 iterations: the iteration number, then the residuals of density, x-momentum, y-momentum, energy and of the Spalart–Allmaras variable, each divided by its value at the start:

```bash
tail -n 3 residual.dat
```

4. When the run has finished you have:

| File | Content |
|---|---|
| `OUT_30000.vtu` | flow field: `density`, `u`, `v`, `pressure`, `turb` (the Spalart–Allmaras variable) |
| `SURF_30000.vtu` | the wall faces with the values of the wall cells and the wall shear: `pressure`, `ssx`, `ssy` |
| `residual.dat` | convergence history |
| `FORCE.dat` | iteration, pseudo time, force coefficients (not used here) |
| `RESTART.dat` | checkpoint; **delete it before a fresh run**, keep it for the restart of section 8 |

5. Post-process. The script reads the last `OUT_*.vtu` and `SURF_*.vtu` of the run folder and writes the wall distributions, a summary and the pictures:

```bash
python3 ../reference/postprocess.py . --alpha 20 --out post
```

```bash
cat post/summary_20.txt
```

### Reading the surface file

`SURF_*.vtu` holds one line cell per wall face. Open it in ParaView together with `OUT_*.vtu`, or read it in python with `read_vtu` from `tools/ucns3d_post.py`. Its arrays are:

- `pressure`, `density`, `u`, `v`: values of the cell that touches the wall face.
- `ssx`, `ssy`: the x and y components of the viscous force on the wall per unit area, divided by the free-stream dynamic pressure ½ ρ∞ U∞². On the flat plate `ssx` is the skin-friction coefficient cf. On the ramp the component along the surface is cf = ssx cos α + ssy sin α.
- `q_heat`: wall heat flux, zero here because the wall is adiabatic.

The flow is separated where cf is negative.

## 7. Results

All numbers in this section come from the run in `case/` (20°, MUSCL, 30,000 iterations). They are stored in [reference/summary_20.txt](reference/summary_20.txt) and [reference/wall_20.dat](reference/wall_20.dat).

### Convergence

![residuals](figures/residual_20.png)

The residuals first rise while the turbulent boundary layer establishes itself along the 2.4 m plate (the first 4,000 iterations) and then fall steadily:

| Iteration | Density residual | Spalart–Allmaras residual |
|---:|---:|---:|
| 10,000 | 1.7e-4 | 1.9e-3 |
| 20,000 | 3.7e-6 | 2.9e-5 |
| 30,000 | 2.9e-7 | 1.2e-6 |

### Incoming boundary layer

Before looking at the interaction, check the boundary layer that enters it. At x = 2.3 m (4 boundary-layer thicknesses ahead of the corner):

| Quantity | Value |
|---|---:|
| Boundary-layer thickness δ0 (99 % of the edge velocity) | 24.36 mm |
| Displacement thickness | 7.14 mm |
| Momentum thickness θ | 1.51 mm |
| Reynolds number based on θ | 9.5 × 10⁴ |
| Skin-friction coefficient cf | 1.135 × 10⁻³ |
| Wall temperature (adiabatic) | 245.6 K |
| y+ of the first cell centre | 0.54 |

The velocity profile, transformed with the van Driest density weighting, follows the logarithmic law of the wall:

![boundary-layer profile](figures/profile_20.png)

The skin friction and y+ along the whole wall:

![skin friction and y+ along the wall](figures/plate_20.png)

### The interaction

![Mach number](figures/mach_20.png)

![pressure](figures/pressure_20.png)

![numerical schlieren](figures/schlieren_20.png)

The schlieren picture (density gradient) shows the shock starting inside the boundary layer slightly ahead of the corner, and the thickened boundary layer on the ramp. Away from the wall the shock is spread over a few of the large outer cells; it is sharp where the mesh is fine.

### Wall pressure and skin friction

![wall pressure and skin friction](figures/wall_20.png)

The horizontal axis is the distance s along the surface from the corner, divided by δ0 = 24.36 mm.

| Quantity | UCNS3D | Inviscid oblique shock |
|---|---:|---:|
| Wall pressure at the end of the ramp, p/p∞ | 3.594 | 3.590 |
| Highest wall pressure, p/p∞ | 3.601 | 3.590 |

The wall pressure ahead of the interaction is 1.017 p∞, not exactly 1, because the growing boundary layer pushes the outer flow slightly away from the plate.

Unlike the inviscid step, the computed pressure starts to rise ahead of the corner and comes within 1 % of the inviscid level only 4.7 δ0 downstream of it. The small kink at the corner separates the two parts of the rise: the first part belongs to the separation shock, the second to the reattachment on the ramp.

### Does the flow separate?

Yes. The skin friction changes sign twice:

| | s | s / δ0 |
|---|---:|---:|
| Separation (on the plate) | −15.8 mm | −0.65 |
| Reattachment (on the ramp) | +20.1 mm | +0.83 |
| Length of the separated region | 35.9 mm | 1.48 |

![separation bubble](figures/bubble_20.png)

The reversed-flow region is thin: its edge (the line of zero streamwise velocity) is about 1.5 mm above the corner, well inside the 24 mm boundary layer.

A small separation at 20° is consistent with the experiment, which reports separated flow at this angle. The measured separation and reattachment positions are not compared here because the data are not part of this tutorial; the Spalart–Allmaras model is known to give separation regions of a size that differs from measurements in this kind of flow, so treat the positions above as the model's answer.

### Effect of the ramp angle

The same set-up was run on the 16° and 24° meshes (`mesh/grid_16`, `mesh/grid_24`), changing nothing in `UCNS3D.DAT` except the number of iterations.

![wall pressure and skin friction for three ramp angles](figures/wall_angles.png)

| Ramp angle | Iterations | Run time | Final density residual | p/p∞ at the end of the ramp | Inviscid p2/p1 | Separation s/δ0 | Reattachment s/δ0 | Separated length |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 16° | 20,000 | 913 s | 3.4e-7 | 2.892 | 2.871 | −0.13 | +0.09 | 0.22 δ0 (5.5 mm) |
| 20° | 30,000 | 1,276 s | 2.9e-7 | 3.594 | 3.590 | −0.65 | +0.83 | 1.48 δ0 (35.9 mm) |
| 24° | 30,000 | 1,265 s | 6.9e-7 | 4.328 | 4.432 | −2.74 | +2.94 | 5.68 δ0 (138.3 mm) |

- **16°.** The skin friction dips just below zero over 5.5 mm at the corner (about five cells). This is the model's version of the incipient separation reported by the experiment at this angle. The wall pressure settles 0.7 % above the inviscid value.
- **20°.** A small separated region, described above.
- **24°.** A large separated region. The separation shock stands 2.7 δ0 ahead of the corner, the wall pressure shows the plateau typical of separated interactions (about 2.3 p∞), and a second compression follows at reattachment on the ramp. The two shocks merge above the boundary layer, as the schlieren picture shows. The ramp is too short for the pressure to recover completely: at its end the wall pressure is 4.33 p∞, 2.4 % below the inviscid value.

![numerical schlieren, 24° ramp](figures/schlieren_24.png)

![separation bubble, 24° ramp](figures/bubble_24.png)

The separated region computed at 24° extends almost 3 δ0 on each side of the corner. We did not compare it with the measured positions, and we did not repeat the run on a finer mesh, so the size of this region should be read as the result of this model on this mesh and not as a validated value.

## 8. Restart with a third-order WENO scheme

A common way to use a higher-order scheme on a RANS problem is to converge the robust second-order MUSCL scheme first and then restart from its solution. Here the 20° case is continued for 10,000 iterations with the third-order compact WENO scheme (CWENOZ).

1. Keep `RESTART.dat` of the MUSCL run in the run folder. The code restarts automatically when this file is present.

2. Change these lines of `UCNS3D.DAT`:

| Line | MUSCL run | WENO restart | Meaning |
|---:|---|---|---|
| 30 | `2 1 2 27 1` | `3 1 3 27 1` | WENO, HLLC, **3rd order** |
| 33 | `1 0 0 1000` | `1 5 1 100` | conserved variables, **compact stencils** (5), **Z-type weights** (1), central-stencil weight 100 |
| 36 | `10 30.0 ...` | `10 20.0 ...` | CFL reduced to 20 |
| 48 | `1.0e9 30000 81000` | `1.0e9 40000 81000` | the iteration counter continues from 30,000, so the limit must be larger |
| 60 | `0 0 0 0` | `1 0 0 1` | **the restart file contains a turbulent, steady solution computed with Spalart–Allmaras** |

The four values of line 60 describe the file being read: turbulent (1), steady (0), no passive scalar (0), previous turbulence model Spalart–Allmaras (1).

3. Run as before. The 10,000 iterations take 733 s (13.6 iterations per second, against 23.5 for MUSCL).

4. Post-process with the extra option `--cfscale 2`:

```bash
python3 ../reference/postprocess.py . --alpha 20 --out post --tag 20_weno3 --cfscale 2
```

**Why the factor 2.** With the third-order scheme the values of `ssx` and `ssy` in `SURF_*.vtu` came out at half their correct size in our run: on the flat plate between x = 0.5 and x = 2.3 the ratio to the MUSCL values is 0.4999 to 0.5002, while the momentum thickness of the boundary layer is unchanged (1.511 mm against 1.509 mm). A third-order face has two quadrature points with weight ½ each, and the surface output appears to keep only one of them. This is a property of the surface output, not of the solution; the factor 2 corrects it. With MUSCL (one quadrature point) no factor is needed.

![MUSCL and WENO wall distributions](figures/wall_muscl_weno.png)

| Quantity | MUSCL 2nd order | WENO 3rd order (restart) |
|---|---:|---:|
| δ0 at x = 2.3 m | 24.36 mm | 24.38 mm |
| cf at x = 2.3 m | 1.1354 × 10⁻³ | 1.1353 × 10⁻³ |
| Wall pressure at the end of the ramp, p/p∞ | 3.594 | 3.591 |
| Separation, s/δ0 | −0.65 | −0.66 |
| Reattachment, s/δ0 | +0.83 | +0.86 |
| Separated length | 35.9 mm | 37.1 mm |

The two schemes agree closely on this mesh: the separated region is 3 % longer with WENO and the largest difference in wall pressure is 0.09 p∞, located in the steep rise at the separation shock.

**Convergence of the restart.** The residuals of the WENO run do not keep falling: after about 1,000 iterations they stay at a constant level (see [reference/residual_20_weno3.dat](reference/residual_20_weno3.dat); the values are normalised by the first iteration of the restart, so they cannot be compared directly with those of the MUSCL run). This stall is common with non-linear WENO weights. The solution itself has stopped changing: the force coefficients in `FORCE.dat` are constant to five significant digits over the last 300 iterations.

![residuals of the WENO restart](figures/residual_20_weno3.png)

## 9. Things to try

- Run the 16° and 24° ramps: copy `GRID.*` from `mesh/grid_16` or `mesh/grid_24` into the run folder, delete `RESTART.dat` and run again. Use `--alpha 16` or `--alpha 24` in the post-processing.
- Make an 8° mesh (`-setnumber ALPHA 8`) and check that the boundary layer stays attached. This case was not run for this tutorial.
- Change the plate length (`-setnumber L 1.2`) to halve the Reynolds number of the incoming boundary layer, and see how the separation length changes when measured in boundary-layer thicknesses.
- Refine the interaction region (`-setnumber DX 0.5e-3`) and check how far the separation and reattachment points move.
- Make the wall isothermal by adding a `THERMAL.DAT` file (first line `1`, second line the wall temperature in kelvin), for example a cold wall at 150 K, and compare the size of the separated region.
- Replace HLLC by the hybrid HLL–HLLC solver (second value of line 30 = `8`), which is the usual choice for stronger shocks at higher Mach numbers.
