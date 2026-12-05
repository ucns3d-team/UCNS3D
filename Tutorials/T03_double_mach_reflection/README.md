# Tutorial 3 — Double Mach reflection of a Mach 10 shock (finite-volume WENO)

| | |
|---|---|
| **Equations** | Euler, 2D, ideal gas with γ = 1.4 |
| **Method** | Finite volume: WENO, 5th order (main run) and 3rd order; hybrid HLL–HLLC, HLLC and Rusanov fluxes |
| **Mesh** | Uniform quadrilaterals from Gmsh, 32,400 cells (h = 1/90); 57,600 cells (h = 1/120) for the finer run |
| **Boundaries** | Supersonic inflow, reflecting wall, outflow, and a top boundary that follows the moving shock |
| **Run time** | About 10 minutes for the main run (2 MPI processes × 5 OpenMP threads) |
| **You will learn** | Shock-capturing set-up, problem-specific boundary conditions, how order and Riemann solver change the result |

## 1. Goal

The double Mach reflection of Woodward and Colella (1984) is the standard stress test for shock-capturing schemes. A Mach 10 shock runs into a 30° ramp. Two Mach stems and two contact lines form, and a jet of dense gas runs along the wall towards the first Mach stem. All schemes get the shocks; what separates them is how sharply they keep the contact line and whether the jet rolls up.

You will run the case with 5th-order WENO, plot the classic 30 density contours at t = 0.2, and then repeat the run with other Riemann solvers and with 3rd-order WENO. The comparison shows a well-known trap of this test: with the plain HLLC flux the Mach stem develops a kink that is a numerical artefact.

## 2. Files

```text
T03_double_mach_reflection/
  mesh/dmr.geo                 Gmsh script (parameter N = cells per unit length)
  mesh/dmr_{90,120}.msh        Gmsh meshes (format 2.2)
  mesh/grid_{90,120}/GRID.*    the same meshes in UCNS3D native format
  case/                        ready-to-run case: WENO5, hybrid HLL-HLLC flux, mesh N = 90
  reference/                   plotting scripts, wall density profiles, run summary
  figures/                     pictures used on this page
  results/                     reference output of our runs (part of the download pack, not in the git repository)
```

## 3. Problem description

**Equations.** The 2D Euler equations for an ideal gas, γ = 1.4.

**Domain.** The rectangle 0 ≤ x ≤ 4, 0 ≤ y ≤ 1. The problem is solved in a frame that is rotated by 30°, so the ramp becomes the bottom side of the rectangle and the shock is inclined instead. The reflecting wall starts at x = 1/6.

**Initial condition** (profile `102` in `src/profile.f90`). A straight shock starts at the point (1/6, 0) and makes an angle of 60° with the wall:

| Region | ρ | u | v | p |
|---|---:|---:|---:|---:|
| behind the shock, x < 1/6 + y/√3 | 8 | 8.25 cos 30° = 7.1447 | −8.25 sin 30° = −4.125 | 116.5 |
| ahead of the shock | 1.4 | 0 | 0 | 1 |

The speed of sound ahead of the shock is 1, so the shock moves at speed 10 normal to itself.

**Boundary conditions.**

| Side | Gmsh name | Code | What the solver does |
|---|---|---:|---|
| left, x = 0 | `inflow_postshock` | 1 | supersonic inflow: the state on line 18 of `UCNS3D.DAT` (the post-shock state) |
| bottom, 0 ≤ x < 1/6 | `inflow_postshock` | 1 | the same post-shock state |
| bottom, x ≥ 1/6 | `wall_ramp` | 4 | reflecting (slip) wall |
| right, x = 4 | `outflow_right` | 2 | supersonic outflow: values copied from the inside |
| top, y = 1 | `symmetry_top` | 3 | **special for profile 102**, see below |

The top boundary has to follow the shock. At time t the shock meets the line y = 1 at

x_s(t) = 1/6 + (1 + 20 t) / √3

For initial profile `102` the solver replaces the usual symmetry condition (code 3) by this exact solution: a boundary face with x < x_s(t) gets the post-shock state and a face with x > x_s(t) gets the undisturbed state (`boundarys2d` in `src/flow_operations.f90`). This holds for *every* face with code 3, so in this case code 3 must be used on the top side only.

The post-shock state on the left and on the first part of the bottom side does not come from the profile. It is the free-stream state that you type on line 18 of `UCNS3D.DAT`, so that line must hold ρ = 8, u = 7.1447, v = −4.125, p = 116.5.

**Final time.** t = 0.2.

## 4. Mesh

![mesh](figures/mesh.png)

The Gmsh script is [mesh/dmr.geo](mesh/dmr.geo). It makes a uniform grid of squares with `N` cells per unit length. Three points matter:

- **A mesh node must sit on x = 1/6**, where the boundary type changes from inflow to wall. The bottom side is therefore split into two lines at that point, and `N` must be a multiple of 6.
- **The transfinite surface is given its four corners explicitly** (`Transfinite Surface {1} = {1, 3, 4, 5};`), because the boundary has five points.
- **The boundary type comes from the first word of the physical-group name**: `inflow_…` gives code 1, `wall_…` code 4, `outflow_…` code 2 and `symmetry_…` code 3.

Generate the mesh and convert it (skip this if you use the files provided):

```bash
gmsh -2 dmr.geo -setnumber N 90 -format msh2 -o dmr_90.msh
```

```bash
python3 ../../tools/gmsh2ucns3d.py dmr_90.msh -o grid_90
```

```text
dmr_90.msh: 2D, 32851 nodes, 32400 cells (32400 quadrilaterals)
  extent: x [0, 4]  y [0, 1]
  boundary inflow_postshock         -> code 1 (inflow  )  105 faces
  boundary wall_ramp                -> code 4 (wall    )  345 faces
  boundary outflow_right            -> code 2 (outflow )  90 faces
  boundary symmetry_top             -> code 3 (symmetry)  360 faces
```

## 5. Setting up `UCNS3D.DAT`

| Line | Value in `case/UCNS3D.DAT` | Meaning |
|---:|---|---|
| 5 | `2 0 0` | 2D, no statistics, default code profile |
| 8 | `2 102` | Euler equations, initial profile 102 (double Mach reflection) |
| 18 | `8.0 7.144709581221619 -4.125 0.0 116.5` | **post-shock state** ρ, u, v, w, p — used by the inflow boundaries |
| 24 | `1.4 0.72 1000 1.0` | γ = 1.4 (the other values are not used by the Euler equations) |
| 30 | `3 8 5 7 1` | WENO, **hybrid HLL–HLLC flux**, **order 5**, limiter 7 (only for cells that fall back to MUSCL), generic polynomials |
| 33 | `2 0 0 1000` | reconstruction in **characteristic variables**, default stencils, central-stencil weight 1000 |
| 36 | `3 0.9 1.0 30 0.000001` | 3rd-order Runge–Kutta, CFL 0.9 |
| 39 | `0 0 1.0` | no periodic boundaries, **supersonic** inflow and outflow, mesh scale 1 |
| 48 | `0.2 1000000 81000` | stop at t = 0.2 |
| 51 | `5 1000 20000 50000 0` | `.vtu` output; next snapshot after 1000 s of wall-clock time, so only the first and the last state are written |

Notes:

- With the second value of line 39 equal to `0` the inflow boundary sets the complete state from line 18 and the outflow boundary copies the interior state. That is what this problem needs: the flow behind a Mach 10 shock is supersonic.
- The hybrid flux (second value of line 30 = `8`) uses HLL in and next to shocks and HLLC elsewhere. Section 7 shows why it is used here instead of plain HLLC.
- Characteristic variables (line 33, first value `2`) are the usual choice for WENO reconstruction at strong shocks. Results in characteristic variables need a UCNS3D version that includes the December 2026 correction to the characteristic reconstruction (`src/reconstruct_p.f90`). With earlier versions of the rewritten code most cells fall back to MUSCL and the pictures look smoother than those shown here.
- For the default code profile the output interval on line 51 is measured in **wall-clock seconds**, not in simulation time. A value larger than the run time gives just `OUT_0.vtu` and the final file.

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

The run takes about 10 minutes (573 s measured, 1543 time steps). It writes `OUT_0.vtu` (initial condition) and `OUT_1543.vtu` (t = 0.2); the number in the file name is the iteration, so it can differ by a few steps on another machine. Delete `RESTART.dat` before you start a fresh run.

3. Draw the 30 density contours and the zoom on the Mach stem:

```bash
python3 ../reference/plot_dmr.py contours OUT_1543.vtu -o density.png
```

```bash
python3 ../reference/plot_dmr.py zoom OUT_1543.vtu -o zoom.png
```

In ParaView: open the `.vtu` file, apply *Cell Data to Point Data*, then *Contour* by `density` with 30 values between 1.5 and 22.

## 7. Results

### Main run: WENO5 with the hybrid HLL–HLLC flux

![density contours](figures/density_contours.png)

The picture shows the 30 equally spaced density contours between 1.5 and 22 that are normally used for this test, for 0 ≤ x ≤ 3. All the features of the double Mach reflection are there: the curved reflected shock, the two triple points, the straight Mach stem that meets the wall at x ≈ 2.8, the contact line that leaves the main triple point and turns into a jet along the wall. The density stays between 1.400 and 21.81.

Two details are common in published results of this test: the thin contour that runs from the top boundary towards the triple point (most likely because the exact shock imposed on the top boundary is sharp while the captured shock is spread over a few cells), and the thin layer along the wall behind x = 1/6. A third detail is the row of small closed contours just behind the incident shock, above the triple point. They are small ripples of the density, at most about 3 % above the post-shock value of 8, where the shock crosses the grid at an angle.

![zoom](figures/zoom_mach_stem.png)

No reference data are compared here. The result was checked only by eye against the published pictures of this test (for example P. Woodward, P. Colella, "The numerical simulation of two-dimensional fluid flow with strong shocks", Journal of Computational Physics 54 (1984) 115–173, doi:10.1016/0021-9991(84)90142-6).

### Comparison of three Riemann solvers

Change the second value of line 30, delete `RESTART.dat` and run again.

![riemann solvers](figures/compare_riemann.png)

| Line 30 | Flux | Time steps | Run time | Maximum density | Mach stem at the wall |
|---|---|---:|---:|---:|---:|
| `3 8 5 7 1` | hybrid HLL–HLLC | 1543 | 573 s | 21.81 | x ≈ 2.80 |
| `3 1 5 7 1` | HLLC | 1624 | 598 s | 21.83 | x ≈ 2.87 |
| `3 2 5 7 1` | Rusanov | 1490 | 542 s | 20.57 | x ≈ 2.77 |

- **HLLC** gives a **kinked Mach stem**: a spurious triple point appears on the stem near y = 0.2 and the foot of the stem runs ahead along the wall. This is a known numerical failure of Riemann solvers that resolve contact waves exactly when a strong shock is aligned with the grid (the same family of problems as the carbuncle). It is not physical.
- **Rusanov** gives a straight stem, but it is the most diffusive of the three: the contact line is a little thicker, the wall jet does not reach as far forward, the stem is slightly behind (x ≈ 2.77) and the maximum density is lower.
- The **hybrid** flux keeps the straight stem and still resolves the contact line and the jet. This is why it is the choice for the main run.

The position of the Mach stem in the table is the last point on the wall where the density is above 4. The wall density of all runs is in [reference/wall_density.dat](reference/wall_density.dat):

![wall density](figures/wall_density.png)

### Order of accuracy and mesh, with the HLLC flux

![order and mesh](figures/compare_order.png)

| Run | Cells | Time steps | Run time |
|---|---:|---:|---:|
| WENO5, HLLC, h = 1/90 | 32,400 | 1624 | 598 s |
| WENO3, HLLC, h = 1/90 (line 30: `3 1 3 7 1`) | 32,400 | 1670 | 156 s |
| WENO5, HLLC, h = 1/120 | 57,600 | 2236 | 1621 s |

WENO3 is almost four times cheaper than WENO5 on the same mesh. The two orders give the same shocks and the same position of the Mach stem, but not the same detail. With WENO5 the contours between the reflected shock and the contact line are wavy and there are small ripples behind the incident shock; with WENO3 the same regions are smooth. The finer mesh makes the contact line and the Mach stem thinner and adds small structures in the wall jet near x = 2.4 to 2.5. The kink of the HLLC flux is present in all three runs, with the foot of the stem at x ≈ 2.87 to 2.88: neither a higher order nor a finer mesh removes it. Only the change of Riemann solver does.

All the numbers of this section are collected in [reference/runs_summary.txt](reference/runs_summary.txt).

## 8. Things to try

- Run the main case (hybrid flux) on the finer mesh in `mesh/grid_120`. Expect about half an hour. We ran this mesh only with the HLLC flux.
- Change the first value of line 33 from `2` to `1` (conserved variables) and look for oscillations behind the incident shock.
- Switch to the compact CWENO stencils: line 33 `2 5 0 1000`.
- Try the HLL flux (`9` as second value of line 30) and the rotated Roe–HLL flux (`4`).
- Replace the quadrilaterals by triangles: remove the `Transfinite Surface` and `Recombine Surface` lines in `dmr.geo` and give the points a mesh size of 1/N.
- Continue with [Tutorial 7](../T07_shock_helium_bubble_2d/README.md), a shock hitting a helium bubble, solved with the multicomponent equations.
