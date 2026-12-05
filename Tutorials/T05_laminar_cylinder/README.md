# Tutorial 5 — Laminar vortex shedding behind a circular cylinder (Re = 100)

| | |
|---|---|
| **Equations** | Compressible Navier–Stokes, 2D, laminar |
| **Method** | Finite volume, MUSCL 2nd order (then WENO 3rd order), implicit dual time stepping (2nd order in time) |
| **Mesh** | Hybrid: structured ring of quadrilaterals round the cylinder, triangles elsewhere, 23,204 cells |
| **Boundaries** | No-slip wall (code 4), subsonic far field (code 6) |
| **Run time** | About 13 minutes for the main run (2 MPI processes × 5 OpenMP threads) |
| **You will learn** | Unsteady implicit runs, wall and far-field boundaries, force output and how it is normalised, restarting a run |

## 1. Goal

At a Reynolds number of 100 the wake of a circular cylinder is unsteady: vortices are shed alternately from the two sides and form the von Kármán vortex street. The flow is laminar, two-dimensional and exactly periodic, so three numbers describe it well: the mean drag coefficient, the amplitude of the lift coefficient and the Strouhal number of the shedding. You will run the case from a uniform free stream until the shedding is periodic, extract the three numbers from `FORCE.dat` and compare them with accepted values. You will then restart the run with a smaller time step and with a higher-order scheme.

## 2. Files

```text
T05_laminar_cylinder/
  mesh/cylinder.geo            Gmsh script
  mesh/cylinder.msh            Gmsh mesh (format 2.2)
  mesh/grid/GRID.*             the same mesh in UCNS3D native format
  case/                        ready-to-run case (main run)
  reference/FORCE.dat          force history of the main run
  reference/forces_summary.txt numbers extracted from it
  reference/restart_runs.txt   numbers of the two restart runs of section 8
  reference/analyse_forces.py  mean CD, CL amplitude, Strouhal number and the force plot
  reference/plot_wake.py       vorticity picture
  reference/plot_mesh.py       mesh pictures
  figures/                     pictures used on this page (line plots and mesh pictures also as PDF)
  results/                     reference output of our runs (part of the download pack, not in the git repository):
                               main_muscl2_dt025/, restart_dt0125/, restart_weno3/ with history.txt, log.txt,
                               FORCE.dat, res1.txt, the last OUT_*.vtu and SURF_*.vtu
```

## 3. Problem description

**Equations.** The compressible Navier–Stokes equations for an ideal gas (γ = 1.4, Prandtl number 0.72), without a turbulence model.

**Geometry.** A cylinder of diameter D = 1 with its centre at the origin. The outer boundary is a circle of radius 40 D.

**Free stream.** ρ = 1, U = 0.2 in the x direction, pressure p = ρ/γ = 0.714. With this pressure the speed of sound is 1, so the Mach number is 0.2. The flow is almost incompressible, which allows a comparison with incompressible reference data.

**Reynolds number.** Re = ρ U D / μ = 100. UCNS3D computes the viscosity from the Reynolds number, the free-stream density and velocity and the characteristic length given in `UCNS3D.DAT`.

**Initial condition** (profile `4`): the free stream everywhere. The shedding starts by itself from the small asymmetries of the unstructured mesh.

**Boundary conditions.**

| Boundary | Code | Condition |
|---|---:|---|
| Cylinder surface | 4 | no-slip, adiabatic wall |
| Outer circle | 6 | far field; with `boundtype = 1` (subsonic) the code decides locally between inflow and outflow |

**Time scale.** One convective time unit is D/U = 5. The expected shedding period is about 6 D/U, that is about 30 in the time units of the code.

## 4. Mesh

![mesh](figures/mesh.png)

The Gmsh script is [mesh/cylinder.geo](mesh/cylinder.geo). It builds two zones:

- **A structured ring** from the wall (radius 0.5) to radius 1.5, made of four transfinite blocks: 160 cells round the cylinder and 28 cells across, growing by a factor 1.1 from a first cell of height 0.0075 D. The boundary layer at Re = 100 is about 0.1 D thick, so it is covered by about 9 cells.
- **Unstructured triangles** from the ring to the far field. A `Box` size field keeps the cell size at 0.15 D in the wake up to x = 22 D; a `Threshold` field lets the cells grow towards the far field.

![wall mesh](figures/mesh_wall.png)

The two physical curves are called `wall_cylinder` and `farfield`; the converter takes the boundary code from the start of these names.

Generate and convert the mesh (skip this if you use the files provided):

```bash
gmsh -2 cylinder.geo -format msh2 -o cylinder.msh
```

```bash
python3 ../../tools/gmsh2ucns3d.py cylinder.msh -o grid
```

```text
cylinder.msh: 2D, 13949 nodes, 23204 cells (18724 triangles, 4480 quadrilaterals)
  extent: x [-40, 40]  y [-40, 40]
  boundary wall_cylinder            -> code 4 (wall    )  160 faces
  boundary farfield                 -> code 6 (farfield)  60 faces
```

Gmsh versions other than the one used here (4.15) may give a slightly different number of triangles.

## 5. Setting up `UCNS3D.DAT`

| Line | Value in `case/UCNS3D.DAT` | Meaning |
|---:|---|---|
| 5 | `2 0 0` | 2D, no statistics, default code profile |
| 8 | `1 4` | Navier–Stokes, initial profile 4 (free stream) |
| 11 | `0 0 0` | no turbulence model |
| 18 | `1.0 0.2 0.0 0.0 -1` | ρ = 1, u = 0.2, v = 0, pressure = ρ/γ (Mach 0.2) |
| 24 | `1.4 0.72 100 1.0` | γ, Prandtl number, **Reynolds number 100**, characteristic length D = 1 |
| 30 | `2 1 2 7 1` | MUSCL, HLLC Riemann solver, 2nd order, Venkatakrishnan limiter |
| 36 | `11 20.0 0.25 20 0.001` | **implicit dual time stepping**, pseudo-time CFL 20, physical time step 0.25, at most 20 inner iterations, inner residual drop 10⁻³ |
| 39 | `0 1 1.0` | no periodic boundaries, **subsonic far field**, mesh scale 1 |
| 42 | `1 1` | Green–Gauss gradients for the viscous fluxes, low-Mach-number correction on |
| 48 | `1500.0 1000000 81000` | stop at t = 1500 (300 D/U) |
| 51 | `5 100000 20000 50000 0` | `.vtu` output; the large interval means only the first and the last solution are written |
| 57 | `1 1 0` | **surface output on, forces every iteration**, no extra shear output |
| 60 | `0 1 0 0` | restart information (used only if a `RESTART.dat` is present, see section 8) |

**Time integration (line 36).** With `temporder = 11` every physical time step is solved implicitly with the second-order backward difference formula. Inside each step the code iterates in pseudo-time (the inner iterations) until the residual has dropped by the factor `reslimit` or `upperlimit` iterations are done. The CFL number applies only to the pseudo-time and can be large. The physical time step is chosen by you: 0.25 gives about 124 steps per shedding period. In this run most steps needed 10 inner iterations (between 7 and 20; 9.7 on average).

**Code profile (line 5).** The default profile `0` uses the block-Jacobi implicit solver and is all that is needed here. Profiles `1` and `11` are meant for DDES with a turbulence model and are not appropriate for a laminar run.

**Force output (line 57).** Forces are computed only when the first value (`outsurf`) is 1. The second value is the interval in iterations.

**Gradients (line 42).** The first value must be `1` here if you want to use `FORCE.dat`; the reason is given in the next section.

## 6. How the forces in `FORCE.dat` are normalised

`FORCE.dat` has four columns: iteration, time, CL and CD. In 2D the code integrates the pressure (relative to the free-stream pressure) and the viscous stress over all wall faces and writes

- CL = 2 Fy / (ρ U²)
- CD = 2 Fx / (ρ U²)

where ρ and U are the free-stream density and the velocity on line 18, and the force is rotated by the angle of attack on line 21 if there is one. **There is no division by a reference length.** The numbers are force coefficients per unit span for a reference length of 1. Here D = 1, so they are the usual coefficients based on the diameter. For a body of another size divide them by its reference length.

**A point to watch.** In the solver version used for this tutorial, the 2D force routine reads the wrong velocity gradients in cells that use least-squares gradients (`greengo = 0`), so the viscous part of the force in `FORCE.dat` is wrong there. At Re = 100 friction is a quarter of the drag, so the error is large: in a test with `greengo = 0` the file gave CD = 1.04 at t = 25, while integrating the surface output `SURF_*.vtu` of the same run gave 1.42. With `greengo = 1` (Green–Gauss gradients in all cells) the routine is correct: at the end of the main run `FORCE.dat` gives CD = 1.354 and CL = 0.308, and the integration of `SURF_6000.vtu`, one time step later, gives 1.359 and 0.307. All results on this page use `greengo = 1`. The flow solution itself is not affected by this issue, only the numbers written to `FORCE.dat`.

## 7. Running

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

The run takes about 13 minutes (760 s measured) for 6,000 time steps. You can follow it while it runs:

```bash
tail -n 3 FORCE.dat
```

3. Files written:

| File | Content |
|---|---|
| `history.txt` | set-up log and a line every 10 time steps |
| `FORCE.dat` | iteration, time, CL, CD at every time step |
| `res1.txt` | inner residual, inner iteration number and time step number, one line per inner iteration |
| `OUT_0.vtu`, `OUT_6000.vtu` | flow field (cell values of density, u, v, pressure) at the start and at the end |
| `SURF_0.vtu`, `SURF_6000.vtu` | wall faces with pressure and wall shear stress (`ssx`, `ssy`, already divided by ½ρU²) |
| `RESTART.dat` | checkpoint written at the end; **delete it before a fresh run** |

4. Extract the mean drag, the lift amplitude and the Strouhal number:

```bash
python3 ../reference/analyse_forces.py FORCE.dat forces.png
```

```text
analysed 8 periods, t = 1245.4 to 1494.3  (t U/D = 249.1 to 298.9)
period T            = 31.110   (124 time steps)
Strouhal number     = 0.1607
mean CD             = 1.3540
CD amplitude        = 0.0105
mean CL             = -0.0002
CL amplitude        = 0.3348
CL rms              = 0.2364
```

The script finds the upward zero crossings of the lift, takes the last 8 periods, and computes St = D / (T U).

5. Make a picture of the wake:

```bash
python3 ../reference/plot_wake.py OUT_6000.vtu wake.png
```

The output file holds the velocity components, not the vorticity. The script computes the vorticity ∂v/∂x − ∂u/∂y; in ParaView use the filters *Cell Data to Point Data* and *Gradient*.

## 8. Results

### Force history

![forces](figures/forces.png)

The lift stays near zero for about 40 D/U, then the wake becomes unstable and the oscillation grows. From t U/D ≈ 100 the flow is periodic. The drag oscillates at twice the frequency of the lift, as it should.

### Wake

![wake](figures/wake.png)

### Comparison with reference values

Published values for the incompressible flow at Re = 100 are CD ≈ 1.33–1.34, CL amplitude ≈ 0.32–0.33 and St ≈ 0.164–0.165: the computations of Park, Kwon and Choi (1998) give CD = 1.33, CL amplitude 0.33, St = 0.165, those of Kang (2003) give CD = 1.33, CL amplitude 0.32, St = 0.165, and the experiments of Williamson (1989) give St = 0.164. These numbers were not read in the original papers: they are taken from the comparison table (Table 1) of K. Lee, K.-S. Yang and D.-H. Yoon, "Forces induced by flows past two nearby circular cylinders" (https://www.koreascience.or.kr/article/CFKO200719463977086.pdf), whose own result is CD = 1.34, CL amplitude 0.33, St = 0.165. The lift column of that table is read here as the amplitude.

- J. Park, K. Kwon, H. Choi, "Numerical solutions of flow past a circular cylinder at Reynolds numbers up to 160", KSME International Journal 12 (1998) 1200–1205, doi:10.1007/BF02942594.
- S. Kang, "Characteristics of flow over two circular cylinders in a side-by-side arrangement at low Reynolds numbers", Physics of Fluids 15 (2003) 2486–2498 (as listed by Lee et al.).
- C.H.K. Williamson, "Oblique and parallel modes of vortex shedding in the wake of a circular cylinder at low Reynolds numbers", Journal of Fluid Mechanics 206 (1989), from page 579 (as listed by Lee et al.).

| Quantity | This tutorial (main run) | Reference | Difference |
|---|---:|---:|---:|
| Mean CD | 1.354 | 1.33–1.34 | +1.0 % to +1.8 % |
| CL amplitude | 0.335 | 0.32–0.33 | +1.5 % to +4.7 % |
| Strouhal number | 0.1607 | 0.164–0.165 | −2.0 % to −2.6 % |

The drag is 1 to 2 % and the lift amplitude 1.5 to 5 % above the reference values. The Strouhal number is 2 to 2.5 % low. The restart runs below show how much of that comes from the time step and from the spatial scheme. Remember also that the run is at Mach 0.2 and in a finite domain, while the reference data are incompressible.

### Restarting: smaller time step and WENO

A run restarts automatically when `RESTART.dat` is in the folder. Line 60 describes **the file that is read**: `0 1 0 0` means no turbulence model, unsteady run, no passive scalar. The time and the iteration counter continue from the checkpoint, and `FORCE.dat` is appended. To continue the main run for another 60 D/U:

1. Keep `RESTART.dat` in the folder. Keep `FORCE.dat` too if you want one continuous history; in our restart runs it was removed, so the files in `results/restart_*` hold only the restarted part.
2. Set the final time on line 48 to `1800.0`.
3. Change what you want to test, then run again.

Two such restarts were made, each from the end of the main run:

| Run | Change in `UCNS3D.DAT` | Steps | Run time | Mean CD | CL amplitude | St |
|---|---|---:|---:|---:|---:|---:|
| Main run (to t = 1500) | — | 6,000 | 760 s | 1.354 | 0.335 | 0.1607 |
| Restart 1 (t = 1500 to 1800) | line 36: time step `0.125` | 2,400 | 218 s | 1.357 | 0.341 | 0.1615 |
| Restart 2 (t = 1500 to 1800) | line 30: `3 1 3 7 1` (WENO, 3rd order) | 1,200 | 317 s | 1.345 | 0.313 | 0.1615 |
| Reference | | | | 1.33–1.34 | 0.32–0.33 | 0.164–0.165 |

The numbers of the restart runs are taken from the last 6 periods (`analyse_forces.py FORCE.dat forces.png --periods 6`), which start about 3 periods after the restart; they are in [reference/restart_runs.txt](reference/restart_runs.txt).

What the table shows:

- Halving the time step changes the Strouhal number by 0.5 % and the forces by less than 2 %. The time step of the main run is adequate.
- The 3rd-order WENO scheme gives the same Strouhal number, a drag 0.7 % lower and a lift amplitude 6 % lower. It costs about twice as much per time step as MUSCL on this mesh.
- In all three runs the Strouhal number stays near 0.161, 1.5 to 2.5 % below the reference. Neither the time step nor the order of the scheme removes this difference. The remaining candidates are the mesh, the size of the domain and the Mach number of 0.2; these were not tested here (see "Things to try").

## 9. Things to try

- Start again from the free stream with `greengo = 0` on line 42 and compare `FORCE.dat` with the main run: this shows the issue described in section 6.
- Switch the low-Mach-number correction off (line 42, second value `0`) and see how the drag and the Strouhal number change.
- Move the far field: `gmsh -2 cylinder.geo -setnumber Rfar 20 ...` and `-setnumber Rfar 80`. The blockage of a small domain raises both CD and St.
- Refine the wake: `-setnumber hw 0.1`, and the ring: `-setnumber Nc 60 -setnumber Nr 40`.
- Change the Reynolds number on line 24. Below a Reynolds number of roughly 45 to 50 the wake is expected to stay steady, and at Re = 200 the Strouhal number is expected to be higher than at Re = 100. These are approximate statements from memory; no reference values were checked against a source for this page.
- Continue with [Tutorial 6](../T06_naca0012_rans/README.md), a steady turbulent flow over an aerofoil with the same implicit solver.
