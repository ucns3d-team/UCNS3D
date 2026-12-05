# Tutorial 2 — 2D linear advection with Discontinuous Galerkin

| | |
|---|---|
| **Equations** | Linear advection, 2D |
| **Method** | Discontinuous Galerkin (DG), P1, P2 and P3 polynomials (2nd, 3rd and 4th order) |
| **Mesh** | Unstructured triangles, 610 / 2,398 / 9,520 cells (the meshes of Tutorial 1) |
| **Boundaries** | Periodic on all four sides |
| **Run time** | 1 second to 8 minutes per run (2 MPI processes × 5 OpenMP threads); the case provided takes 12 seconds |
| **You will learn** | How to switch UCNS3D from finite volume to DG, how the CFL number works in DG, what DG gains in accuracy and what it costs in run time |

## 1. Goal

This tutorial repeats the test of [Tutorial 1](../T01_linear_advection_fv/README.md) with the Discontinuous Galerkin method. The problem, the meshes and the final time are the same, so the errors and run times can be put side by side with the finite-volume ones. Only three lines of `UCNS3D.DAT` change.

In a finite-volume scheme each cell stores one number per variable (the cell average) and the high-order polynomial is rebuilt at every stage from the neighbouring cells. In DG each cell stores the polynomial itself: 3 coefficients per variable for P1, 6 for P2 and 10 for P3 on a 2D cell. Nothing is reconstructed from neighbours, the scheme is very compact, but there are more unknowns and the stable time step is smaller.

## 2. Files

```text
T02_linear_advection_dg/
  mesh/square_tri.geo              Gmsh script (parameter N = edges per side), same as Tutorial 1
  mesh/square_tri_{16,32,64}.msh   Gmsh meshes (format 2.2)
  mesh/grid_{16,32,64}/GRID.*      the same meshes in UCNS3D native format
  case/                            ready-to-run case: DG P2 on the 32 mesh
  reference/errors_summary.txt     errors and run times of the nine DG runs
  reference/fv_errors_tutorial1.txt   the finite-volume numbers of Tutorial 1 (copy)
  reference/plot_dg_vs_fv.py       draws the two comparison plots and prints the table
  figures/                         pictures used on this page (line plots and mesh also as PDF)
  results/p{1,2,3}_{16,32,64}/     reference output of our runs (part of the download pack, not in the git repository)
```

## 3. Problem description

Identical to Tutorial 1.

**Equation.** ∂u/∂t + a·∇u = 0 with advection velocity a = (1, 1).

**Domain.** The unit square, 0 ≤ x ≤ 1, 0 ≤ y ≤ 1.

**Initial condition** (profile `2`): u(x, y, 0) = sin(2πx) sin(2πy).

**Boundary conditions.** Periodic in x and y (boundary code 5).

**Final time.** t = 1, when the exact solution is again the initial condition. The code writes the error to `errors.dat`.

## 4. Mesh

![mesh](figures/mesh_32.png)

The meshes are the ones of Tutorial 1 (same script, same cell counts). The script is [mesh/square_tri.geo](mesh/square_tri.geo). The two rules for periodic meshes still apply: opposite sides need matching nodes (`Periodic Curve` in the script) and the lower-left corner of the domain must be at the origin.

Generate and convert a mesh (skip this if you use the files provided):

```bash
gmsh -2 square_tri.geo -setnumber N 32 -format msh2 -o square_tri_32.msh
```

```bash
python3 ../../tools/gmsh2ucns3d.py square_tri_32.msh -o grid_32
```

```text
  periodic: 66 node pairs made to coincide exactly
square_tri_32.msh: 2D, 1264 nodes, 2398 cells (2398 triangles)
  extent: x [0, 1]  y [0, 1]
  boundary periodic                 -> code 5 (periodic)  128 faces
```

Use `-setnumber N 16` and `-setnumber N 64` for the other two meshes (610 and 9,520 cells).

## 5. Setting up `UCNS3D.DAT`

Start from the file of Tutorial 1. **Three lines change, nothing else:**

| Line | Tutorial 1 (FV, WENO 4) | This tutorial (DG P2) | What changed |
|---:|---|---|---|
| 5 | `2 0 0` | `2 0 102` | third value: code profile **102 = pure DG** |
| 30 | `3 1 4 7 1` | `1 1 3 7 4` | first value **1** (linear scheme, no limiter); third value = **order = P + 1**; last value **4** (DG modal basis) |
| 36 | `4 1.0 1.0 30 0.000001` | `3 0.45 1.0 30 0.000001` | 3rd-order Runge–Kutta and a **smaller CFL number** |

In detail:

- **Line 5, code profile.** `102` switches the solver to DG in every cell. Profiles `100` and `101` are the hybrid DG–finite-volume method that is used for flows with discontinuities ([Tutorial 4](../T04_kelvin_helmholtz/README.md) shows one such run).
- **Line 30, scheme.** The first value must be `1`: DG does not use the MUSCL or WENO reconstruction on a smooth problem. The third value is the order of accuracy, which is the polynomial degree plus one: `2` for P1, `3` for P2, `4` for P3. The last value selects the polynomial basis and must be `4` for DG. The second value (Riemann solver) and the fourth (limiter) are not used in this case.
- **Line 36, time stepping.** The time step of a DG run is computed as

  Δt = CFL × h / ( |a| × (2P + 1) )

  where h is the cell length scale used by the code and P the polynomial degree. The factor 1/(2P + 1) is applied by the code, so the CFL number you type does not have to shrink in proportion to the order, but it is still lower than in finite volume. The values used here are:

| Scheme | Line 30 | Line 36 | Time steps to t = 1 on the 610 / 2,398 / 9,520 mesh |
|---|---|---|---|
| DG P1, 2nd order | `1 1 2 7 4` | `3 0.9 1.0 30 0.000001` | 605 / 1,151 / 2,198 |
| DG P2, 3rd order | `1 1 3 7 4` | `3 0.45 1.0 30 0.000001` | 2,015 / 3,835 / 7,326 |
| DG P3, 4th order | `1 1 4 7 4` | `3 0.3 1.0 30 0.000001` | 4,231 / 8,052 / 15,384 |

  For comparison, WENO 4 with CFL 1.0 needs 346 steps on the 2,398-cell mesh.

  How these CFL numbers were chosen: on the coarse mesh we ran P1 with CFL 0.3, 0.6, 0.9 and 1.2, P2 with 0.15, 0.45 and 0.6, and P3 with 0.1, 0.3 and 0.4. All of these runs were stable up to t = 1 and the error did not depend on the CFL number to three digits, so the error is dominated by the space discretisation. The table uses three quarters of the largest value tested. We did not search for the actual stability limits; if a run of yours blows up, lower the CFL number.

The other lines are as in Tutorial 1; the ones worth a second look are:

| Line | Value in `case/UCNS3D.DAT` | Meaning |
|---:|---|---|
| 8 | `3 2` | linear advection, initial profile 2 (sine wave) |
| 39 | `1 0 1.0` | periodic boundaries on |
| 48 | `1.0 1000000 81000` | stop at t = 1 |
| 51 | `5 100 20000 50000 0` | output as one `.vtu` file; see the note below |

**Note on line 51.** With the DG code profiles (100, 101, 102) the second value of line 51 is an interval in **simulation time**, not in wall-clock seconds as in the default profile. With `100` and a final time of 1 the code writes the initial and the final solution only. A value of `0.25` would write a file every 0.25 time units.

## 6. Running

1. Go to the case folder and copy (or link) the executable into it:

```bash
cd case
```

```bash
cp /path/to/ucns3d_p .
```

2. Check that `GRID.cel`, `GRID.vrt`, `GRID.bnd` and `UCNS3D.DAT` are present.

3. Run on 2 MPI processes with 5 OpenMP threads each:

```bash
export OMP_NUM_THREADS=5
```

```bash
mpirun -np 2 ./ucns3d_p
```

The run takes about 12 seconds (3,835 time steps).

4. Read the error:

```bash
cat errors.dat
```

```text
     2398    2    1  0.2871520E-04  0.4946376E-05  0.4124775E-03  0.2287827E+02
```

The columns are: number of cells, polynomial degree, scheme id (1 = linear/DG), **L∞ error**, **L2 error**, mean of the solution, CPU time. The L2 error is 4.9e-6; WENO 4 on the same mesh gave 7.5e-5 and WENO 3, which has the same formal order as DG P2, gave 3.0e-3.

5. Open `OUT_3835.vtu` in ParaView and colour by `solution`, or make a picture from the command line:

```bash
python3 ../../tools/ucns3d_post.py contour OUT_3835.vtu --var solution --lines 11 -o solution.png
```

![solution](figures/solution_dgp2_32.png)

The output file holds one value per cell, so the picture looks like a finite-volume one even though the solution inside each cell is a polynomial.

## 7. Order of accuracy and cost: DG against finite volume

Repeat the run for P1, P2 and P3 on the three meshes. For every run:

1. Copy `GRID.*` from `mesh/grid_16`, `mesh/grid_32` or `mesh/grid_64` into the run folder.
2. Set lines 30 and 36 of `UCNS3D.DAT` from the table in section 5.
3. Delete `RESTART.dat` and `errors.dat`, then run.

Our results (L2 error at t = 1, and wall-clock time of the whole run on 2 MPI × 5 OpenMP):

| Scheme | Unknowns per cell | L2 error, 610 cells | L2 error, 2,398 cells | L2 error, 9,520 cells | Measured order (coarse pair / fine pair) | Wall time, 610 / 2,398 / 9,520 cells |
|---|---:|---:|---:|---:|---:|---:|
| DG P1 | 3 | 4.43e-3 | 7.57e-4 | 1.55e-4 | 2.6 / 2.3 | 0.8 s / 1.8 s / 8.6 s |
| DG P2 | 6 | 6.17e-5 | 4.95e-6 | 3.18e-7 | 3.7 / 4.0 | 2.3 s / 12.1 s / 86.6 s |
| DG P3 | 10 | 1.65e-6 | 9.08e-8 | 2.68e-9 | 4.2 / 5.1 | 9.0 s / 61.9 s / 464 s |

The order is log(e₁/e₂) / log(h₁/h₂) with h = 1/√(number of cells), as in Tutorial 1.

Every scheme reaches at least its design order P + 1. The measured orders are in fact higher than P + 1, most visibly for P3 between the two finest meshes (5.1 instead of 4). We report this as measured and did not investigate it further; three meshes are few, and a wider mesh sequence would be needed to say what the asymptotic rate is.

![convergence](figures/convergence_dg_fv.png)

The dashed lines are the finite-volume results of Tutorial 1 on the same meshes. Three things can be read from the plot and the table:

- **On the same mesh, DG is far more accurate than a finite-volume scheme of the same formal order.** On 9,520 cells: DG P1 1.55e-4 against MUSCL 3.43e-3 (22 times smaller); DG P2 3.18e-7 against WENO 3 3.77e-4 (about 1,200 times smaller); DG P3 2.68e-9 against WENO 4 5.36e-6 (about 2,000 times smaller).
- **On the same mesh, DG is much more expensive.** On 9,520 cells DG P2 takes 86.6 s against 5.3 s for WENO 3, and DG P3 takes 464 s against 11.6 s for WENO 4. There are more unknowns per cell, and many more time steps (15,384 for P3 against a few hundred for the finite-volume runs).
- **The fair comparison is error against run time,** shown in the next plot.

![cost](figures/error_vs_walltime.png)

In this plot a scheme is better when its line is lower and further to the left. For an error near 1.5e-6, DG P3 needs the coarsest mesh and 9.0 s (1.65e-6), while WENO 5 needs the finest mesh and 26.2 s (1.50e-6). Around 5e-6 the two methods cost the same: DG P2 on 2,398 cells takes 12.1 s (4.95e-6) and WENO 4 on 9,520 cells takes 11.6 s (5.36e-6). For loose tolerances (errors of 1e-3 and above) the cheap finite-volume schemes are sufficient and nothing is gained from DG. For tight tolerances the DG P3 line is the lowest.

Keep the limits of this comparison in mind. It is one smooth scalar problem on small meshes; the runs shorter than a few seconds include the start-up time of the code; the finite-volume times were measured in Tutorial 1 on the same machine but in a different session; and DG was run with CFL numbers we know to be stable, not with the largest possible ones.

All the numbers are in [reference/errors_summary.txt](reference/errors_summary.txt) (columns: scheme, N, cells, polynomial degree, scheme id, L∞, L2, mean, CPU time, wall time, time integrator, CFL, time steps). To redraw the plots and print the table:

```bash
python3 reference/plot_dg_vs_fv.py figures
```

## 8. Things to try

- Raise the CFL number of the P2 run step by step (0.6 was still stable for us on the coarse mesh) and find where the run blows up.
- Run DG P1 with CFL 0.9 and with 0.3 and compare `errors.dat`: the error should hardly change, which shows that the time-integration error is negligible here.
- Use 4th-order Runge–Kutta (first value of line 36 = `4`) with P3 and see whether the error or the largest stable CFL number changes.
- Build a quadrilateral mesh by adding `Recombine Surface {1};` to the `.geo` file and repeat the P2 runs.
- Go on to [Tutorial 4](../T04_kelvin_helmholtz/README.md), where DG is applied to a flow with density discontinuities.
