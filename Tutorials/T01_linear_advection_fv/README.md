# Tutorial 1 — 2D linear advection: first run, order of accuracy and MUSCL limiters (finite volume)

| | |
|---|---|
| **Equations** | Linear advection, 2D |
| **Method** | Finite volume: MUSCL (2nd order) and WENO (3rd to 5th order) |
| **Mesh** | Unstructured triangles, 610 / 2,398 / 9,520 cells |
| **Boundaries** | Periodic on all four sides |
| **Run time** | 1 to 30 seconds per run (2 MPI processes × 5 OpenMP threads); the limiter study is 84 runs of 1 to 2 seconds |
| **You will learn** | The run workflow, the layout of `UCNS3D.DAT`, periodic meshes in Gmsh, how to measure the order of accuracy, what the MUSCL limiters do to a smooth and to a discontinuous profile |

## 1. Goal

This is the "hello world" of UCNS3D. A smooth profile is carried once across a periodic box, so the exact solution at the end is the initial condition. The code compares the two and writes the error to `errors.dat`. You will repeat the run on three meshes with four schemes and check that each scheme reaches its design order. In the second part (sections 8 and 9) you compare the slope limiters of the MUSCL scheme, evaluated at the face points or at the cell vertices, on the smooth profile and on a discontinuous one.

## 2. Files

```text
T01_linear_advection_fv/
  mesh/square_tri.geo          Gmsh script (parameter N = edges per side)
  mesh/square_tri_{16,32,64}.msh   Gmsh meshes (format 2.2)
  mesh/grid_{16,32,64}/GRID.*  the same meshes in UCNS3D native format
  case/                        ready-to-run case: WENO4 on the 32 mesh
  reference/                   errors of all runs and the plotting scripts (errors_summary.txt, limiter_study.txt,
                               plot_convergence.py, plot_limiters.py)
  figures/                     pictures used on this page
  results/weno4_32/            reference output of our run of case/ (part of the download pack, not in the git repository)
  results/limiters/            limiter study: UCNS3D.DAT, history and final solution of the 28 runs shown in the
                               figures of sections 8 and 9 (download pack)
```

## 3. Problem description

**Equation.** ∂u/∂t + a·∇u = 0 with advection velocity a = (1, 1), which is fixed by the default code profile.

**Domain.** The unit square, 0 ≤ x ≤ 1, 0 ≤ y ≤ 1.

**Initial condition** (profile `2`): u(x, y, 0) = sin(2πx) sin(2πy).

**Boundary conditions.** Periodic in x and y (boundary code 5).

**Final time.** t = 1. The profile has moved by one box length in each direction and is back where it started.

## 4. Mesh

![mesh](figures/mesh_32.png)

The Gmsh script is [mesh/square_tri.geo](mesh/square_tri.geo). Two points matter for UCNS3D:

- **Periodic sides must have matching nodes.** The `Periodic Curve` lines make Gmsh copy the node distribution of the left side to the right side, and of the bottom to the top.
- **The boundary type comes from the name of the physical group.** Here all four sides are in one group called `periodic`.

A periodic domain must also have its lower-left corner at the origin; UCNS3D pairs the periodic faces by their coordinates.

Generate the three meshes and convert them to the native format (skip this if you use the files provided):

```bash
gmsh -2 square_tri.geo -setnumber N 32 -format msh2 -o square_tri_32.msh
```

```bash
python3 ../../tools/gmsh2ucns3d.py square_tri_32.msh -o grid_32
```

The converter prints the cell count, the domain extent and the boundary codes it assigned:

```text
  periodic: 66 node pairs made to coincide exactly
square_tri_32.msh: 2D, 1264 nodes, 2398 cells (2398 triangles)
  extent: x [0, 1]  y [0, 1]
  boundary periodic                 -> code 5 (periodic)  128 faces
```

## 5. Setting up `UCNS3D.DAT`

`UCNS3D.DAT` is read **by line number**. Change values, never add or delete lines. The lines that matter for this case are:

| Line | Value in `case/UCNS3D.DAT` | Meaning |
|---:|---|---|
| 5 | `2 0 0` | 2D, no statistics, default code profile |
| 8 | `3 2` | linear advection, initial profile 2 (sine wave) |
| 30 | `3 1 4 7 1` | WENO, HLLC (unused here), **order 4**, limiter 7, generic polynomials |
| 33 | `1 0 0 1000` | conserved variables, default stencils, central-stencil weight 1000 |
| 36 | `4 1.0 1.0 30 0.000001` | 4th-order Runge–Kutta, CFL 1.0 |
| 39 | `1 0 1.0` | **periodic boundaries on**, mesh scale 1 |
| 48 | `1.0 1000000 81000` | stop at t = 1 |
| 51 | `5 100 20000 50000 0` | output as one `.vtu` file (ParaView) |

The first two entries of line 30 select the scheme:

| Scheme | Line 30 |
|---|---|
| MUSCL, 2nd order | `2 1 2 7 1` |
| WENO, 3rd order | `3 1 3 7 1` |
| WENO, 4th order | `3 1 4 7 1` |
| WENO, 5th order | `3 1 5 7 1` |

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

The run takes about 2 seconds. The code partitions the mesh itself, so the same files work on any number of processes.

4. Look at what was written:

| File | Content |
|---|---|
| `history.txt` | set-up log, then one line per iteration (iteration, time step, time) |
| `OUT_0.vtu`, `OUT_346.vtu` | solution at the start and at the end (the number is the iteration) |
| `errors.dat` | error against the exact solution |
| `RESTART.dat` | checkpoint; **delete it before starting a fresh run**, otherwise the code restarts from it |

5. Read the error:

```bash
cat errors.dat
```

```text
     2398    3    3  0.1938492E-03  0.7504031E-04  0.4126033E-03  0.2766346E+01
```

The columns are: number of cells, polynomial degree (order − 1), scheme id, **L∞ error**, **L2 error**, mean of the solution, CPU time.

6. Open `OUT_346.vtu` in ParaView and colour by `solution`, or make a picture from the command line:

```bash
python3 ../../tools/ucns3d_post.py contour OUT_346.vtu --var solution --lines 11 -o solution.png
```

![solution](figures/solution_weno4_32.png)

## 7. Order-of-accuracy study

Repeat the run on the three meshes for each scheme. For every run:

1. Copy `GRID.*` from `mesh/grid_16`, `mesh/grid_32` or `mesh/grid_64` into the run folder.
2. Edit line 30 of `UCNS3D.DAT`.
3. Delete `RESTART.dat` and `errors.dat`, then run.

The L2 errors obtained with the files of this tutorial are:

| Scheme | 610 cells | 2,398 cells | 9,520 cells | Measured order (two finest) |
|---|---:|---:|---:|---:|
| MUSCL 2 | 5.05e-2 | 1.29e-2 | 3.43e-3 | 1.9 |
| WENO 3 | 2.22e-2 | 2.98e-3 | 3.77e-4 | 3.0 |
| WENO 4 | 1.14e-3 | 7.50e-5 | 5.36e-6 | 3.8 |
| WENO 5 | 1.34e-3 | 4.57e-5 | 1.50e-6 | 4.9 |

The order is log(e₁/e₂) / log(h₁/h₂), where h = 1/√(number of cells). The longest run (WENO 5 on the fine mesh) takes about 26 seconds.

![convergence](figures/convergence.png)

All the numbers are in [reference/errors_summary.txt](reference/errors_summary.txt); `reference/plot_convergence.py` draws the plot.

## 8. MUSCL limiters on the smooth profile

The MUSCL scheme (first value of line 30 = `2`) builds a polynomial in each cell and multiplies its non-constant part by a factor ψ between 0 and 1, the *limiter*. The limiter compares the reconstructed values at a set of test points of the cell with the smallest and largest cell averages among the cell and its direct (face) neighbours. Two things are chosen with the fourth value of line 30:

**The limiter function** (as coded in `slope_limiters`, `src/reconstruct_p.f90`):

| Id | Function |
|---:|---|
| `1` | Barth–Jespersen: ψ = min(1, r), where r is the ratio of the allowed to the reconstructed deviation from the cell average |
| `2` | Michalak–Ollivier-Gooch: a smooth cubic in r that reaches 1 at r = 1.5, blended to ψ = 1 where the solution varies little across the neighbours |
| `7` | Venkatakrishnan: a smooth rational function of r with the threshold ε² = (0.5 h)³, h being the shortest edge of the cell |

Ids `3` to `6` and `8` to `11` select further variants; they are not covered here.

**The test points.**

| Id | Test points |
|---|---|
| `1` to `11` | the quadrature points of the cell faces, which are the points where the fluxes are computed ("face points" below) |
| `21` to `31` | the same function as id − 20, tested at the **vertices** of the cell |

The polynomial degree is set by the order (third value of line 30): order 2 is a linear and order 3 a quadratic reconstruction. So `2 1 3 27 1` is MUSCL, 3rd order, Venkatakrishnan tested at the vertices. For comparison, the scheme without a limiter is the linear scheme (first value `1`).

Run the sine wave of sections 3 to 7 with each combination on the three meshes. Only line 30 changes; lines 8, 33, 36 and 48 stay as in `case/UCNS3D.DAT`. Each run takes 1 to 2 seconds.

L2 error on the sine wave and maximum of the solution at t = 1 (exact maximum of the cell averages: 0.999 on the fine mesh):

| Order | Limiter | Tested at | Line 30 | 610 cells | 2,398 cells | 9,520 cells | Order (two finest) | Max. u, fine mesh |
|---:|---|---|---|---:|---:|---:|---:|---:|
| 2 | none (linear scheme) | – | `1 1 2 1 1` | 2.45e-02 | 5.39e-03 | 1.66e-03 | 1.7 | 0.995 |
| 2 | Barth–Jespersen | face points | `2 1 2 1 1` | 3.49e-02 | 7.47e-03 | 1.98e-03 | 1.9 | 0.983 |
| 2 | Michalak–Ollivier-Gooch | face points | `2 1 2 2 1` | 3.85e-02 | 8.43e-03 | 2.17e-03 | 2.0 | 0.981 |
| 2 | Venkatakrishnan | face points | `2 1 2 7 1` | 5.05e-02 | 1.29e-02 | 3.43e-03 | 1.9 | 0.973 |
| 2 | Barth–Jespersen | vertices | `2 1 2 21 1` | 1.50e-01 | 8.15e-02 | 4.64e-02 | 0.8 | 0.911 |
| 2 | Michalak–Ollivier-Gooch | vertices | `2 1 2 22 1` | 1.73e-01 | 9.49e-02 | 5.15e-02 | 0.9 | 0.899 |
| 2 | Venkatakrishnan | vertices | `2 1 2 27 1` | 1.95e-01 | 1.09e-01 | 5.87e-02 | 0.9 | 0.886 |
| 3 | none (linear scheme) | – | `1 1 3 1 1` | 2.23e-02 | 2.99e-03 | 3.79e-04 | 3.0 | 0.999 |
| 3 | Barth–Jespersen | face points | `2 1 3 1 1` | 7.33e-02 | 3.38e-02 | 2.10e-02 | 0.7 | 0.966 |
| 3 | Michalak–Ollivier-Gooch | face points | `2 1 3 2 1` | 1.06e-01 | 5.38e-02 | 2.96e-02 | 0.9 | 0.944 |
| 3 | Venkatakrishnan | face points | `2 1 3 7 1` | 1.44e-01 | 7.65e-02 | 4.04e-02 | 0.9 | 0.922 |
| 3 | Barth–Jespersen | vertices | `2 1 3 21 1` | 1.43e-01 | 8.04e-02 | 4.63e-02 | 0.8 | 0.914 |
| 3 | Michalak–Ollivier-Gooch | vertices | `2 1 3 22 1` | 1.68e-01 | 9.42e-02 | 5.15e-02 | 0.9 | 0.902 |
| 3 | Venkatakrishnan | vertices | `2 1 3 27 1` | 1.91e-01 | 1.08e-01 | 5.86e-02 | 0.9 | 0.889 |

![limiters sine](figures/limiters_sine_convergence.png)

The solution along the line y = 0.5 on the medium mesh (one value per cell):

![limiters sine cut](figures/limiters_sine_cut.png)

What the numbers show:

- **Order 2, face points.** The three limiters keep second-order convergence. They cost accuracy at the crests of the wave, which they clip: on the fine mesh the error is 1.2 (Barth–Jespersen), 1.3 (Michalak–Ollivier-Gooch) and 2.1 times (Venkatakrishnan) that of the scheme without a limiter. The row "Venkatakrishnan, face points" is the MUSCL row of section 7.
- **Order 2, vertices.** The error is 15 to 35 times that of the scheme without a limiter on the medium and fine meshes, and it falls only at first order. The amplitude of the wave drops to 0.91 or less after one period on the fine mesh.
- **Order 3.** Without a limiter the scheme is third-order accurate. With any of the limiters, at the face points or at the vertices, the convergence is first order and the errors on the fine mesh are 55 to 155 times those of the unlimited scheme. Limited MUSCL at order 3 is less accurate here than limited MUSCL at order 2 with face points.
- The ranking of the three functions is the same everywhere: Barth–Jespersen is the least dissipative, Venkatakrishnan the most.

Why the vertex test is so dissipative on this mesh: the bounds are still the cell averages of the face neighbours only. In a triangle the vertices are twice as far from the centroid as the face midpoints, and they lie in the directions *away* from the three face neighbours. For an equilateral triangle and a solution that is exactly linear, the reconstructed value at a vertex can exceed the largest neighbour average by a factor of two, so the limiter halves a slope that needed no limiting. This is a geometric argument that we did not verify cell by cell; it is consistent with the first-order convergence measured. Bounds taken from all cells that share a vertex would remove the effect, but the current code has no input switch for them (`extended_bounds` is fixed to 0 in `src/parameters.f90`), and we did not test them. On quadrilateral meshes the vertices lie between the directions of the face neighbours and the argument does not apply; [Tutorial 8](../T08_turbulent_swbli/README.md) uses limiter `27` on quadrilaterals. We did not repeat this study on quadrilaterals.

We did not investigate why the limited 3rd-order scheme loses its order with the face points as well. For smooth flow at 3rd order and above use the WENO family (section 7).

All numbers are in [reference/limiter_study.txt](reference/limiter_study.txt). The L1, L2 and L∞ errors in that file are computed from the output files, by comparing the last solution file of a run with its first one:

```bash
python3 ../reference/plot_limiters.py errors OUT_0.vtu OUT_346.vtu
```

The output is: number of cells, L1, L2 and L∞ error, minimum and maximum of the solution. For the sine wave the L2 and L∞ values are the same as those in `errors.dat`.

## 9. MUSCL limiters on a discontinuous profile

**Initial condition** (profile `1`): u = 1 inside the square 0.25 ≤ x, y ≤ 0.75 and u = 0 outside. Everything else is as before; the square is carried once across the periodic box and must return unchanged at t = 1. One line of `UCNS3D.DAT` changes with respect to the sine-wave case:

| Line | Value | Meaning |
|---:|---|---|
| 8 | `3 1` | linear advection, initial profile 1 (square) |

For profile 1 the file `errors.dat` has a different layout (number of cells, time, scheme id, L∞ error, mean of the solution) and contains no L2 error. Use the script of section 8 to get the errors and the extrema.

The exact solution has the values 0 and 1 only, so any value below 0 or above 1 is an over- or undershoot created by the scheme. The error is measured in the L1 norm, which is the usual choice for discontinuous solutions.

| Order | Limiter | Tested at | Line 30 | L1, 610 cells | L1, 2,398 cells | L1, 9,520 cells | Order (two finest) | min u / (max u − 1), fine mesh |
|---:|---|---|---|---:|---:|---:|---:|---:|
| 2 | none (linear scheme) | – | `1 1 2 1 1` | 1.11e-01 | 6.93e-02 | 4.22e-02 | 0.7 | -9.1e-02 / +1.2e-01 |
| 2 | Barth–Jespersen | face points | `2 1 2 1 1` | 1.00e-01 | 6.00e-02 | 3.58e-02 | 0.7 | -3.9e-22 / -7.9e-08 |
| 2 | Michalak–Ollivier-Gooch | face points | `2 1 2 2 1` | 1.03e-01 | 6.16e-02 | 3.68e-02 | 0.7 | -9.1e-04 / +7.8e-04 |
| 2 | Venkatakrishnan | face points | `2 1 2 7 1` | 1.09e-01 | 6.68e-02 | 4.09e-02 | 0.7 | -4.9e-04 / +5.2e-04 |
| 2 | Barth–Jespersen | vertices | `2 1 2 21 1` | 1.54e-01 | 1.08e-01 | 7.48e-02 | 0.5 | +1.0e-11 / -3.6e-05 |
| 2 | Michalak–Ollivier-Gooch | vertices | `2 1 2 22 1` | 1.63e-01 | 1.15e-01 | 8.04e-02 | 0.5 | -7.9e-05 / +4.3e-05 |
| 2 | Venkatakrishnan | vertices | `2 1 2 27 1` | 1.72e-01 | 1.23e-01 | 8.62e-02 | 0.5 | -3.8e-05 / -2.9e-05 |
| 3 | none (linear scheme) | – | `1 1 3 1 1` | 9.15e-02 | 6.06e-02 | 3.58e-02 | 0.8 | -6.4e-02 / +1.1e-01 |
| 3 | Barth–Jespersen | face points | `2 1 3 1 1` | 9.26e-02 | 6.59e-02 | 4.40e-02 | 0.6 | +9.7e-24 / -7.9e-08 |
| 3 | Michalak–Ollivier-Gooch | face points | `2 1 3 2 1` | 1.08e-01 | 7.78e-02 | 5.30e-02 | 0.6 | -3.1e-04 / +2.3e-04 |
| 3 | Venkatakrishnan | face points | `2 1 3 7 1` | 1.25e-01 | 9.18e-02 | 6.45e-02 | 0.5 | -1.5e-04 / +1.9e-04 |
| 3 | Barth–Jespersen | vertices | `2 1 3 21 1` | 1.24e-01 | 9.05e-02 | 6.24e-02 | 0.5 | -4.8e-05 / +7.2e-05 |
| 3 | Michalak–Ollivier-Gooch | vertices | `2 1 3 22 1` | 1.36e-01 | 1.01e-01 | 7.13e-02 | 0.5 | -1.3e-04 / +1.6e-04 |
| 3 | Venkatakrishnan | vertices | `2 1 3 27 1` | 1.46e-01 | 1.09e-01 | 7.79e-02 | 0.5 | -9.3e-05 / +9.5e-05 |

The solution at t = 1 on the fine mesh with the 2nd-order schemes:

![limiters square fields](figures/limiters_square_fields.png)

and along the line y = 0.5 for all cases:

![limiters square cut](figures/limiters_square_cut.png)

![limiters square convergence](figures/limiters_square_convergence.png)

What the numbers show:

- **Without a limiter** the solution overshoots by 11 to 12 % and undershoots by 6 to 9 % on the fine mesh, and the oscillations do not get smaller when the mesh is refined (they get narrower).
- **Barth–Jespersen at the face points** keeps the solution inside 0 to 1 to round-off, at order 2 and at order 3. It is also the most accurate scheme of the table at order 2: its L1 error is 15 % below that of the scheme without a limiter.
- **The smooth limiters at the face points** (Michalak–Ollivier-Gooch and Venkatakrishnan) leave over- and undershoots below 0.1 % on the fine mesh. They are not strictly bounded, by construction.
- **At the vertices** the remaining over- and undershoots are smaller still (below 0.02 % on the fine mesh), but the price is a much wider front: the L1 error is about twice that of the face-point version at order 2, and 1.2 to 1.4 times at order 3. The second picture shows the square smeared over about twice as many cells. This is the same over-limiting as in section 8.
- **Order 3 brings no gain here**: with a limiter, every 3rd-order run has a larger L1 error than the same limiter at 2nd order with face points.
- The convergence rate in L1 is 0.5 to 0.8 for all schemes, as expected for a discontinuity (the error is proportional to the width of the smeared front).

Summary for this code version, triangular meshes and compact bounds: for MUSCL use order 2 with the limiter tested at the face points; Barth–Jespersen (`1`) is the least dissipative and strictly bounded, Venkatakrishnan (`7`) is somewhat more dissipative but smooth, which helps the convergence of steady computations (Tutorials 5, 6 and 9 use it). These are results for scalar linear advection with 4th-order Runge–Kutta at CFL 1.0 on one family of meshes; we did not test other time schemes, CFL numbers, mesh types or the Euler equations.

To redraw the figures of sections 8 and 9 from a folder of runs (one sub-folder per run, named as explained at the top of the script):

```bash
python3 plot_limiters.py figures ../results/limiters ../figures
```

## 10. Things to try

- Set the scheme to linear (first entry of line 30 = `1`) and compare the error with WENO at the same order. On a smooth problem the two should be close.
- Change `wenocentralweight` (line 33, last value) from 1000 to 10 and see how the error of WENO 4 changes.
- Build a quadrilateral mesh by adding `Recombine Surface {1};` to the `.geo` file and repeat the study.
- Repeat the limiter study of sections 8 and 9 on a quadrilateral mesh and check whether the vertex-tested limiters still lose accuracy.
- Run the square profile with WENO 3 and CWENOZ 3 (line 33 = `1 5 1 1e4`, see [Tutorial 4](../T04_kelvin_helmholtz/README.md)) and compare the front width and the overshoots with the limited MUSCL results.
- Continue with [Tutorial 2](../T02_linear_advection_dg/README.md), which solves the same problem with the Discontinuous Galerkin method.
