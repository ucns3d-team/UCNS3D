# Tutorial 4 — 2D Kelvin–Helmholtz instability (Euler)

| | |
|---|---|
| **Equations** | Euler (inviscid, compressible), 2D |
| **Method** | Finite volume: MUSCL (2nd order), CWENOZ (3rd and 5th order); one hybrid DG–finite-volume run (DG P2 with WENO 3 in troubled cells) |
| **Mesh** | Unstructured triangles, 14,798 cells (finite volume) and 3,710 cells (hybrid DG) |
| **Boundaries** | Periodic on all four sides |
| **Run time** | Main run (CWENOZ 5) 5 minutes; MUSCL 31 seconds; CWENOZ 3 about 1.5 minutes; hybrid DG 11 minutes (2 MPI processes × 5 OpenMP threads) |
| **You will learn** | Setting up an Euler case with a built-in initial condition, the effect of the order of accuracy on an unstable shear layer, how to select the CWENOZ scheme, which reconstruction variables to use, how to switch on the hybrid DG–FV method and its troubled-cell indicator |

## 1. Goal

Two streams of different density slide past each other. The interface between them is unstable: a small perturbation grows and rolls the interface up into vortices. The flow is inviscid, so nothing sets a smallest scale except the numerical scheme. This makes the case a good visual test of the numerical dissipation: the same mesh gives different pictures with different schemes.

You will run the case with three finite-volume schemes on one mesh, and then once with the hybrid DG–finite-volume method.

There is no exact or converged reference solution for this set-up (the initial interface is a sharp jump, and the fine-scale structure depends on the scheme and the mesh at any resolution). The comparison in this tutorial is therefore qualitative, supported by a few integral numbers.

## 2. Files

```text
T04_kelvin_helmholtz/
  mesh/khi_tri.geo               Gmsh script (parameter N = edges per side)
  mesh/khi_tri_{40,80}.msh       Gmsh meshes (format 2.2)
  mesh/grid_{40,80}/GRID.*       the same meshes in UCNS3D native format
  case/                          ready-to-run main case: CWENOZ 5 on the 80 mesh
  case_dg_hybrid/                ready-to-run hybrid DG P2 - WENO 3 case on the 40 mesh (with INDICATOR.DAT)
  reference/density_stats.txt    time, min/max density, mass and vertical kinetic energy of the output files
  reference/troubled_dg_hybrid.dat   history of the percentage of troubled cells (hybrid run)
  reference/plot_khi.py          density pictures and the numbers in density_stats.txt
  reference/plot_troubled.py     plot of the troubled-cell history
  figures/                       pictures used on this page (line plots and mesh also as PDF)
  results/                       reference output of our runs: muscl2, cwenoz3, cwenoz5, dg_hybrid, and the
                                 runs discussed in the notes: cwenoz3_characteristic, cwenoz5_characteristic,
                                 weno5 and dg_pure_failed (part of the download pack, not in the git repository)
```

## 3. Problem description

**Equations.** The 2D Euler equations for a perfect gas with γ = 1.4 (line 24 of `UCNS3D.DAT`).

**Domain.** The unit square, 0 ≤ x ≤ 1, 0 ≤ y ≤ 1.

**Initial condition** (profile `95`, coded in `initialise_euler2d` in `src/profile.f90`):

| | Middle band, 0.25 ≤ y ≤ 0.75 | Outside, y < 0.25 or y > 0.75 |
|---|---|---|
| Density ρ | 2 | 1 |
| Velocity u | −0.5 | +0.5 |
| Velocity v | 0.01 sin(2π(x − 0.5)) | 0.01 sin(2π(x − 0.5)) |
| Pressure p | 2.5 | 2.5 |

The heavy band moves to the left, the light fluid above and below it moves to the right. The two interfaces at y = 0.25 and y = 0.75 are sharp jumps in density and in u (they are not smoothed). The perturbation is a single sine wave of the vertical velocity with amplitude 0.01, the same at every height. The speed of sound is 1.87 in the light fluid and 1.32 in the heavy fluid, so the velocity difference of 1 is subsonic.

These values are set inside the code. The free-stream values on line 18 of `UCNS3D.DAT` are not used by this profile; only γ is taken from the file.

**Boundary conditions.** Periodic in x and y (boundary code 5).

**Final time.** t = 2.

## 4. Mesh

![mesh](figures/mesh_80.png)

The script [mesh/khi_tri.geo](mesh/khi_tri.geo) is the periodic square of Tutorial 1 with 80 edges per side, which gives 14,798 triangles (the picture shows the lower-left quarter). The interfaces at y = 0.25 and y = 0.75 are not aligned with mesh lines, as would be the case in a real application.

```bash
gmsh -2 khi_tri.geo -setnumber N 80 -format msh2 -o khi_tri_80.msh
```

```bash
python3 ../../tools/gmsh2ucns3d.py khi_tri_80.msh -o grid_80
```

```text
  periodic: 162 node pairs made to coincide exactly
khi_tri_80.msh: 2D, 7560 nodes, 14798 cells (14798 triangles)
  extent: x [0, 1]  y [0, 1]
  boundary periodic                 -> code 5 (periodic)  320 faces
```

The hybrid DG run of section 8 uses the same script with `-setnumber N 40` (3,710 triangles).

## 5. Setting up `UCNS3D.DAT`

The lines that matter in `case/UCNS3D.DAT`:

| Line | Value | Meaning |
|---:|---|---|
| 5 | `2 0 0` | 2D, no statistics, default code profile |
| 8 | `2 95` | **Euler equations, initial profile 95** (Kelvin–Helmholtz) |
| 18 | `1.0 0.0 0.0 0.0 2.5` | free-stream density, velocities and pressure; not used by profile 95 |
| 24 | `1.4 0.72 1000 1.0` | γ = 1.4 (the other values are for viscous flow) |
| 30 | `3 1 5 7 1` | **WENO family**, HLLC Riemann solver, **order 5**, limiter 7 (used by MUSCL only), generic polynomials |
| 33 | `1 5 1 1e4` | reconstruction in **conserved variables**, stencil option **5 = CWENO**, **WENO-Z weights on**, central-stencil weight 10⁴ |
| 36 | `4 1.2 1.0 30 0.000001` | 4th-order Runge–Kutta, CFL 1.2 |
| 39 | `1 0 1.0` | periodic boundaries on |
| 48 | `2.0 1000000 81000` | stop at t = 2 |
| 51 | `5 60 20000 50000 0` | `.vtu` output; with the default profile the second value is in **wall-clock seconds**: a file every 60 s of run time, plus the first and the last |

For the comparison of schemes only line 30 changes:

| Scheme | Line 30 |
|---|---|
| MUSCL, 2nd order | `2 1 2 7 1` |
| CWENOZ, 3rd order | `3 1 3 7 1` |
| CWENOZ, 5th order | `3 1 5 7 1` |

**Line 33 selects the member of the WENO family.** Its four values are:

| Value | Here | Meaning |
|---|---|---|
| 1st | `1` | variables in which the reconstruction is done: `1` conserved, `2` characteristic, `3` primitive |
| 2nd | `5` | stencil option: `0` is the classical WENO with a central stencil and directional stencils of the same order; `5` is **CWENO**, a high-order central stencil combined with compact low-order directional stencils |
| 3rd | `1` | `1` switches on the **WENO-Z** form of the non-linear weights (`0` = classical weights). With stencil option 5 this gives the CWENOZ scheme |
| 4th | `1e4` | linear weight of the central stencil |

MUSCL ignores the last three values, so the same line 33 can stay in the file for the MUSCL run.

**Note on the first value (reconstruction variables).** We use `1` (conserved) here for two reasons. First, MUSCL accepts only `1` or `3`; with `2` the code stops at start-up with the message `MUSCL reconstruction variable must be 1(conserved) or 3(primitive)`. Second, for this shock-free case the characteristic option (`2 5 1 1e4`) costs more than twice as much and brings no clear gain; the comparison is in section 7.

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

The CWENOZ 5 run takes about 5 minutes (299 s, 3,751 time steps). Follow the progress in `history.txt`, which gets a line every 10 steps:

```bash
tail -n 2 history.txt
```

3. The solution files are `OUT_0.vtu` (initial condition), one file for every 60 seconds of run time, and `OUT_3751.vtu` at t = 2. The number in the name is the time step, so the intermediate file names depend on the speed of your machine. Each file stores its simulation time; list it together with the variables with

```bash
python3 ../../tools/ucns3d_post.py info OUT_3751.vtu
```

```text
OUT_3751.vtu: 7560 points, 14798 cells, time 2.0
  density                  (14798,)       min  0.899657  max  2.14059
  ...
```

The variables are `density`, `u`, `v`, `pressure`, and two flags (`q`, `reduce_flag`). `reduce_flag` is non-zero in cells where the code rejected the high-order reconstruction and fell back to first order for that step; it is zero everywhere at t = 2 in this run.

4. Open the files in ParaView and colour by `density`, or use the script of this tutorial, which draws several files side by side (`%t` in a label is replaced by the time of the file):

```bash
python3 ../reference/plot_khi.py panels -o evolution.png --ncol 2 "t = %t" OUT_0.vtu "t = %t" OUT_3751.vtu
```

Our run, at four of its output times:

![evolution](figures/khi_cwenoz5_evolution.png)

The sine perturbation tips the two interfaces, and each of them rolls up. Besides the single long wave that was seeded, shorter waves appear along the interfaces. They are triggered by the mesh: a sharp jump that cuts through triangles is a small perturbation at the scale of the cells, and in an inviscid flow the short waves grow fastest.

5. `errors.dat` is also written, because the domain is periodic. For this case it has no meaning as an error (it compares the final solution with the initial condition). Ignore it.

To start again from t = 0, delete `RESTART.dat` first.

## 7. Effect of the order of accuracy

Repeat the run with the other two versions of line 30 (delete `RESTART.dat` and the old `OUT_*.vtu` files before each run). Same mesh, same CFL number, same final time:

![orders](figures/khi_orders.png)

| Scheme | Time steps | Wall time | Min / max density at t = 2 | Vertical kinetic energy at t = 2 |
|---|---:|---:|---:|---:|
| MUSCL 2 | 3,752 | 31 s | 0.917 / 2.181 | 3.40e-2 |
| CWENOZ 3 | 3,766 | 86 s | 0.963 / 2.134 | 2.42e-2 |
| CWENOZ 5 | 3,751 | 299 s | 0.900 / 2.141 | 3.10e-2 |

The vertical kinetic energy is the integral of ρv²/2 over the domain; it starts at 3.75e-5 and measures how far the instability has developed. The numbers come from

```bash
python3 ../reference/plot_khi.py stats OUT_3751.vtu
```

and are collected in [reference/density_stats.txt](reference/density_stats.txt).

What the pictures and the numbers show:

- All three schemes give the same large-scale picture: one large roll-up per interface, at about the same place.
- The small-scale structure is richest with CWENOZ 5: thin filaments of heavy fluid are wound into the vortices and stay separate, and more of the short waves along the upper interface have grown into separate vortices. CWENOZ 3 on the same mesh smears these filaments into broad bands of intermediate density and has the lowest vertical kinetic energy of the three.
- MUSCL with the Venkatakrishnan limiter is not simply "the most diffusive of the three" here. It keeps the main interfaces fairly sharp, and its vertical kinetic energy is the highest of the three. What it loses is the fine detail inside the vortices, which is smooth.
- The cost rises with the order: on this mesh CWENOZ 3 costs 2.8 times MUSCL, and CWENOZ 5 costs 3.5 times CWENOZ 3. The number of time steps is almost the same, so this is the cost per step of the larger stencils.
- The density leaves its initial range of 1 to 2 in all runs (down to 0.90 and up to 2.14 for CWENOZ 5). Part of this is physical: the pressure is no longer uniform once the vortices form, so the density changes even without mixing. We did not separate this from numerical over- and undershoots.
- Mass is conserved: the integral of the density over the domain changes only in the 7th digit between t = 0 and t = 2 (1.5002293 to 1.5002286 for CWENOZ 5, with the values read from the single-file output).
- In none of the three runs is a cell flagged by `reduce_flag` at t = 2.

Do not read the table as a convergence study. In an inviscid Kelvin–Helmholtz flow that starts from a sharp interface, a less dissipative scheme resolves more small structures and there is no limit solution to approach; two correct schemes give two different pictures.

**Note: characteristic variables.** Reconstruction in characteristic variables (line 33 = `2 5 1 1e4`) is the usual recommendation for flows with shocks: the polynomials are projected onto the wave families of the flux normal to each face before the non-linear weights are computed, and projected back afterwards. Repeat the two CWENOZ runs with this setting:

![char](figures/khi_cwenoz_char_vs_cons.png)

| Scheme | Line 33 | Time steps | Wall time | Min / max density at t = 2 | Cells with `reduce_flag` at t = 2 | Vertical kinetic energy at t = 2 |
|---|---|---:|---:|---:|---:|---:|
| CWENOZ 3, conserved | `1 5 1 1e4` | 3,766 | 86 s | 0.963 / 2.134 | 0 | 2.42e-2 |
| CWENOZ 3, characteristic | `2 5 1 1e4` | 3,754 | 194 s | 0.959 / 2.145 | 0 | 3.01e-2 |
| CWENOZ 5, conserved | `1 5 1 1e4` | 3,751 | 299 s | 0.900 / 2.141 | 0 | 3.10e-2 |
| CWENOZ 5, characteristic | `2 5 1 1e4` | 3,779 | 662 s | 0.887 / 2.148 | 0 | 2.87e-2 |

What this shows:

- Both choices give clean solutions: no cell is flagged at t = 2, the density range is almost the same, and mass is conserved equally well.
- The large-scale picture is the same. The small scales differ, as they do between any two schemes for this flow: at 3rd order the characteristic run has a higher vertical kinetic energy (3.01e-2 against 2.42e-2); at 5th order the two are close (2.87e-2 against 3.10e-2).
- The characteristic reconstruction costs 2.2 times the conserved one on this mesh, because the projection is done separately for every face of every cell.
- This flow has no shocks, so it does not show the main benefit of characteristic variables, which is fewer oscillations at strong shocks. For this tutorial conserved variables are the economical choice; [Tutorial 3](../T03_double_mach_reflection/README.md) is the place to compare the two on a shock problem.

**Code version needed for characteristic variables.** The characteristic-variable results above need a UCNS3D version that includes the December 2026 correction to the characteristic reconstruction (`src/reconstruct_p.f90`). With earlier versions of the rewritten code most cells fall back to MUSCL, and this case shows patches of cell-to-cell noise and flagged cells. Conserved variables (`1 ...`) are not affected.

**Note: classical WENO against CWENOZ.** The first version of this tutorial used the classical WENO scheme (line 33 = `1 0 0 1000`). At 5th order on the same mesh:

![weno vs cwenoz](figures/khi_weno_vs_cwenoz.png)

| Scheme | Line 33 | Time steps | Wall time | Min / max density at t = 2 | Vertical kinetic energy at t = 2 |
|---|---|---:|---:|---:|---:|
| WENO 5 | `1 0 0 1000` | 3,792 | 606 s | 0.858 / 2.228 | 3.52e-2 |
| CWENOZ 5 | `1 5 1 1e4` | 3,751 | 299 s | 0.900 / 2.141 | 3.10e-2 |

CWENOZ 5 takes half the time, because its directional stencils are small, and stays closer to the initial density range. The two pictures differ in the small scales, as expected for this flow; neither is "the" solution. The two runs differ in three settings at once (stencil type, weight formula and central weight), so the comparison does not say which of the three is responsible for which difference.

## 8. The same problem with Discontinuous Galerkin (hybrid DG–FV)

[Tutorial 2](../T02_linear_advection_dg/README.md) used pure DG (code profile 102) on a smooth problem. This flow has density jumps, and pure DG without a limiter does not survive them: with DG P2, 3rd-order Runge–Kutta and CFL 0.3 on the 3,710-cell mesh, our pure DG run produced NaN at t ≈ 0.09 (after 1,586 time steps; output in `results/dg_pure_failed`).

UCNS3D handles this with the **hybrid DG–FV method** (code profiles 100 and 101). At every stage a *troubled-cell indicator* inspects the DG solution of each cell. In cells that are flagged, the DG polynomial is replaced for that stage by the finite-volume reconstruction selected on line 30 (here WENO); all other cells stay pure DG.

The files are in `case_dg_hybrid/`. Compared with `case/UCNS3D.DAT`, five lines change and one file is added:

| Line | Finite volume (`case/`) | Hybrid DG–FV (`case_dg_hybrid/`) | What changed |
|---:|---|---|---|
| 5 | `2 0 0` | `2 0 100` | code profile **100 = hybrid DG–FV** |
| 30 | `3 1 5 7 1` | `3 1 3 7 4` | first value stays **3**: WENO is the scheme used in troubled cells; order **3** = DG P2 (and WENO 3); last value **4** = DG basis |
| 33 | `1 5 1 1e4` | `1 0 0 1000` | the troubled cells use the classical WENO 3 scheme; this run was not repeated with CWENOZ |
| 36 | `4 1.2 1.0 30 0.000001` | `3 0.3 1.0 30 0.000001` | 3rd-order Runge–Kutta, **CFL 0.3** |
| 51 | `5 100 20000 50000 0` | `5 0.5 20000 50000 0` | with the DG profiles the second value is in **simulation time**: a file every 0.5 time units |

The indicator is chosen in the extra file `INDICATOR.DAT` (two comment lines, then four values):

```text
!------------INDICATOR DAT FILE-----! (TROUBLED CELL INDICATOR FOR HYBRID DG-FV METHOD)
!--------------UCNS3D-------------------!
22		!INDICATOR_TYPE=TYPE OF INDICATOR (1=MOOD,2=SHU,3=...)
0.1		!INDICATOR_PAR1=PARAMETER 1
0.6		!INDICATOR_PAR2=PARAMETER 2
4E-1		!INDICATOR_PAR3=PARAMETER 3
```

This is the example file distributed with the code (`tests/troubled_indicator/INDICATOR.DAT`), unchanged. Type `22` is a discontinuity detector that looks at density and total energy only: for each of the two variables it sums the differences between the cell and its neighbours, divides by the largest value among them, and flags the cell when the ratio is above parameter 1 (0.1 here). Parameters 2 and 3 are not used by type 22. If `INDICATOR.DAT` is absent the code uses a different indicator (type 11, a bounds check with very small tolerances), which we did not test.

The mesh is the coarser one (N = 40, 3,710 triangles). DG P2 stores 6 coefficients per variable in each cell, so this run has 22,260 unknowns per variable, against 14,798 for the finite-volume runs. The time step is much smaller than in finite volume (see Tutorial 2): 33,781 steps to t = 2. The run takes about 11 minutes (646 s).

```bash
cd case_dg_hybrid
```

```bash
export OMP_NUM_THREADS=5
```

```bash
mpirun -np 2 ./ucns3d_p
```

![dg](figures/khi_dg_hybrid.png)

The pictures show one value per cell (the output file stores cell values only), on a mesh with half the resolution of the finite-volume one, so they look coarser than the solution really is inside the cells. The roll-up starts from the same long wave, but more of the short waves grow into separate vortices than in the finite-volume runs, and they are still distinct at t = 2. At t = 2 the density is between 0.951 and 2.149 and the vertical kinetic energy is 2.43e-2. Mass is conserved to all printed digits (1.50335142 at every output time).

In the output of a DG run the variable `q` is the troubled-cell flag (1 = the cell used the WENO reconstruction at the time of output):

![troubled](figures/khi_dg_troubled.png)

The indicator follows the density interfaces and leaves the rest of the domain to DG. The file `troubled.dat` (time, percentage of troubled cells) is written every 100 steps:

```bash
python3 ../reference/plot_troubled.py troubled.dat troubled_cells
```

![troubled history](figures/troubled_cells.png)

The fraction starts at 7.4 % (the two sharp interfaces) and grows to 28 % at t = 2 as the interfaces lengthen and wind up.

What was and was not done for this DG part: it is one run, with the example indicator settings, and only the hybrid profile 100. We did not tune the indicator threshold, did not try profile 101 or other indicator types, and did not try the modal filter (`FILTER.DAT`). The comparison with the finite-volume runs is not at equal cost or equal resolution, so no ranking of the two methods should be drawn from it.

## 9. Things to try

- Run to t = 3 or 4 (line 48) and watch the vortices of each interface merge.
- Change the Riemann solver (second value of line 30: `1` HLLC, `2` Rusanov, `3` Roe) with CWENOZ 3 and compare the thickness of the interfaces.
- Lower the central-stencil weight (last value of line 33) from `1e4` to `100` and compare the small-scale structure.
- Switch the WENO-Z weights off (third value of line 33 = `0`) and compare.
- Generate the mesh with `-setnumber N 160` and repeat the CWENOZ 3 run; expect roughly 8 times the run time. Are the short waves along the interface the same?
- In the hybrid DG case, change the threshold in `INDICATOR.DAT` (third line) from 0.1 to 0.05 or 0.2, and watch `troubled.dat` and the density field.
- Add `Recombine Surface {1};` to the `.geo` file to get quadrilaterals, whose edges are nearly aligned with the interfaces, and see how the short-wave content changes.
