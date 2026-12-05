# Tutorial 7 — Shock wave hitting a helium bubble, 2D (multicomponent flow)

| | |
|---|---|
| **Equations** | Multicomponent Euler (two ideal gases, five-equation model), 2D |
| **Method** | Finite volume: CWENO, 5th order, HLLC flux, reconstruction in primitive variables |
| **Mesh** | Quadrilaterals from Gmsh, 20,592 cells, 1.39 mm cells around the bubble (36 cells across the bubble); a finer mesh with 38,400 cells is included |
| **Boundaries** | Inflow with the post-shock state, outflow, slip walls |
| **Run time** | About 12 minutes (2 MPI processes × 5 OpenMP threads) |
| **You will learn** | The multicomponent solver and `MULTISPECIES.DAT`, how the inflow state is defined, snapshots during a run, numerical schlieren |

## 1. Goal

A Mach 1.22 shock in air runs over a cylinder of helium. This is the experiment of Haas and Sturtevant (1987) and one of the standard tests for interface-capturing schemes. Sound travels almost three times faster in helium than in air, so the shock inside the bubble runs ahead of the shock outside. The bubble is flattened, an air jet pierces it from behind and it ends up as a pair of vortices.

You will set up the two-gas model, run the case to 983 µs and plot the helium volume fraction, the density and a numerical schlieren picture at several times. You will also check that the inflow boundary is consistent with the initial condition, which is the usual place where this case goes wrong.

## 2. Files

```text
T07_shock_helium_bubble_2d/
  mesh/channel2d.geo           Gmsh script (N = cells across the channel height)
  mesh/channel2d_{72,100}.msh  Gmsh meshes (format 2.2)
  mesh/grid_{72,100}/GRID.*    the same meshes in UCNS3D native format
  case/                        ready-to-run case (mesh N = 72): GRID.*, UCNS3D.DAT, MULTISPECIES.DAT, 405.DAT
  reference/                   plotting scripts, interface positions, boundary history
  figures/                     pictures used on this page
  results/                     reference output of our runs (part of the download pack, not in the git repository)
```

## 3. Problem description

**Equations.** Two ideal gases share one velocity and one pressure. The solver advances the two partial densities α₁ρ₁ and α₂ρ₂, the momentum, the total energy and the volume fraction α₁ of the first gas (the five-equation model of Allaire et al.). Gas 1 is helium (γ = 1.66) and gas 2 is air (γ = 1.4).

**Domain.** A channel, −0.25 ≤ x ≤ 0.25 m and 0 ≤ y ≤ 0.1 m.

**Initial condition** (profile `405`, 2D branch of `initialise_euler2d` in `src/profile.f90`; SI units). The states are hard-coded in the solver:

| Region | α₁ (helium) | ρ₁ | ρ₂ | mixture ρ | u | v | p |
|---|---:|---:|---:|---:|---:|---:|---:|
| post-shock air, x < −0.10 | 0 | 0.166315789 | 1.658 | 1.658 | **+114.49** | 0 | 159060 |
| bubble, (x + 0.05)² + (y − 0.05)² ≤ 0.025² | 0.95 | 0.166315789 | 1.204 | 0.2182 | 0 | 0 | 101325 |
| air at rest, everywhere else | 0 | 0.166315789 | 1.204 | 1.204 | 0 | 0 | 101325 |

The mixture density is α₁ρ₁ + α₂ρ₂. The bubble holds 95 % helium and 5 % air by volume, which stands for the contamination of the helium in the experiment.

The two air states satisfy the jump conditions of a Mach 1.22 shock: the speed of sound in the air at rest is 343.2 m/s, so the shock moves at 418.8 m/s **in the +x direction**, from x = −0.10 towards the bubble, and the air behind it follows at 114.49 m/s. The shock reaches the bubble (at x = −0.075) after 60 µs.

**Optional file `405.DAT`.** The bubble radius can be perturbed: r(θ) = 0.025 + A cos(n θ), with θ the angle around the bubble centre. `405.DAT` has one comment line, then A (in metres), then n. This tutorial ships the file with A = 0, which gives the plain circle. Keep the file in the case folder: without it the solver never assigns A and n.

**Boundary conditions.**

| Side | Gmsh name | Code | What the solver does |
|---|---|---:|---|
| left, x = −0.25 | `inflow_postshock` | 1 | imposes the **post-shock** state (see below) |
| right, x = +0.25 | `outflow_right` | 2 | copies the interior state |
| y = 0 and y = 0.1 | `wall_channel` | 4 | slip wall |

**Where the inflow state comes from — read this before changing the case.** With `MULTISPECIES.DAT` present, the state of an inflow boundary (code 1) is not taken from the initial profile. The solver builds it from two files (`multispecies_reference_state` in `src/flow_operations.f90`):

- velocity and pressure from line 18 of `UCNS3D.DAT` (the density on that line is not used),
- the gas densities and volume fractions from the lines "inflow densities" and "inflow volume fraction" of `MULTISPECIES.DAT`.

The inflow boundary must therefore be on the post-shock side, x = −0.25, and these two files must hold exactly the post-shock row of the table above: u = +114.49, p = 159060, α = (0, 1), ρ = (0.166315789, 1.658). If the boundary codes are swapped, or the velocity is given the opposite sign as in set-ups where the shock travels from right to left, the boundary state contradicts the initial condition and a spurious wave enters the domain from the first time step. Section 7 shows what that looks like.

**Final time.** 983 µs. By then the bubble has turned into a vortex pair and the shock has left the channel.

## 4. Mesh

![mesh](figures/mesh.png)

The Gmsh script is [mesh/channel2d.geo](mesh/channel2d.geo). It makes three transfinite blocks: a uniform block of square cells for −0.15 ≤ x ≤ 0.15, where the shock meets the bubble and the bubble travels, and one stretched block at each end. `N` is the number of cells across the channel. The main run uses N = 72: the cells are 1.39 mm and the bubble is covered by 36 cells. N = 100 gives 1 mm cells and 50 cells across the bubble.

```bash
gmsh -2 channel2d.geo -setnumber N 72 -format msh2 -o channel2d_72.msh
```

```bash
python3 ../../tools/gmsh2ucns3d.py channel2d_72.msh -o grid_72
```

```text
channel2d_72.msh: 2D, 20951 nodes, 20592 cells (20592 quadrilaterals)
  extent: x [-0.25, 0.25]  y [0, 0.1]
  boundary inflow_postshock         -> code 1 (inflow  )  72 faces
  boundary outflow_right            -> code 2 (outflow )  72 faces
  boundary wall_channel             -> code 4 (wall    )  572 faces
```

For initial profile 405 the solver also lowers the order of the scheme by itself in the cells with |x| > 0.2 (`adapt_criterion` in `src/grid_p.f90`), so the two ends of the channel act as cheap buffer zones. These cells have `reduce_flag = 1` in the output.

## 5. Input files

### `MULTISPECIES.DAT`

The presence of this file switches the multicomponent model on.

```text
!------------MULTI-SPECIES DAT FILE-----!
!--------------UCNS3D-------------------!
2		!NUMBER OF SPECIES (1 = helium, 2 = air)
1.66	1.4 	!GAMMAS
0.0	1.0	!INFLOW VOLUME FRACTION
0.166315789	1.658	!INFLOW DENSITIES
0.0	0.0	!STIFFENED EOS PRESSURES
```

The last line holds the stiffened-gas pressures, which are zero for ideal gases.

### `UCNS3D.DAT`

| Line | Value in `case/UCNS3D.DAT` | Meaning |
|---:|---|---|
| 5 | `2 0 0` | 2D, no statistics, default code profile |
| 8 | `-1 405` | **multicomponent Euler equations**, initial profile 405 |
| 18 | `1.658 114.49 0.0 0.0 159060.0` | **post-shock state**: the inflow boundary uses u, v and p from this line |
| 30 | `3 1 5 1 1` | WENO, HLLC flux, **order 5**, limiter 1 (only for cells that fall back to MUSCL), generic polynomials |
| 33 | `3 5 0 1000` | reconstruction in **primitive variables**, **compact stencils (CWENO)**, default weights, central weight 1000 |
| 36 | `3 0.8 1.0 30 0.000001` | 3rd-order Runge–Kutta, CFL 0.8 |
| 39 | `0 0 1.0` | no periodic boundaries, **supersonic** type for inflow and outflow, mesh scale 1 |
| 48 | `0.000983 1000000 81000` | stop at t = 983 µs |
| 51 | `5 20 20000 50000 0` | `.vtu` output, one snapshot every **20 s of wall-clock time** |

The second value of line 39 must be `0` here. Then the inflow boundary imposes the full post-shock state and the outflow boundary simply copies the interior state. With `1` the outflow would try to hold the pressure of line 18, which is the post-shock pressure and is wrong for the right end of the channel.

Notes:

- Roe-type fluxes are not available for the multicomponent equations. Use HLLC (`1`), Rusanov (`2`) or HLL (`9`).
- For the default code profile the output interval on line 51 is measured in **wall-clock seconds**, not in simulation time. With 20 s this run writes 37 snapshots. The simulation time of each snapshot is stored inside the file, and the times will be different on another machine.

## 6. Running

1. Go to the case folder and copy (or link) the executable into it:

```bash
cd case
```

```bash
cp /path/to/ucns3d_p .
```

2. Check that `GRID.cel`, `GRID.vrt`, `GRID.bnd`, `UCNS3D.DAT`, `MULTISPECIES.DAT` and `405.DAT` are present, then run:

```bash
export OMP_NUM_THREADS=5
```

```bash
mpirun -np 2 ./ucns3d_p
```

The run takes about 12 minutes (718 s measured, 3895 time steps). `history.txt` starts with the line `multi-phase inviscid euler solver engaged`.

3. Besides the usual files the solver writes three files that are specific to this initial condition, at every time step:

| File | Content |
|---|---|
| `pos1.dat` | time, x of the most upstream cell with helium volume fraction ≥ 0.4, then the flow variables in that cell |
| `pos2.dat` | the same for the most upstream such cell near the axis y = 0.05 |
| `pos3.dat` | the same for the most downstream such cell near the axis |

4. List the simulation times of the snapshots:

```bash
python3 ../reference/plot_bubble2d.py list .
```

5. Plot volume fraction, density and schlieren at chosen times (the nearest snapshot to each time is used):

```bash
python3 ../reference/plot_bubble2d.py panels . --times 0 100e-6 230e-6 337e-6 446e-6 668e-6 983e-6 -o evolution.png
```

6. Plot the shock and interface positions and the pressure in the cells next to the two open boundaries:

```bash
python3 ../reference/plot_bubble2d.py history . -o history.png --dat history.dat
```

In ParaView, open the `OUT_*.vtu` series and colour by `volume_fraction`, `density` or `pressure`. The variables in the files are `density`, `u`, `v`, `pressure`, `rho vf1`, `rho vf2` (the partial densities), `volume_fraction` (helium) and `reduce_flag`.

## 7. Results

### Evolution of the bubble

![evolution](figures/evolution.png)

The rows show the snapshots nearest to 0, 100, 230, 337, 446, 668 and 983 µs. The schlieren picture is exp(−40 |∇ρ| / max|∇ρ|).

- **94 µs.** The shock has entered the bubble. Inside the helium the transmitted wave is ahead of the shock in the air, and a weak wave is reflected back into the shocked air.
- **230 µs.** The transmitted wave has left the bubble on the downstream side. The upstream side of the bubble is flat.
- **337 to 446 µs.** The upstream side folds inwards: an air jet forms on the axis. The waves reflected by the channel walls cross behind the bubble.
- **668 µs.** The jet has almost reached the downstream side of the bubble (on the axis it breaks through at about 750 µs).
- **983 µs.** The bubble is split into two counter-rotating vortices that are joined by a thin bridge of helium.

In these seven snapshots the helium volume fraction stays between 0 and 0.950 (largest value 0.9503) and the density between 0.218 and 2.01 kg/m³.

### Interface velocities

The straight-line fits of the positions in `pos1.dat`, `pos2.dat` and `pos3.dat` give the mean velocities of the three interfaces. The time windows are the ones of Table 2 of Coralic and Colonius (cited below), counted from the moment the shock reaches the bubble (60 µs in this set-up).

![interfaces](figures/interfaces.png)

| | Upstream interface, 10–52 µs | Jet on the axis, 140–240 µs | Downstream interface, 140–240 µs |
|---|---:|---:|---:|
| This tutorial, N = 72 | 177 m/s | 212 m/s | 148 m/s |
| This tutorial, N = 100 | 176 m/s | 215 m/s | 148 m/s |
| Haas and Sturtevant, experiment | 170 ± 17 | 230 ± 23 | 145 ± 15 |
| Coralic and Colonius, WENO5 | 173 | 230 | 145 |

The two reference rows are taken from Table 2 of V. Coralic, T. Colonius, "Finite-volume WENO scheme for viscous compressible multicomponent flows", Journal of Computational Physics 274 (2014) 95–121, doi:10.1016/j.jcp.2014.06.003, which lists their computed velocities next to the measurements of J.-F. Haas, B. Sturtevant, "Interaction of weak shock waves with cylindrical and spherical gas inhomogeneities", Journal of Fluid Mechanics 181 (1987) 41–76, doi:10.1017/S0022112087002003, with an experimental uncertainty of 10 %. The experimental values were read in that table, not in the 1987 paper, and none of these are values that we recomputed. The upstream and downstream velocities are close to the references. The jet velocity is 6.5 to 8 % below the reference value, inside the scatter of the experiment; it rises slightly with the mesh. Two cautions: the positions are cell centres, so they move in steps of one cell, and our reading of the time windows (shifted by 60 µs) is an assumption.

```bash
python3 ../reference/plot_interfaces.py . -o interfaces.png
```

### Are the boundaries clean?

![history](figures/history.png)

The left plot shows the shock position (in the row of cells at y ≈ 0.0125), and the two ends of the bubble on the axis. Before it meets the bubble the shock follows the line x = −0.10 + 418.8 t of a Mach 1.22 shock, so it moves in the +x direction at the right speed. Afterwards the front is a little ahead of that line.

The right plot shows the smallest and the largest pressure in the cells next to the inflow and outflow boundaries:

- **Inflow, x = −0.25.** The cells stay at exactly 159060 Pa and 114.49 m/s until about 640 µs. Nothing enters from the boundary: the imposed state and the initial condition agree. After 640 µs the waves that the bubble sent upstream arrive at the boundary, and the pressure there moves between 150 and 159 kPa. The boundary holds a fixed state, so it reflects part of these waves. In the 340 µs that remain, a reflected wave travels at most 0.17 m and stays upstream of x ≈ −0.08, while the bubble is at x ≈ 0.05 to 0.10. The pictures of the bubble are therefore not affected. If you run longer than about 1.2 ms they will be.
- **Outflow, x = +0.25.** The cells stay at 101325 Pa until the shock arrives at about 740 µs. After that the pressure settles near the post-shock value (157 to 159 kPa at the end).

The numbers are in [reference/history_n72.dat](reference/history_n72.dat) and [reference/history_n100.dat](reference/history_n100.dat).

### What a wrong inflow state does

To see the pitfall of section 3, we repeated the first 300 time steps on the N = 100 mesh with the wrong sign on line 18, `1.658 -114.49 0.0 0.0 159060.0`:

![inflow check](figures/inflow_check.png)

With the wrong sign the boundary pulls the gas out of the channel instead of feeding it. A strong expansion wave starts at x = −0.25 at the first time step: after 67 µs the pressure next to the boundary has fallen from 159 kPa to 97 kPa and the wave has reached x ≈ −0.19. It would overtake the shock and destroy the solution. With the correct sign the state behind the shock is flat. This is the first thing to check in a new set-up of this case: plot the pressure after a few hundred steps and make sure the region behind the shock is uniform.

```bash
python3 ../reference/plot_inflow_check.py OUT_correct.vtu OUT_wrong.vtu -o inflow_check.png
```

### Finer mesh

The same case on the N = 100 mesh (38,400 cells, 50 cells across the bubble; use `mesh/grid_100`) takes 5479 time steps and 31 minutes (1888 s).

| N = 72, t = 983 µs | N = 100, t = 983 µs |
|---|---|
| ![n72](figures/final_n72.png) | ![n100](figures/final_n100.png) |

The position and the size of the two vortices are the same on both meshes. The finer mesh shows more of the roll-up inside the vortices and a thinner helium bridge. This part of the flow does not converge with the mesh: the Euler equations have no physical viscosity, so the small scales of the interface are set by the numerical dissipation.

Run times, time steps and interface velocities are collected in [reference/runs_summary.txt](reference/runs_summary.txt).

## 8. Things to try

- Perturb the bubble: set A = 0.002 and n = 8 in `405.DAT` and see how the interface instabilities change.
- Lower the order to 3 (line 30: `3 1 3 1 1`) and compare the thickness of the interface and the run time.
- Use conserved variables for the reconstruction (line 33: `1 5 0 1000`) and look at the pressure near the interface.
- Replace the inflow by a second outflow (name both ends `outflow_…` in the `.geo` file). With the supersonic type on line 39 both ends then copy the interior state, which is how older set-ups of this case were run.
- Continue with [Tutorial 11](../T11_shock_helium_bubble_3d/README.md), the same problem in three dimensions.

