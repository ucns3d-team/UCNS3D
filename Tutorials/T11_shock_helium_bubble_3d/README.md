# Tutorial 11 — Shock wave hitting a helium bubble, 3D (multicomponent flow)

| | |
|---|---|
| **Equations** | Multicomponent Euler (two ideal gases, five-equation model), 3D |
| **Method** | Finite volume: CWENO, 3rd order, HLLC flux |
| **Mesh** | Hexahedra from Gmsh, 108,544 cells, 3.125 mm cells around the bubble (16 cells across the bubble) |
| **Boundaries** | Inflow with the post-shock state, outflow, slip walls |
| **Run time** | About 29 minutes (2 MPI processes × 5 OpenMP threads) |
| **You will learn** | A 3D multicomponent run from a Gmsh hexahedral mesh, plane cuts and isosurfaces of a 3D solution |

## 1. Goal

This is the three-dimensional version of [Tutorial 7](../T07_shock_helium_bubble_2d/README.md): the helium cylinder becomes a helium sphere in a square channel. The physics is the same up to the point where the bubble is pierced by the air jet. After that the 2D bubble becomes a vortex pair, while the sphere becomes a **vortex ring**.

The mesh of this tutorial is deliberately coarse so that the run fits in half an hour on ten cores. The aim is to show the complete 3D workflow (Gmsh hexahedra, run, cuts, isosurface), not to give a converged solution. Read Tutorial 7 first: the input files and the rule for the inflow boundary are explained there.

## 2. Files

```text
T11_shock_helium_bubble_3d/
  mesh/channel3d.geo           Gmsh script (N = cells across the channel)
  mesh/channel3d_32.msh        Gmsh mesh (format 2.2)
  mesh/grid_32/GRID.*          the same mesh in UCNS3D native format
  case/                        ready-to-run case: GRID.*, UCNS3D.DAT, MULTISPECIES.DAT
  reference/                   plotting and rendering scripts, interface positions, boundary history
  figures/                     pictures used on this page
  results/                     reference output of our run (part of the download pack, not in the git repository)
```

## 3. Problem description

**Equations.** The same two-gas model as in Tutorial 7, now with three velocity components. Gas 1 is helium (γ = 1.66), gas 2 is air (γ = 1.4).

**Domain.** A square channel, −0.25 ≤ x ≤ 0.25 m, 0 ≤ y ≤ 0.1 m, 0 ≤ z ≤ 0.1 m.

**Initial condition** (profile `405` in `initialise_euler3d`, `src/profile.f90`; SI units), hard-coded in the solver:

| Region | α₁ (helium) | ρ₁ | ρ₂ | mixture ρ | u | v, w | p |
|---|---:|---:|---:|---:|---:|---:|---:|
| post-shock air, x < −0.10 | 0 | 0.166315789 | 1.658 | 1.658 | **+114.49** | 0 | 159060 |
| bubble, (x + 0.05)² + (y − 0.05)² + (z − 0.05)² ≤ 0.025² | 0.95 | 0.166315789 | 1.204 | 0.2182 | 0 | 0 | 101325 |
| air at rest, everywhere else | 0 | 0.166315789 | 1.204 | 1.204 | 0 | 0 | 101325 |

The shock is a Mach 1.22 shock. It starts at x = −0.10 and moves in the **+x direction** at 418.8 m/s. The optional file `405.DAT` of Tutorial 7 has no effect in 3D.

**Boundary conditions.**

| Side | Gmsh name | Code | What the solver does |
|---|---|---:|---|
| x = −0.25 | `inflow_postshock` | 1 | imposes the **post-shock** state: u, v, w, p from line 18 of `UCNS3D.DAT`, densities and volume fractions from `MULTISPECIES.DAT` |
| x = +0.25 | `outflow_right` | 2 | copies the interior state |
| y = 0, y = 0.1, z = 0, z = 0.1 | `wall_channel` | 4 | slip wall |

As in 2D, the inflow boundary has to be on the post-shock side and line 18 has to hold the post-shock velocity with its sign: u = **+114.49**. A set-up with the inflow at x = +0.25 or with u = −114.49 does not match this initial condition.

**Final time.** 700 µs. This is shorter than the 983 µs of Tutorial 7; it keeps the run within 30 minutes and it ends just as the first waves reach the two ends of the channel (section 7).

## 4. Mesh

![mesh](figures/mesh.png)

The Gmsh script is [mesh/channel3d.geo](mesh/channel3d.geo). The plane z = 0 is meshed with three transfinite blocks of quadrilaterals, exactly as in 2D, and then extruded in z with `Extrude { ... Layers{N}; Recombine; }`, which turns the quadrilaterals into hexahedra.

- For −0.12 ≤ x ≤ 0.08 the cells are cubes of size h = 0.1/N. This zone holds the shock–bubble interaction and the path of the bubble up to the final time.
- Outside it the cells grow in x by 8 % per cell towards the two ends.
- The names of the physical surfaces give the boundary codes. `Extrude` returns the new surfaces in a fixed order (top, volume, then the sides in the order of the curve loop), which the script uses to pick the inflow and outflow faces.

With N = 32 the cells are 3.125 mm and the bubble (diameter 50 mm) is covered by **16 cells**. This is a coarse mesh. For comparison, the 2D tutorial has 50 cells across the bubble.

```bash
gmsh -3 channel3d.geo -setnumber N 32 -format msh2 -o channel3d_32.msh
```

```bash
python3 ../../tools/gmsh2ucns3d.py channel3d_32.msh -o grid_32
```

```text
channel3d_32.msh: 3D, 116523 nodes, 108544 cells (108544 hexahedra)
  extent: x [-0.25, 0.25]  y [0, 0.1]  z [0, 0.1]
  boundary inflow_postshock         -> code 1 (inflow  )  1024 faces
  boundary outflow_right            -> code 2 (outflow )  1024 faces
  boundary wall_channel             -> code 4 (wall    )  13568 faces
```

## 5. Input files

`MULTISPECIES.DAT` is the same file as in Tutorial 7:

```text
!------------MULTI-SPECIES DAT FILE-----!
!--------------UCNS3D-------------------!
2		!NUMBER OF SPECIES (1 = helium, 2 = air)
1.66	1.4 	!GAMMAS
0.0	1.0	!INFLOW VOLUME FRACTION
0.166315789	1.658	!INFLOW DENSITIES
0.0	0.0	!STIFFENED EOS PRESSURES
```

The lines of `UCNS3D.DAT` that matter:

| Line | Value in `case/UCNS3D.DAT` | Meaning |
|---:|---|---|
| 5 | `3 0 0` | **3D**, no statistics, default code profile |
| 8 | `-1 405` | multicomponent Euler equations, initial profile 405 |
| 18 | `1.658 114.49 0.0 0.0 159060.0` | **post-shock state**: the inflow boundary uses u, v, w and p from this line |
| 30 | `3 1 3 1 1` | WENO, HLLC flux, **order 3**, limiter 1 (only for cells that fall back to MUSCL), generic polynomials |
| 33 | `1 5 0 1000` | conserved variables, **compact stencils (CWENO)**, default weights, central weight 1000 |
| 36 | `3 0.9 1.0 30 0.000001` | 3rd-order Runge–Kutta, CFL 0.9 |
| 39 | `0 0 1.0` | no periodic boundaries, supersonic type for inflow and outflow, mesh scale 1 |
| 48 | `0.0007 1000000 81000` | stop at t = 700 µs |
| 51 | `5 150 20000 50000 0` | `.vtu` output, one snapshot every **150 s of wall-clock time** |

The scheme is cheaper than in Tutorial 7 (order 3 instead of 5, conserved variables) to keep the 3D run short. As in 2D, the solver lowers the order by itself in the cells with |x| > 0.2.

## 6. Running

1. Go to the case folder and copy (or link) the executable into it:

```bash
cd case
```

```bash
cp /path/to/ucns3d_p .
```

2. Check that `GRID.cel`, `GRID.vrt`, `GRID.bnd`, `UCNS3D.DAT` and `MULTISPECIES.DAT` are present, then run:

```bash
export OMP_NUM_THREADS=5
```

```bash
mpirun -np 2 ./ucns3d_p
```

The run takes about 29 minutes (1716 s measured, 1559 time steps) and writes 13 snapshots of 16 MB each. The snapshot times depend on the speed of your machine.

3. List the simulation times of the snapshots:

```bash
python3 ../reference/plot_bubble3d.py list .
```

4. Plot the mid-plane z = 0.05 at chosen times:

```bash
python3 ../reference/plot_bubble3d.py slices . --times 0 126e-6 233e-6 347e-6 474e-6 609e-6 700e-6 -o slices.png
```

5. Render the isosurface of the helium volume fraction without opening a window:

```bash
python3 ../reference/render_iso.py OUT_0.vtu OUT_402.vtu OUT_814.vtu OUT_1091.vtu OUT_1373.vtu OUT_1559.vtu -o isosurface.png
```

6. Plot the shock and bubble positions and the pressure next to the open boundaries:

```bash
python3 ../reference/plot_bubble3d.py history . -o history.png --dat history.dat
```

In ParaView: open the `OUT_*.vtu` series, apply *Slice* (normal z, origin z = 0.05) and colour by `volume_fraction`; for the isosurface apply *Cell Data to Point Data* and then *Contour* by `volume_fraction` at 0.5.

## 7. Results

### Mid-plane

![slices](figures/slices.png)

The early stages look like the 2D case: the wave inside the helium runs ahead (126 µs), the upstream side becomes flat (233 µs) and then folds inwards (347 µs). From 474 µs on the two lobes in the cut are the cross-section of a **ring**: the air jet goes through the middle of the bubble.

With 16 cells across the bubble the interface is smeared over a few cells, and the helium is diluted as the ring forms: the largest volume fraction is 0.950 at t = 0, 0.927 at 347 µs, 0.901 at 474 µs and 0.859 at 700 µs. Compare this with Tutorial 7, where the largest value stays at 0.95. Treat the 3D pictures as qualitative.

### Isosurface

![isosurface](figures/isosurface.png)

The surface is the helium volume fraction 0.5, coloured by the streamwise velocity u. The grey plane is the density on z = 0.05, which shows the position of the shock. The sphere is flattened into a cap, the back of the cap moves faster than the front (red and yellow against green), and it is pushed through to make the ring.

The picture is made by `reference/render_iso.py` with the `vtk` Python package in off-screen mode.

### Checks

![history](figures/history.png)

- **Direction and speed of the shock.** The shock moves in the +x direction. In the corner of the channel it goes from x = −0.103 at t = 0 to x = +0.100 at 474 µs, a mean speed of 428 m/s. The exact value for Mach 1.22 is 418.8 m/s; the difference is 1.5 cells over that distance.
- **Helium volume.** The integral of the volume fraction falls from 6.22 × 10⁻⁵ m³ to 4.75 × 10⁻⁵ m³ when the shock compresses the bubble and then stays constant to within 2 %. The ratio 0.764 agrees with the isentropic compression of helium by the pressure ratio 159060/101325, which gives 0.762.
- **Inflow boundary, x = −0.25.** The cells next to the boundary stay at 159060 Pa and 114.49 m/s (five digits) until 347 µs. No wave enters from the boundary. At the end of the run the first upstream-running waves from the bubble have arrived: 158.45 to 158.54 kPa and 115.3 to 115.5 m/s at 700 µs, a change of 0.4 %.
- **Outflow boundary, x = +0.25.** The cells stay at 101325 Pa until 609 µs. At 700 µs the shock is at x = 0.19 in the stretched part of the mesh, where it is spread over several long cells, and its front has raised the pressure at the boundary by 0.2 %.

The numbers are in [reference/history.dat](reference/history.dat) and [reference/runs_summary.txt](reference/runs_summary.txt).

For this mesh the solver writes only `pos1.dat` (the most upstream point with helium volume fraction above 0.1, every 100 time steps). `pos2.dat` and `pos3.dat` need cell centres within 1.5 mm of the channel axis, and with an even number of cells of 3.125 mm there are none. No comparison with reference interface velocities is made in this tutorial.

## 8. Things to try

- Continue to 983 µs (line 48). The shock then leaves through the outflow boundary and the waves reflected by the bubble reach the inflow boundary, as in Tutorial 7. Expect about 40 minutes (extrapolated from the run time above; we did not run it).
- Refine: N = 40 gives 2.5 mm cells and 20 cells across the bubble. The cost grows roughly as N⁴.
- Raise the order to 4 or 5 on line 30 and compare the largest volume fraction at the final time with the values above. We did not run these.
- Use the symmetry of the problem: mesh only the quarter 0.05 ≤ y, z ≤ 0.1 and name the two planes y = 0.05 and z = 0.05 `symmetry_…`. For the same cost the cells can then be about 1.4 times smaller. We did not run this.
- Use an odd N (for example 33) so that a row of cells lies on the axis and the solver can write `pos2.dat` and `pos3.dat` (not tested).

