# Tutorial 9 — 3D Taylor–Green vortex at Re = 1600: implicit LES on a coarse mesh

| | |
|---|---|
| **Equations** | Compressible Navier–Stokes, 3D, no turbulence model (implicit LES) |
| **Method** | Finite volume: MUSCL (2nd order) and WENO (3rd order), with and without the low-Mach correction; one Discontinuous Galerkin run (3rd order) |
| **Mesh** | Hexahedra, 32³ = 32,768 cells (main run); 48³ = 110,592 cells and 16³ = 4,096 cells for the extra runs |
| **Boundaries** | Periodic on all six faces |
| **Run time** | Main run 6 minutes; the other runs 5 to 81 minutes (2 MPI processes × 5 OpenMP threads) |
| **You will learn** | Setting the Reynolds number, the `ENERGY`-type diagnostics of the Taylor–Green profile, why a low-Mach flow needs the low-Mach correction, what "under-resolved" means in practice |

## 1. Goal

The Taylor–Green vortex starts as one large, smooth vortex pattern in a periodic box. The vortices stretch, roll up and break down into turbulence, which then decays. No turbulence model is used: the numerical scheme itself has to remove the energy at the smallest scales the mesh can carry. This is called implicit large-eddy simulation (ILES).

The case is a standard test of how much numerical dissipation a scheme has. You will compute the kinetic energy and its dissipation rate up to t = 10 and compare them with a reference direct numerical simulation (DNS).

**Read this first.** A DNS of this flow needs about 512³ points. The meshes here have 32³ and 48³ cells, so that every run fits in a tutorial. The results are therefore strongly under-resolved and do **not** match the DNS; the tutorial shows by how much, and why.

## 2. Files

```text
T09_taylor_green_vortex/
  mesh/box_hex.geo              Gmsh script (parameter N = cells per direction)
  mesh/box_hex_{16,32,48}.msh   Gmsh meshes (format 2.2)
  mesh/grid_{16,32,48}/GRID.*   the same meshes in UCNS3D native format
  case/                         ready-to-run case: MUSCL 2nd order + low-Mach correction on the 32³ mesh
  reference/                    energy histories of all runs, summary table, python scripts
  figures/                      pictures used on this page
  results/<run_name>/           reference output of our runs (part of the download pack, not in the git repository):
                                history.txt, log.txt, energy.dat, UCNS3D.DAT and OUT_*.vtu of the six runs quoted below
```

## 3. Problem description

**Equations.** The compressible Navier–Stokes equations for an ideal gas, γ = 1.4, Prandtl number 0.71.

**Domain.** The cube 0 ≤ x, y, z ≤ 2π.

**Initial condition** (profile `95`, subsonic branch). The profile is written in coordinates shifted by π, X = x − π, Y = y − π, Z = z − π:

```text
ρ = 1
u =  sin X cos Y cos Z
v = −cos X sin Y cos Z
w =  0
p = 100 + (ρ/16) (cos 2Z + 2) (cos 2X + cos 2Y)
```

The reference velocity is U = 1 and the reference length is L = 1 (the wavelength is 2π), so one time unit is L/U. The speed of sound is √(γ·100) = 11.8, which gives a Mach number of 0.085: the flow is nearly incompressible, as in the reference DNS.

Profile 95 has two branches, selected by the second entry of line 39 (`boundtype`). With `1` you get the low-Mach set-up above, which is the one used here. With `0` the mean pressure is 1/(γ·1.25²) and the density follows the pressure; that is a different, compressible test case (Mach 1.25) and its results cannot be compared with the incompressible DNS.

**Reynolds number.** Re = ρ U L / μ = 1600. UCNS3D computes the viscosity from line 18 and line 24 of `UCNS3D.DAT` as μ = (density × U-velocity × characteristic length) / Reynolds number, so here μ = 1 × 1 × 1 / 1600. The free-stream values of line 18 are not used for anything else in this case, but they must be set consistently:

- the U-velocity must be 1 (with 0 the viscosity would be zero),
- the pressure must be 100, because the viscosity law (Sutherland) uses the temperature p/ρ of line 18 as its reference temperature.

**Boundary conditions.** Periodic in all three directions (boundary code 5).

**Final time.** t = 10.

**Diagnostics.** For profile 95 the code writes a file `energy.dat` with one line per time step:

| Column | Content |
|---:|---|
| 1 | time |
| 2 | K / K₀, the volume-integrated kinetic energy ½ρ(u² + v² + w²) divided by its initial value. The exact initial mean value is K₀ = 1/8 |
| 3 | −dK/dt, where K is the mean kinetic energy per unit volume (the integral divided by (2π)³), from the difference between two time steps |
| 4 | enstrophy divided by its initial value. The enstrophy is the volume integral of ½ρ\|ω\|², ω being the vorticity. The exact initial mean value is 3/8. (Not written by the DG solver.) |

In an incompressible flow −dK/dt = 2ν × (mean enstrophy), with ν = μ/ρ. In a simulation the left side is the total dissipation (physical + numerical) and the right side is the part that the resolved velocity gradients account for. The difference is the numerical dissipation. At t = 0 the exact value of both is 2 × (1/1600) × 3/8 = 4.69e-4.

Column 3 is a difference of a 7-digit number over one small time step and is noisy. The scripts of this tutorial compute −dK/dt from column 2 over windows of 0.1 time units instead.

**Reference.** DNS with a dealiased pseudo-spectral code on 512³ points: W.M. van Rees, A. Leonard, D.I. Pullin, P. Koumoutsakos, "A comparison of vortex and pseudo-spectral methods for the simulation of periodic vortical flows at high Reynolds numbers", Journal of Computational Physics 230 (2011) 2794–2805, doi:10.1016/j.jcp.2010.11.031. Time is counted in units of L/U, as here, and the dissipation rate has a single peak at t ≈ 9 (stated for example in J.R. DeBonis, "Solutions of the Taylor-Green vortex problem using high-resolution explicit finite difference methods", NASA/TM-2013-217850, which compares with this DNS). The star in the plots marks a peak value of about 0.0129 at t = 9.0. **This peak value is approximate and unverified:** it was typed from memory, we do not have the tabulated DNS curve, and we could not confirm the number in a source that we read. Use it as an indication of the level only. The classical reference is M.E. Brachet, D.I. Meiron, S.A. Orszag, B.G. Nickel, R.H. Morf, U. Frisch, "Small-scale structure of the Taylor–Green vortex", Journal of Fluid Mechanics 130 (1983) 411–452, doi:10.1017/S0022112083001159.

## 4. Mesh

![mesh](figures/mesh_32.png)

The Gmsh script is [mesh/box_hex.geo](mesh/box_hex.geo). A square with N × N structured quadrilaterals (`Transfinite` + `Recombine`) is extruded in N layers, which gives N³ hexahedra. Two points matter for UCNS3D:

- **The box starts at the origin** and has side 2π. UCNS3D pairs periodic faces by their coordinates, and profile 95 expects exactly this box.
- **Opposite faces have matching nodes.** The three `Periodic Surface` lines tell Gmsh to copy the nodes of one face to the opposite one. All six faces are in one physical group called `periodic`.

Generate the mesh and convert it to the native format (skip this if you use the files provided):

```bash
gmsh -3 box_hex.geo -setnumber N 32 -format msh2 -o box_hex_32.msh
```

```bash
python3 ../../tools/gmsh2ucns3d.py box_hex_32.msh -o grid_32
```

```text
  periodic: 3267 node pairs made to coincide exactly
box_hex_32.msh: 3D, 35937 nodes, 32768 cells (32768 hexahedra)
  extent: x [0, 6.28319]  y [0, 6.28319]  z [0, 6.28319]
  boundary periodic                 -> code 5 (periodic)  6144 faces
```

The old set-ups of this case use a unit cube and the entry `scaler` on line 39 (the coordinates are divided by it, so 0.1591549 = 1/(2π) stretches the cube to 2π). Here the mesh already has the right size and `scaler` is 1.

## 5. Setting up `UCNS3D.DAT`

The lines that matter (values of `case/UCNS3D.DAT`):

| Line | Value | Meaning |
|---:|---|---|
| 5 | `3 0 0` | 3D, no statistics, default code profile |
| 8 | `1 95` | **Navier–Stokes**, initial profile 95 (Taylor–Green vortex) |
| 11 | `0 0 0` | no turbulence model |
| 18 | `1.0 1.0 0.0 0.0 100.0` | density 1, U-velocity 1, pressure 100: used for the viscosity (see section 3) |
| 24 | `1.4 0.71 1600 1.0` | γ, Prandtl number, **Reynolds number 1600**, characteristic length 1 |
| 30 | `2 1 2 7 1` | MUSCL, HLLC Riemann solver, 2nd order, Venkatakrishnan limiter |
| 33 | `1 0 0 1000` | only used by WENO: conserved variables, default stencils, central weight 1000 |
| 36 | `4 1.3 1.0 30 0.000001` | 4th-order Runge–Kutta, CFL 1.3 |
| 39 | `1 1 1.0` | **periodic** on, **subsonic branch of profile 95**, mesh scale 1 |
| 42 | `0 1` | least-squares gradients, **low-Mach correction on** |
| 48 | `10.0 1000000 81000` | stop at t = 10 |
| 51 | `5 40 20000 50000 0` | `.vtu` output, one file every 40 seconds of wall-clock time |

Notes:

- The old `UCNS3D.DAT` files of this case have `2` (Euler) on line 8 and a zero velocity on line 18. That is the inviscid Taylor–Green vortex. For Re = 1600 you need `1` on line 8 and the values of lines 18 and 24 above. The code confirms the value at the top of `history.txt`: `----reynolds number:   1600.00`.
- With the default code profile the output interval on line 51 is in **wall-clock seconds**, so you cannot ask for a file at a given simulation time. The file name carries the iteration number, and the file itself stores the time (ParaView shows it; `python3 ../../tools/ucns3d_post.py info OUT_1670.vtu` prints it).
- The time step is Δt = CFL · h / (6 (|u| + c)) for a cube of side h. With c = 11.8 this is 3.3e-3 on the 32³ mesh: about 3,000 steps to t = 10. The low Mach number makes this case expensive for an explicit compressible solver, because the time step follows the speed of sound while the flow evolves with U = 1.

The other schemes used on this page need these changes:

| Run | Line 30 | Line 42 | Mesh |
|---|---|---|---|
| MUSCL 2, no correction | `2 1 2 7 1` | `0 0` | 32³ |
| MUSCL 2 + low-Mach (the case folder) | `2 1 2 7 1` | `0 1` | 32³ |
| WENO 3 + low-Mach | `3 1 3 7 1` | `0 1` | 32³ |
| MUSCL 2 + low-Mach, finer mesh | `2 1 2 7 1` | `0 1` | 48³ |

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

The run takes 2,960 time steps and about 6 minutes (0.12 seconds per step).

3. Look at what was written:

| File | Content |
|---|---|
| `history.txt` | set-up log, then one line per time step (iteration, time step, time) |
| `energy.dat` | kinetic energy, dissipation rate and enstrophy at every time step (section 3) |
| `OUT_*.vtu` | solution files: density, u, v, w, pressure |
| `RESTART.dat` | checkpoint; **delete it before starting a fresh run**. Delete `energy.dat` as well: the code opens it as a new file at the first step |

4. Plot the energy history against the runs of this tutorial:

```bash
python3 ../reference/tgv_post.py energy my_energy "my run=energy.dat" "reference run=../reference/energy_muscl2_lm_32.dat"
```

5. Make pictures of the flow. The first command draws the vorticity magnitude on the plane x = π, the second an iso-surface of the Q-criterion (it needs the python package `vtk`). Replace the file names by the ones of your run:

```bash
python3 ../reference/tgv_post.py slices slices.png OUT_0.vtu OUT_1003.vtu OUT_1670.vtu OUT_2673.vtu
```

```bash
python3 ../reference/tgv_post.py iso iso.png OUT_1670.vtu 0.5
```

In ParaView the same picture is obtained with the filters *Cell Data to Point Data*, *Gradient* (of the velocity vector, with the Q-criterion option) and *Contour*.

## 7. Results

### 7.1 The flow

Vorticity magnitude on the plane x = π at four times (MUSCL 2 + low-Mach correction, 32³). The smooth initial vortices are stretched into thin sheets, which roll up and break down:

![slices](figures/vorticity_slices_muscl2_lm.png)

Iso-surfaces Q = 0.5 coloured by the velocity magnitude, at t = 5.6 and t = 9.0 (same run). Q and the vorticity are computed by the script from the cell values with central differences:

![iso 5.6](figures/q_iso_muscl2_lm_t5.6.png)

![iso 9.0](figures/q_iso_muscl2_lm_t9.0.png)

At the DNS resolution the flow at t = 9 is full of fine vortex tubes. On 32³ cells only a few thick structures are left: everything smaller than a few cells has been removed by the scheme.

### 7.2 Kinetic energy and dissipation rate

![energy](figures/energy_dissipation.png)

LM = low-Mach correction. The DG run (purple) is described in section 7.5.

| Run | Mesh | Peak of −dK/dt | Time of the peak | K/K₀ at t = 5 | K/K₀ at t = 10 | −dK/dt at the first step |
|---|---|---:|---:|---:|---:|---:|
| DNS (van Rees et al. 2011) | 512³ | about 0.0129 (unverified, see section 3) | about 9 | | | 4.69e-4 (exact) |
| MUSCL 2, no correction | 32³ | 0.0161 | 2.3 | 0.479 | 0.231 | 8.68e-3 |
| MUSCL 2 + low-Mach | 32³ | 0.0125 | 5.4 | 0.772 | 0.389 | 1.01e-3 |
| WENO 3 + low-Mach | 32³ | 0.0131 | 5.6 | 0.790 | 0.417 | 8.36e-4 |
| MUSCL 2 + low-Mach | 48³ | 0.0125 | 5.9 | 0.833 | 0.425 | 6.68e-4 |
| DG P2 (3rd order), no correction | 16³ (40,960 degrees of freedom) | 0.0161 | 6.0 | 0.783 | 0.411 | see 7.5 |

What the numbers say:

- **Without the low-Mach correction the result is useless.** The dissipation of an upwind scheme is proportional to the speed of sound, which is 12 times the flow velocity here. Already at the first step MUSCL 2 dissipates 18 times more than the physical value, the energy starts to drop at once and the "peak" at t = 2.3 is purely numerical. The same happens with 3rd-order schemes on this mesh: in 20-step tests the first-step value was 6.2e-3 for WENO 3 and 5.6e-4 for WENO 5 (physical value 4.7e-4).
- **The low-Mach correction (line 42) removes most of this.** It reduces the jump of the velocity at the cell faces in proportion to the local Mach number before the Riemann solver is called. The early laminar phase is then nearly right (energy loss of 3 % at t = 2.5 on the 48³ mesh) and the breakdown takes place.
- **The peak is at the wrong time.** All corrected runs peak near t = 5.4 to 5.9 instead of t = 9. The peak *value* is close to the approximate DNS value quoted above, but this is a coincidence of the resolution and not an agreement: on a coarse mesh the energy reaches the smallest resolved scale early, and is removed there by the scheme.
- **Scheme order and mesh.** WENO 3 keeps slightly more energy than MUSCL 2 on the same mesh, for ten times the cost. Going from 32³ to 48³ with MUSCL 2 moves the peak later (5.4 to 5.9) and keeps more energy, at 5 times the cost. Both changes go in the right direction, slowly.

### 7.3 How much of the dissipation is physical?

![resolved](figures/resolved_dissipation.png)

The solid lines are the measured −dK/dt, the dashed lines are 2ν × enstrophy, the dissipation that the resolved velocity gradients produce through the viscous terms. In a DNS the two coincide. Here, at the peak, the viscous part is 0.0010 of 0.0125 on the 32³ mesh (8 %) and 0.0015 of 0.0125 on the 48³ mesh (12 %). The rest is numerical dissipation, acting as the sub-grid model. This is what "implicit LES" means, and it is also why the result depends on the scheme.

The same four runs at the time of their peak (plane x = π). Without the correction the vortex sheets are smeared out; the finer mesh carries vorticity twice as strong:

![schemes](figures/vorticity_slices_schemes.png)

### 7.4 Cost

Measured with 2 MPI processes × 5 OpenMP threads:

| Run | Mesh | Set-up | Seconds per step | Steps to t = 10 | Total wall time |
|---|---|---:|---:|---:|---:|
| MUSCL 2, no correction | 32³ | 0.5 s | 0.10 | 2,942 | 5.0 min |
| MUSCL 2 + low-Mach | 32³ | 0.5 s | 0.12 | 2,960 | 5.9 min |
| WENO 3 + low-Mach | 32³ | 10 s | 1.28 | 2,962 | 63.5 min |
| MUSCL 2 + low-Mach | 48³ | 1.8 s | 0.41 | 4,471 | 30.5 min |
| DG P2, CFL 1.2, RK3 | 16³ | 0.9 s | 0.60 | 7,997 | 80.5 min |
| WENO 5 (first 25 steps only) | 32³ | 314 s | 15 | about 3,000 | about 13 hours (not run) |

The 5th-order WENO scheme, which the published studies of this case use on 64³ to 128³ meshes, has 7 stencils of about 110 cells per hexahedron and is far outside the 30-minute budget of a tutorial on 10 cores. That is why this page uses low-order schemes.

### 7.5 Discontinuous Galerkin on a coarser mesh

The same problem was run once with the pure DG solver: code profile 102, 3rd order (polynomials of degree 2, 10 unknowns per cell and variable) on the 16³ mesh. That is 40,960 degrees of freedom, close to the 32,768 cells of the finite-volume runs. The changes with respect to `case/UCNS3D.DAT` are:

| Line | Value | Meaning |
|---:|---|---|
| 5 | `3 0 102` | code profile 102: pure DG |
| 30 | `1 1 3 7 4` | no limiter, HLLC, 3rd order, DG basis (`poly` = 4) |
| 36 | `3 1.2 1.0 30 0.000001` | 3rd-order Runge–Kutta, CFL 1.2 |
| 42 | `0 0` | low-Mach correction off |
| 51 | `5 2.5 20000 50000 0` | with profile 102 the output interval is in **simulation time**: one file every 2.5 time units |

The mesh is `mesh/grid_16`. The run is stable to t = 10 and needs 7,997 steps and 80.5 minutes, so it is well outside the 30-minute budget and is given here as a reference only (its output is in `results/dg_p2_16`).

- For DG the code divides the time step by a further factor (2p + 1) = 5, so Δt = CFL · h / (30 (|u| + c)) = 1.2e-3 with CFL 1.2. A short test with CFL 0.15 (the value used in the 2D advection tutorial) was stable too, but would need about 65,000 steps.
- The DG curve is the purple line in the figure of section 7.2. With the same number of unknowns its early evolution is close to the corrected finite-volume runs although no low-Mach correction is used. Its dissipation peak is higher (0.0161 at t = 6.0) and is followed by a dip and a second rise; like the others it is far too early.
- During the first few steps the DG run reports a small negative −dK/dt (the kinetic energy rises by 8e-6 of its value before it starts to decay). After t = 0.05 the value is 5.1e-4, close to the exact 4.69e-4.
- The DG solver writes only three columns to `energy.dat` (no enstrophy), and the `.vtu` files contain the cell averages only, so pictures made from them show 16³ values and look coarser than the solution really is.
- This is the only 3D Navier–Stokes DG run we made. It was not checked against a finer DG run or another DG code.

### 7.6 A run that failed

The linear (unlimited) 3rd-order scheme, line 30 = `1 1 3 7 1`, with the low-Mach correction ran to t = 10 in 30.5 minutes without stopping, but the result is wrong: from t ≈ 4 the kinetic energy grows instead of decaying, from 0.90 to 3.2 times its initial value at t = 5, and it is still 3.5 at t = 10. The correction removes the dissipation that the unlimited scheme needs for stability. The history is kept in [reference/energy_linear3_lm_32.dat](reference/energy_linear3_lm_32.dat) as a warning: always look at `energy.dat`, a run that finishes is not necessarily a good run. The low-Mach correction should be used with MUSCL or WENO.

All the numbers of this section are in [reference/summary.txt](reference/summary.txt); the energy histories are the files `reference/energy_*.dat`.

## 8. Things to try

- Change the limiter of the MUSCL scheme (4th entry of line 30) and see how the dissipation peak moves.
- Run the 48³ mesh with WENO 3 + low-Mach (expect about 5 hours on 10 cores).
- Set `boundtype` (line 39, second entry) to 0. This is the compressible Taylor–Green vortex at Mach 1.25; the time step is about 7 times larger. Do not compare it with the incompressible DNS.
- If you have more cores, run 64³ or 96³ with WENO 5 (`3 1 5 7 1`, low-Mach correction off) up to t = 20 and see the peak move towards t = 9.
- Use line 8 = `2 95` (Euler) to compute the inviscid Taylor–Green vortex, where all the dissipation is numerical.
