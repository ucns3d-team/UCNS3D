# Very big meshes, the UGRID translator and the Gmsh reader

This page describes one set of changes to UCNS3D:

1. meshes with more than 2^31-1 (about 2.1 billion) cells or vertices, through the build option `BIGMESH=1`;
2. a UGRID translator that reads the file in pieces instead of holding it in memory;
3. a reader for Gmsh `.msh` files (2D and 3D);
4. a correction to the timing statistics of Taylor–Green runs.

A normal build behaves as before: for meshes below 2^31-1 the results and the restart files are bit-identical to the previous version.

## 1. Very big meshes (`BIGMESH=1`)

### Building

```bash
make -f Makefile COMPILER=gnu BIGMESH=1 clean all
```

`BIGMESH=1` can be combined with every compiler profile and with the GPU (`-Dxpu`) build. Always run `clean` when switching between a normal and a `BIGMESH` build.

### What the option does

Global cell and vertex numbers are stored in variables of kind `gid` and sent through MPI with the datatype `gid_mpi`, both defined in `src/gid_kinds.f90`.

| Build | Global numbers | MPI datatype | Largest mesh |
|---|---|---|---|
| normal | 32-bit | `MPI_INTEGER` | 2^31-1 cells and vertices |
| `BIGMESH=1` | 64-bit | `MPI_INTEGER8` | limited by memory |

Local (per-process) indices and MPI message counts stay 32-bit in both builds, so one MPI process must still hold fewer than 2^31-1 cells. No `-i8` flag is used.

A normal build that is given a mesh too big for it stops at start-up with a message asking for a `BIGMESH=1` build.

### Requirements for a mesh beyond 2^31-1

The solver checks these at start-up and stops with a message if one is not met:

- binary native `GRID` files and the ParMETIS partitioner (option 6), i.e. the distributed mesh path;
- non-periodic boundaries;
- partitioned VTK output (output format 6);
- in 2D: no time averaging.

ParMETIS must be built with 64-bit `idx_t`.

### Memory

Measured on a 276,480-cell mesh, WENO3, 4 MPI processes: about 20.0 kB per cell for the normal build and 21.5 kB per cell for the `BIGMESH` build, i.e. about 7% more.

### GRID files

Native `GRID` files can hold 4-byte or 8-byte numbers. The solver detects which from the record sizes, so no option is needed. The translators write 8-byte numbers only when the mesh needs them.

### Rule for new code

A variable that holds a global cell or vertex number must be declared `integer(gid)` and sent with `gid_mpi`. Convert to a local index with `gid_local(value, 'what')`, which checks the range.

## 2. UGRID translator

`src/ugrid_stream.f90` replaces the previous in-memory translator. It is used by the solver (files `grid.ugrid` and `grid.mapbc` in the run folder) and by the standalone program:

```bash
gfortran -O2 ../../src/ugrid_stream.f90 UGRID2NAT.f90 -o ugrid2nat
```

```bash
./ugrid2nat file.ugrid file.mapbc
```

- Variants `b8`, `lb8`, `b8l`, `lb8l` and `b4` are detected from the header and the file size, not from the file name.
- The output is byte-identical to the previous translator for meshes below 2^31-1.
- Memory: 21 MB instead of 179 MB on a 4-million-cell mesh.
- `--ids 8` forces 8-byte numbers in the output (for testing).
- An unknown boundary code in the `.mapbc` file is an error.

## 3. Gmsh reader

`src/gmsh_reader.f90` reads Gmsh meshes. A file `grid.msh` in the run folder that starts with `$MeshFormat` is read as Gmsh; any other `grid.msh` is read as ANSYS Fluent, as before. Standalone program:

```bash
gfortran -O2 ../../src/gmsh_reader.f90 GMSH2NAT.f90 -o gmsh2nat
```

```bash
./gmsh2nat mesh.msh
```

- Formats MSH 2.2 and 4.1, ASCII and binary, 2D and 3D, first-order elements.
- The mesh is held in memory: meshes below 2^31-1 cells and vertices only.
- It gives the same native files as `Tutorials/tools/gmsh2ucns3d.py`.

Boundary conditions come from the names of the Gmsh physical groups (`Physical Curve` in 2D, `Physical Surface` in 3D). The name must start with one of:

| Name starts with | Code | Boundary condition |
|---|---:|---|
| `inflow`, `inlet` | 1 | Inflow |
| `outflow`, `outlet` | 2 | Outflow |
| `symmetry`, `slip` | 3 | Symmetry plane or slip wall |
| `wall` | 4 | Solid wall |
| `periodic` | 5 | Periodic |
| `farfield` | 6 | Pressure far field |

The cells need a physical group too (`Physical Surface` in 2D, `Physical Volume` in 3D); its name is free.

## 4. Timing statistics of Taylor–Green runs

With initial condition 95 the diagnostic at the end of a time step already exchanges the halo and reconstructs the solution, and the first stage of the next step reuses that work. The statistics file measured `t_recon` and `t_halo` of that stage from the start time of an earlier stage, so `t_recon` and `t_comp` were too large (and the first row contained a raw clock value).

The diagnostic now times its own exchange and reconstruction, and these times are reported in `t_halo`, `t_recon` and `t_time` of the stage that reuses them. `t_comm + t_comp` equals `t_time` again. The solution is not affected.

## Testing

`tests/big_ids` contains mesh generators and an input file. In a `BIGMESH` build, the environment variable `UCNS3D_GID_TEST_SHIFT` adds a constant to every global number, so that a small mesh exercises the 64-bit path:

```bash
UCNS3D_GID_TEST_SHIFT=4294967296 mpirun -np 4 ./ucns3d_p
```

The restart file must be identical to the one of a run without the variable.

Checked with gfortran on macOS:

| Check | Result |
|---|---|
| Normal and `BIGMESH` builds against the previous version (3D mixed mesh, 2D double Mach reflection, 2D and 3D periodic) | restart files identical |
| Shifted numbers, 4 and 6 processes, restart, surface output, 8-byte `GRID` files | restart files identical |
| `-Dxpu` build run on the host, both widths | identical |
| UGRID variants | native files identical to the previous translator |
| Gmsh reader on five tutorial meshes | native files identical to the Python converter |

Not tested: a real mesh beyond 2^31-1, a real GPU, the Intel, Cray and AMD compilers, RANS wall distance, DG and implicit time stepping on the big-mesh path, pyramids in the Gmsh reader, UGRID files with 32-bit reals.

## Files

New:

| File | Purpose |
|---|---|
| `src/gid_kinds.f90` | kind and MPI datatype of global numbers, checked conversions |
| `src/ugrid_stream.f90` | streaming UGRID translator |
| `src/gmsh_reader.f90` | Gmsh reader |
| `scripts/translators/GMSH2NAT.f90` | standalone Gmsh translator |
| `tests/big_ids/` | test meshes, input file, instructions |
| `docs/BIGMESH.md` | documentation |

Changed:

| Area | Files |
|---|---|
| Build | `src/Makefile`, `src/Makefile_common` |
| Mesh reading and partitioning | `mesh_mpi_io.f90`, `mesh_local_cells.f90`, `mesh_local_nodes.f90`, `parts.f90`, `translate.f90` |
| Connectivity, stencils, boundaries | `grid_p.f90`, `grid_t.f90`, `local_pt.f90`, `prestore.f90`, `bc_p.f90`, `axisymmetric.f90` |
| Communication and memory | `communications.f90`, `memory.f90`, `declarations.f90`, `init_p.f90` |
| Input and output | `io.f90`, `checkpoint_mpi_io.f90`, `vtk_ghost_core.inc`, `main.f90` |
| Timing statistics | `time_p.f90`, `declarations.f90` |
| Translators and documentation | `scripts/translators/UGRID2NAT.f90`, `scripts/translators/README.md`, `README.md` |
