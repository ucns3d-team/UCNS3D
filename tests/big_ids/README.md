# 64-bit global IDs: test meshes and checks

Global cell and vertex IDs have their own integer kind (`integer(gid)`, see `src/gid_kinds.f90`); local
indices and per-rank counts stay default integers. The width of `gid` is chosen at build time:

```
make -f Makefile COMPILER=gnu clean all              # 32-bit IDs: up to 2^31-1 cells and vertices
make -f Makefile COMPILER=gnu BIGMESH=1 clean all    # 64-bit IDs: meshes beyond that
```

A normal build stops at start-up with a message if the mesh needs `BIGMESH=1`. A `BIGMESH` build runs
small meshes too (about 1.5 kB more memory per cell in a third-order WENO test). Meshes beyond 2^31-1
cells or vertices also need binary GRID files, a non-periodic mesh and output format 6; anything else is
refused at start-up (`check_big_mesh_support`).

A small mesh can exercise the same code as a very big one. In a `BIGMESH` build, with

```
export UCNS3D_GID_TEST_SHIFT=4294967296
```

the mesh reader adds that constant to every global cell and vertex ID. Results, `RESTART.dat` and the
solution fields of the `.vtu` files must be identical to a run without it.

- `make_box_ugrid.py NX NY NZ [--little] [--long]` writes a mixed prism/hexahedron box as `grid.ugrid`
  (b8, lb8, b8l or lb8l) with its `grid.mapbc`.
- `make_native_box.py dmr|square|box N` writes small native meshes: 2D non-periodic, 2D periodic and
  3D periodic.
- `UCNS3D.DAT` is the input file used with the UGRID box.
