# Scripts to translate input formats

These translators convert meshes in Gmsh, AFLR3 UGRID or STAR-CD format to the native UCNS3D binary format
(`GRID.cel`, `GRID.vrt`, `GRID.bnd`).

## UGRID

```
gfortran -O2 ../../src/ugrid_stream.f90 UGRID2NAT.f90 -o ugrid2nat
./ugrid2nat [file.ugrid] [file.mapbc] [--ids 4|8]
```

(`ifort`/`ifx` work the same way; no `-i4 -r8` option is needed.) With no arguments it reads `grid.ugrid`
and `grid.mapbc`.

- Byte order, integer width and real width of the UGRID file are detected from the header and the file
  size: `b8`, `lb8`, `b8l`, `lb8l` and the 32-bit-real variants are all accepted.
- The mesh is converted in blocks of 65536 records, so the translator needs about 20 MB of memory whatever
  the mesh size.
- The native files hold 4-byte integers. Above 2^31-1 cells or vertices (or with `--ids 8`) every integer
  is written as 8 bytes instead; the solver recognises either from the record length.
- `mapbc` codes: 7036/7011 inflow, 7031/7012 outflow, 6661/6662/6663/3000 symmetry or slip wall,
  4000 wall, 6100 periodic, 5000/5050 far field. Any other code stops the translator with a message.

The solver uses the same routine when it finds `grid.ugrid` and no `GRID.bnd` in the run folder.

## Gmsh

```
gfortran -O2 ../../src/gmsh_reader.f90 GMSH2NAT.f90 -o gmsh2nat
./gmsh2nat mesh.msh
```

- Reads MSH format 2.2 and 4.1, ASCII or binary, 2D or 3D, first-order elements (triangles, quadrilaterals,
  tetrahedra, hexahedra, prisms, pyramids). The dimension is detected from the elements.
- The boundary condition of each boundary comes from the name of its physical group (Physical Curve in 2D,
  Physical Surface in 3D), which must start with `inflow`/`inlet` (1), `outflow`/`outlet` (2),
  `symmetry`/`slip` (3), `wall` (4), `periodic` (5) or `farfield` (6). The cells need a physical group too.
- The output is the same as `Tutorials/tools/gmsh2ucns3d.py`: positive cell orientation, unused vertices
  removed, periodic vertex pairs made to coincide exactly. Periodic domains need their lower corner at the origin.
- The mesh is held in memory, so this translator is for meshes below 2^31-1 cells and vertices.

The solver uses the same routine when the run folder holds a `grid.msh` that starts with `$MeshFormat`
(any other `grid.msh` is read as an ANSYS Fluent mesh) and no `GRID.bnd`.

## STAR-CD

```
ifort -i4 -r8 STAR2NAT.f90
```
