#!/usr/bin/env python3
"""Small structured test meshes written directly in the native binary format (4-byte IDs).

usage: make_native_box.py dmr N        2D 4 x 1 rectangle of quadrilaterals, double-Mach-reflection boundaries
       make_native_box.py square N     2D periodic unit square of quadrilaterals
       make_native_box.py box N        3D periodic box [0, 2*pi]^3 of hexahedra

Writes GRID.cel, GRID.vrt and GRID.bnd in the current folder. Pure standard library.
"""
import math, struct, sys

def rec(fmt, *v):
    body = struct.pack('=' + fmt, *v)
    m = struct.pack('=i', len(body))
    return m + body + m

kind, N = sys.argv[1], int(sys.argv[2])
cel, vrt, bnd = [], [], []
if kind in ('dmr', 'square'):
    nx, ny, lx, ly = (4 * N, N, 4.0, 1.0) if kind == 'dmr' else (N, N, 1.0, 1.0)
    node = lambda i, j: j * (nx + 1) + i + 1
    for j in range(ny + 1):
        for i in range(nx + 1):
            vrt.append(rec('i2d', node(i, j), lx * i / nx, ly * j / ny))
    for j in range(ny):
        for i in range(nx):
            cel.append(rec('5i', len(cel) + 1, node(i, j), node(i + 1, j), node(i + 1, j + 1), node(i, j + 1)))
    def edge(a, b, code):
        bnd.append(rec('6i', len(bnd) + 1, a, b, 0, 0, code))
    per = kind == 'square'
    for i in range(nx):                                   # bottom: post-shock inflow for x < 1/6, then wall
        edge(node(i, 0), node(i + 1, 0), 5 if per else (1 if (i + 1) * lx / nx <= 1.0 / 6.0 + 1e-12 else 4))
    for j in range(ny): edge(node(nx, j), node(nx, j + 1), 5 if per else 2)       # right: outflow
    for i in range(nx): edge(node(i + 1, ny), node(i, ny), 5 if per else 3)       # top
    for j in range(ny): edge(node(0, j + 1), node(0, j), 5 if per else 1)         # left: inflow
elif kind == 'box':
    L = 2.0 * math.pi
    node = lambda i, j, k: (k * (N + 1) + j) * (N + 1) + i + 1
    for k in range(N + 1):
        for j in range(N + 1):
            for i in range(N + 1):
                vrt.append(rec('i3d', node(i, j, k), L * i / N, L * j / N, L * k / N))
    for k in range(N):
        for j in range(N):
            for i in range(N):
                cel.append(rec('9i', len(cel) + 1, node(i, j, k), node(i + 1, j, k), node(i + 1, j + 1, k), node(i, j + 1, k),
                               node(i, j, k + 1), node(i + 1, j, k + 1), node(i + 1, j + 1, k + 1), node(i, j + 1, k + 1)))
    def quad(a, b, c, d):
        bnd.append(rec('6i', len(bnd) + 1, a, b, c, d, 5))
    for a in range(N):
        for b in range(N):
            for s in (0, N):
                quad(node(a, b, s), node(a + 1, b, s), node(a + 1, b + 1, s), node(a, b + 1, s))
                quad(node(a, s, b), node(a + 1, s, b), node(a + 1, s, b + 1), node(a, s, b + 1))
                quad(node(s, a, b), node(s, a + 1, b), node(s, a + 1, b + 1), node(s, a, b + 1))
else:
    sys.exit(__doc__)
for name, data in (('GRID.cel', cel), ('GRID.vrt', vrt), ('GRID.bnd', bnd)):
    open(name, 'wb').write(b''.join(data))
print(kind, 'cells', len(cel), 'vertices', len(vrt), 'boundary faces', len(bnd))
