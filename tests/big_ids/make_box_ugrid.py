#!/usr/bin/env python3
"""Write a small mixed prism/hex box mesh as a UGRID file plus grid.mapbc.

usage: make_box_ugrid.py NX NY NZ [--little] [--long] [--out grid.ugrid]

Cells with i < NX/2 are split into two prisms, the rest stay hexahedra.
Boundary tags: 1,2 = x faces (symmetry), 3,4 = y faces (wall), 5,6 = z faces (farfield).
--little writes little-endian (lb8), --long writes 64-bit integers (b8l / lb8l).
"""
import math, struct, sys

args = sys.argv[1:]
little = '--little' in args
wide = '--long' in args
out = 'grid.ugrid'
if '--out' in args:
    out = args[args.index('--out') + 1]
nx, ny, nz = (int(a) for a in [a for a in args if a.isdigit()][:3])
e = '<' if little else '>'
ic = 'q' if wide else 'i'


def nid(i, j, k):
    return 1 + i + (nx + 1) * (j + (ny + 1) * k)


L = 2.0 * math.pi
tris, quads, ttags, qtags, prisms, hexes = [], [], [], [], [], []
half = nx // 2
for k in range(nz):
    for j in range(ny):
        for i in range(nx):
            n = [nid(i, j, k), nid(i + 1, j, k), nid(i + 1, j + 1, k), nid(i, j + 1, k),
                 nid(i, j, k + 1), nid(i + 1, j, k + 1), nid(i + 1, j + 1, k + 1), nid(i, j + 1, k + 1)]
            pr = i < half
            if pr:
                prisms.append((n[0], n[1], n[2], n[4], n[5], n[6]))
                prisms.append((n[0], n[2], n[3], n[4], n[6], n[7]))
            else:
                hexes.append(tuple(n))
            if i == 0:
                quads.append((n[0], n[4], n[7], n[3])); qtags.append(1)
            if i == nx - 1:
                quads.append((n[1], n[2], n[6], n[5])); qtags.append(2)
            if j == 0:
                quads.append((n[0], n[1], n[5], n[4])); qtags.append(3)
            if j == ny - 1:
                quads.append((n[3], n[7], n[6], n[2])); qtags.append(4)
            if k == 0:
                if pr:
                    tris.append((n[0], n[2], n[1])); ttags.append(5)
                    tris.append((n[0], n[3], n[2])); ttags.append(5)
                else:
                    quads.append((n[0], n[3], n[2], n[1])); qtags.append(5)
            if k == nz - 1:
                if pr:
                    tris.append((n[4], n[5], n[6])); ttags.append(6)
                    tris.append((n[4], n[6], n[7])); ttags.append(6)
                else:
                    quads.append((n[4], n[5], n[6], n[7])); qtags.append(6)

nn = (nx + 1) * (ny + 1) * (nz + 1)
with open(out, 'wb') as f:
    f.write(struct.pack(e + '7' + ic, nn, len(tris), len(quads), 0, 0, len(prisms), len(hexes)))
    for k in range(nz + 1):
        for j in range(ny + 1):
            for i in range(nx + 1):
                f.write(struct.pack(e + '3d', L * i / nx, L * j / ny, L * k / nz))
    for group in (tris, quads):
        for item in group:
            f.write(struct.pack(e + str(len(item)) + ic, *item))
    f.write(struct.pack(e + str(len(ttags) + len(qtags)) + ic, *(ttags + qtags)))
    for group in (prisms, hexes):
        for item in group:
            f.write(struct.pack(e + str(len(item)) + ic, *item))
with open('grid.mapbc', 'w') as f:
    f.write('6\n1 6662\n2 6662\n3 4000\n4 4000\n5 5000\n6 5000\n')
print('nodes', nn, 'tris', len(tris), 'quads', len(quads), 'prisms', len(prisms), 'hexes', len(hexes))
