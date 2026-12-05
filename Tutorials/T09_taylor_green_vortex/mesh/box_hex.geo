// Tutorial 9 -- triply periodic box [0, 2*pi]^3, N x N x N hexahedra
// usage: gmsh -3 box_hex.geo -setnumber N 32 -format msh2 -o box_hex_32.msh
If (!Exists(N)) N = 32; EndIf          // number of cells per direction
L = 2*Pi;
Point(1) = {0, 0, 0};  Point(2) = {L, 0, 0};
Point(3) = {L, L, 0};  Point(4) = {0, L, 0};
Line(1) = {1, 2};  Line(2) = {2, 3};  Line(3) = {3, 4};  Line(4) = {4, 1};
Curve Loop(1) = {1, 2, 3, 4};
Plane Surface(1) = {1};
// structured quadrilaterals on the bottom face ...
Transfinite Curve {1, 2, 3, 4} = N + 1;
Transfinite Surface {1};
Recombine Surface {1};
// ... extruded into N layers of hexahedra
out[] = Extrude {0, 0, L} { Surface{1}; Layers{N}; Recombine; };
// out[0] = top face, out[1] = volume, out[2..5] = side faces on lines 1 (y=0), 2 (x=L), 3 (y=L), 4 (x=0)
// the nodes of opposite faces must match for periodic boundaries
Periodic Surface {out[0]} = {1}      Translate {0, 0, L};
Periodic Surface {out[3]} = {out[5]} Translate {L, 0, 0};
Periodic Surface {out[4]} = {out[2]} Translate {0, L, 0};
Physical Surface("periodic") = {1, out[0], out[2], out[3], out[4], out[5]};
Physical Volume("fluid") = {out[1]};
